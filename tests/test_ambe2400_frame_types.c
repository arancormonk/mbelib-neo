// SPDX-License-Identifier: GPL-2.0-or-later AND ISC
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 *
 * D-STAR parameter bit positions from mbelib (https://github.com/szechyjs/mbelib), ISC license:
 * Copyright (C) 2010 mbelib Author
 * GPG Key ID: 0xEA5EFE2C (9E7A 5527 9CDC EBF7 BF1B  D772 4F98 E863 EA5E FE2C)
 * Permission notice and disclaimer: docs/upstream-mbelib-attribution.md
 */

/**
 * @file
 * @brief D-STAR (AMBE 3600x2400) frame classes outside plain voice.
 *
 * DVSI's AMBE-3000 plays b0 125, a b0 126 tone frame whose index carries no
 * tone, and b0 127 frames sample for sample as it plays a lost frame. These
 * tests pin the library's matching rules: such a frame repeats the previous
 * frame exactly as a frame with too many errors does, through every decode
 * API, and counts toward the repeat limit; b0 120..124 (the null frame
 * included) stay voice; a b0 126 tone frame plays at any volume; the all-ones
 * DV frame is a b0 127 frame like any other.
 */

#include <assert.h>
#include <float.h>
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "ambe2400_held_history.h"
#include "ambe3600x2400_internal.h"
#include "ambe_common.h"
#include "dstar_tone_train_oracle.h"
#include "error_state_reference.h"
#include "mbe_adaptive.h"
#include "mbe_pcm_convert.h"
#include "mbe_subframe.h"
#include "mbe_tone.h"
#include "mbe_unvoiced_fft.h"
#include "mbelib-neo/mbelib.h"
#include "running_extrema.h"

#define NVOICE 6

/* int16 output of one frame, as the short entry points round it. */
static void
to_int16(const float* pcm, short* out) {
    mbe_floattoshort_nearest(pcm, out);
}

/* The D-STAR path's float output limit, int16 full scale on the float scale
 * (32767 / 7 and the float nearest -32768 / 7), applied by the test itself. */
#define DSTAR_UPPER 4681.0f
#define DSTAR_LOWER (-4681.14306640625f)

static float
full_scale(float v) {
    return (v > DSTAR_UPPER) ? DSTAR_UPPER : ((v < DSTAR_LOWER) ? DSTAR_LOWER : v);
}

/* The tone of D-STAR index `index` at the volume `bits` carry, as the D-STAR
 * path plays it: the library's tone renderer unlimited, from the phases
 * `state` carries (updated), then limited at full scale here (the test's
 * own full-scale limit, full_scale()). The public synthesizer,
 * mbe_synthesizeTonefdstar(), limits at 0.95 of full scale instead. */
static void
dstar_path_tone(float out[160], const char bits[49], mbe_parms* state, int index) {
    mbe_renderToneDstarf(out, state, index, mbe_tone_dstar_volume(bits), MBE_OUTPUT_UNLIMITED);
    for (int n = 0; n < 160; ++n) {
        out[n] = full_scale(out[n]);
    }
}

/* A call's status: the call is made by the caller, outside assert(). */
static void
assert_status(int got, int want) {
    assert(got == want);
}

/* A call's status, at least 0: the call is made by the caller, outside assert(). */
static void
assert_status_ok(int got) {
    assert(got >= 0);
}

static void
put_b0(char d[49], int b0) {
    for (int i = 0; i < 6; ++i) {
        d[i] = (char)((b0 >> (6 - i)) & 1);
    }
    d[48] = (char)(b0 & 1);
}

static void
put_b2(char d[49], int b2) {
    static const int bits[6] = {6, 7, 8, 9, 42, 43};
    for (int i = 0; i < 6; ++i) {
        d[bits[i]] = (char)((b2 >> (5 - i)) & 1);
    }
}

static void
pack_tone(char d[49], int b0, int index, int volume) {
    memset(d, 0, 49);
    put_b0(d, b0);
    mbe_ambe2400_set_tone_index(d, index);
    mbe_tone_dstar_set_volume(d, volume);
}

/* Voiced frames with changing pitch, gain and envelope, so a repeat is
 * distinguishable from the frame it replaces. */
static void
make_voice(char voice[NVOICE][49]) {
    for (int f = 0; f < NVOICE; ++f) {
        memset(voice[f], 0, 49);
        put_b0(voice[f], 60 + (7 * f));
        put_b2(voice[f], 40 + (3 * f));
        for (int i = 18; i < 38; ++i) {
            voice[f][i] = (char)(((i * 5) + f) % 3 == 0);
        }
        voice[f][38] = 1; /* b1 >= 8: voiced low bands */
        voice[f][39] = (char)(f & 1);
        voice[f][40] = 1;
        voice[f][41] = 1;
    }
}

static void
air_frame(const char d[49], char fr[4][24]) {
    assert_status(mbe_encodeAmbe3600x2400Frame(d, fr), 0);
}

static void
soft_frame(const char fr[4][24], mbe_soft_bit soft[4][24]) {
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 24; ++j) {
            soft[i][j].bit = (uint8_t)fr[i][j];
            soft[i][j].reliability = 255;
        }
    }
}

static void
assert_same_pcm(const float* a, const float* b, size_t n, const char* what) {
    for (size_t i = 0; i < n; ++i) {
        uint32_t x, y;
        memcpy(&x, &a[i], sizeof(x));
        memcpy(&y, &b[i], sizeof(y));
        if (x != y) {
            printf("%s: sample %zu differs (%g vs %g)\n", what, i, (double)a[i], (double)b[i]);
            assert(0);
        }
    }
}

/* The first `frames` frames of two runs, frame by frame: each row of 160
 * samples is compared on its own (a row pointer does not reach the next row). */
static void
assert_same_frames(const float (*a)[160], const float (*b)[160], int frames, const char* what) {
    for (int f = 0; f < frames; ++f) {
        assert_same_pcm(a[f], b[f], 160, what);
    }
}

static void assert_same_state(const mbe_parms* a, const mbe_parms* b, const char* what);

/* Two computed samples, equal up to rounding (optimized builds may fuse the
 * crossfade's multiply-adds differently in the library and here, or
 * reassociate them, which near a zero crossing of a signal in the hundreds
 * leaves a few 1e-5; 1e-4 is under a thousandth of an int16 step). Both must
 * be finite, told by their bit patterns before the tolerance (a NaN fails no
 * comparison, and fast-math builds may fold isfinite() away). */
static void
assert_close_sample(float got, float want, const char* what, int n) {
    uint32_t got_bits, want_bits;
    memcpy(&got_bits, &got, sizeof(got_bits));
    memcpy(&want_bits, &want, sizeof(want_bits));
    if ((got_bits & 0x7F800000u) == 0x7F800000u || (want_bits & 0x7F800000u) == 0x7F800000u) {
        printf("%s: sample %d is not finite (bits 0x%08x vs 0x%08x)\n", what, n, (unsigned)got_bits,
               (unsigned)want_bits);
        assert(0);
    }
    const float tolerance = 1e-5f * fmaxf(10.0f, fabsf(want));
    if (fabsf(got - want) > tolerance) {
        printf("%s: sample %d differs (%g vs %g)\n", what, n, (double)got, (double)want);
        assert(0);
    }
}

/* A clean frame result, or one that reports `errors` protected-bit corrections. */
static void
make_result(mbe_process_result* r, int errors) {
    mbe_initProcessResult(r);
    r->flags = MBE_PROCESS_FLAG_C0_VALID;
    r->protected_errors = errors;
    r->total_errors = errors;
}

/* A frame whose C0 word is uncorrectable, with `errors` protected-bit
 * corrections: the repeat for errors. */
static void
make_uncorrectable_result(mbe_process_result* r, int errors) {
    make_result(r, errors);
    r->flags |= MBE_PROCESS_FLAG_C0_UNCORRECTABLE;
}

/* A frame result with `c0` Golay corrections in C0 and `protected` elsewhere. */
static void
make_result_c0(mbe_process_result* r, int c0, int protected_errors) {
    make_result(r, protected_errors);
    r->c0_errors = c0;
    r->total_errors = c0 + protected_errors;
}

/*
 * b1's bits 3..0 voice the 1 kHz bands from 0 Hz up, and each voiced band also
 * reaches 250 Hz into the band below, as on DVSI's AMBE-3000 (#157): a
 * harmonic at f Hz is voiced when some set bit's band [1000 k - 250, 1000 k +
 * 1000) holds it (from 0 Hz for the lowest). Checked for every b1 at pitches
 * whose harmonics all lie at least 40 Hz from those edges, and at pitches with
 * a harmonic 3 to 10 Hz above or below 750, 1750 or 2750 Hz, which pin the
 * overlap between 247 and 253 Hz.
 */
static void
test_voicing_bands(void) {
    static const int pitches[] = {0, 19, 30, 38, 4, 8, 12, 24, 45, 54, 77, 91, 100, 106};
    for (size_t p = 0; p < sizeof(pitches) / sizeof(pitches[0]); ++p) {
        for (int b1 = 0; b1 < 16; ++b1) {
            char d[49];
            mbe_parms cur, prev, enh;
            memset(d, 0, sizeof(d));
            put_b0(d, pitches[p]);
            put_b2(d, 40);
            for (int i = 0; i < 4; ++i) {
                d[38 + i] = (char)((b1 >> (3 - i)) & 1);
            }
            mbe_initMbeParms(&cur, &prev, &enh);
            assert_status(mbe_decodeAmbe2400Parms(d, &cur, &prev), 0);
            for (int l = 1; l <= cur.L; ++l) {
                const double hz = (double)l * (double)cur.w0 / (2.0 * M_PI) * 8000.0;
                int voiced = 0;
                for (int k = 0; k < 4; ++k) {
                    const double low = (k == 0) ? 0.0 : (1000.0 * k) - 250.0;
                    voiced |= ((b1 >> (3 - k)) & 1) && hz >= low && hz < 1000.0 * (k + 1);
                }
                if (cur.Vl[l] != voiced) {
                    printf("b0 %d b1 %d: harmonic %d (%.1f Hz) voiced %d, expected %d\n", pitches[p], b1, l, hz,
                           cur.Vl[l], voiced);
                    assert(0);
                }
            }
        }
    }
    puts("voicing: each b1 band reaches 250 Hz into the band below");
}

/* Every b0 0..124 is voice; 125 is lost; a b0 126 tone frame plays exactly the
 * indexes D-STAR has a tone for, at any volume; b0 127 is lost. */
static void
test_classes(void) {
    mbe_parms cur, prev, enh;
    char d[49];
    for (int b0 = 0; b0 <= 125; ++b0) {
        memset(d, 0, sizeof(d));
        put_b0(d, b0);
        mbe_initMbeParms(&cur, &prev, &enh);
        int got = mbe_decodeAmbe2400Parms(d, &cur, &prev);
        assert(got == ((b0 == 125) ? MBE_AMBE2400_FRAME_LOST : 0));
    }
    static const int volumes[] = {0, 1, 180, 255};
    for (int index = 0; index < 256; ++index) {
        int playable = (index >= 5 && index <= 122) || (index >= 128 && index <= 147);
        for (size_t v = 0; v < sizeof(volumes) / sizeof(volumes[0]); ++v) {
            pack_tone(d, 126, index, volumes[v]);
            mbe_initMbeParms(&cur, &prev, &enh);
            assert_status(mbe_decodeAmbe2400Parms(d, &cur, &prev), (playable ? index : MBE_AMBE2400_FRAME_LOST));
            pack_tone(d, 127, index, volumes[v]);
            mbe_initMbeParms(&cur, &prev, &enh);
            assert_status(mbe_decodeAmbe2400Parms(d, &cur, &prev), MBE_AMBE2400_FRAME_LOST);
        }
    }
    puts("classes: b0 0..124 voice, 125 lost, 126 tone or lost by index at any volume, 127 lost");
}

/* The D-STAR null frame decodes cleanly to b0 124, a silence frame decoded as
 * voice: the AMBE+2 silence model (w0 2 pi / 32, L 14), every band unvoiced. */
static void
test_null_frame_is_voice(void) {
    static const unsigned char null_frame[9] = {0x9E, 0x8D, 0x32, 0x88, 0x26, 0x1A, 0x3F, 0x61, 0xE8};
    char fr[4][24], d[49];
    mbe_process_result r;
    mbe_parms cur, prev, enh;
    float out[160];
    assert_status(mbe_decodeDStarDVData(null_frame, fr), 0);
    assert_status(mbe_decodeAmbe3600x2400Frame((const char (*)[24])fr, d, &r), 0);
    mbe_initMbeParms(&cur, &prev, &enh);
    assert_status(mbe_processAmbe2400Dataf(out, &r, d, &cur, &prev, &enh), 0);
    assert((r.flags & (MBE_PROCESS_FLAG_TONE | MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_REPEAT)) == 0u);
    assert(cur.L == 14 && fabsf(cur.w0 / (2.0f * (float)M_PI / 32.0f) - 1.0f) < 1e-6f);
    for (int l = 1; l <= cur.L; ++l) {
        assert(cur.Vl[l] == 0);
    }
    puts("null frame: b0 124, a silence frame decoded as voice");
}

/*
 * Decode voice[0..3], `count` copies of `special`, then voice[4..5]. With no
 * `special` the frames are instead voice[3] with an uncorrectable C0 word and
 * `errors` corrections, which takes the repeat path for errors. Writes all PCM
 * and the special frames' flags.
 */
static void
run_stream(const char voice[NVOICE][49], const char* special, int count, int errors, float* pcm, unsigned* flags) {
    mbe_parms cur, prev, enh;
    mbe_process_result r;
    int f = 0;
    mbe_setThreadRngSeed(1);
    mbe_initMbeParms(&cur, &prev, &enh);
    for (int i = 0; i < 4; ++i, ++f) {
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(pcm + ((size_t)160 * (size_t)f), &r, voice[i], &cur, &prev, &enh), 0);
    }
    for (int i = 0; i < count; ++i, ++f) {
        if (special) {
            make_result(&r, 0);
        } else {
            make_uncorrectable_result(&r, errors);
        }
        assert_status_ok(mbe_processAmbe2400Dataf(pcm + ((size_t)160 * (size_t)f), &r, special ? special : voice[3],
                                                  &cur, &prev, &enh));
        flags[i] = r.flags;
        assert(r.total_errors == (special ? 0 : errors));
    }
    for (int i = 4; i < NVOICE; ++i, ++f) {
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(pcm + ((size_t)160 * (size_t)f), &r, voice[i], &cur, &prev, &enh), 0);
    }
}

/* Process voice[0..3], `special` through the parameter-bit (path 0), hard-frame
 * (1) or soft-frame (2) API, then voice[4..5]; writes all PCM, the prediction
 * history before the special frame and the history it commits. */
static void
run_silence_stream(const char voice[NVOICE][49], const char special[49], int path, float* pcm, mbe_parms* before,
                   mbe_parms* history) {
    mbe_parms cur, prev, enh;
    mbe_process_result r;
    int f = 0;
    mbe_setThreadRngSeed(1);
    mbe_initMbeParms(&cur, &prev, &enh);
    for (int i = 0; i < 4; ++i, ++f) {
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(pcm + ((size_t)160 * (size_t)f), &r, voice[i], &cur, &prev, &enh), 0);
    }
    char fr[4][24], d[49];
    mbe_soft_bit soft[4][24];
    air_frame(special, fr);
    soft_frame((const char (*)[24])fr, soft);
    float* out = pcm + ((size_t)160 * (size_t)f++);
    *before = prev;
    if (path == 0) {
        assert_status(mbe_decodeAmbe3600x2400Frame((const char (*)[24])fr, d, &r), 0);
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(out, &r, d, &cur, &prev, &enh), 0);
    } else if (path == 1) {
        assert_status(mbe_processAmbe3600x2400Framef(out, &r, (const char (*)[24])fr, d, &cur, &prev, &enh), 0);
    } else {
        assert_status(
            mbe_processAmbe3600x2400SoftFramef(out, &r, (const mbe_soft_bit(*)[24])soft, d, &cur, &prev, &enh), 0);
    }
    assert((r.flags & (MBE_PROCESS_FLAG_TONE | MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_REPEAT)) == 0u);
    *history = prev;
    for (int i = 4; i < NVOICE; ++i, ++f) {
        make_result(&r, 0);
        r.flags |= (path == 2) ? MBE_PROCESS_FLAG_SOFT_INPUT : 0u;
        assert_status(mbe_processAmbe2400Dataf(pcm + ((size_t)160 * (size_t)f), &r, voice[i], &cur, &prev, &enh), 0);
    }
}

/*
 * b0 124 is a silence frame decoded as voice, as DVSI's AMBE-3000 plays it:
 * the AMBE+2 silence model with every band unvoiced, so all 16 b1 values play
 * sample for sample alike, on every API, through the voice after it; its
 * amplitudes are decoded and committed to the prediction history as a voice
 * frame's (the history after it is the silence model, not the last voice).
 */
static void
test_b0_124_silence_frame(void) {
    char voice[NVOICE][49], silence[49];
    make_voice(voice);
    float first[160 * (NVOICE + 1)], pcm[160 * (NVOICE + 1)];
    mbe_parms before, history, first_history;
    memset(&first_history, 0, sizeof(first_history));
    const size_t n = (size_t)160 * (NVOICE + 1);
    for (int path = 0; path < 3; ++path) {
        for (int b1 = 0; b1 < 16; ++b1) {
            memcpy(silence, voice[3], sizeof(silence));
            put_b0(silence, 124);
            for (int i = 0; i < 4; ++i) {
                silence[38 + i] = (char)((b1 >> (3 - i)) & 1);
            }
            run_silence_stream((const char (*)[49])voice, silence, path, pcm, &before, &history);
            /* The committed history is the silence frame's own decode from the
             * history before it: its amplitudes and gain, not the last voice's. */
            mbe_parms decoded = before, last = before;
            assert_status(mbe_decodeAmbe2400Parms(silence, &decoded, &last), 0);
            assert(history.L == 14 && decoded.L == 14);
            for (int l = 1; l <= 14; ++l) {
                assert(history.Vl[l] == 0);
            }
            assert_same_pcm(history.log2Ml + 1, decoded.log2Ml + 1, 14, "committed log2Ml");
            assert_same_pcm(history.Ml + 1, decoded.Ml + 1, 14, "committed Ml");
            assert_same_pcm(&history.gamma, &decoded.gamma, 1, "committed gamma");
            int replaced = 0;
            for (int l = 1; l <= 14; ++l) {
                uint32_t now_bits, before_bits;
                memcpy(&now_bits, &history.log2Ml[l], sizeof(now_bits));
                memcpy(&before_bits, &before.log2Ml[l], sizeof(before_bits));
                replaced |= now_bits != before_bits;
            }
            assert(replaced);
            if (path == 0 && b1 == 0) {
                memcpy(first, pcm, sizeof(first));
                first_history = history;
            }
            assert_same_pcm(pcm, first, n, "b0 124 across b1 and APIs");
        }
    }
    /* The history is the silence frame's own decoded amplitudes, which the
     * voice after it predicts from: it plays otherwise than after a lost frame,
     * which keeps the last voice frame's history. */
    char lost[49];
    memcpy(lost, voice[3], sizeof(lost));
    put_b0(lost, 125);
    unsigned lost_flags[1];
    run_stream((const char (*)[49])voice, lost, 1, 0, pcm, lost_flags);
    assert(first_history.L == 14 && first_history.w0 < 0.2f);
    int differs = 0;
    for (size_t i = (size_t)160 * 5u; i < n; ++i) {
        differs |= fabsf(pcm[i] - first[i]) > 1.0f;
    }
    assert(differs);
    puts("b0 124: a silence frame, every band unvoiced whatever b1, committed as voice");
}

/* A lost frame plays sample for sample as a frame repeated for errors and
 * keeps its own (zero) error count (which the adaptive smoothing of later
 * frames reads, so only the first repeat is compared sample for sample); every
 * kind of lost frame plays identically; the 4th in a row mutes, as on DVSI's
 * decoder. */
static void
test_lost_plays_as_repeat(void) {
    char voice[NVOICE][49];
    make_voice(voice);
    char b125[49], unused[49], old_silence[49], b127_tone[49];
    memcpy(b125, voice[3], sizeof(b125));
    put_b0(b125, 125);
    pack_tone(unused, 126, 148, 180);
    pack_tone(old_silence, 127, 128, 0);
    pack_tone(b127_tone, 127, 130, 200);
    const char* lost[] = {b125, unused, old_silence, b127_tone};
    for (int count = 1; count <= 5; count += 2) {
        float want[160 * 11], got[160 * 11], first[160 * 11];
        unsigned want_flags[5], got_flags[5];
        const size_t exact = (size_t)160 * 5u; /* through the first lost frame */
        const size_t n = (size_t)160 * (size_t)(NVOICE + count);
        run_stream((const char (*)[49])voice, NULL, count, 4, want, want_flags);
        for (size_t k = 0; k < sizeof(lost) / sizeof(lost[0]); ++k) {
            run_stream((const char (*)[49])voice, lost[k], count, 0, got, got_flags);
            assert_same_pcm(got, want, exact, "lost frame vs error repeat");
            if (k == 0) {
                memcpy(first, got, n * sizeof(float));
            }
            assert_same_pcm(got, first, n, "lost frame kinds");
            for (int i = 0; i < count; ++i) {
                unsigned tone = (k == 0) ? 0u : MBE_PROCESS_FLAG_TONE;
                unsigned mute = want_flags[i] & MBE_PROCESS_FLAG_MUTE;
                assert(
                    got_flags[i]
                    == (MBE_PROCESS_FLAG_C0_VALID | MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_REPEAT | tone | mute));
                assert(want_flags[i]
                       == (MBE_PROCESS_FLAG_C0_VALID | MBE_PROCESS_FLAG_C0_UNCORRECTABLE | MBE_PROCESS_FLAG_ERASURE
                           | MBE_PROCESS_FLAG_REPEAT | mute));
                assert((i < 3) ? (mute == 0u) : (i == 3) ? (mute != 0u) : 1);
            }
        }
    }
    puts("lost frames: b0 125, unused tone index, b0 127 play as error repeats; the 4th mutes");
}

/* A D-STAR voice frame of pitch code b0 and voicing b1 (b2 and the spectral
 * bits fixed). */
static void
pack_voice(char d[49], int b0, int b1) {
    memset(d, 0, 49);
    put_b0(d, b0);
    put_b2(d, 46);
    for (int i = 18; i < 38; ++i) {
        d[i] = (char)((i * 5) % 3 == 0);
    }
    for (int i = 0; i < 4; ++i) {
        d[38 + i] = (char)((b1 >> (3 - i)) & 1);
    }
}

/* The marks of the other codecs' decoders and the late onset, which D-STAR's
 * decoder never writes. */
static const enum mbe_frame_mark k_foreign_marks[] = {MBE_FRAME_MARK_LATE_ONSET, MBE_FRAME_MARK_MID_COLUMN_0,
                                                      MBE_FRAME_MARK_MID_COLUMNS_0_1, MBE_FRAME_MARK_ONSET_COLUMNS};

/* Three voiced frames (b0 60, b1 15); with `onset`, then a frame with no
 * voiced band and the voiced frames' history put back, as a caller's state
 * can hold it: the history voiced, the last frame played unvoiced. */
static void
foreign_mark_stream(int onset, mbe_parms* cur, mbe_parms* prev, mbe_parms* enh) {
    char voice[49], unvoiced[49];
    float out[160];
    mbe_process_result r;
    pack_voice(voice, 60, 15);
    pack_voice(unvoiced, 60, 0);
    mbe_initMbeParms(cur, prev, enh);
    for (int f = 0; f < 3; ++f) {
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(out, &r, voice, cur, prev, enh), 0);
    }
    if (onset) {
        const mbe_parms history = *prev;
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(out, &r, unvoiced, cur, prev, enh), 0);
        *prev = history;
    }
}

/*
 * A caller's state can hold any frame mark. D-STAR plays each as it did before
 * the marks of the other codecs' mid-frame voicing existed: P25's onset
 * columns and rate 33's rows 13 and 17 as none, and the late onset only after
 * a frame with no voiced band. Three voiced frames, then the history (or the
 * last frame played, or both) so marked, then a lost frame or a tone's first
 * frame, which repeat the history, and a voice frame: the output is that of
 * the same stream with no mark there, through the frame after. With the last frame
 * played unvoiced and the history voiced, the repeat is an onset, and still
 * only the late onset acts, as it always has there (test_late_onset() in
 * test_subframe_synthesis.c). One thing a mark's word does decide: a tone
 * after a voiced frame continues that frame's pulse train only from models
 * whose words are all a D-STAR voice decode's (no mark word but +0; P25's
 * model of a D-STAR code's pitch carries its onset columns'), so a marked
 * history would start the tone fresh where the unmarked one continues
 * (test_ambe2400_tone_train). For the tone, both streams' histories carry a
 * repeat count of 1, which withholds the continuation in both and changes
 * nothing else a tone frame plays: the two still compare like with like.
 */
static void
test_foreign_marks_in_history(void) {
    char lost[49], tone[49], voice[49];
    pack_voice(lost, 125, 15);
    pack_tone(tone, 126, 128, 200);
    pack_voice(voice, 66, 15);
    const char* nexts[2] = {lost, tone};
    for (int onset = 0; onset < 2; ++onset) {
        for (int n = 0; n < 2; ++n) {
            for (int target = 0; target < 3; ++target) {
                for (size_t m = 0; m < sizeof(k_foreign_marks) / sizeof(k_foreign_marks[0]); ++m) {
                    mbe_parms cur[2], prev[2], enh[2];
                    float out[2][320];
                    foreign_mark_stream(onset, &cur[0], &prev[0], &enh[0]);
                    cur[1] = cur[0];
                    prev[1] = prev[0];
                    enh[1] = enh[0];
                    /* Stream 0 holds no mark where stream 1 holds the foreign one. */
                    for (int s = 0; s < 2; ++s) {
                        const enum mbe_frame_mark mark = (s == 0) ? MBE_FRAME_MARK_NONE : k_foreign_marks[m];
                        if (target != 1) {
                            mbe_set_frame_mark(&prev[s], mark);
                        }
                        if (target != 0) {
                            mbe_set_frame_mark(&enh[s], mark);
                        }
                    }
                    if (n == 1) {
                        prev[0].repeatCount = 1; /* the tone starts fresh in both */
                        prev[1].repeatCount = 1;
                    }
                    for (int s = 0; s < 2; ++s) {
                        mbe_process_result r;
                        make_result(&r, 0);
                        assert_status_ok(mbe_processAmbe2400Dataf(out[s], &r, nexts[n], &cur[s], &prev[s], &enh[s]));
                        make_result(&r, 0);
                        assert_status(mbe_processAmbe2400Dataf(out[s] + 160, &r, voice, &cur[s], &prev[s], &enh[s]), 0);
                    }
                    const int late_onset_acts = onset && target != 1 && k_foreign_marks[m] == MBE_FRAME_MARK_LATE_ONSET;
                    if (!late_onset_acts) {
                        assert_same_pcm(out[1], out[0], 320, "a foreign mark in D-STAR's state");
                    }
                }
            }
        }
    }
    puts("foreign marks: D-STAR plays the other codecs' marks as none");
}

/* The phases a frame's log2 amplitudes give (the kernel the codec paths
 * regenerate them with, mbe_regenerate_phases_log2()), at harmonic count L. */
static void
phases_of(const float log2Ml[57], int L, float phase[57]) {
    mbe_regenerate_phases_log2(log2Ml, L, phase);
}

/* How far apart two phases are, wrapped to [0, pi]. */
static double
phase_distance(double a, double b) {
    const double d = fmod(fabs(a - b), 2.0 * M_PI);
    return (d > M_PI) ? (2.0 * M_PI) - d : d;
}

/* The largest distance between the phases a synthesized frame left in its
 * state (harmonic l's at the frame's end, PHIl, less the pulse train's,
 * PSIl) and `phase`, over its harmonics. */
static double
rendered_phase_gap(const mbe_parms* state, const float phase[57]) {
    double gap = 0.0;
    for (int l = 1; l <= state->L; ++l) {
        gap = running_max(gap, phase_distance((double)state->PHIl[l] - (double)state->PSIl[l], (double)phase[l]));
    }
    return gap;
}

/* The largest distance between two sets of phases over harmonics 1..L. */
static double
phase_gap(const float a[57], const float b[57], int L) {
    double gap = 0.0;
    for (int l = 1; l <= L; ++l) {
        gap = running_max(gap, phase_distance((double)a[l], (double)b[l]));
    }
    return gap;
}

/*
 * The envelopes a stream holding a held history carries apart, and the one it
 * renders: the last synthesized frame (`enh`) holds the repeated model's
 * log2Ml (those `lost_enh`, a stream of lost frames in their place, holds),
 * the prediction history (`prev`) the held one, which differ in shape; and
 * the frame's phases came from the first, not from the held history's nor
 * from the amplitudes it rendered (Ml).
 */
static void
assert_renders_the_repeated_envelope(const mbe_parms* enh, const mbe_parms* prev, const mbe_parms* lost_enh) {
    float played[57], held[57], rendered[57];
    assert(enh->L == lost_enh->L);
    assert_same_pcm(&enh->log2Ml[1], &lost_enh->log2Ml[1], (size_t)enh->L, "the repeated model's log2Ml");
    phases_of(enh->log2Ml, enh->L, played);
    phases_of(prev->log2Ml, enh->L, held);
    mbe_regenerate_phases(enh->Ml, enh->L, rendered);
    assert(phase_gap(played, held, enh->L) > 0.1);
    assert(phase_gap(played, rendered, enh->L) > 0.1);
    assert(rendered_phase_gap(enh, played) < 1e-3);
}

/* The patterns of test_untrusted_frames_commit_nothing() and
 * test_held_history_plays_the_repeated_model(), frames 4 to 6 after four
 * voice frames: 0 a b0 125 lost frame, 1 a voice frame the decoders did not
 * trust (voice[4] first, voice[5] after), or a lost frame whose state is then
 * given the history that frame held (seed_held_history()). */
static const char k_held_patterns[4][3] = {{0, 0, 0}, {1, 1, 1}, {1, 0, 0}, {0, 1, 0}};

/* Frame f (4..6) of pattern k: 1 where the pattern puts a voice frame. */
static const char*
held_pattern_bits(const char voice[NVOICE][49], const char b125[49], int k, int f) {
    return k_held_patterns[k][f - 4] ? voice[(f == 4) ? 4 : 5] : b125;
}

/*
 * A voice frame the decoders did not trust (an uncorrectable C0 word from
 * hard decisions, the soft decoder's verdict) plays as a lost frame and
 * commits nothing of its own: a run of three such frames, or of lost frames
 * after one, plays sample for sample as three b0 125 lost frames (all without
 * corrections, so the adaptive smoothing reads the same counts), and leaves
 * all three states as those leave them, by every field, with no history bits
 * in any word (#253). The 2.6 releases from 2.6.3 kept the frame's own decode
 * as a held history here (test_held_history_plays_the_repeated_model() reads
 * one).
 */
static void
test_untrusted_frames_commit_nothing(void) {
    static const unsigned untrusted[2] = {MBE_PROCESS_FLAG_C0_UNCORRECTABLE,
                                          MBE_PROCESS_FLAG_SOFT_REJECTED | MBE_PROCESS_FLAG_SOFT_INPUT};
    char voice[NVOICE][49], b125[49];
    static float pcm[4][160 * 7];
    static mbe_parms lost_states[7][3];
    make_voice(voice);
    memcpy(b125, voice[3], sizeof(b125));
    put_b0(b125, 125);
    for (int flag = 0; flag < 2; ++flag) {
        for (int k = 0; k < 4; ++k) {
            mbe_parms cur, prev, enh;
            mbe_process_result r;
            mbe_setThreadRngSeed(1);
            mbe_initMbeParms(&cur, &prev, &enh);
            for (int f = 0; f < 7; ++f) {
                const int lost = f >= 4;
                const int flagged = lost && k_held_patterns[k][f - 4];
                make_result(&r, 0);
                if (flagged) {
                    r.flags |= untrusted[flag];
                }
                const char* bits = !lost ? voice[f] : held_pattern_bits((const char (*)[49])voice, b125, k, f);
                const int ret =
                    mbe_processAmbe2400Dataf(pcm[k] + ((size_t)160 * (size_t)f), &r, bits, &cur, &prev, &enh);
                assert(ret >= 0);
                (void)ret;
                assert(((r.flags & MBE_PROCESS_FLAG_REPEAT) != 0u) == lost);
                assert(((cur.Vl[0] | prev.Vl[0] | enh.Vl[0]) & MBE_AMBE2400_HISTORY_BITS) == 0);
                if (k == 0) {
                    lost_states[f][0] = cur;
                    lost_states[f][1] = prev;
                    lost_states[f][2] = enh;
                } else {
                    assert_same_state(&cur, &lost_states[f][0], "cur_mp after an untrusted frame");
                    assert_same_state(&prev, &lost_states[f][1], "prev_mp after an untrusted frame");
                    assert_same_state(&enh, &lost_states[f][2], "prev_mp_enhanced after an untrusted frame");
                }
            }
            assert_same_pcm(pcm[k], pcm[0], (size_t)160 * 7u, "untrusted frames vs lost frames");
        }
    }
    puts("untrusted frames: play and commit as b0 125 lost frames, no history held");
}

/*
 * A state holding a prediction history apart from the repeated model, as a
 * 2.6 release from 2.6.3 left it after a frame with an uncorrectable C0 word
 * (seed_held_history()), plays as a lost frame does, whatever history it
 * holds: a run of three lost frames holding such histories, or of lost frames
 * after one, plays sample for sample as three lost frames. Each repeat
 * renders the repeated model with its own log2 amplitudes, which its phases
 * come from, not with the held history's nor from the amplitudes it renders
 * (docs/dvsi-parity.md, "Phase regeneration"): the states carry the two
 * envelopes apart (assert_renders_the_repeated_envelope()).
 */
static void
test_held_history_plays_the_repeated_model(void) {
    char voice[NVOICE][49], b125[49];
    static float pcm[4][160 * 7];
    static mbe_parms lost_enh[7];
    make_voice(voice);
    memcpy(b125, voice[3], sizeof(b125));
    put_b0(b125, 125);
    for (int k = 0; k < 4; ++k) {
        const int held_from = (k == 0) ? 7 : (k == 3) ? 5 : 4;
        mbe_parms cur, prev, enh;
        mbe_process_result r;
        mbe_setThreadRngSeed(1);
        mbe_initMbeParms(&cur, &prev, &enh);
        for (int f = 0; f < 7; ++f) {
            const int lost = f >= 4;
            const int seeded = lost && k_held_patterns[k][f - 4];
            const mbe_parms cur_before = cur, prev_before = prev;
            make_result(&r, 0);
            const int ret = mbe_processAmbe2400Dataf(pcm[k] + ((size_t)160 * (size_t)f), &r, lost ? b125 : voice[f],
                                                     &cur, &prev, &enh);
            assert(ret >= 0);
            (void)ret;
            if (seeded) {
                (void)seed_held_history(held_pattern_bits((const char (*)[49])voice, b125, k, f), &cur_before,
                                        &prev_before, &cur, &prev, &enh);
            }
            assert(((r.flags & MBE_PROCESS_FLAG_REPEAT) != 0u) == lost);
            assert(((prev.Vl[0] & MBE_AMBE2400_HISTORY_HELD) != 0) == (f >= held_from));
            if (k == 0) {
                lost_enh[f] = enh;
            } else if (f >= held_from) {
                assert_renders_the_repeated_envelope(&enh, &prev, &lost_enh[f]);
            }
        }
        assert_same_pcm(pcm[k], pcm[0], (size_t)160 * 7u, "held histories vs lost frames");
    }
    puts("held history: lost frames over a held history repeat the model with its own amplitudes");
}

/* Lost frames and frames repeated for errors share one repeat count. */
static void
test_mixed_repeat_count(void) {
    char voice[NVOICE][49], b125[49];
    make_voice(voice);
    memcpy(b125, voice[3], sizeof(b125));
    put_b0(b125, 125);
    mbe_parms cur, prev, enh;
    mbe_process_result r;
    float out[160];
    mbe_initMbeParms(&cur, &prev, &enh);
    for (int i = 0; i < 4; ++i) {
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(out, &r, voice[i], &cur, &prev, &enh), 0);
    }
    for (int i = 0; i < 4; ++i) {
        int errored = (i & 1) != 0;
        if (errored) {
            make_uncorrectable_result(&r, 4);
        } else {
            make_result(&r, 0);
        }
        assert_status_ok(mbe_processAmbe2400Dataf(out, &r, errored ? voice[3] : b125, &cur, &prev, &enh));
        assert((r.flags & MBE_PROCESS_FLAG_REPEAT) != 0u);
        assert(((r.flags & MBE_PROCESS_FLAG_MUTE) != 0u) == (i == 3));
    }
    puts("repeat count: lost and errored frames count together");
}

/* Hard and soft air frames reach the same lost-frame result as parameter bits. */
static void
test_frame_apis_agree(void) {
    char voice[NVOICE][49], b125[49], unused[49];
    make_voice(voice);
    memcpy(b125, voice[3], sizeof(b125));
    put_b0(b125, 125);
    pack_tone(unused, 126, 200, 180);
    /* Five lost frames in a row pass the repeat limit, so the mute is covered too. */
    const char* seq[] = {voice[0], voice[1], voice[2], b125, unused, b125, b125, unused, voice[4], voice[5]};
    const size_t n = sizeof(seq) / sizeof(seq[0]);
    mbe_parms c[3], p[3], e[3];
    for (int k = 0; k < 3; ++k) {
        mbe_initMbeParms(&c[k], &p[k], &e[k]);
    }
    for (size_t i = 0; i < n; ++i) {
        char fr[4][24], d[49], dh[49], ds[49];
        mbe_soft_bit soft[4][24];
        mbe_process_result r[3];
        float out[3][160];
        air_frame(seq[i], fr);
        soft_frame((const char (*)[24])fr, soft);
        /* The frame encoder rewrites bit 24 (a parity bit), so decode the bits back. */
        assert_status(mbe_decodeAmbe3600x2400Frame((const char (*)[24])fr, d, &r[0]), 0);
        /* Mute noise comes from a per-thread RNG: give each path the same draws. */
        make_result(&r[0], 0);
        mbe_setThreadRngSeed((uint32_t)i + 1u);
        assert_status_ok(mbe_processAmbe2400Dataf(out[0], &r[0], d, &c[0], &p[0], &e[0]));
        mbe_setThreadRngSeed((uint32_t)i + 1u);
        assert_status_ok(
            mbe_processAmbe3600x2400Framef(out[1], &r[1], (const char (*)[24])fr, dh, &c[1], &p[1], &e[1]));
        mbe_setThreadRngSeed((uint32_t)i + 1u);
        assert_status_ok(mbe_processAmbe3600x2400SoftFramef(out[2], &r[2], (const mbe_soft_bit(*)[24])soft, ds, &c[2],
                                                            &p[2], &e[2]));
        assert(memcmp(dh, d, sizeof(d)) == 0 && memcmp(ds, d, sizeof(d)) == 0);
        assert(r[1].flags == r[0].flags);
        assert(r[2].flags == (r[0].flags | MBE_PROCESS_FLAG_SOFT_INPUT));
        assert_same_pcm(out[1], out[0], 160, "hard frame vs parameter bits");
        assert_same_pcm(out[2], out[0], 160, "soft frame vs parameter bits");
    }
    puts("frame APIs: hard, soft and parameter-bit decoding agree on lost frames");
}

/* A valid b0 126 tone frame at volume 0 is a tone frame, not a reset or a repeat. */
static void
test_zero_volume_tone(void) {
    char voice[NVOICE][49], tone[49];
    make_voice(voice);
    mbe_parms cur, prev, enh;
    mbe_process_result r;
    float out[160];
    for (int index = 5; index <= 147; index += (index == 122) ? 6 : 1) {
        pack_tone(tone, 126, index, 0);
        mbe_initMbeParms(&cur, &prev, &enh);
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(out, &r, voice[0], &cur, &prev, &enh), 0);
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(out, &r, tone, &cur, &prev, &enh), 0);
        assert(r.flags == (MBE_PROCESS_FLAG_C0_VALID | MBE_PROCESS_FLAG_TONE));
        assert(prev.repeatCount == 0);
    }
    puts("zero-volume tones: every playable index is a tone frame");
}

/* A played tone ends a run of repeats: after three lost or errored frames, a
 * tone, then another repeat, the repeat count restarts instead of muting. */
static void
test_tone_ends_repeat_run(void) {
    char voice[NVOICE][49], b125[49];
    make_voice(voice);
    memcpy(b125, voice[3], sizeof(b125));
    put_b0(b125, 125);
    static const int tones[][2] = {{128, 0}, {128, 200}, {30, 204}};
    for (size_t t = 0; t < sizeof(tones) / sizeof(tones[0]); ++t) {
        for (int errored = 0; errored <= 1; ++errored) {
            char tone[49];
            mbe_parms cur, prev, enh;
            mbe_process_result r;
            float out[160];
            pack_tone(tone, 126, tones[t][0], tones[t][1]);
            mbe_initMbeParms(&cur, &prev, &enh);
            make_result(&r, 0);
            assert_status(mbe_processAmbe2400Dataf(out, &r, voice[0], &cur, &prev, &enh), 0);
            for (int i = 0; i < 3; ++i) {
                if (errored) {
                    make_uncorrectable_result(&r, 4);
                } else {
                    make_result(&r, 0);
                }
                assert_status_ok(mbe_processAmbe2400Dataf(out, &r, errored ? voice[1] : b125, &cur, &prev, &enh));
                assert((r.flags & MBE_PROCESS_FLAG_REPEAT) != 0u);
            }
            make_result(&r, 0);
            assert_status(mbe_processAmbe2400Dataf(out, &r, tone, &cur, &prev, &enh), 0);
            assert(r.flags == (MBE_PROCESS_FLAG_C0_VALID | MBE_PROCESS_FLAG_TONE));
            assert(prev.repeatCount == 0);
            if (errored) {
                make_uncorrectable_result(&r, 4);
            } else {
                make_result(&r, 0);
            }
            assert_status_ok(mbe_processAmbe2400Dataf(out, &r, errored ? voice[1] : b125, &cur, &prev, &enh));
            assert((r.flags & (MBE_PROCESS_FLAG_REPEAT | MBE_PROCESS_FLAG_MUTE)) == MBE_PROCESS_FLAG_REPEAT);
            assert(prev.repeatCount == 1);
        }
    }
    puts("repeat count: a played tone ends a run of repeats");
}

/*
 * The all-ones DV frame (FF x 9, b0 127 after three corrections) plays as a lost
 * frame, as on DVSI's decoder for runs of 1, 3 and 20: through the hard-frame
 * API its first frame repeats the last frame exactly as a frame repeated for
 * errors does, the 4th mutes, the frames after it play mute noise, and the
 * voice after the run keeps the prediction history.
 */
static void
test_all_ones_frame(void) {
    unsigned char ones[9];
    char fr[4][24], d[49];
    char voice[NVOICE][49];
    mbe_process_result r;
    mbe_parms cur, prev, enh, rcur, rprev, renh;
    float out[160], want[160 * 7];
    unsigned want_flags[1];
    short pcm[160];
    memset(ones, 0xFF, sizeof(ones));
    make_voice(voice);
    assert_status(mbe_decodeDStarDVData(ones, fr), 0);
    assert_status(mbe_decodeAmbe3600x2400Frame((const char (*)[24])fr, d, &r), 3);
    for (int i = 0; i < 6; ++i) {
        assert(d[i] == 1);
    }
    assert(d[48] == 1); /* b0 127 */
    mbe_initMbeParms(&cur, &prev, &enh);
    assert_status(mbe_decodeAmbe2400Parms(d, &cur, &prev), MBE_AMBE2400_FRAME_LOST);
    run_stream((const char (*)[49])voice, NULL, 1, 4, want, want_flags);
    static const int runs[] = {1, 3, 20};
    for (size_t k = 0; k < sizeof(runs) / sizeof(runs[0]); ++k) {
        mbe_setThreadRngSeed(1);
        mbe_initMbeParms(&cur, &prev, &enh);
        for (int i = 0; i < 4; ++i) {
            make_result(&r, 0);
            assert_status(mbe_processAmbe2400Dataf(out, &r, voice[i], &cur, &prev, &enh), 0);
        }
        for (int i = 0; i < runs[k]; ++i) {
            assert_status(mbe_processAmbe3600x2400Framef(out, &r, (const char (*)[24])fr, d, &cur, &prev, &enh), 3);
            const unsigned mute = (i >= 3) ? MBE_PROCESS_FLAG_MUTE : 0u;
            assert(r.flags
                   == (MBE_PROCESS_FLAG_C0_VALID | MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_REPEAT
                       | MBE_PROCESS_FLAG_TONE | mute));
            if (i == 0) {
                assert_same_pcm(out, want + (size_t)160 * 4u, 160, "all-ones frame vs error repeat");
            }
            if (i >= 4) {
                to_int16(out, pcm);
                for (int n = 0; n < 160; ++n) {
                    assert(abs(pcm[n]) <= 1);
                }
            }
        }
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(out, &r, voice[4], &cur, &prev, &enh), 0);
        /* The same voice with no all-ones frames in between. */
        mbe_initMbeParms(&rcur, &rprev, &renh);
        for (int i = 0; i < 5; ++i) {
            make_result(&r, 0);
            assert_status(mbe_processAmbe2400Dataf(out, &r, voice[i], &rcur, &rprev, &renh), 0);
        }
        assert_same_pcm(prev.log2Ml, rprev.log2Ml, sizeof(prev.log2Ml) / sizeof(prev.log2Ml[0]),
                        "log2Ml after the all-ones run");
        assert_same_pcm(&prev.gamma, &rprev.gamma, 1, "gamma after the all-ones run");
    }
    puts("all-ones frame: plays as a lost frame for runs of 1, 3 and 20, prediction kept");
}

/* While the error rate mutes hard-decision voice, a tone frame is muted too
 * (DVSI's decoder stays silent on a channel error that reads as a tone). */
static void
test_tone_muted_by_error_rate(void) {
    char voice[NVOICE][49], tone[49];
    make_voice(voice);
    pack_tone(tone, 126, 76, 212);
    mbe_parms cur, prev, enh;
    mbe_process_result r;
    float out[160];
    mbe_initMbeParms(&cur, &prev, &enh);
    for (int i = 0; i < 140; ++i) { /* 7 corrected bits a frame mute from the 130th frame on */
        make_result(&r, 7);
        assert_status(mbe_processAmbe2400Dataf(out, &r, voice[i % NVOICE], &cur, &prev, &enh), 7);
    }
    assert((r.flags & MBE_PROCESS_FLAG_MUTE) != 0u);
    make_result(&r, 0);
    assert_status(mbe_processAmbe2400Dataf(out, &r, tone, &cur, &prev, &enh), 0);
    assert(r.flags == (MBE_PROCESS_FLAG_C0_VALID | MBE_PROCESS_FLAG_TONE | MBE_PROCESS_FLAG_MUTE));
    float peak = 0.0f;
    for (int i = 0; i < 160; ++i) {
        peak = (out[i] > peak) ? out[i] : ((-out[i] > peak) ? -out[i] : peak);
    }
    /* Mute noise (float is int16 / 7); a tone at volume 212 peaks above 100. */
    assert(peak <= MBE_AMBE_MUTE_NOISE_AMPLITUDE * MBE_SPEECH_OUTPUT_GAIN);
    /* Soft decisions do not mute on the error rate, so the tone plays. */
    mbe_soft_bit soft[4][24];
    char fr[4][24], d[49];
    air_frame(tone, fr);
    soft_frame((const char (*)[24])fr, soft);
    mbe_processAmbe3600x2400SoftFramef(out, &r, (const mbe_soft_bit(*)[24])soft, d, &cur, &prev, &enh);
    assert((r.flags & MBE_PROCESS_FLAG_MUTE) == 0u);
    /* A muted tone still advances the tone state, as muted voice advances its
     * synthesis: the tone after it continues exactly as after a played tone. */
    mbe_parms mc = cur, mp = prev, me = enh, pc = cur, pp = prev, pe = enh;
    pc.errorRate = 0.0f;
    pp.errorRate = 0.0f;
    pc.PSIl[0] = 0.0f;
    pp.PSIl[0] = 0.0f;
    float muted[160], played[160], after_muted[160], after_played[160];
    make_result(&r, 0);
    assert_status(mbe_processAmbe2400Dataf(muted, &r, tone, &mc, &mp, &me), 0);
    assert((r.flags & MBE_PROCESS_FLAG_MUTE) != 0u);
    make_result(&r, 0);
    assert_status(mbe_processAmbe2400Dataf(played, &r, tone, &pc, &pp, &pe), 0);
    assert((r.flags & MBE_PROCESS_FLAG_MUTE) == 0u);
    assert_status(
        mbe_processAmbe3600x2400SoftFramef(after_muted, &r, (const mbe_soft_bit(*)[24])soft, d, &mc, &mp, &me), 0);
    assert_status(
        mbe_processAmbe3600x2400SoftFramef(after_played, &r, (const mbe_soft_bit(*)[24])soft, d, &pc, &pp, &pe), 0);
    assert_same_pcm(after_muted, after_played, 160, "tone after a muted tone vs after a played tone");
    puts("tones: muted with the error rate on hard decisions, tone state still advancing");
}

/*
 * The unvoiced noise across a tone. DVSI's generator stands still through a
 * tone frame, so the voice after the tone draws the noise the frame before
 * the tone left off at, over the overlap that frame left. With unvoiced
 * speech on both sides of a tone, the frame after the tone is then the frame
 * an unbroken stream plays there, fading in over its first 80 samples under
 * the tone's tail.
 */
static void
test_noise_overlap_across_a_tone(void) {
    char voice[NVOICE][49], tone[49];
    make_voice(voice);
    for (int f = 0; f < NVOICE; ++f) {
        for (int i = 38; i <= 41; ++i) {
            voice[f][i] = 0; /* b1 0: no voiced band */
        }
    }
    pack_tone(tone, 126, 130, 0);
    mbe_parms cur, prev, enh, ucur, uprev, uenh;
    mbe_process_result r;
    float out[160], unbroken[160], tail[160];
    mbe_initMbeParms(&cur, &prev, &enh);
    mbe_initMbeParms(&ucur, &uprev, &uenh);
    for (int i = 0; i < 4; ++i) {
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(out, &r, voice[i], &cur, &prev, &enh), 0);
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(unbroken, &r, voice[i], &ucur, &uprev, &uenh), 0);
    }
    float energy = 0.0f;
    for (int n = 0; n < 160; ++n) {
        energy += unbroken[n] * unbroken[n];
    }
    assert(energy > 160.0f); /* the speech is there to compare */
    mbe_parms tone_state = cur;
    mbe_startToneDstar(&tone_state, 130); /* after a frame that was not a tone */
    dstar_path_tone(tail, tone, &tone_state, 130);
    make_result(&r, 0);
    assert_status(mbe_processAmbe2400Dataf(out, &r, tone, &cur, &prev, &enh), 0);
    assert((r.flags & MBE_PROCESS_FLAG_TONE) != 0u);
    assert_same_pcm(&cur.noiseSeed, &ucur.noiseSeed, 1, "noise seed through a tone frame");
    assert_same_pcm(enh.previousUw, uenh.previousUw, 256, "unvoiced overlap through a tone frame");
    /* The tone goes on from its phases through the first 80 samples of the next frame. */
    dstar_path_tone(tail, tone, &tone_state, 130);
    for (int i = 4; i < 6; ++i) {
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(out, &r, voice[i], &cur, &prev, &enh), 0);
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(unbroken, &r, voice[i], &ucur, &uprev, &uenh), 0);
        for (int n = 0; n < 160; ++n) {
            const float gain = (i > 4 || n >= 80) ? 1.0f : (float)n / 80.0f;
            const float want = (gain * unbroken[n]) + ((1.0f - gain) * tail[n]);
            assert_close_sample(out[n], want, "unvoiced speech after a tone", n);
        }
    }
    /* After a frame the other rendering played (a caller's own mbe_synthesizeSpeechf()),
     * there is no subframe overlap to keep: the tone and the voice after it play as from
     * a state with none. */
    float plain[160], kept[160];
    for (int with_overlap = 0; with_overlap < 2; ++with_overlap) {
        mbe_initMbeParms(&cur, &prev, &enh);
        for (int i = 0; i < 4; ++i) {
            make_result(&r, 0);
            assert_status(mbe_processAmbe2400Dataf(out, &r, voice[i], &cur, &prev, &enh), 0);
        }
        mbe_parms model = enh;
        mbe_synthesizeSpeechf(out, &model, &enh);
        enh = model;
        cur.noiseSeed = enh.noiseSeed;
        memcpy(cur.noiseOverlap, enh.noiseOverlap, sizeof(cur.noiseOverlap));
        if (!with_overlap) {
            memset(enh.previousUw, 0, sizeof(enh.previousUw));
        }
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(out, &r, tone, &cur, &prev, &enh), 0);
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(with_overlap ? kept : plain, &r, voice[4], &cur, &prev, &enh), 0);
    }
    assert_same_pcm(kept, plain, 160, "voice after a tone after the other rendering");
    puts("tones: the unvoiced noise goes on after a tone where it stopped before it");
}

/*
 * A caller may keep one state as cur_mp and prev_mp_enhanced. The buffers a
 * stream carries then stay its own through the frames that load a model from
 * elsewhere or bypass the synthesis: a lost frame repeats the history's model,
 * not what the history state holds in previousUw and noiseOverlap; a tone
 * leaves the noise generator where it was; and the repeat limit's mute hands
 * cur_mp the overlap that goes with the pulse state it hands it.
 */
static void
test_one_state_as_current_and_last(void) {
    char voice[NVOICE][49], lost[49], tone[49];
    make_voice(voice);
    for (int f = 0; f < NVOICE; ++f) {
        voice[f][39] = 0; /* an unvoiced band in every frame: there is an overlap to mix up */
    }
    memcpy(lost, voice[3], sizeof(lost));
    put_b0(lost, 125);
    pack_tone(tone, 126, 130, 180);
    mbe_process_result r;
    float out[2][160];

    for (int foreign = 0; foreign < 2; ++foreign) {
        mbe_parms cur, prev, unused;
        mbe_initMbeParms(&cur, &prev, &unused);
        for (int i = 0; i < 3; ++i) {
            make_result(&r, 0);
            assert_status(mbe_processAmbe2400Dataf(out[foreign], &r, voice[i], &cur, &prev, &cur), 0);
        }
        if (foreign) {
            /* As a caller's own mbe_synthesizeSpeechf() on the history state leaves them. */
            for (int n = 0; n < 256; ++n) {
                prev.previousUw[n] = 400.0f * sinf(0.31f * (float)n);
            }
            for (int n = 0; n < 96; ++n) {
                prev.noiseOverlap[n] = (float)((n * 977) % 53125);
            }
        }
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(out[foreign], &r, lost, &cur, &prev, &cur), 0);
        assert((r.flags & MBE_PROCESS_FLAG_REPEAT) != 0u);
    }
    assert_same_pcm(out[0], out[1], 160, "lost frame with one state as current and last");

    mbe_parms cur, prev, enh;
    mbe_initMbeParms(&cur, &prev, &enh);
    for (int i = 0; i < 3; ++i) {
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(out[0], &r, voice[i], &cur, &prev, &cur), 0);
    }
    const float seed_before_tone = cur.noiseSeed;
    make_result(&r, 0);
    assert_status(mbe_processAmbe2400Dataf(out[0], &r, tone, &cur, &prev, &cur), 0);
    assert((r.flags & MBE_PROCESS_FLAG_TONE) != 0u);
    assert_same_pcm(&cur.noiseSeed, &seed_before_tone, 1,
                    "noise seed through a tone with one state as current and last");

    mbe_initMbeParms(&cur, &prev, &enh);
    for (int i = 0; i < 3; ++i) {
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(out[0], &r, voice[i], &cur, &prev, &enh), 0);
    }
    for (int i = 0; i < 4; ++i) {
        if (i == 3) {
            for (int n = 0; n < 256; ++n) {
                cur.previousUw[n] = 400.0f * sinf(0.31f * (float)n);
            }
        }
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(out[0], &r, lost, &cur, &prev, &enh), 0);
    }
    assert((r.flags & MBE_PROCESS_FLAG_MUTE) != 0u);
    assert(mbe_subframe_state_is_marked(&cur));
    assert_same_pcm(cur.previousUw, enh.previousUw, 256, "overlap handed to cur_mp by the repeat limit's mute");
    puts("state: one state as current and last keeps its own buffers");
}

/*
 * A frame sequence for test_one_state_held_history(): V a voice frame, U the
 * same voice frame with an uncorrectable C0 word, L a lost frame (b0 125), S
 * a single tone (index 32), D a dual tone (index 130). Each V, U or L takes
 * the next of the voice frames, so a sequence and its copy with every U
 * played as L carry the same voice frames. A U plays as `u` says.
 */
#define HELD_SEQ_MAX 16

enum held_u {
    U_HOLDS,     /* the frame, then its decode held as the history (seed_held_history()) */
    U_AS_LOST,   /* a b0 125 lost frame */
    U_UNTRUSTED, /* the frame, and nothing else: what the library does with it */
};

struct held_run {
    float pcm[HELD_SEQ_MAX][160];
    mbe_parms prev[HELD_SEQ_MAX]; /* prev_mp after each frame */
};

static void
run_held_sequence(const char* seq, int one_state, enum held_u u, struct held_run* run) {
    char voice[NVOICE][49], lost[49], single[49], dual[49];
    make_voice(voice);
    memcpy(lost, voice[3], sizeof(lost));
    put_b0(lost, 125);
    pack_tone(single, 126, 32, 180);
    pack_tone(dual, 126, 130, 180);
    mbe_parms cur, prev, enh;
    mbe_parms* last = one_state ? &cur : &enh;
    mbe_setThreadRngSeed(1);
    mbe_initMbeParms(&cur, &prev, &enh);
    size_t v = 0;
    for (size_t f = 0; seq[f] != '\0'; ++f) {
        assert(f < HELD_SEQ_MAX);
        const char kind = (u == U_AS_LOST && seq[f] == 'U') ? 'L' : seq[f];
        const char* bits = (kind == 'S') ? single : (kind == 'D') ? dual : (kind == 'L') ? lost : voice[v % NVOICE];
        v += (kind == 'V' || kind == 'U' || kind == 'L') ? 1u : 0u;
        mbe_process_result r;
        if (kind == 'U') {
            make_uncorrectable_result(&r, 0);
        } else {
            make_result(&r, 0);
        }
        const mbe_parms cur_before = cur, prev_before = prev;
        const int ret = mbe_processAmbe2400Dataf(run->pcm[f], &r, bits, &cur, &prev, last);
        assert(ret >= 0);
        (void)ret;
        if (kind == 'U' && u == U_HOLDS) {
            (void)seed_held_history(bits, &cur_before, &prev_before, &cur, &prev, last);
        }
        run->prev[f] = prev;
    }
}

/* Whether a frame plays no more than the mute noise (uniform within
 * MBE_AMBE_MUTE_NOISE_AMPLITUDE int16 steps): nothing of a model under it. The
 * margin is for a build that may compute the noise's last bit otherwise. */
static int
at_mute_noise_level(const float* pcm) {
    const float bound = MBE_AMBE_MUTE_NOISE_AMPLITUDE * MBE_SPEECH_OUTPUT_GAIN * 1.0001f;
    for (int n = 0; n < 160; ++n) {
        if (!(fabsf(pcm[n]) <= bound)) {
            return 0;
        }
    }
    return 1;
}

/* Whether a frame is digital silence: every sample +0 or -0, by its bits. */
static int
is_silent(const float* pcm) {
    for (int n = 0; n < 160; ++n) {
        uint32_t bits;
        memcpy(&bits, &pcm[n], sizeof(bits));
        if ((bits & 0x7FFFFFFFu) != 0u) {
            return 0;
        }
    }
    return 1;
}

/* A repeat after the repeat limit's mute with one state as with three: the
 * same samples, by their bits (both are the library's own output), and the
 * mute noise, not silence, which the level bound alone would accept. */
static void
assert_same_mute_noise(const float* one_state, const float* three_states, const char* what) {
    assert_same_pcm(one_state, three_states, 160, what);
    if (is_silent(three_states)) {
        printf("%s: silence where the mute noise plays\n", what);
        assert(0);
    }
}

/* The prediction history two runs leave after a frame: log2Ml and w0 by their
 * bits, L, and every Vl (element 0 holds the held history's count). */
static void
assert_same_history(const mbe_parms* a, const mbe_parms* b, const char* seq, size_t f) {
    int same = memcmp(a->Vl, b->Vl, sizeof(a->Vl)) == 0 && a->L == b->L;
    for (int l = 0; l < 57; ++l) {
        uint32_t x, y;
        memcpy(&x, &a->log2Ml[l], sizeof(x));
        memcpy(&y, &b->log2Ml[l], sizeof(y));
        same &= x == y;
    }
    uint32_t wa, wb;
    memcpy(&wa, &a->w0, sizeof(wa));
    memcpy(&wb, &b->w0, sizeof(wb));
    if (!same || wa != wb) {
        printf("%s: prediction history after frame %zu differs\n", seq, f);
        assert(0);
    }
}

/*
 * A held prediction history (as the releases from 2.6.3 to 2.6.15 left one
 * after a voice frame with an uncorrectable C0 word, seed_held_history()),
 * with one state as cur_mp and prev_mp_enhanced as with three. A frame that
 * holds a history plays as a lost frame, and so does every frame after it
 * until the next voice frame, which predicts from it: through repeats, single
 * and dual tones and the repeat limit's mute, each sequence plays sample for
 * sample as its copy with lost frames in place of the held ones, in both
 * arrangements, up to the first voice frame after a held one (that frame
 * predicts from another history than the copy's), so each repeat renders the
 * repeated model with its own log2Ml. Every repeat after the repeat limit's
 * mute, until a voice or tone frame, plays the mute noise alone, in both
 * arrangements and both copies, and with one state the samples three states
 * play there (not silence). And the history committed to prev_mp after
 * each frame (log2Ml, L, w0 and the voicing) is the same with one state as
 * with three, in these sequences, none of which has channel errors: with
 * errors the amplitudes a tone's first frame commits can differ between the
 * arrangements (the smoothing's scaling; D-STAR's smoothing voices no band,
 * so the voicing cannot; the decoder and the D-STAR encoder predict from
 * log2Ml, L and w0). The library itself holds no history (#253): each
 * sequence with its U frames played as untrusted frames, with nothing seeded,
 * plays and commits as its copy with lost frames in their place, every frame
 * through, in both arrangements.
 */
static void
test_one_state_held_history(void) {
    static const char* const sequences[] = {
        "VVVVULL",      "VVVVUUL",     "VVVVULLLLL",  "VVVVLLLULV", "VVVVUS",       "VVVVUSL",
        "VVVVUSLV",     "VVVVULS",     "VVVVUSD",     "VVVVUD",     "VVVVUDLLLLV",  "VVVVDUL",
        "VVVVDULLLV",   "VVVVSUL",     "VVVVLLLLV",   "VVVVLLLLVV", "VVVVULLLLVV",  "VVVVDLLLLLVV",
        "VVVVULVLUSLV", "VVVVSLUSDUL", "VVVVLLLLSUL", "VVVVUVV",    "VVVVLLLLULLV",
    };
    static struct held_run runs[2][3]; /* [one state][enum held_u] */
    for (size_t k = 0; k < sizeof(sequences) / sizeof(sequences[0]); ++k) {
        const char* seq = sequences[k];
        const size_t n = strlen(seq);
        /* The frames that play as lost frames: up to the first voice frame after a held one. */
        const char* held = strchr(seq, 'U');
        const char* next_voice = held ? strchr(held, 'V') : NULL;
        const size_t as_lost = next_voice ? (size_t)(next_voice - seq) : n;
        for (int one_state = 0; one_state < 2; ++one_state) {
            for (int u = 0; u < 3; ++u) {
                run_held_sequence(seq, one_state, (enum held_u)u, &runs[one_state][u]);
            }
            for (size_t f = 0; f < n; ++f) {
                char what[64];
                snprintf(what, sizeof(what), "%s frame %zu, %s, untrusted", seq, f,
                         one_state ? "one state" : "three states");
                assert_same_pcm(runs[one_state][U_UNTRUSTED].pcm[f], runs[one_state][U_AS_LOST].pcm[f], 160, what);
                assert_same_state(&runs[one_state][U_UNTRUSTED].prev[f], &runs[one_state][U_AS_LOST].prev[f], what);
            }
            for (size_t f = 0; f < as_lost; ++f) {
                char what[64];
                snprintf(what, sizeof(what), "%s frame %zu, %s", seq, f, one_state ? "one state" : "three states");
                assert_same_pcm(runs[one_state][0].pcm[f], runs[one_state][1].pcm[f], 160, what);
            }
            /* After the repeat limit's mute, until a voice or tone frame, the
             * mute noise alone: two streams that both replayed speech there
             * would match each other. */
            for (int held_as_lost = 0; held_as_lost < 2; ++held_as_lost) {
                const struct held_run* run = &runs[one_state][held_as_lost];
                for (size_t f = 1; f < n; ++f) {
                    const int after_limit = run->prev[f - 1].repeatCount >= MBE_MAX_FRAME_REPEATS;
                    if (after_limit && (seq[f] == 'L' || seq[f] == 'U') && !at_mute_noise_level(run->pcm[f])) {
                        printf("%s frame %zu, %s: speech after the repeat limit\n", seq, f,
                               one_state ? "one state" : "three states");
                        assert(0);
                    }
                }
            }
        }
        /* And there one state plays the three states' mute noise. */
        for (int held_as_lost = 0; held_as_lost < 2; ++held_as_lost) {
            const struct held_run* three = &runs[0][held_as_lost];
            for (size_t f = 1; f < n; ++f) {
                if (three->prev[f - 1].repeatCount >= MBE_MAX_FRAME_REPEATS && (seq[f] == 'L' || seq[f] == 'U')) {
                    char what[64];
                    snprintf(what, sizeof(what), "%s frame %zu, %s", seq, f, held_as_lost ? "held as lost" : "held");
                    assert_same_mute_noise(runs[1][held_as_lost].pcm[f], three->pcm[f], what);
                }
            }
        }
        for (size_t f = 0; f < n; ++f) {
            assert_same_history(&runs[1][0].prev[f], &runs[0][0].prev[f], seq, f);
        }
    }
    puts("state: a held history plays and predicts alike with one state as current and last");
}

/* A voice frame staged on copies of a stream's three states, as the D-STAR
 * path renders a heard voice frame: the staged decode, the enhancement with
 * its pre-enhancement rm0, and the synthesis against the last synthesized
 * frame, its train started at *begin (the first voice frame after a tone,
 * mbe_synthesizeSpeechAfterTonef()) or, with begin NULL, as any voice frame.
 * *decoded gets the decoded model, *played the model as synthesized. */
static void
staged_voice(float out[160], const char d[49], const mbe_parms* cur, const mbe_parms* prev, const mbe_parms* enh,
             const struct mbe_train_start* begin, mbe_parms* decoded, mbe_parms* played) {
    mbe_parms c = *cur, p = *prev, e = *enh;
    assert_status(mbe_decodeAmbe2400Parms(d, &c, &p), 0);
    *decoded = c;
    const float rm0 = mbe_spectralAmpEnhanceWithRm0(&c, MBE_HIGH_BAND_GAIN_AMBE2400);
#ifndef MBELIB_TEST_NOTONES
    if (begin != NULL) {
        mbe_synthesizeSpeechAfterTonef(out, &c, &e, rm0, begin);
        *played = c;
        return;
    }
#else
    assert(begin == NULL);
#endif
    mbe_synthesizeSpeechWithPreEnhRm0Startf(out, &c, &e, rm0, MBE_MUTE_NOISE_COMFORT, MBE_VOICED_SYNTHESIS_DVSI,
                                            MBE_AMPLITUDE_LIMIT_SPEC, MBE_SYNTHESIS_CONTINUES,
                                            MBE_OUTPUT_LIMITED_FULL_SCALE);
    *played = c;
}

/* The voice the first voice frame `d` after `frames` frames of tone `index`
 * fades in (out), from the stream's states before it (`cur`, `prev`, `enh`):
 * where the exit oracle serves it (oracle_exit(), `entry` the tone's entry),
 * the staged voice from the oracle's start, else the staged voice as any
 * (and in a build without tones). *plain gets the staged voice as any, *e the
 * oracle's start, *played the model as synthesized. */
static void
exit_voice(float out[160], float plain[160], const char d[49], const struct train_oracle* entry, int index, int frames,
           const mbe_parms* cur, const mbe_parms* prev, const mbe_parms* enh, struct exit_oracle* e,
           mbe_parms* played) {
    mbe_parms decoded;
    staged_voice(plain, d, cur, prev, enh, NULL, &decoded, played);
    oracle_exit(entry, index, frames, enh, &decoded, e);
#ifndef MBELIB_TEST_NOTONES
    if (e->served) {
        const struct mbe_train_start begin = {e->phase, e->from};
        staged_voice(out, d, cur, prev, enh, &begin, &decoded, played);
        return;
    }
#endif
    e->served = 0;
    memcpy(out, plain, 160 * sizeof(float));
}

/* Copy the pulse train a frame left (the pulses and the phase in noiseOverlap,
 * the harmonic phases PSIl and PHIl after the mark word) from one state to
 * another. */
static void
copy_train_words(mbe_parms* to, const mbe_parms* from) {
    memcpy(to->noiseOverlap, from->noiseOverlap, (MBE_PULSE_PHASE_SLOT + 1) * sizeof(float));
    memcpy(&to->PSIl[1], &from->PSIl[1], 56 * sizeof(float));
    memcpy(&to->PHIl[1], &from->PHIl[1], 56 * sizeof(float));
}

/* After the first voice frame after a tone: the train phase it stored is the
 * oracle's end phase (oracle_exit_end_phase(), within 1e-6 cycle) where the
 * exit continues the tone's train, else the one the same frame stores after
 * the lost frame (`lost`); and the two streams' last synthesized frames differ
 * at most in their train words and the tone's oscillators, which the stream
 * after the tone carries on unread by speech. */
static void
check_exit_train(const struct exit_oracle* e, const mbe_parms* enh, const mbe_parms* lost) {
    const float* stored = &enh->noiseOverlap[MBE_PULSE_PHASE_SLOT];
    if (e->served) {
        const double want = oracle_exit_end_phase(e);
        const int in_unit = oracle_unit_phase(stored);
        double gap = 1.0;
        if (in_unit) {
            gap = fabs((double)*stored - want);
            gap = (gap > 0.5) ? 1.0 - gap : gap;
        }
        if (!in_unit || gap > 1.0e-6) {
            printf("exit train: stored end phase %08x, the oracle's %.9f\n", (unsigned)oracle_bits(stored), want);
            assert(0);
        }
    } else {
        assert_same_pcm(&enh->noiseOverlap[MBE_PULSE_PHASE_SLOT], &lost->noiseOverlap[MBE_PULSE_PHASE_SLOT], 1,
                        "exit train phase");
    }
    mbe_parms a = *enh;
    copy_train_words(&a, lost);
    a.swn = lost->swn;
    a.tonePhase = lost->tonePhase;
    assert_same_state(&a, lost, "the last synthesized frame after the exit");
}

/*
 * Tone transitions, as on DVSI's decoder: the first tone frame crossfades
 * linearly over its first 80 samples from the last frame repeated (what a lost
 * frame plays there) to the tone, and the first voice frame after it from the
 * tone, which goes on, to the voice. That voice continues the tone's train
 * (oracle_exit(): from the phase of the tone's fundamental, at the tone's
 * rate); otherwise it is what the frame plays after that lost frame, and so is
 * the voice after it once the train words are alike.
 * Outside the crossfades the output is the plain tone and the plain voice.
 * At volume 255 the tone passes full scale: its tail fades out from full
 * scale, and each crossfade is limited after the blend (full_scale()). After
 * this voiced speech the tone starts where the voiced frame's train leaves it
 * (dstar_tone_train_oracle.h; the fresh start after speech with no voiced band:
 * test_noise_overlap_across_a_tone(), lost_after_tone_run()).
 */
static void
tone_transitions_at(int volume) {
    char voice[NVOICE][49], tone[49], lost[49];
    make_voice(voice);
    pack_tone(tone, 126, 130, volume);
    memcpy(lost, voice[3], sizeof(lost));
    put_b0(lost, 125);
    mbe_parms cur, prev, enh, lcur, lprev, lenh;
    mbe_process_result r;
    float out[160], ref[160], plain[160];
    mbe_initMbeParms(&cur, &prev, &enh);
    mbe_initMbeParms(&lcur, &lprev, &lenh);
    for (int i = 0; i < 4; ++i) {
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(out, &r, voice[i], &cur, &prev, &enh), 0);
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(out, &r, voice[i], &lcur, &lprev, &lenh), 0);
    }
    /* The tone frame: the lost frame's speech fading out, the tone fading in. */
    mbe_parms tone_state = cur;
    struct train_oracle train;
    oracle_tone_start(&tone_state, &prev, &enh, 130, &train);
    assert(train.continues);
    dstar_path_tone(plain, tone, &tone_state, 130);
    make_result(&r, 0);
    assert_status(mbe_processAmbe2400Dataf(out, &r, tone, &cur, &prev, &enh), 0);
    assert(r.flags == (MBE_PROCESS_FLAG_C0_VALID | MBE_PROCESS_FLAG_TONE));
    const float seed_before_lost = lcur.noiseSeed;
    make_result(&r, 0);
    assert_status(mbe_processAmbe2400Dataf(ref, &r, lost, &lcur, &lprev, &lenh), 0);
    for (int n = 0; n < 160; ++n) {
        const float gain = (n >= 80) ? 1.0f : (float)n / 80.0f;
        const float want = full_scale((gain * plain[n]) + ((1.0f - gain) * ref[n]));
        assert_close_sample(out[n], want, "tone frame crossfade", n);
    }
    /* A tone frame draws no unvoiced noise (DVSI's generator stands still
     * through it) and a lost frame does: put the reference's generator back,
     * so the voice after it draws the same noise in both streams. */
    const float seed_after_lost = (float)mbe_dvsi_noise_skip((uint32_t)seed_before_lost, 160);
    assert_same_pcm(&lcur.noiseSeed, &seed_after_lost, 1, "noise seed after a lost frame");
    assert_same_pcm(&cur.noiseSeed, &seed_before_lost, 1, "noise seed through a tone frame");
    lcur.noiseSeed = seed_before_lost;
    lenh.noiseSeed = seed_before_lost;
    float voice_after[160], voice_plain[160], lost_plain[160];
    struct exit_oracle exit;
    mbe_parms played, lost_decoded, lost_played;
    exit_voice(voice_after, voice_plain, voice[4], &train, 130, 1, &cur, &prev, &enh, &exit, &played);
    staged_voice(lost_plain, voice[4], &lcur, &lprev, &lenh, NULL, &lost_decoded, &lost_played);
#ifndef MBELIB_TEST_NOTONES
    assert(exit.served);
#endif
    /* The voice after it: the tone going on and fading out, the voice fading in. */
    int tail_past = 0;
    dstar_path_tone(plain, tone, &tone_state, 130);
    make_result(&r, 0);
    assert_status(mbe_processAmbe2400Dataf(out, &r, voice[4], &cur, &prev, &enh), 0);
    assert((r.flags & (MBE_PROCESS_FLAG_TONE | MBE_PROCESS_FLAG_MUTE)) == 0u);
    make_result(&r, 0);
    assert_status(mbe_processAmbe2400Dataf(ref, &r, voice[4], &lcur, &lprev, &lenh), 0);
    /* The staged voice is the voice after the lost frame, bit for bit, and so
     * from the states after the tone; the voice faded in is the oracle's. */
    assert_same_pcm(lost_plain, ref, 160, "staged voice after the lost frame");
    for (int n = 0; n < 160; ++n) {
        assert_close_sample(voice_plain[n], ref[n], "staged voice after the tone", n);
    }
    memcpy(ref, voice_after, sizeof(ref));
    for (int n = 0; n < 160; ++n) {
        const float gain = (n >= 80) ? 1.0f : (float)n / 80.0f;
        const float want = full_scale((gain * ref[n]) + ((1.0f - gain) * plain[n]));
        assert_close_sample(out[n], want, "voice after the tone crossfade", n);
        /* The old limit as the float it is (0x458af79a): the expression
         * (32767 * 0.95) / 7 is a wider value below it where float constants
         * are evaluated wider, and a tail limited there would count as past. */
        tail_past += (n < 80) && (fabsf(plain[n]) > 4446.9501953125f);
    }
    /* And the voice after that plays as after the lost frame, given the train
     * the staged exit (exit_voice()'s model as synthesized) leaves, not the
     * one the stream under test stored. */
    check_exit_train(&exit, &enh, &lenh);
    copy_train_words(&lcur, &played);
    copy_train_words(&lenh, &played);
    make_result(&r, 0);
    assert_status(mbe_processAmbe2400Dataf(out, &r, voice[5], &cur, &prev, &enh), 0);
    make_result(&r, 0);
    assert_status(mbe_processAmbe2400Dataf(ref, &r, voice[5], &lcur, &lprev, &lenh), 0);
    assert_same_pcm(out, ref, 160, "second voice frame after the tone");
    /* After the repeat limit's mute the last frame is silent: the tone fades
     * in with no speech under it. */
    for (int i = 0; i < 5; ++i) {
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(out, &r, lost, &cur, &prev, &enh), 0);
    }
    assert((r.flags & MBE_PROCESS_FLAG_MUTE) != 0u);
    tone_state = cur;
    oracle_tone_start(&tone_state, &prev, &enh, 130, &train);
    assert(!train.continues); /* after the repeat limit's mute */
    dstar_path_tone(plain, tone, &tone_state, 130);
    make_result(&r, 0);
    assert_status(mbe_processAmbe2400Dataf(out, &r, tone, &cur, &prev, &enh), 0);
    for (int n = 0; n < 160; ++n) {
        const float gain = (n >= 80) ? 1.0f : (float)n / 80.0f;
        const float want = full_scale((gain * plain[n]) + ((1.0f - gain) * 0.0f));
        assert_close_sample(out[n], want, "tone after the mute", n);
    }
    /* At volume 255 the tail faded out passes the old limit (0.95 of full
     * scale), which a tail limited there would not; a build without AMBE
     * tones (NOTONES, the build option) plays none. */
#ifdef MBELIB_TEST_NOTONES
    assert(tail_past == 0);
#else
    assert((volume < 255) || (tail_past > 0));
#endif
    (void)tail_past;
}

static void
test_tone_transitions(void) {
    tone_transitions_at(180);
    tone_transitions_at(255);
    puts("tones: crossfade in and out over the first 80 samples, as on DVSI's decoder, a tone past full scale too");
}

/*
 * Muting is decided per frame from that frame's decisions (hard decisions mute
 * on the error rate, soft ones do not), and a transition looks at whether the
 * last frame was muted, not at how this frame is decoded: hard-decision voice
 * muted by the error rate leaves no speech under a soft-decision tone, and a
 * muted hard-decision tone leaves no tail under soft-decision voice.
 */
static void
test_tone_transitions_after_mute(void) {
    char voice[NVOICE][49], tone[49];
    make_voice(voice);
    pack_tone(tone, 126, 32, 180);
    mbe_parms cur, prev, enh;
    mbe_process_result r;
    float out[160], plain[160], ref[160];
    /* (a) muted hard-decision voice, then a soft-decision tone. */
    mbe_initMbeParms(&cur, &prev, &enh);
    for (int i = 0; i < 140; ++i) { /* 7 corrected bits a frame mute from the 130th frame on */
        make_result(&r, 7);
        assert_status(mbe_processAmbe2400Dataf(out, &r, voice[i % NVOICE], &cur, &prev, &enh), 7);
    }
    assert((r.flags & MBE_PROCESS_FLAG_MUTE) != 0u);
    mbe_parms tone_state = cur;
    mbe_startToneDstar(&tone_state, 32); /* after a frame that was not a tone */
    dstar_path_tone(plain, tone, &tone_state, 32);
    make_result(&r, 0);
    r.flags |= MBE_PROCESS_FLAG_SOFT_INPUT;
    assert_status(mbe_processAmbe2400Dataf(out, &r, tone, &cur, &prev, &enh), 0);
    assert((r.flags & MBE_PROCESS_FLAG_MUTE) == 0u);
    for (int n = 0; n < 160; ++n) {
        const float gain = (n >= 80) ? 1.0f : (float)n / 80.0f;
        assert_close_sample(out[n], gain * plain[n], "soft tone after muted hard voice", n);
    }
    /* (b) a muted hard-decision tone, then soft-decision voice. */
    mbe_initMbeParms(&cur, &prev, &enh);
    for (int i = 0; i < 140; ++i) { /* 7 corrected bits a frame mute from the 130th frame on */
        make_result(&r, 7);
        assert_status(mbe_processAmbe2400Dataf(out, &r, voice[i % NVOICE], &cur, &prev, &enh), 7);
    }
    make_result(&r, 0);
    assert_status(mbe_processAmbe2400Dataf(out, &r, tone, &cur, &prev, &enh), 0);
    assert((r.flags & MBE_PROCESS_FLAG_MUTE) != 0u);
    mbe_parms rc = cur, rp = prev, re = enh;
    rp.Vl[0] = 0; /* the same state with no tone held */
    make_result(&r, 0);
    r.flags |= MBE_PROCESS_FLAG_SOFT_INPUT;
    assert_status(mbe_processAmbe2400Dataf(out, &r, voice[0], &cur, &prev, &enh), 0);
    assert((r.flags & MBE_PROCESS_FLAG_MUTE) == 0u);
    make_result(&r, 0);
    r.flags |= MBE_PROCESS_FLAG_SOFT_INPUT;
    assert_status(mbe_processAmbe2400Dataf(ref, &r, voice[0], &rc, &rp, &re), 0);
    for (int n = 0; n < 160; ++n) {
        const float gain = (n >= 80) ? 1.0f : (float)n / 80.0f;
        assert_close_sample(out[n], gain * ref[n], "soft voice after a muted hard tone", n);
    }
    puts("tones: a muted last frame leaves no speech under a tone and no tail under voice");
}

/*
 * The repeat limit's mute, as on DVSI's decoder: the 4th lost frame in a row
 * fades the last frame out instead of cutting to noise, the frames after it
 * are DVSI-level mute noise (int16 0 or +-1), and the prediction history is
 * kept, so the voice after the mute decodes the same model as with no lost
 * frames at all.
 */
static void
test_repeat_limit_mute(void) {
    char voice[NVOICE][49], b125[49];
    make_voice(voice);
    memcpy(b125, voice[3], sizeof(b125));
    put_b0(b125, 125);
    mbe_parms cur, prev, enh, rcur, rprev, renh;
    mbe_process_result r;
    float out[160];
    short pcm[160];
    mbe_initMbeParms(&cur, &prev, &enh);
    mbe_initMbeParms(&rcur, &rprev, &renh);
    for (int i = 0; i < 4; ++i) {
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(out, &r, voice[i], &cur, &prev, &enh), 0);
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(out, &r, voice[i], &rcur, &rprev, &renh), 0);
    }
    for (int i = 0; i < 5; ++i) {
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(out, &r, b125, &cur, &prev, &enh), 0);
        assert(((r.flags & MBE_PROCESS_FLAG_MUTE) != 0u) == (i >= 3));
        to_int16(out, pcm);
        double head = 0.0, tail = 0.0;
        int peak = 0;
        for (int n = 0; n < 160; ++n) {
            head += (n < 40) ? (double)pcm[n] * pcm[n] : 0.0;
            tail += (n >= 120) ? (double)pcm[n] * pcm[n] : 0.0;
            peak = (abs(pcm[n]) > peak) ? abs(pcm[n]) : peak;
        }
        if (i == 3) {
            /* Fading out: the previous frame continues at the start, gone by the end. */
            assert(head > 100.0 * 40.0 * 40.0 && tail < 40.0 * 4.0);
        } else if (i == 4) {
            assert(peak <= 1);
        }
    }
    make_result(&r, 0);
    assert_status(mbe_processAmbe2400Dataf(out, &r, voice[4], &cur, &prev, &enh), 0);
    make_result(&r, 0);
    assert_status(mbe_processAmbe2400Dataf(out, &r, voice[4], &rcur, &rprev, &renh), 0);
    assert_same_pcm(prev.log2Ml, rprev.log2Ml, sizeof(prev.log2Ml) / sizeof(prev.log2Ml[0]), "log2Ml after the mute");
    assert_same_pcm(&prev.gamma, &rprev.gamma, 1, "gamma after the mute");
    puts("repeat limit: fades out, mutes at DVSI's level, keeps the prediction history");
}

/*
 * The repeats after the repeat limit's mute play the mute noise alone, with
 * one state as cur_mp and prev_mp_enhanced as with three: with one state each
 * repeat loaded the repeated model over the silent last frame the mute left,
 * and the mute faded that speech out again on every frame. Those repeats play
 * with one state the samples they play with three, which are the mute noise,
 * not silence. The 4th repeat still fades the last frame out. The state left
 * as the last frame carries the repeat count at the limit in both
 * arrangements.
 */
static void
test_repeat_limit_mute_holds(void) {
    static float pcm[2][7][160]; /* [one state][frame] */
    char voice[49], lost[49];
    memset(voice, 0, sizeof(voice));
    memset(lost, 0, sizeof(lost));
    put_b0(voice, 60);
    voice[38] = voice[39] = voice[40] = voice[41] = 1; /* b1 15 */
    put_b2(voice, 40);
    put_b0(lost, 125);
    for (int one_state = 0; one_state < 2; ++one_state) {
        mbe_parms cur, prev, enh;
        mbe_parms* last = one_state ? &cur : &enh;
        mbe_setThreadRngSeed(1);
        mbe_initMbeParms(&cur, &prev, &enh);
        for (int f = 0; f < 7; ++f) {
            mbe_process_result r;
            float* out = pcm[one_state][f];
            make_result(&r, 0);
            const int ret = mbe_processAmbe2400Dataf(out, &r, (f == 0) ? voice : lost, &cur, &prev, last);
            assert(ret == 0);
            (void)ret;
            assert(((r.flags & MBE_PROCESS_FLAG_MUTE) != 0u) == (f >= 4));
            if (f == 4) {
                /* The limit's frame fades the last frame out. */
                assert(!at_mute_noise_level(out));
            }
            if (f > 4 && !at_mute_noise_level(out)) {
                printf("%s, lost frame %d: speech after the repeat limit\n", one_state ? "one state" : "three states",
                       f);
                assert(0);
            }
            if (f >= 4) {
                assert(last->repeatCount == MBE_MAX_FRAME_REPEATS);
            }
        }
    }
    for (int f = 5; f < 7; ++f) {
        char what[64];
        snprintf(what, sizeof(what), "lost frame %d after the repeat limit, one state", f);
        assert_same_mute_noise(pcm[1][f], pcm[0][f], what);
    }
    puts("repeat limit: the repeats after it stay at the mute noise, with one state as with three");
}

/* Reaching the repeat limit while the error rate mutes does not fade the
 * suppressed speech back in: the output stays DVSI-level noise. */
static void
test_repeat_limit_under_error_mute(void) {
    char voice[NVOICE][49];
    make_voice(voice);
    mbe_parms cur, prev, enh;
    mbe_process_result r;
    float out[160];
    short pcm[160];
    mbe_initMbeParms(&cur, &prev, &enh);
    for (int i = 0; i < 140; ++i) { /* 7 corrected bits a frame mute from the 130th frame on */
        make_result(&r, 7);
        assert_status(mbe_processAmbe2400Dataf(out, &r, voice[i % NVOICE], &cur, &prev, &enh), 7);
    }
    assert((r.flags & MBE_PROCESS_FLAG_MUTE) != 0u);
    for (int i = 0; i < 6; ++i) {
        make_uncorrectable_result(&r, 4);
        assert_status(mbe_processAmbe2400Dataf(out, &r, voice[i % NVOICE], &cur, &prev, &enh), 4);
        assert((r.flags & (MBE_PROCESS_FLAG_REPEAT | MBE_PROCESS_FLAG_MUTE))
               == (MBE_PROCESS_FLAG_REPEAT | MBE_PROCESS_FLAG_MUTE));
        to_int16(out, pcm);
        for (int n = 0; n < 160; ++n) {
            assert(abs(pcm[n]) <= 1);
        }
    }
    puts("repeat limit under the error-rate mute: stays at the mute level");
}

/*
 * The error level's mute on received frames (#253): hard-decision frames with
 * three corrected bits in C0 and two in C1 never mute in 1,000 frames (the
 * level tends to 500); with three in each they mute from the 189th frame on,
 * the first on which the level (0.99 of the last level plus the frame's
 * corrections), computed here as every build stores it (each product and sum
 * rounded by itself, error_state_reference.h), is above 510. The same frames
 * as soft decisions, the five or six cells read wrong at reliability 220,
 * which the verdict accepts and counts as that many corrections, never mute
 * on the level.
 */
static void
test_error_level_mute_on_frames(void) {
    char voice[NVOICE][49];
    make_voice(voice);
    for (int c1 = 2; c1 <= 3; ++c1) {
        mbe_parms hc, hp, he, sc, sp, se;
        mbe_initMbeParms(&hc, &hp, &he);
        mbe_initMbeParms(&sc, &sp, &se);
        float level = 0.0f;
        int first = -1;
        for (int f = 0; f < 1000; ++f) {
            char fr[4][24], d[49];
            mbe_soft_bit soft[4][24];
            float out[160];
            mbe_process_result r;
            air_frame(voice[f % NVOICE], fr);
            for (int k = 0; k < 3 + c1; ++k) {
                const int row = (k < 3) ? 0 : 1;
                const int cell = (k < 3) ? 12 + k : 8 + k;
                fr[row][cell] = (char)!fr[row][cell];
            }
            soft_frame((const char (*)[24])fr, soft);
            for (int k = 0; k < 3 + c1; ++k) {
                soft[(k < 3) ? 0 : 1][(k < 3) ? 12 + k : 8 + k].reliability = 220;
            }
            assert_status(mbe_processAmbe3600x2400Framef(out, &r, (const char (*)[24])fr, d, &hc, &hp, &he), 3 + c1);
            assert(r.c0_errors == 3 && r.protected_errors == c1);
            assert((r.flags & (MBE_PROCESS_FLAG_REPEAT | MBE_PROCESS_FLAG_C0_UNCORRECTABLE)) == 0u);
            level = reference_error_level(level, 3 + c1);
            const int muted = (r.flags & MBE_PROCESS_FLAG_MUTE) != 0u;
            assert(muted == (level > 510.0f));
            if (muted && first < 0) {
                first = f;
            }
            assert_status(
                mbe_processAmbe3600x2400SoftFramef(out, &r, (const mbe_soft_bit(*)[24])soft, d, &sc, &sp, &se), 3 + c1);
            assert((r.flags & (MBE_PROCESS_FLAG_MUTE | MBE_PROCESS_FLAG_REPEAT | MBE_PROCESS_FLAG_SOFT_REJECTED))
                   == 0u);
        }
        assert(first == ((c1 == 3) ? 188 : -1));
    }
    puts("error level: 3 + 2 corrections a frame never mute, 3 + 3 from the 189th frame; soft never");
}

/* Every frame advances the unvoiced noise generator once, muted frames
 * included, so after voice, 8 lost frames and voice the generator is where
 * 13 voice frames leave it (it used to rewind after the mute). */
static void
test_repeat_limit_noise_continuity(void) {
    char voice[NVOICE][49], b125[49];
    make_voice(voice);
    memcpy(b125, voice[3], sizeof(b125));
    put_b0(b125, 125);
    mbe_parms cur, prev, enh, rcur, rprev, renh;
    mbe_process_result r;
    float out[160];
    mbe_initMbeParms(&cur, &prev, &enh);
    mbe_initMbeParms(&rcur, &rprev, &renh);
    for (int i = 0; i < 13; ++i) {
        const char* d = (i < 4 || i == 12) ? voice[i % NVOICE] : b125;
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(out, &r, d, &cur, &prev, &enh), 0);
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(out, &r, voice[i % NVOICE], &rcur, &rprev, &renh), 0);
    }
    assert_same_pcm(&cur.noiseSeed, &rcur.noiseSeed, 1, "noise seed after the mute");
    puts("repeat limit: the noise generator advances on every frame");
}

/* DVSI's noise generator runs through every frame but a tone: on its tone
 * vectors the unvoiced noise after a tone continues from where the voice before
 * it left off (docs/dvsi-parity.md, "Unvoiced synthesis"). The first tone frame
 * plays the last frame's speech fading out and still draws nothing. */
static void
test_tone_frames_hold_noise_generator(void) {
    char voice[NVOICE][49], tone[49];
    make_voice(voice);
    pack_tone(tone, 126, 32, 180);
    mbe_parms cur, prev, enh, rcur, rprev, renh;
    mbe_process_result r;
    float out[160];
    mbe_initMbeParms(&cur, &prev, &enh);
    mbe_initMbeParms(&rcur, &rprev, &renh);
    for (int i = 0; i < 9; ++i) {
        const int is_tone = (i >= 3 && i < 6);
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(out, &r, is_tone ? tone : voice[i % NVOICE], &cur, &prev, &enh), 0);
        assert(((r.flags & MBE_PROCESS_FLAG_TONE) != 0u) == is_tone);
        if (!is_tone) {
            make_result(&r, 0);
            assert_status(mbe_processAmbe2400Dataf(out, &r, voice[i % NVOICE], &rcur, &rprev, &renh), 0);
        }
        assert_same_pcm(&cur.noiseSeed, &rcur.noiseSeed, 1, "noise seed across a tone");
        assert_same_pcm(&enh.noiseSeed, &cur.noiseSeed, 1, "noise seed of the last synthesized frame");
    }
    const float seed_after_six = (float)mbe_dvsi_noise_skip(0u, 6 * 160);
    assert_same_pcm(&cur.noiseSeed, &seed_after_six, 1, "noise seed after six voice frames");
    puts("tones: the noise generator stands still through tone frames");
}

/* How the frames before the voice that follows the repeat limit's mute run. */
enum resume_lead {
    RESUME_AFTER_VOICE,         /* voice, then lost frames */
    RESUME_AFTER_TONE,          /* voice, a single tone, then lost frames */
    RESUME_AFTER_UNCORRECTABLE, /* voice, then frames with an uncorrectable C0 word */
    RESUME_AFTER_HELD_HISTORY,  /* voice, then lost frames, each holding a history (seed_held_history()) */
    RESUME_FROM_FRESH_START,    /* lost frames from the initial state */
};

/* Whole parameter sets equal, per field (float bits, no padding bytes). */
static void
assert_same_state(const mbe_parms* a, const mbe_parms* b, const char* what) {
    assert(a->L == b->L && a->K == b->K && a->swn == b->swn && a->tonePhase == b->tonePhase
           && a->amplitudeThreshold == b->amplitudeThreshold && a->errorCountTotal == b->errorCountTotal
           && a->errorCount4 == b->errorCount4 && a->repeatCount == b->repeatCount
           && memcmp(a->Vl, b->Vl, sizeof(a->Vl)) == 0);
    const float* fa[] = {&a->w0, &a->gamma, &a->localEnergy, &a->errorRate, &a->mutingThreshold, &a->noiseSeed};
    const float* fb[] = {&b->w0, &b->gamma, &b->localEnergy, &b->errorRate, &b->mutingThreshold, &b->noiseSeed};
    for (size_t i = 0; i < sizeof(fa) / sizeof(fa[0]); ++i) {
        assert_same_pcm(fa[i], fb[i], 1, what);
    }
    assert_same_pcm(a->Ml, b->Ml, 57, what);
    assert_same_pcm(a->log2Ml, b->log2Ml, 57, what);
    assert_same_pcm(a->PHIl, b->PHIl, 57, what);
    assert_same_pcm(a->PSIl, b->PSIl, 57, what);
    assert_same_pcm(a->previousUw, b->previousUw, 256, what);
    assert_same_pcm(a->noiseOverlap, b->noiseOverlap, 96, what);
}

/* The int16 energy of a frame's first 40 samples (up to 40 * 32768^2, which
 * a 32-bit long cannot hold). */
static int64_t
head_energy(const float* out) {
    short pcm[160];
    int64_t energy = 0;
    to_int16(out, pcm);
    for (int n = 0; n < 40; ++n) {
        energy += (int64_t)pcm[n] * pcm[n];
    }
    return energy;
}

static void
resume_frame(float* out, const char d[49], int uncorrectable, mbe_parms* cur, mbe_parms* prev, mbe_parms* enh) {
    mbe_process_result r;
    make_result(&r, 0);
    if (uncorrectable) {
        r.flags |= MBE_PROCESS_FLAG_C0_UNCORRECTABLE;
    }
    assert_status(mbe_processAmbe2400Dataf(out, &r, d, cur, prev, enh), 0);
}

/* What the first voice frame after the lost run should do. */
enum resume_expect {
    RESUMES,            /* starts from the prediction history */
    FADES_FROM_SILENCE, /* the mute's fade-in from a silent model */
    UNAFFECTED,         /* a run short of the limit: no mute to resume from */
};

/*
 * The model the first voice frame after the mute starts from, built here as
 * docs/dvsi-parity.md describes it: the history's amplitudes from log2Ml (the
 * decoder's unvoiced scale on unvoiced bands) at gain 0.3, enhanced, with the
 * unvoiced overlap a frame of it leaves from the noise block after the next
 * frame's, and the history's log2Ml, which its phases come from.
 */
static void
expected_resume_model(mbe_parms* enh, const mbe_parms* history) {
    mbe_parms m = *enh;
    m.L = history->L;
    m.w0 = history->w0;
    memcpy(m.log2Ml, history->log2Ml, sizeof(m.log2Ml));
    memset(m.Ml, 0, sizeof(m.Ml));
    for (int l = 1; l <= history->L; ++l) {
        const float scale = (history->Vl[l] == 1) ? 1.0f : 0.2046f / sqrtf(history->w0);
        m.Vl[l] = history->Vl[l];
        m.Ml[l] = 0.3f * scale * exp2f(history->log2Ml[l]);
    }
    (void)mbe_spectralAmpEnhanceWithRm0(&m, MBE_HIGH_BAND_GAIN_AMBE2400);
    mbe_parms first = m, second = m, model = m;
    float scratch[160];
    first.repeatCount = second.repeatCount = model.repeatCount = 0;
    mbe_synthesizeRepeatedSpeechf(scratch, &first, &model, MBE_VOICED_SYNTHESIS_DVSI);
    second.noiseSeed = first.noiseSeed;
    memcpy(second.noiseOverlap, first.noiseOverlap, sizeof(second.noiseOverlap));
    model = m;
    model.repeatCount = 0;
    mbe_synthesizeRepeatedSpeechf(scratch, &second, &model, MBE_VOICED_SYNTHESIS_DVSI);
    memcpy(enh->Ml, m.Ml, sizeof(m.Ml));
    memcpy(enh->log2Ml, m.log2Ml, sizeof(m.log2Ml));
    memcpy(&enh->Vl[1], &m.Vl[1], sizeof(m.Vl) - sizeof(m.Vl[0]));
    enh->L = m.L;
    enh->w0 = m.w0;
    memcpy(enh->previousUw, second.previousUw, sizeof(second.previousUw));
}

/*
 * Runs `lead` (voiced, or every band unvoiced), `lost` frames to drop, then
 * voice twice, and checks the first voice frame against `expect`, using twins
 * of the stream at that point: one with the start from the history disabled
 * (the repeat count the mute left cleared just before it), one also given the
 * expected model. From the next frame on, output and state match the twin.
 */
static void
resume_run(enum resume_lead lead, int lost, int unvoiced, enum resume_expect expect) {
    char voice[NVOICE][49], tone[49], b125[49];
    make_voice(voice);
    for (int f = 0; unvoiced && f < NVOICE; ++f) {
        memset(voice[f] + 38, 0, 4); /* b1 0: every band unvoiced */
    }
    pack_tone(tone, 126, 32, 180);
    memcpy(b125, voice[3], sizeof(b125));
    put_b0(b125, 125);
    mbe_parms cur, prev, enh;
    float out[160], twin_out[160], expected[160];
    mbe_initMbeParms(&cur, &prev, &enh);
    for (int i = 0; lead != RESUME_FROM_FRESH_START && i < 4; ++i) {
        resume_frame(out, voice[i], 0, &cur, &prev, &enh);
    }
    for (int i = 0; lead == RESUME_AFTER_TONE && i < 2; ++i) {
        resume_frame(out, tone, 0, &cur, &prev, &enh);
    }
    const int uncorrectable = lead == RESUME_AFTER_UNCORRECTABLE;
    for (int i = 0; i < lost; ++i) {
        const mbe_parms cur_before = cur, prev_before = prev;
        resume_frame(out, uncorrectable ? voice[(i + 1) % NVOICE] : b125, uncorrectable, &cur, &prev, &enh);
        if (lead == RESUME_AFTER_HELD_HISTORY) {
            (void)seed_held_history(voice[(i + 1) % NVOICE], &cur_before, &prev_before, &cur, &prev, &enh);
        }
    }
    if (expect == RESUMES) {
        /* The silent last frame's log2Ml, apart from the history's (they are
         * the same there after lost frames): the frame resumed from must take
         * the history's, or its phases are another envelope's. */
        for (int l = 1; l <= 56; ++l) {
            enh.log2Ml[l] += 4.0f * sinf(0.9f * (float)l);
        }
    }
    mbe_parms tcur = cur, tprev = prev, tenh = enh;
    mbe_parms ecur = cur, eprev = prev, eenh = enh;
    tprev.repeatCount = 0;
    eprev.repeatCount = 0;
    expected_resume_model(&eenh, &prev);
    resume_frame(out, voice[4], 0, &cur, &prev, &enh);
    resume_frame(twin_out, voice[4], 0, &tcur, &tprev, &tenh);
    resume_frame(expected, voice[4], 0, &ecur, &eprev, &eenh);
    if (expect == UNAFFECTED) {
        assert_same_pcm(out, twin_out, 160, "first voice frame after a short run");
    } else {
        assert(head_energy(twin_out) == 0);
        if (expect == RESUMES) {
            assert(head_energy(out) > 0);
            /* The model is rebuilt here and in the library, which fast-math
             * builds round differently (a few 1e-5 of a sample); a wrong gain,
             * unvoiced scale or noise block moves samples by tens of percent. */
            for (int n = 0; n < 160; ++n) {
                if (fabsf(out[n] - expected[n]) > 0.01f + (1e-3f * fabsf(expected[n]))) {
                    printf("first voice frame after the mute: sample %d differs (%g vs %g)\n", n, (double)out[n],
                           (double)expected[n]);
                    assert(0);
                }
            }
        } else {
            assert_same_pcm(out, twin_out, 160, "first voice frame faded in from silence");
        }
    }
    resume_frame(out, voice[5], 0, &cur, &prev, &enh);
    resume_frame(twin_out, voice[5], 0, &tcur, &tprev, &tenh);
    assert_same_pcm(out, twin_out, 160, "the voice frame after it");
    assert_same_state(&cur, &tcur, "cur_mp after it");
    assert_same_state(&prev, &tprev, "prev_mp after it");
    assert_same_state(&enh, &tenh, "prev_mp_enhanced after it");
}

/*
 * The first voice frame after the repeat limit's mute starts from the
 * prediction history at gain 0.3, as on DVSI's AMBE-3000 (#156), rather than
 * fading in from silence, also after a single tone (whose lost frames play
 * silent while the history stays the voice before it), from voiced and from
 * unvoiced history alike. It changes only that frame. Frames with an
 * uncorrectable C0 word are lost frames that commit nothing, so the voice
 * after them resumes from the last good frame (#253; the releases from 2.6.3
 * to 2.6.15 held each one's decode, which faded in from silence). A history
 * held so (a state such a release left) and the initial state keep the
 * fade-in from silence, and a run short of the limit is not affected.
 */
static void
test_resume_after_repeat_limit(void) {
    for (int unvoiced = 0; unvoiced <= 1; ++unvoiced) {
        resume_run(RESUME_AFTER_VOICE, 5, unvoiced, RESUMES);
        resume_run(RESUME_AFTER_VOICE, 20, unvoiced, RESUMES);
        resume_run(RESUME_AFTER_TONE, 5, unvoiced, RESUMES);
        resume_run(RESUME_AFTER_UNCORRECTABLE, 5, unvoiced, RESUMES);
        resume_run(RESUME_AFTER_HELD_HISTORY, 5, unvoiced, FADES_FROM_SILENCE);
        resume_run(RESUME_FROM_FRESH_START, 5, unvoiced, FADES_FROM_SILENCE);
        resume_run(RESUME_AFTER_VOICE, 3, unvoiced, UNAFFECTED);
    }
    puts("repeat limit: the voice after it starts from the prediction history");
}

/* The start from the history installs a subframe's overlap in the last
 * synthesized frame. Where a caller rendered that frame itself, with
 * mbe_synthesizeSpeechf(), the state is the other rendering's: the overlap
 * installed still plays, and that rendering's noise is not taken for pulses.
 * The frame is the one a state of this rendering with no pulses gives. */
static void
test_resume_after_the_other_rendering(void) {
    char voice[NVOICE][49], b125[49];
    make_voice(voice);
    for (int f = 0; f < NVOICE; ++f) {
        for (int i = 38; i <= 41; ++i) {
            voice[f][i] = 0; /* b1 0: unvoiced speech, whose overlap is the one at stake */
        }
    }
    memcpy(b125, voice[3], sizeof(b125));
    put_b0(b125, 125);
    float out[160], expected[160], silent_start[160];
    mbe_parms cur, prev, enh;
    mbe_initMbeParms(&cur, &prev, &enh);
    for (int i = 0; i < 4; ++i) {
        resume_frame(out, voice[i], 0, &cur, &prev, &enh);
    }
    for (int i = 0; i < 5; ++i) {
        resume_frame(out, b125, 0, &cur, &prev, &enh);
    }
    mbe_parms model = enh;
    model.repeatCount = 0; /* a frame the caller plays, not another repeat at the limit */
    mbe_synthesizeSpeechf(out, &model, &enh);
    model.repeatCount = enh.repeatCount;
    enh = model;
    cur.noiseSeed = enh.noiseSeed;
    memcpy(cur.noiseOverlap, enh.noiseOverlap, sizeof(cur.noiseOverlap));
    assert(!mbe_subframe_state_is_marked(&enh));

    mbe_parms ecur = cur, eprev = prev, eenh = enh;
    memset(eenh.noiseOverlap, 0, sizeof(eenh.noiseOverlap));
    mbe_subframe_state_mark(&eenh);
    mbe_parms scur = cur, sprev = prev, senh = enh;
    sprev.repeatCount = 0; /* no mute to resume from: the fade-in from silence */
    resume_frame(out, voice[4], 0, &cur, &prev, &enh);
    resume_frame(expected, voice[4], 0, &ecur, &eprev, &eenh);
    resume_frame(silent_start, voice[4], 0, &scur, &sprev, &senh);
    assert_same_pcm(out, expected, 160, "first voice frame after a mute and the other rendering");
    float difference = 0.0f;
    for (int n = 0; n < 80; ++n) {
        difference += fabsf(out[n] - silent_start[n]);
    }
    assert(difference > 1.0f); /* the start from the history is there */
    puts("repeat limit: the start from the history holds after the other rendering");
}

/* A history whose w0 is not in (0, pi] (caller-owned state can hold
 * anything) keeps the fade-in from silence: the frame plays exactly as with
 * the start from the history disabled. The values are made at run time from
 * bit patterns: under fast-math a guard folded at compile time would still
 * pass constants. */
static void
test_resume_guards(void) {
    static const uint32_t bad_w0[] = {0x7FC00000u, 0x7F800000u, 0x00000000u, 0xBF800000u, 0x40800000u};
    char voice[NVOICE][49], b125[49];
    make_voice(voice);
    memcpy(b125, voice[3], sizeof(b125));
    put_b0(b125, 125);
    for (size_t k = 0; k < sizeof(bad_w0) / sizeof(bad_w0[0]); ++k) {
        mbe_parms cur, prev, enh;
        float out[160], twin_out[160];
        mbe_initMbeParms(&cur, &prev, &enh);
        for (int i = 0; i < 4; ++i) {
            resume_frame(out, voice[i], 0, &cur, &prev, &enh);
        }
        for (int i = 0; i < 5; ++i) {
            resume_frame(out, b125, 0, &cur, &prev, &enh);
        }
        memcpy(&prev.w0, &bad_w0[k], sizeof(prev.w0));
        mbe_parms tcur = cur, tprev = prev, tenh = enh;
        tprev.repeatCount = 0;
        resume_frame(out, voice[4], 0, &cur, &prev, &enh);
        resume_frame(twin_out, voice[4], 0, &tcur, &tprev, &tenh);
        assert_same_pcm(out, twin_out, 160, "first voice frame after an invalid history");
    }
    puts("repeat limit: a history with an invalid w0 keeps the fade-in from silence");
}

/* What follows the mute may be a b0 124 frame (a silence model), or a frame
 * the error level still mutes; either plays as without the start from the
 * history: finite, and DVSI-level noise while muted. */
static void
test_resume_edge_frames(void) {
    char voice[NVOICE][49], b125[49], b124[49];
    make_voice(voice);
    memcpy(b125, voice[3], sizeof(b125));
    put_b0(b125, 125);
    memcpy(b124, voice[2], sizeof(b124));
    put_b0(b124, 124);
    mbe_parms cur, prev, enh;
    float out[160];
    short pcm[160];
    mbe_initMbeParms(&cur, &prev, &enh);
    for (int i = 0; i < 4; ++i) {
        resume_frame(out, voice[i], 0, &cur, &prev, &enh);
    }
    for (int i = 0; i < 5; ++i) {
        resume_frame(out, b125, 0, &cur, &prev, &enh);
    }
    resume_frame(out, b124, 0, &cur, &prev, &enh);
    for (int n = 0; n < 160; ++n) {
        uint32_t bits; /* finite, compared as a bit pattern (fast-math builds) */
        memcpy(&bits, &out[n], sizeof(bits));
        assert((bits & 0x7FFFFFFFu) < 0x7F800000u);
    }

    mbe_process_result r;
    mbe_initMbeParms(&cur, &prev, &enh);
    for (int i = 0; i < 140; ++i) { /* 7 corrected bits a frame mute from the 130th frame on */
        make_result(&r, 7);
        assert_status(mbe_processAmbe2400Dataf(out, &r, voice[i % NVOICE], &cur, &prev, &enh), 7);
    }
    for (int i = 0; i < 5; ++i) {
        make_result(&r, 7);
        assert_status(mbe_processAmbe2400Dataf(out, &r, b125, &cur, &prev, &enh), 7);
    }
    make_result(&r, 7);
    assert_status(mbe_processAmbe2400Dataf(out, &r, voice[4], &cur, &prev, &enh), 7);
    assert((r.flags & MBE_PROCESS_FLAG_MUTE) != 0u);
    to_int16(out, pcm);
    for (int n = 0; n < 160; ++n) {
        assert(abs(pcm[n]) <= 1);
    }
    puts("repeat limit: a b0 124 frame or a muted frame after it plays as before");
}

/* A clean frame at the largest gain and b3 (b2 63, b3 511) held for 50
 * frames plays every frame, as DVSI's AMBE-3000 does (#158). Its prediction
 * builds the amplitudes up to about 2^45; the enhancement's weights used to
 * overflow on the way, and from the 5th copy the output was NaN, played as
 * silence. */
static void
test_loud_held_frame_plays(void) {
    static const unsigned char dv[9] = {0x9e, 0xb0, 0x6f, 0xee, 0xf8, 0x7b, 0x9f, 0xfe, 0x74};
    mbe_parms cur, prev, enh;
    mbe_process_result r;
    char fr[4][24], d[49];
    float out[160];
    mbe_initMbeParms(&cur, &prev, &enh);
    for (int f = 0; f < 50; ++f) {
        assert_status(mbe_decodeDStarDVData(dv, fr), 0);
        assert_status(mbe_processAmbe3600x2400Framef(out, &r, (const char (*)[24])fr, d, &cur, &prev, &enh), 0);
        assert((r.flags & (MBE_PROCESS_FLAG_REPEAT | MBE_PROCESS_FLAG_MUTE)) == 0u);
        double energy = 0.0;
        for (int n = 0; n < 160; ++n) {
            uint32_t bits;
            memcpy(&bits, &out[n], sizeof(bits));
            assert((bits & UINT32_C(0x7f800000)) != UINT32_C(0x7f800000));
            energy += (double)out[n] * out[n];
        }
        /* At least -30 dBFS (the float output is the int16 scale over 7). */
        assert(energy / 160.0 > pow(32768.0 * 0.0316 / 7.0, 2.0));
    }
    puts("loud held frame: every frame plays");
}

/* One step of the next k-combination of 0..n-1 in idx[]; 0 after the last. */
static int
next_combination(int* idx, int k, int n) {
    int i = k - 1;
    while (i >= 0 && idx[i] == n - k + i) {
        --i;
    }
    if (i < 0) {
        return 0;
    }
    ++idx[i];
    for (int j = i + 1; j < k; ++j) {
        idx[j] = idx[j - 1] + 1;
    }
    return 1;
}

/*
 * The hard frame decoder flags every C0 error pattern of weight 4, which the
 * extended Golay (24,12) code detects, as uncorrectable, and none of weight 1
 * to 3; the error count is the pattern's weight, parity bits included (DVSI's
 * AMBE-3000 plays exactly the weight-4 frames as lost, #155). The soft decoder
 * never sets that flag: at full reliability it judges the frame by its changed
 * cells, lost when 2 k0 + k1 > 8 (#253), so no pattern of weight 1 to 3 is
 * lost, and one of weight 4 is lost where C1 changes too (which takes another
 * C0 word than the one sent: C1 then descrambles with another sequence, which
 * may still leave a code word), or where the four cells the decode changed are
 * four of the eight cells of the code word of C0's top data bit (cells 0, 2,
 * 4, 5, 6, 10, 11 and 23: the decoded word then fits no better than its
 * neighbour through that bit, which C1's cells fit as well, #261). The latter
 * are the 35 patterns with the parity cell and three of the seven others,
 * which decode the word sent; the 35 with four of the seven, which decode the
 * neighbour; and 140 that decode another word (a tetrad of the eight with the
 * parity cell lies in four more weight-8 words, 35 tetrads), where in this
 * frame C1 changes too. The tie alone loses the first 70.
 */
static void
test_c0_uncorrectable_detection(void) {
    char voice[NVOICE][49], fr[4][24], clean_d[49];
    make_voice(voice);
    air_frame(voice[2], fr);
    mbe_process_result r;
    assert_status(mbe_decodeAmbe3600x2400Frame((const char (*)[24])fr, clean_d, &r), 0);
    int flagged[5] = {0, 0, 0, 0, 0}, patterns[5] = {0, 0, 0, 0, 0}, soft_lost[5] = {0, 0, 0, 0, 0};
    int tied_right = 0, tied_neighbour = 0, tied_other = 0, tied_alone = 0;
    for (int w = 1; w <= 4; ++w) {
        int idx[4] = {0, 1, 2, 3};
        do {
            char bad[4][24], d[49];
            memcpy(bad, fr, sizeof(bad));
            for (int i = 0; i < w; ++i) {
                bad[0][idx[i]] ^= 1;
            }
            assert_status_ok(mbe_decodeAmbe3600x2400Frame((const char (*)[24])bad, d, &r));
            const int is_flagged = (r.flags & MBE_PROCESS_FLAG_C0_UNCORRECTABLE) != 0u;
            assert(is_flagged == (w == 4));
            assert(r.c0_errors == w); /* every flipped bit counts, parity bits included */
            if (w < 4) {
                assert(memcmp(d, clean_d, sizeof(d)) == 0);
            }
            mbe_soft_bit soft[4][24];
            soft_frame((const char (*)[24])bad, soft);
            assert_status_ok(mbe_decodeAmbe3600x2400SoftFrame((const mbe_soft_bit(*)[24])soft, d, &r));
            assert((r.flags & MBE_PROCESS_FLAG_C0_UNCORRECTABLE) == 0u);
            assert(r.c0_errors == w);
            const int rejected = (r.flags & MBE_PROCESS_FLAG_SOFT_REJECTED) != 0u;
            /* The cells the decode changed: the received C0 cells against the code word of the decoded bits. */
            char word[4][24];
            air_frame(d, word);
            int changed = 0, of_the_eight = 0;
            for (int c = 0; c < 24; ++c) {
                const int differs = ((bad[0][c] ^ word[0][c]) & 1) != 0;
                changed += differs;
                of_the_eight += differs && ((UINT32_C(0x800c75) >> c) & 1u) != 0u;
            }
            assert(changed == w);
            const int tied = of_the_eight == 4;
            assert(rejected == (((2 * w) + r.protected_errors > 8) || tied));
            /* A C0 word chosen right leaves C1 as sent: only the tie loses such a frame. */
            const int right = memcmp(d, clean_d, 12) == 0;
            assert(!right || (r.protected_errors == 0 && memcmp(d, clean_d, sizeof(d)) == 0 && rejected == tied));
            /* The neighbour through the top data bit: C0's first bit other than sent, its eleven others as sent. */
            const int neighbour = d[0] != clean_d[0] && memcmp(d + 1, clean_d + 1, 11) == 0;
            tied_right += tied && right;
            tied_neighbour += tied && neighbour;
            tied_other += tied && !right && !neighbour;
            tied_alone += tied && (2 * w) + r.protected_errors <= 8;
            flagged[w] += is_flagged;
            soft_lost[w] += rejected;
            ++patterns[w];
        } while (next_combination(idx, w, 24));
    }
    assert(patterns[1] == 24 && patterns[2] == 276 && patterns[3] == 2024 && patterns[4] == 10626);
    assert(flagged[4] == 10626);
    assert(soft_lost[1] == 0 && soft_lost[2] == 0 && soft_lost[3] == 0 && soft_lost[4] > 0);
    printf("C0: %d of 10626 weight-4 patterns lost with soft decisions (at the tie: %d that decode the word sent, %d "
           "its neighbour through the top data bit, %d another word; %d lost by the tie alone)\n",
           soft_lost[4], tied_right, tied_neighbour, tied_other, tied_alone);
    /* The frame's C0 word has one neighbour under which C1 reads clean, the one through the top data bit: all but
     * 1,736 of the 10,626 are lost (the 1,771 that decode the word sent, less the 35 of the tie). */
    assert(tied_right == 35 && tied_neighbour == 35 && tied_other == 140 && tied_alone == 70);
    assert(soft_lost[4] == 10626 - 1736);
    puts("C0: every weight-4 error pattern, and none lighter, is uncorrectable");
}

/* Air frames of voice[0..5] with frame 3 replaced by `third`. */
static void
air_stream(const char voice[NVOICE][49], const char third[4][24], char frames[NVOICE][4][24]) {
    for (int f = 0; f < NVOICE; ++f) {
        if (f == 3) {
            memcpy(frames[f], third, sizeof(frames[f]));
        } else {
            air_frame(voice[f], frames[f]);
        }
    }
}

/*
 * A frame with an uncorrectable C0 word plays as a lost frame (sample for
 * sample as a b0 125 frame there) and commits nothing of its own: the frames
 * after it predict from the last good frame, so the whole stream plays and
 * leaves its states as the stream with a b0 125 frame in its place (#253).
 * DVSI's AMBE-3000 predicts the frames after it from the damaged frame's
 * decode instead (#155; docs/dvsi-parity.md, "D-STAR channel errors"), as the
 * releases from 2.6.3 to 2.6.15 did. The staged decode passes the flag on to
 * the parameter-bit API, and fully reliable soft decisions decode as hard
 * ones, counting D-STAR's C1 parity cell as well; the soft decoder judges the
 * damaged frame by its own rule (#253) and plays it as lost by the same path.
 */
static void
test_c0_uncorrectable_plays_lost(void) {
    char voice[NVOICE][49], b125[49], bad[4][24], lost[4][24];
    make_voice(voice);
    memcpy(b125, voice[3], sizeof(b125));
    put_b0(b125, 125);
    air_frame(voice[3], bad);
    for (int i = 0; i < 4; ++i) {
        bad[0][12 + (3 * i)] ^= 1; /* four C0 data bits */
    }
    air_frame(b125, lost);
    char frames[2][NVOICE][4][24];
    air_stream((const char (*)[49])voice, (const char (*)[24])bad, frames[0]);
    air_stream((const char (*)[49])voice, (const char (*)[24])lost, frames[1]);
    float pcm[3][NVOICE][160];
    mbe_parms state[3][3], before, after;
    mbe_process_result r, damaged;
    char d[49];
    memset(&before, 0, sizeof(before));
    memset(&after, 0, sizeof(after));
    assert_status_ok(mbe_decodeAmbe3600x2400Frame((const char (*)[24])bad, d, &damaged));
    for (int run = 0; run < 3; ++run) {
        mbe_parms* s3 = state[run];
        mbe_setThreadRngSeed(1);
        mbe_initMbeParms(&s3[0], &s3[1], &s3[2]);
        for (int f = 0; f < NVOICE; ++f) {
            const char (*fr)[24] = (const char (*)[24])frames[run == 1][f];
            if (run == 0 && f == 3) {
                before = s3[1];
            }
            if (run == 1) {
                /* Staged, the lost frame with the damaged frame's counts (the
                 * error level and the smoothing read them): a frame apart
                 * only in its bits and its flag. */
                assert_status_ok(mbe_decodeAmbe3600x2400Frame(fr, d, &r));
                if (f == 3) {
                    r.c0_errors = damaged.c0_errors;
                    r.protected_errors = damaged.protected_errors;
                    r.total_errors = damaged.total_errors;
                }
                assert_status_ok(mbe_processAmbe2400Dataf(pcm[run][f], &r, d, &s3[0], &s3[1], &s3[2]));
            } else if (run == 2) {
                /* Staged: decode, then process the bits with the decode's result. */
                assert_status_ok(mbe_decodeAmbe3600x2400Frame(fr, d, &r));
                assert_status_ok(mbe_processAmbe2400Dataf(pcm[run][f], &r, d, &s3[0], &s3[1], &s3[2]));
            } else {
                assert_status_ok(mbe_processAmbe3600x2400Framef(pcm[run][f], &r, fr, d, &s3[0], &s3[1], &s3[2]));
            }
            if (run != 1 && f == 3) {
                assert(r.flags
                       == (MBE_PROCESS_FLAG_C0_VALID | MBE_PROCESS_FLAG_C0_UNCORRECTABLE | MBE_PROCESS_FLAG_ERASURE
                           | MBE_PROCESS_FLAG_REPEAT));
                if (run == 0) {
                    after = s3[1];
                }
            }
        }
    }
    assert_same_frames((const float (*)[160])pcm[0], (const float (*)[160])pcm[2], NVOICE,
                       "staged decode vs frame API");
    assert_same_frames((const float (*)[160])pcm[0], (const float (*)[160])pcm[1], NVOICE,
                       "uncorrectable C0 vs lost frame");
    for (int i = 0; i < 3; ++i) {
        assert_same_state(&state[0][i], &state[1][i], "the states after an uncorrectable C0 frame's stream");
    }
    /* What it commits is the repeat of the frame before it: no history of its own. */
    assert((after.Vl[0] & MBE_AMBE2400_HISTORY_BITS) == 0);
    assert(after.L == before.L);
    assert_same_pcm(after.log2Ml, before.log2Ml, 57, "the history after the frame");
    /* Fully reliable soft decisions decode the bits the hard decisions do.
     * Their count adds D-STAR's C1 parity cell, which the hard count leaves
     * out: for the damaged frame it disagrees with the decoded word, one more
     * protected error, and the error rate the next frames' smoothing reads
     * moves with it. The soft decoder does not flag C0 as uncorrectable; it
     * judges the frame by its changed cells, four in C0 and at least one in C1
     * (2 * 4 + 1 > 8), and rejects it, which plays it as lost by the same path.
     * With the soft decoder's counts and flags the stream plays as the hard
     * decode. */
    mbe_soft_bit soft[4][24];
    mbe_process_result counts[NVOICE];
    mbe_parms c, p, e;
    float out[NVOICE][160], staged[NVOICE][160];
    mbe_setThreadRngSeed(1);
    mbe_initMbeParms(&c, &p, &e);
    for (int f = 0; f < NVOICE; ++f) {
        const char (*fr)[24] = (const char (*)[24])frames[0][f];
        char hard_d[49];
        mbe_process_result hard;
        soft_frame(fr, soft);
        assert_status_ok(mbe_decodeAmbe3600x2400SoftFrame((const mbe_soft_bit(*)[24])soft, d, &counts[f]));
        assert_status_ok(mbe_decodeAmbe3600x2400Frame(fr, hard_d, &hard));
        assert(memcmp(d, hard_d, sizeof(d)) == 0);
        assert(counts[f].c0_errors == hard.c0_errors);
        assert(counts[f].protected_errors == hard.protected_errors + (f == 3 ? 1 : 0));
        assert(counts[f].flags
               == ((hard.flags & ~MBE_PROCESS_FLAG_C0_UNCORRECTABLE) | MBE_PROCESS_FLAG_SOFT_INPUT
                   | (f == 3 ? MBE_PROCESS_FLAG_SOFT_REJECTED : 0u)));
        assert(((hard.flags & MBE_PROCESS_FLAG_C0_UNCORRECTABLE) != 0u) == (f == 3));
        assert_status_ok(
            mbe_processAmbe3600x2400SoftFramef(out[f], &r, (const mbe_soft_bit(*)[24])soft, d, &c, &p, &e));
    }
    assert_same_frames((const float (*)[160])out, (const float (*)[160])pcm[0], 4,
                       "soft vs hard frames up to the damaged one");
    mbe_setThreadRngSeed(1);
    mbe_initMbeParms(&c, &p, &e);
    for (int f = 0; f < NVOICE; ++f) {
        assert_status_ok(mbe_decodeAmbe3600x2400Frame((const char (*)[24])frames[0][f], d, &r));
        r.c0_errors = counts[f].c0_errors;
        r.protected_errors = counts[f].protected_errors;
        r.total_errors = counts[f].total_errors;
        r.flags = counts[f].flags;
        assert_status_ok(mbe_processAmbe2400Dataf(staged[f], &r, d, &c, &p, &e));
    }
    assert_same_frames((const float (*)[160])out, (const float (*)[160])staged, NVOICE,
                       "soft frames vs hard bits with the soft counts");
    puts("uncorrectable C0: plays as a lost frame, the next frame predicts from the last good one");
}

/* Voice frames 0..2, voice frame 3 with an uncorrectable C0 word whose decode
 * the states then hold as the history (`held`, seed_held_history()) or a lost
 * frame in its place, then `between`: its output in `out`, the states after
 * it in cur, prev and enh. */
static void
run_held_then(const char voice[NVOICE][49], const char between[49], int held, float out[160], mbe_parms* cur,
              mbe_parms* prev, mbe_parms* enh) {
    char b125[49];
    mbe_process_result r;
    memcpy(b125, voice[3], sizeof(b125));
    put_b0(b125, 125);
    mbe_initMbeParms(cur, prev, enh);
    for (int i = 0; i < 3; ++i) {
        make_result(&r, 0);
        const int ret = mbe_processAmbe2400Dataf(out, &r, voice[i], cur, prev, enh);
        assert(ret == 0);
        (void)ret;
    }
    if (held) {
        make_uncorrectable_result(&r, 0);
    } else {
        make_result(&r, 0);
    }
    const mbe_parms cur_before = *cur, prev_before = *prev;
    int ret = mbe_processAmbe2400Dataf(out, &r, held ? voice[3] : b125, cur, prev, enh);
    assert(ret == 0);
    if (held) {
        (void)seed_held_history(voice[3], &cur_before, &prev_before, cur, prev, enh);
    }
    make_result(&r, 0);
    ret = mbe_processAmbe2400Dataf(out, &r, between, cur, prev, enh);
    assert(ret == 0);
    (void)ret;
}

/* A held history (as the releases from 2.6.3 to 2.6.15 left one after an
 * uncorrectable frame) outlasts the frames that do not replace it: a lost
 * frame or a tone between it and the next voice frame. Either plays as after
 * a lost frame in its place: the speech under the tone's first frame repeats
 * the model the lost frame repeated, with that model's own log2Ml. */
static void
test_c0_uncorrectable_history_kept(void) {
    char voice[NVOICE][49], b125[49], tone[49], d[49];
    make_voice(voice);
    memcpy(b125, voice[3], sizeof(b125));
    put_b0(b125, 125);
    pack_tone(tone, 126, 32, 180);
    const char* between[] = {b125, tone};
    for (size_t k = 0; k < sizeof(between) / sizeof(between[0]); ++k) {
        mbe_parms cur, prev, enh, decoded, history, lcur, lprev, lenh;
        mbe_process_result r;
        float out[160], lost_out[160];
        mbe_initMbeParms(&cur, &prev, &enh);
        for (int i = 0; i < 3; ++i) {
            make_result(&r, 0);
            const int ret = mbe_processAmbe2400Dataf(out, &r, voice[i], &cur, &prev, &enh);
            assert(ret == 0);
            (void)ret;
        }
        decoded = cur;
        history = prev;
        const int decode = mbe_decodeAmbe2400Parms(voice[3], &decoded, &history);
        assert(decode == 0);
        (void)decode;
        run_held_then((const char (*)[49])voice, between[k], 1, out, &cur, &prev, &enh);
        run_held_then((const char (*)[49])voice, between[k], 0, lost_out, &lcur, &lprev, &lenh);
        assert_same_pcm(out, lost_out, 160, "the frame after an uncorrectable one vs after a lost one");
        assert_renders_the_repeated_envelope(&enh, &prev, &lenh);
        mbe_parms want = decoded, want_prev = decoded;
        memcpy(d, voice[4], sizeof(d));
        const int want_decode = mbe_decodeAmbe2400Parms(d, &want, &want_prev);
        assert(want_decode == 0);
        (void)want_decode;
        make_result(&r, 0);
        const int ret = mbe_processAmbe2400Dataf(out, &r, voice[4], &cur, &prev, &enh);
        assert(ret == 0);
        (void)ret;
        assert(cur.L == want.L);
        assert_same_pcm(&prev.log2Ml[1], &want.log2Ml[1], (size_t)want.L, "prediction after the frame between");
        assert((prev.Vl[0] & ~0xFFFF) == 0); /* a decoded voice frame drops the held history */
    }
    puts("held history: outlasts a lost frame or a tone after it");
}

/* State that holds a held history (as the releases from 2.6.3 to 2.6.15 left
 * one after an uncorrectable frame) works with the other entry points: a
 * direct parameter decode predicts from it and leaves its own model as the
 * history, and the encoder predicts from it as the decoder does, so decoding
 * its bits from that state gives the model it reports. */
static void
test_c0_uncorrectable_history_entry_points(void) {
    char voice[NVOICE][49];
    make_voice(voice);
    mbe_parms cur, prev, enh;
    mbe_process_result r;
    float out[160];
    mbe_initMbeParms(&cur, &prev, &enh);
    for (int i = 0; i < 3; ++i) {
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(out, &r, voice[i], &cur, &prev, &enh), 0);
    }
    const mbe_parms cur_before = cur, prev_before = prev;
    make_uncorrectable_result(&r, 0);
    assert_status(mbe_processAmbe2400Dataf(out, &r, voice[3], &cur, &prev, &enh), 0);
    (void)seed_held_history(voice[3], &cur_before, &prev_before, &cur, &prev, &enh);
    assert((prev.Vl[0] & ~0x3FFFF) != 0);
    /* Direct decoding, as a caller of the staged API would chain it. */
    mbe_parms dcur = cur, dprev = prev, pcur = cur, pprev = prev, penh = enh;
    assert_status(mbe_decodeAmbe2400Parms(voice[4], &dcur, &dprev), 0);
    assert((dcur.Vl[0] & ~0x3FFFF) == 0);
    make_result(&r, 0);
    assert_status(mbe_processAmbe2400Dataf(out, &r, voice[4], &pcur, &pprev, &penh), 0);
    assert(dcur.L == pprev.L);
    assert_same_pcm(&dcur.log2Ml[1], &pprev.log2Ml[1], (size_t)dcur.L, "direct decode after the frame");
    mbe_moveMbeParms(&dcur, &dprev);
    mbe_moveMbeParms(&pprev, &pcur);
    assert_status(mbe_decodeAmbe2400Parms(voice[5], &dcur, &dprev), 0);
    assert_status(mbe_decodeAmbe2400Parms(voice[5], &pcur, &pprev), 0);
    assert_same_pcm(&dcur.log2Ml[1], &pcur.log2Ml[1], (size_t)dcur.L, "direct decode, the frame after");
    /* The encoder, given the same state. */
    mbe_ambe2400_encoder* enc = mbe_ambe2400EncoderAlloc();
    assert(enc != NULL);
    float pcm[160];
    int voiced = 0;
    for (int f = 0; f < 12; ++f) {
        for (int n = 0; n < 160; ++n) {
            const double t = (double)((f * 160) + n) / 8000.0;
            pcm[n] = (float)(6000.0 * (sin(2.0 * M_PI * 180.0 * t) + (0.5 * sin(2.0 * M_PI * 540.0 * t))));
        }
        char d[49];
        mbe_parms ecur = cur, eprev = prev;
        assert_status(mbe_encodeAmbe2400Parms(enc, pcm, d, &ecur, &eprev), 0);
        mbe_parms check = cur, check_prev = prev;
        if (mbe_decodeAmbe2400Parms(d, &check, &check_prev) != 0) {
            continue;
        }
        ++voiced;
        assert(check.L == ecur.L);
        assert_same_pcm(&check.log2Ml[1], &ecur.log2Ml[1], (size_t)check.L, "encoder vs decoder prediction");
        assert((ecur.Vl[0] & ~0x3FFFF) == 0);
    }
    assert(voiced > 0);
    mbe_ambe2400EncoderFree(enc);
    puts("held history: direct decoding and the encoder predict from it");
}

/*
 * No frame is repeated for its count of corrected errors: DVSI's AMBE-3000
 * plays voice with 3 + 3 corrections in C0 and C1 (#155).
 */
static void
test_corrected_errors_play(void) {
    char voice[NVOICE][49];
    make_voice(voice);
    for (int errors = 4; errors <= 6; ++errors) {
        for (int soft = 0; soft <= 1; ++soft) {
            mbe_parms cur, prev, enh, rcur, rprev;
            mbe_process_result r;
            float out[160];
            mbe_initMbeParms(&cur, &prev, &enh);
            for (int i = 0; i < 3; ++i) {
                make_result(&r, 0);
                assert_status(mbe_processAmbe2400Dataf(out, &r, voice[i], &cur, &prev, &enh), 0);
            }
            rcur = cur;
            rprev = prev;
            assert_status(mbe_decodeAmbe2400Parms(voice[3], &rcur, &rprev), 0);
            make_result_c0(&r, 3, errors - 3);
            r.flags |= soft ? MBE_PROCESS_FLAG_SOFT_INPUT : 0u;
            assert_status(mbe_processAmbe2400Dataf(out, &r, voice[3], &cur, &prev, &enh), errors);
            assert((r.flags & MBE_PROCESS_FLAG_REPEAT) == 0u);
            assert_same_pcm(&prev.log2Ml[1], &rcur.log2Ml[1], (size_t)rcur.L, "corrected frame's model");
        }
    }
    puts("corrected errors: a frame with corrections plays, hard or soft");
}

/*
 * A tone frame with any correctable errors plays, hard or soft, as DVSI's
 * AMBE-3000 plays it for 0 + 3, 2 + 0, 1 + 2 and 3 + 3 corrections in C0 and
 * C1 (#155): the tone is sample for sample the clean tone frames' (the speech
 * fading out under the first one is smoothed by its error count); an
 * uncorrectable C0 word makes it a lost frame. The library used to play a tone
 * frame with 2 C0 corrections, or 3 in all, as lost.
 */
static void
test_hard_tone_with_corrections(void) {
    char voice[NVOICE][49], tone[49];
    make_voice(voice);
    pack_tone(tone, 126, 32, 180);
    static const int errors[][3] = {{0, 0, 0}, {0, 3, 0}, {2, 0, 0}, {1, 2, 0}, {3, 3, 0}, {2, 4, 1}, {0, 5, 1}};
    float want[2][160], got[2][160];
    for (size_t k = 0; k < sizeof(errors) / sizeof(errors[0]); ++k) {
        mbe_parms cur, prev, enh;
        mbe_process_result r;
        float out[160];
        mbe_setThreadRngSeed(1);
        mbe_initMbeParms(&cur, &prev, &enh);
        for (int i = 0; i < 4; ++i) {
            make_result(&r, 0);
            assert_status(mbe_processAmbe2400Dataf(out, &r, voice[i], &cur, &prev, &enh), 0);
        }
        for (int t = 0; t < 2; ++t) {
            const unsigned soft = errors[k][2] ? MBE_PROCESS_FLAG_SOFT_INPUT : 0u;
            make_result_c0(&r, errors[k][0], errors[k][1]);
            r.flags |= soft;
            assert_status_ok(mbe_processAmbe2400Dataf(k == 0 ? want[t] : got[t], &r, tone, &cur, &prev, &enh));
            assert(r.flags == (MBE_PROCESS_FLAG_C0_VALID | MBE_PROCESS_FLAG_TONE | soft));
        }
        if (k > 0) {
            /* The first frame's crossfade can round differently in optimized builds,
             * by a few ulps of the tone's peak. */
            float peak = 0.0f;
            for (int n = 80; n < 160; ++n) {
                peak = running_maxf(peak, fabsf(want[0][n]));
            }
            for (int n = 80; n < 160; ++n) {
                if (fabsf(got[0][n] - want[0][n]) > 1e-5f * peak) {
                    printf("tone frame with corrections: sample %d differs (%g vs %g)\n", n, (double)got[0][n],
                           (double)want[0][n]);
                    assert(0);
                }
            }
            assert_same_pcm(got[1], want[1], 160, "second tone frame with corrections");
        }
        make_uncorrectable_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(out, &r, tone, &cur, &prev, &enh), 0);
        assert((r.flags & (MBE_PROCESS_FLAG_TONE | MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_REPEAT))
               == (MBE_PROCESS_FLAG_TONE | MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_REPEAT));
    }
    puts("tones: a tone frame with corrected errors plays, hard or soft");
}

static void lost_after_tone_run(int unvoiced);

/*
 * Lost frames right after a tone, as on DVSI's AMBE-3000 (#156): the first
 * plays the tone going on and fading out over the first 80 samples, then
 * silence; the next two are silent; the 4th and later are mute noise; the
 * prediction history is the one from before the tone.
 */
static void
test_lost_after_tone(void) {
    for (int unvoiced = 0; unvoiced <= 1; ++unvoiced) {
        lost_after_tone_run(unvoiced);
    }
    puts("lost frames after a tone: the tone fades out, then silence, history kept");
}

static void
lost_after_tone_run(int unvoiced) {
    char voice[NVOICE][49], tone[49], b125[49];
    make_voice(voice);
    for (int f = 0; unvoiced && f < NVOICE; ++f) {
        memset(voice[f] + 38, 0, 4); /* b1 0: every band unvoiced */
    }
    pack_tone(tone, 126, 32, 180);
    memcpy(b125, voice[3], sizeof(b125));
    put_b0(b125, 125);
    mbe_parms cur, prev, enh, tone_state, before;
    mbe_process_result r;
    float out[160], plain[160];
    short pcm[160];
    mbe_initMbeParms(&cur, &prev, &enh);
    for (int i = 0; i < 4; ++i) {
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(out, &r, voice[i], &cur, &prev, &enh), 0);
    }
    before = prev;
    tone_state = cur;
    struct train_oracle train;
    oracle_tone_start(&tone_state, &prev, &enh, 32, &train);
    assert(train.continues == !unvoiced);
    for (int i = 0; i < 2; ++i) {
        dstar_path_tone(plain, tone, &tone_state, 32);
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(out, &r, tone, &cur, &prev, &enh), 0);
    }
    dstar_path_tone(plain, tone, &tone_state, 32);
    for (int i = 0; i < 6; ++i) {
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(out, &r, b125, &cur, &prev, &enh), 0);
        assert((r.flags & MBE_PROCESS_FLAG_REPEAT) != 0u);
        assert(((r.flags & MBE_PROCESS_FLAG_MUTE) != 0u) == (i >= 3));
        if (i == 0) {
            for (int n = 0; n < 160; ++n) {
                const float gain = (n >= 80) ? 1.0f : (float)n / 80.0f;
                assert_close_sample(out[n], (1.0f - gain) * plain[n], "tone tail", n);
            }
        } else if (i < 3) {
            to_int16(out, pcm); /* digital silence */
            for (int n = 0; n < 160; ++n) {
                assert(pcm[n] == 0);
            }
        } else {
            to_int16(out, pcm);
            for (int n = 0; n < 160; ++n) {
                assert(abs(pcm[n]) <= 1);
            }
        }
    }
    assert_same_pcm(&prev.log2Ml[1], &before.log2Ml[1], (size_t)before.L, "history after the tone");
}

static void lost_after_dual_tone_run(int index, int unvoiced);

/*
 * Lost frames after a dual tone, as on a DVMEGA DVstick 30 (#156): the tone
 * goes on, from its phases, through the first three, fades out over the first
 * 80 samples of the 4th under the repeat limit's mute noise, and mute noise
 * follows; the prediction history is the one from before the tone.
 */
static void
test_lost_after_dual_tone(void) {
    static const int indexes[] = {128, 143, 144, 147};
    for (size_t i = 0; i < sizeof(indexes) / sizeof(indexes[0]); ++i) {
        for (int unvoiced = 0; unvoiced <= 1; ++unvoiced) {
            lost_after_dual_tone_run(indexes[i], unvoiced);
        }
    }
    puts("lost frames after a dual tone: the tone goes on for three, fades out on the 4th");
}

static void
lost_after_dual_tone_run(int index, int unvoiced) {
    char voice[NVOICE][49], tone[49], b125[49];
    make_voice(voice);
    for (int f = 0; unvoiced && f < NVOICE; ++f) {
        memset(voice[f] + 38, 0, 4); /* b1 0: every band unvoiced */
    }
    pack_tone(tone, 126, index, 180);
    memcpy(b125, voice[3], sizeof(b125));
    put_b0(b125, 125);
    mbe_parms cur, prev, enh, tone_state, before;
    mbe_process_result r;
    float out[160], plain[160];
    short pcm[160];
    mbe_initMbeParms(&cur, &prev, &enh);
    for (int i = 0; i < 4; ++i) {
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(out, &r, voice[i], &cur, &prev, &enh), 0);
    }
    before = prev;
    tone_state = cur;
    struct train_oracle train;
    oracle_tone_start(&tone_state, &prev, &enh, index, &train);
    assert(train.continues == !unvoiced);
    for (int i = 0; i < 2; ++i) {
        dstar_path_tone(plain, tone, &tone_state, index);
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(out, &r, tone, &cur, &prev, &enh), 0);
    }
    for (int i = 0; i < 6; ++i) {
        dstar_path_tone(plain, tone, &tone_state, index);
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(out, &r, b125, &cur, &prev, &enh), 0);
        assert((r.flags & MBE_PROCESS_FLAG_REPEAT) != 0u);
        assert(((r.flags & MBE_PROCESS_FLAG_MUTE) != 0u) == (i >= 3));
        if (i < 3) {
            for (int n = 0; n < 160; ++n) {
                assert_close_sample(out[n], plain[n], "tone going on", n);
            }
        } else if (i == 3) {
            for (int n = 0; n < 160; ++n) {
                const float gain = (n >= 80) ? 1.0f : (float)n / 80.0f;
                assert(fabsf(out[n] - ((1.0f - gain) * plain[n])) <= 2.0f);
            }
        } else {
            to_int16(out, pcm);
            for (int n = 0; n < 160; ++n) {
                assert(abs(pcm[n]) <= 1);
            }
        }
    }
    assert_same_pcm(&prev.log2Ml[1], &before.log2Ml[1], (size_t)before.L, "history after the dual tone");
}

/* Expected output of a tone frame whose volume moves from `from` to `to`:
 * the gain ramps over the first 80 samples, then the full-scale clip, from
 * the tone at the new volume before its limit. */
static float
volume_ramp_sample(float plain_to, int from, int to, int n) {
    const float ratio = (float)pow(10.0, (mbe_tone_dstar_level_db(from) - mbe_tone_dstar_level_db(to)) / 20.0);
    const float g = (n < 80) ? (ratio + ((1.0f - ratio) * ((float)n / 80.0f))) : 1.0f;
    return full_scale(g * plain_to);
}

/*
 * A tone that goes on at another volume moves to it over the first 80
 * samples, before the output clips, as on DVSI's AMBE-3000 (#155: a step
 * from volume 245 to 117 plays -8.2 dBFS there, near what the ramp gives,
 * not the new volume at once); a new index starts at once, and a tone held at
 * one volume does not ramp.
 */
static void
test_tone_volume_step(void) {
    static const int steps[][3] = {{32, 180, 120}, {32, 120, 180}, {130, 200, 150}, {32, 255, 117}};
    for (size_t k = 0; k < sizeof(steps) / sizeof(steps[0]); ++k) {
        const int index = steps[k][0], from = steps[k][1], to = steps[k][2];
        char tone_from[49], tone_to[49], voice[NVOICE][49];
        make_voice(voice);
        pack_tone(tone_from, 126, index, from);
        pack_tone(tone_to, 126, index, to);
        mbe_parms cur, prev, enh, tone_state;
        mbe_process_result r;
        float out[160], plain[160];
        mbe_initMbeParms(&cur, &prev, &enh);
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(out, &r, voice[0], &cur, &prev, &enh), 0);
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(out, &r, tone_from, &cur, &prev, &enh), 0);
        tone_state = cur;
        /* The ramp scales the tone before its limit: the tone at the new
         * volume unlimited, the clip applied to the ramped samples. */
        mbe_renderToneDstarf(plain, &tone_state, index, to, MBE_OUTPUT_UNLIMITED);
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(out, &r, tone_to, &cur, &prev, &enh), 0);
        for (int n = 0; n < 160; ++n) {
            assert_close_sample(out[n], volume_ramp_sample(plain[n], from, to, n), "tone volume step", n);
        }
        /* Held at the new volume, the next frame is the plain tone. */
        dstar_path_tone(plain, tone_to, &tone_state, index);
        make_result(&r, 0);
        assert_status(mbe_processAmbe2400Dataf(out, &r, tone_to, &cur, &prev, &enh), 0);
        for (int n = 0; n < 160; ++n) {
            assert_close_sample(out[n], plain[n], "tone held after the step", n);
        }
    }
    /* A new index at the same volume starts at once. */
    char a[49], b[49], voice[NVOICE][49];
    make_voice(voice);
    pack_tone(a, 126, 32, 180);
    pack_tone(b, 126, 40, 180);
    mbe_parms cur, prev, enh, tone_state;
    mbe_process_result r;
    float out[160], plain[160];
    mbe_initMbeParms(&cur, &prev, &enh);
    make_result(&r, 0);
    assert_status(mbe_processAmbe2400Dataf(out, &r, voice[0], &cur, &prev, &enh), 0);
    make_result(&r, 0);
    assert_status(mbe_processAmbe2400Dataf(out, &r, a, &cur, &prev, &enh), 0);
    tone_state = cur;
    dstar_path_tone(plain, b, &tone_state, 40);
    make_result(&r, 0);
    assert_status(mbe_processAmbe2400Dataf(out, &r, b, &cur, &prev, &enh), 0);
    for (int n = 0; n < 160; ++n) {
        assert_close_sample(out[n], plain[n], "new tone index", n);
    }
    puts("tones: a volume step ramps over 80 samples before clipping; a new index starts at once");
}

/* The error-rate mute plays the same DVSI-level noise: int16 0 or +-1, about a
 * third of the samples nonzero (DVSI's muted dam_e10_hd: 33%). */
static void
test_error_rate_mute_level(void) {
    char voice[NVOICE][49];
    make_voice(voice);
    mbe_parms cur, prev, enh;
    mbe_process_result r;
    float out[160];
    short pcm[160];
    int nonzero = 0, muted = 0;
    mbe_initMbeParms(&cur, &prev, &enh);
    for (int i = 0; i < 300; ++i) { /* 6 corrected bits a frame mute from the 189th frame on: 112 frames */
        make_result(&r, 6);
        assert_status(mbe_processAmbe2400Dataf(out, &r, voice[i % NVOICE], &cur, &prev, &enh), 6);
        if ((r.flags & MBE_PROCESS_FLAG_MUTE) == 0u) {
            continue;
        }
        ++muted;
        to_int16(out, pcm);
        for (int n = 0; n < 160; ++n) {
            assert(abs(pcm[n]) <= 1);
            nonzero += pcm[n] != 0;
        }
    }
    assert(muted == 112);
    double share = (double)nonzero / (160.0 * muted);
    assert(share > 0.30 && share < 0.37);
    puts("error-rate mute: DVSI-level noise");
}

/* Whether x is `want` bit for bit. */
static int
float_is(float x, float want) {
    uint32_t a, b;
    memcpy(&a, &x, sizeof(a));
    memcpy(&b, &want, sizeof(b));
    return a == b;
}

/* Whether x is +0 or -0, by its bits. */
static int
float_is_zero(float x) {
    uint32_t bits;
    memcpy(&bits, &x, sizeof(bits));
    return (bits & 0x7FFFFFFFu) == 0u;
}

/*
 * D-STAR tones play the frequencies DVSI's decoders play, through the index
 * mapping of the nominal lookup: DTMF 128 + 4 * column + row as the AMBE+2
 * tone of the same pair (134: 852 + 1336 Hz, AMBE+2 136, harmonics 7 and 11 of
 * 7968 steps of 2^-19 cycle per sample), the row tone first; call progress
 * 144..147 as AMBE+2's 160..163 (145: 161, harmonics 7 and 6 of 4642), the
 * upper first; single tones as AMBE+2's (30: harmonic 2 of 30720). The
 * nominal lookup is unchanged. A tone after a voice frame with no voiced band
 * starts as a fresh pulse train: past the crossfade, sample t of the tone from
 * its first frame's start is the amplitude times cos(2 pi F (t - 16) + p), p
 * the output high-pass's phase at F, within a few 1e-4 of the amplitude; the
 * tone's second frame goes on from there. After a heard voiced frame each
 * component of harmonic number h of the tone's fundamental is h psi cycles
 * further on, psi the train's offset (dstar_tone_train_oracle.h).
 */
static void
test_tone_played_frequencies(void) {
    static const struct {
        int index;
        int has;
        unsigned first;
        unsigned second;
    } played[] = {
        {134, 1, 7u * 7968u, 11u * 7968u},
        {145, 1, 7u * 4642u, 6u * 4642u},
        {30, 1, 61440u, 61440u},
        {148, 0, 0u, 0u},
        {123, 0, 0u, 0u},
    };

    unsigned first, second;
    for (size_t i = 0; i < sizeof(played) / sizeof(played[0]); ++i) {
        const int has = mbe_tone_dstar_played_steps(played[i].index, &first, &second);
        assert(has == played[i].has && first == played[i].first && second == played[i].second);
    }
    for (int index = 0; index < 256; ++index) {
        /* Set first: the lookup may leave them unwritten for an index without a tone. */
        float f1 = 0.0f;
        float f2 = 0.0f;
        const int has = mbe_tone_dstar_played_steps(index, &first, &second);
        const int nominal = mbe_tone_lookup_dstar_freqs(index, &f1, &f2);
        assert(has == nominal);
        if (has) {
            assert(fabs((double)first * 8000.0 / 524288.0 - (double)f1) < 20.0);
            assert(fabs((double)second * 8000.0 / 524288.0 - (double)f2) < 20.0);
        }
    }
    float f1, f2;
    const int nominal = mbe_tone_lookup_dstar_freqs(134, &f1, &f2);
    assert(nominal && float_is(f1, 852.0f) && float_is(f2, 1336.0f));

    char voice[NVOICE][49], tone[49];
    make_voice(voice);
    const int volume = 180;
    pack_tone(tone, 126, 134, volume);
    /* A build without tones (NOTONES, a private library definition) plays none. */
    mbe_parms probe;
    float probe_out[160];
    memset(&probe, 0, sizeof(probe));
    mbe_synthesizeTonefdstar(probe_out, tone, &probe, 134);
    if (float_is_zero(probe_out[40]) && float_is_zero(probe_out[41])) {
        return;
    }
    const double amplitude = sqrt(2.0) * 32768.0 * pow(10.0, mbe_tone_dstar_level_db(volume) / 20.0) / 7.0;
    for (int voiced = 0; voiced <= 1; ++voiced) {
        mbe_parms cur, prev, enh;
        mbe_process_result r;
        float out[160];
        char lead[NVOICE][49];
        memcpy(lead, voice, sizeof(lead));
        for (int f = 0; !voiced && f < NVOICE; ++f) {
            memset(lead[f] + 38, 0, 4); /* b1 0: every band unvoiced */
        }
        mbe_initMbeParms(&cur, &prev, &enh);
        for (int i = 0; i < 4; ++i) {
            make_result(&r, 0);
            assert_status(mbe_processAmbe2400Dataf(out, &r, lead[i], &cur, &prev, &enh), 0);
        }
        struct train_oracle train;
        oracle_train(&prev, &enh, 134, &train);
        assert(train.continues == voiced && train.h1 == 7u && train.h2 == 11u);
        const double psi = (double)train.offset / 4294967296.0; /* 0 when fresh */
        for (int f = 0; f < 2; ++f) {
            make_result(&r, 0);
            assert_status(mbe_processAmbe2400Dataf(out, &r, tone, &cur, &prev, &enh), 0);
            assert((r.flags & MBE_PROCESS_FLAG_TONE) != 0u);
            for (int n = (f == 0) ? 80 : 0; n < 160; ++n) {
                const double t = (double)(160 * f + n);
                double want = 0.0;
                for (int harmonic = 7; harmonic <= 11; harmonic += 4) {
                    const double cycles = (double)harmonic * 7968.0 / 524288.0;
                    /* DVSI's fixed high-pass: a third-order Butterworth at 75 Hz. */
                    const double x = cycles * 8000.0 / 75.0;
                    const double high_pass = (1.5 * M_PI) - atan(x) - atan2(x, 1.0 - (x * x));
                    want +=
                        amplitude
                        * cos((2.0 * M_PI * cycles * (t - 16.0)) + high_pass + (2.0 * M_PI * (double)harmonic * psi));
                }
                assert(fabs((double)out[n] - want) < 3e-4 * amplitude);
            }
        }
    }
    puts("tones: DVSI's frequencies, started fresh after unvoiced speech, on the train after voiced speech");
}

/*
 * A held-tone word counts only with a tone index D-STAR plays (the index test
 * the decoder applies to a tone frame, mbe_tone_lookup_dstar_freqs()): a word
 * in the caller's state that says a tone is held but names an index with no
 * tone (255, 148, 124, 123, 0) leaves the next tone frame a tone after a frame
 * that was not one (the last frame's speech fading out under it, the fresh
 * start), the next voice frame without a tone's tail and a lost frame a plain
 * repeat: each plays as the stream without the word, bit for bit, and so does
 * the voice frame after it. (The tone frame after this voiced lead would
 * continue its train in the stream without the word and not with it, since
 * any word in Vl[0] withholds the continuation: both histories carry a repeat
 * count of 1 there, which withholds it in both.)
 */
static void
test_invalid_held_tone(void) {
    static const int indexes[] = {255, 148, 124, 123, 0};
    char voice[NVOICE][49], tone[49], b125[49];
    make_voice(voice);
    pack_tone(tone, 126, 134, 180);
    memcpy(b125, voice[3], sizeof(b125));
    put_b0(b125, 125);
    const char* nexts[] = {tone, voice[4], b125};
    mbe_process_result r;
    float out[160], plain_out[160];
    for (size_t i = 0; i < sizeof(indexes) / sizeof(indexes[0]); ++i) {
        for (size_t k = 0; k < sizeof(nexts) / sizeof(nexts[0]); ++k) {
            mbe_parms cur, prev, enh;
            mbe_initMbeParms(&cur, &prev, &enh);
            for (int f = 0; f < 4; ++f) {
                make_result(&r, 0);
                assert_status(mbe_processAmbe2400Dataf(out, &r, voice[f], &cur, &prev, &enh), 0);
            }
            assert(prev.Vl[0] == 0);
            if (k == 0) {
                /* A word in Vl[0] withholds a tone's continuation of the voiced
                 * train (test_ambe2400_tone_train); a repeat count of 1 in both
                 * streams withholds it in both, so they compare like with like. */
                prev.repeatCount = 1;
            }
            mbe_parms pcur = cur, pprev = prev, penh = enh;
            prev.Vl[0] = (1 << 16) | indexes[i]; /* held, with the index */
            for (int f = 0; f < 2; ++f) {
                const char* d = (f == 0) ? nexts[k] : voice[5];
                make_result(&r, 0);
                assert_status(mbe_processAmbe2400Dataf(out, &r, d, &cur, &prev, &enh), 0);
                make_result(&r, 0);
                assert_status(mbe_processAmbe2400Dataf(plain_out, &r, d, &pcur, &pprev, &penh), 0);
                assert_same_pcm(out, plain_out, 160, "a held word with no tone");
            }
            assert_same_state(&prev, &pprev, "history after a held word with no tone");
            assert_same_state(&enh, &penh, "last frame after a held word with no tone");
        }
    }
    puts("held tones: a word counts only with a tone D-STAR plays");
}

/* ---- b0 124 after a frame that was heard: the model before stands at mid-frame (#218) ---- */

/* The frame-muted bit of the word a frame leaves in Vl[0] of its history
 * (ambe3600x2400.c), as a test forges it there. A voice frame that does not
 * leave a tone reads it for one thing only, whether the frame before was
 * heard, so a stream with it forged before a b0 124 frame is that stream's
 * twin with the hold switched off. */
#define WORD_FRAME_MUTED (1 << 17)

struct triple {
    mbe_parms cur, prev, enh;
};

/* The parameter bits of the D-STAR null frame (b0 124, b2 4). */
static void
null_bits(char d[49]) {
    static const unsigned char null_frame[9] = {0x9E, 0x8D, 0x32, 0x88, 0x26, 0x1A, 0x3F, 0x61, 0xE8};
    char fr[4][24];
    mbe_process_result r;
    assert_status(mbe_decodeDStarDVData(null_frame, fr), 0);
    assert_status(mbe_decodeAmbe3600x2400Frame((const char (*)[24])fr, d, &r), 0);
}

/* The parameter bits of a lost frame (b0 125). */
static void
lost_bits(char d[49]) {
    pack_voice(d, 125, 0);
}

/* One frame through the parameter-bit path with a clean result. */
static unsigned
clean_frame(float out[160], const char d[49], struct triple* s) {
    mbe_process_result r;
    make_result(&r, 0);
    assert_status(mbe_processAmbe2400Dataf(out, &r, d, &s->cur, &s->prev, &s->enh), 0);
    return r.flags;
}

/* What stands before the b0 124 frame. */
enum lead {
    LEAD_VOICED,   /* eight frames of one fully voiced model */
    LEAD_UNVOICED, /* eight frames with no voiced band, at b0 34 */
    LEAD_PULSED,   /* eight frames with no voiced band at a reserved pitch code whose own model emits a pulse */
    LEAD_RESET,    /* nothing: the initial state */
};

static void
lead_in(enum lead lead, struct triple* s) {
    char d[49];
    float out[160];
    mbe_setThreadRngSeed(1);
    mbe_initMbeParms(&s->cur, &s->prev, &s->enh);
    /* The initial AMBE model, as the path's first call makes the generic
     * initial state: done here so that a reference rendered from the state
     * before the first frame starts from what that frame starts from. */
    mbe_ensureAmbeDefaults_common(&s->cur, &s->prev, &s->enh);
    if (lead == LEAD_RESET) {
        return;
    }
    /* b0 96: of the pulsed state's patterns, every channel pulsed in the
     * frame's own subframe and none at mid-frame, so the frame's own model
     * emits the pulse, MBE_PULSED_DELAY samples into the frame after it. */
    pack_voice(d, (lead == LEAD_VOICED) ? 40 : ((lead == LEAD_UNVOICED) ? 34 : 96), (lead == LEAD_VOICED) ? 15 : 0);
    for (int f = 0; f < 8; ++f) {
        (void)clean_frame(out, d, s);
    }
}

static double
span_rms(const float* x, int n) {
    double energy = 0.0;
    for (int i = 0; i < n; ++i) {
        energy += (double)x[i] * (double)x[i];
    }
    return sqrt(energy / (double)n);
}

/*
 * Whether the library computes its floats as written (see the same switch in
 * test_ambe2450_frame_types.c): with MBELIB_ENABLE_FAST_MATH the library's own
 * call of its synthesis and this test's call of the same function may be
 * compiled otherwise (link-time inlining), so a frame against a reference this
 * test renders through the library is compared bit for bit in an IEEE build
 * and within a few units in the last place of the reference's peak under
 * fast-math. What that tolerance cannot tell apart is a change under 1e-6 of a
 * frame's peak; the mutations named beside the tests below that change a
 * frame's samples move them by percents of it, and those that change none are
 * caught by a returned mark, a stored pulse count or the predicate's table,
 * which no tolerance touches. Two streams the library runs the same way are
 * compared bit for bit in every build.
 */
#if defined(MBELIB_TEST_LIBRARY_FAST_MATH) || defined(__FAST_MATH__) || defined(_M_FP_FAST)
#define K_LIBRARY_FAST_MATH 1
#else
#define K_LIBRARY_FAST_MATH 0
#endif

static int
rendered_matches(const float* out, const float* want, int n, int tolerant) {
    double peak = 0.0;
    for (int i = 0; i < n; ++i) {
        peak = running_max(peak, fabs((double)want[i]));
    }
    const double bound = 8.0 * (double)FLT_EPSILON * peak;
    for (int i = 0; i < n; ++i) {
        if (!float_is(out[i], want[i]) && !(tolerant && fabs((double)out[i] - (double)want[i]) <= bound)) {
            printf("sample %d: %g against the reference's %g\n", i, (double)out[i], (double)want[i]);
            return 0;
        }
    }
    return 1;
}

static int
same_samples(const float* a, const float* b, int n) {
    for (int i = 0; i < n; ++i) {
        if (!float_is(a[i], b[i])) {
            return 0;
        }
    }
    return 1;
}

/*
 * The frame a decoded voice frame plays, rendered here through the library's
 * own synthesis as the D-STAR path calls it: `committed` is the model the
 * frame committed to its history (the state the path copies before it
 * enhances and synthesizes, as a run of the same frame returns it in prev_mp),
 * `last` the last synthesized frame before it; with `held`, the model carries
 * MBE_FRAME_MARK_PREVIOUS_HELD for the synthesis and the decoder's mark of a
 * b0 124 frame after it. `model`, if given, gets the model as the synthesis
 * leaves it, which the path moves to prev_mp_enhanced.
 */
static void
render_voice_frame(float out[160], const mbe_parms* committed, const mbe_parms* last, int held, mbe_parms* model) {
    mbe_parms cur = *committed, before = *last;
    const float rm0 = mbe_spectralAmpEnhanceWithRm0(&cur, MBE_HIGH_BAND_GAIN_AMBE2400);
    if (held) {
        mbe_set_frame_mark(&cur, MBE_FRAME_MARK_PREVIOUS_HELD);
    }
    mbe_synthesizeSpeechWithPreEnhRm0Startf(out, &cur, &before, rm0, MBE_MUTE_NOISE_COMFORT, MBE_VOICED_SYNTHESIS_DVSI,
                                            MBE_AMPLITUDE_LIMIT_SPEC, MBE_SYNTHESIS_CONTINUES,
                                            MBE_OUTPUT_LIMITED_FULL_SCALE);
    if (held) {
        mbe_set_frame_mark(&cur, MBE_FRAME_MARK_PITCH_ABSENT);
    }
    if (model) {
        *model = cur;
    }
}

/* The states the path hands the rule for the frame `d` after the states `s`:
 * the current model as the decoder leaves it, with the word of a frame that
 * is not muted. Returns the frame's class. */
static int
decoded_for_rule(const struct triple* s, const char d[49], struct triple* t) {
    *t = *s;
    const int frame_class = mbe_decodeAmbe2400Parms(d, &t->cur, &t->prev);
    assert(frame_class >= 0);
    t->cur.Vl[0] = 0;
    return frame_class;
}

/*
 * When a b0 124 frame holds the frame before (mbe_ambe2400_null_frame_holds(),
 * the one decision of the rule): a decoded voice frame (a lost frame has
 * another class by the time the path asks) whose model is the one b0 124
 * decodes to, after a frame that left no tone, was not muted by the error
 * level and was not at the repeat limit, itself not muted by the error level,
 * with three distinct states. The rule reads the frame's class, the decoded
 * model (its pitch by bit pattern and its harmonic count: never the frame's
 * bits again, which the decode may have overwritten in a caller's storage)
 * and stored words; each condition alone decides, and nothing else in the
 * states does. Every condition also fails one of the tests below when it is
 * removed, but for four that rest on this table alone. Two are pairings of
 * states: one object as the current model and the last synthesized frame, and
 * all three one object, where the model a hold would keep is the frame's own
 * and the two renderings are one (test_null_frame_unheld_cases()). Two are
 * the halves of the null model's test, its pitch and its harmonic count: the
 * frames of the other tests are b0 124 or far from it, so a rule that read
 * the pitch alone, or the count alone, plays them all the same; here a
 * model with one of the two and not the other does not hold.
 */
static void
test_null_frame_hold_conditions(void) {
    struct triple s, t;
    char null[49], d[49];
    null_bits(null);
    lead_in(LEAD_VOICED, &s);
    const int null_class = decoded_for_rule(&s, null, &t);
    assert(null_class == 0);
    assert(mbe_ambe2400_null_frame_holds(0, 0, &t.cur, &t.prev, &t.enh) == 1);
    /* b0 124 alone of the 128 pitch codes, whatever its other fields: by the
     * model the decoder leaves, and by its class for a code that is no voice
     * frame. */
    for (int b0 = 0; b0 < 128; ++b0) {
        for (int other = 0; other < 2; ++other) {
            struct triple u;
            pack_voice(d, b0, other ? 15 : 0);
            put_b2(d, other ? 63 : 0);
            const int frame_class = decoded_for_rule(&s, d, &u);
            assert(mbe_ambe2400_null_frame_holds(frame_class, 0, &u.cur, &u.prev, &u.enh) == (b0 == 124));
        }
    }
    /* A frame that does not play its own decoded model: a lost frame or a tone,
     * by its class, whatever model stands in the current state. */
    assert(mbe_ambe2400_null_frame_holds(MBE_AMBE2400_FRAME_LOST, 0, &t.cur, &t.prev, &t.enh) == 0);
    assert(mbe_ambe2400_null_frame_holds(32, 0, &t.cur, &t.prev, &t.enh) == 0);
    /* The null model is its pitch and its harmonic count together. */
    struct triple v = t;
    v.cur.L = 15;
    assert(mbe_ambe2400_null_frame_holds(0, 0, &v.cur, &v.prev, &v.enh) == 0);
    v = t;
    v.cur.w0 = nextafterf(t.cur.w0, 1.0f);
    assert(mbe_ambe2400_null_frame_holds(0, 0, &v.cur, &v.prev, &v.enh) == 0);
    /* The frame before left a tone (the caller's validated reading of its word). */
    assert(mbe_ambe2400_null_frame_holds(0, 1, &t.cur, &t.prev, &t.enh) == 0);
    /* The frame before was muted by the error level, or stood at the repeat limit. */
    v = t;
    v.prev.Vl[0] |= WORD_FRAME_MUTED;
    assert(mbe_ambe2400_null_frame_holds(0, 0, &v.cur, &v.prev, &v.enh) == 0);
    v = t;
    v.prev.repeatCount = MBE_MAX_FRAME_REPEATS - 1;
    assert(mbe_ambe2400_null_frame_holds(0, 0, &v.cur, &v.prev, &v.enh) == 1);
    v.prev.repeatCount = MBE_MAX_FRAME_REPEATS;
    assert(mbe_ambe2400_null_frame_holds(0, 0, &v.cur, &v.prev, &v.enh) == 0);
    v.prev.repeatCount = MBE_MAX_FRAME_REPEATS + 5;
    assert(mbe_ambe2400_null_frame_holds(0, 0, &v.cur, &v.prev, &v.enh) == 0);
    /* The frame itself is muted by the error level (the word the path has
     * just stored in the current model). */
    v = t;
    v.cur.Vl[0] |= WORD_FRAME_MUTED;
    assert(mbe_ambe2400_null_frame_holds(0, 0, &v.cur, &v.prev, &v.enh) == 0);
    /* Every other bit of the two words, and the words of the last synthesized
     * frame, decide nothing. */
    v = t;
    v.prev.Vl[0] |= ~WORD_FRAME_MUTED;
    v.cur.Vl[0] |= ~WORD_FRAME_MUTED;
    v.enh.Vl[0] = ~0;
    v.enh.repeatCount = MBE_MAX_FRAME_REPEATS;
    v.cur.repeatCount = MBE_MAX_FRAME_REPEATS;
    assert(mbe_ambe2400_null_frame_holds(0, 0, &v.cur, &v.prev, &v.enh) == 1);
    /* One object in two roles, in any pairing, and in all three. */
    assert(t.cur.repeatCount < MBE_MAX_FRAME_REPEATS);
    assert(mbe_ambe2400_null_frame_holds(0, 0, &t.cur, &t.prev, &t.cur) == 0);
    assert(mbe_ambe2400_null_frame_holds(0, 0, &t.cur, &t.cur, &t.enh) == 0);
    assert(mbe_ambe2400_null_frame_holds(0, 0, &t.cur, &t.prev, &t.prev) == 0);
    assert(mbe_ambe2400_null_frame_holds(0, 0, &t.cur, &t.cur, &t.cur) == 0);
    puts("b0 124: holds after a frame that was heard, and only then");
}

/*
 * The library plays the frame before a b0 124 frame on through that frame's
 * first half and brings the frame's own model in over the second, as an
 * AMBE-3003's reported waveform after speech and a ThumbDV's frame levels
 * after speech and 16-sample levels from reset suggest (#218;
 * docs/dvsi-parity.md "D-STAR b0 124"). After
 * eight frames of one loud voiced model the null frame's first 80 samples stay
 * at the level of that model (within 1 dB of the last 80 samples before it),
 * and its last 40 lie at least 6 dB under its first 80. Before the rule the
 * frame faded from its first sample: the mid-frame model was the log mean of
 * the two, and the first 80 samples of this stream lay 3.6 dB under the model
 * before (measured on the twin; +0.4 dB with the hold).
 */
static void
test_null_frame_holds_the_frame_before(void) {
    struct triple s;
    char voiced[49], null[49];
    float before[160], out[160];
    pack_voice(voiced, 40, 15);
    null_bits(null);
    mbe_initMbeParms(&s.cur, &s.prev, &s.enh);
    for (int f = 0; f < 8; ++f) {
        (void)clean_frame(before, voiced, &s);
    }
    const unsigned flags = clean_frame(out, null, &s);
    assert(
        (flags & (MBE_PROCESS_FLAG_TONE | MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_REPEAT | MBE_PROCESS_FLAG_MUTE))
        == 0u);
    const double level_before = span_rms(before + 80, 80);
    const double first = span_rms(out, 80);
    const double last = span_rms(out + 120, 40);
    assert(level_before > 100.0);
    assert(fabs(20.0 * log10(first / level_before)) < 1.0);
    assert(20.0 * log10(last / first) < -6.0);
    puts("b0 124: the frame before plays on through its first half");
}

static void
assert_same_triple(const struct triple* a, const struct triple* b, const char* what) {
    assert_same_state(&a->cur, &b->cur, what);
    assert_same_state(&a->prev, &b->prev, what);
    assert_same_state(&a->enh, &b->enh, what);
}

/* The elements of the stored train: the pulse count, the pulse times and the
 * pulse phase (mbe_subframe.h); the stored words follow them. */
#define TRAIN_ELEMENTS (MBE_PULSE_HISTORY + 2)

/* Two states that differ in nothing but the pulse train and the harmonic
 * phases it gives: the model, the mark, the words, the error state, the
 * unvoiced generator's seed and overlap, and the stored words after the train
 * (the pulsed state's, the low cut's tracker and corner) are one, bit for bit. */
static void
assert_same_but_train(const mbe_parms* a, const mbe_parms* b, const char* what) {
    mbe_parms x = *a, y = *b;
    for (int i = 0; i < TRAIN_ELEMENTS; ++i) {
        x.noiseOverlap[i] = 0.0f;
        y.noiseOverlap[i] = 0.0f;
    }
    for (int l = 1; l <= 56; ++l) {
        x.PHIl[l] = 0.0f;
        y.PHIl[l] = 0.0f;
        x.PSIl[l] = 0.0f;
        y.PSIl[l] = 0.0f;
    }
    assert_same_state(&x, &y, what);
}

/* What a held frame leaves, against its twin with the hold off. */
enum leaves {
    LEAVES_THE_SAME,  /* every state, and the frames after, as the twin's */
    LEAVES_ITS_TRAIN, /* the pulse train of the pulses it played, which is not the twin's */
};

/*
 * A b0 124 frame from the states `base`, where it holds the frame before: it
 * is the synthesis of its own model with the last synthesized model standing
 * at mid-frame too (MBE_FRAME_MARK_PREVIOUS_HELD for that call), and its twin
 * with the frame before forged as muted is the synthesis without the mark, as
 * every b0 124 frame was before the rule; both references are rendered here
 * through the library's synthesis from the model the frame committed. The
 * frame leaves the decoder's mark of such a frame (MBE_FRAME_MARK_PITCH_ABSENT)
 * in the three states and the history its twin commits. With `expect`
 * LEAVES_THE_SAME every returned state is the twin's, field for field, and so
 * are three voiced frames after it, samples and states. With
 * LEAVES_ITS_TRAIN the pulse train and the harmonic phases it gives are the
 * held synthesis's, not the twin's, everything else in the three states is
 * still the twin's, bit for bit (assert_same_but_train()), and the voiced
 * frame after it follows that train.
 *
 * Mutations these fail under: the predicate false (the frame is the unheld
 * synthesis); any other mark (not the held synthesis); the mark not put back
 * (the returned mark); the mark set before the commit (the committed
 * history's mark, and the twin's state); a train reset after the synthesis
 * (LEAVES_ITS_TRAIN).
 */
static void
check_null_frame_held(const struct triple* base, const char test[49], enum leaves expect, const char* what) {
    struct triple held = *base, twin = *base;
    float out[160], twin_out[160], want[160], want_unheld[160];
    mbe_parms want_model;
    twin.prev.Vl[0] |= WORD_FRAME_MUTED;
    const unsigned flags = clean_frame(out, test, &held);
    (void)clean_frame(twin_out, test, &twin);
    assert(
        (flags & (MBE_PROCESS_FLAG_TONE | MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_REPEAT | MBE_PROCESS_FLAG_MUTE))
        == 0u);
    render_voice_frame(want, &twin.prev, &base->enh, 1, &want_model);
    render_voice_frame(want_unheld, &twin.prev, &base->enh, 0, NULL);
    if (!rendered_matches(twin_out, want_unheld, 160, K_LIBRARY_FAST_MATH)) {
        printf("%s: the twin with the hold off is not the synthesis without the mark\n", what);
        assert(0);
    }
    if (!rendered_matches(out, want, 160, K_LIBRARY_FAST_MATH)) {
        printf("%s: the frame is not the synthesis with the frame before held\n", what);
        assert(0);
    }
    assert(!same_samples(out, twin_out, 160));
    assert(mbe_frame_mark(&held.cur) == MBE_FRAME_MARK_PITCH_ABSENT
           && mbe_frame_mark(&held.prev) == MBE_FRAME_MARK_PITCH_ABSENT
           && mbe_frame_mark(&held.enh) == MBE_FRAME_MARK_PITCH_ABSENT);
    assert_same_state(&held.prev, &twin.prev, what);
    char voiced[49];
    float after[160], twin_after[160];
    pack_voice(voiced, 44, 15);
    if (expect == LEAVES_THE_SAME) {
        assert_same_triple(&held, &twin, what);
        for (int f = 0; f < 3; ++f) {
            (void)clean_frame(after, voiced, &held);
            (void)clean_frame(twin_after, voiced, &twin);
            assert_same_pcm(after, twin_after, 160, what);
            assert_same_triple(&held, &twin, what);
        }
        return;
    }
    /* The train is the held synthesis's and not the twin's: the pulse count
     * (element 0, a whole number stored as a float), then the pulse times and
     * the pulse phase, and the harmonic phases, as rendered_matches() compares
     * a reference. Nothing else differs from the twin, in any of the three
     * states. */
    assert(float_is(held.enh.noiseOverlap[0], want_model.noiseOverlap[0]));
    assert(rendered_matches(held.enh.noiseOverlap + 1, want_model.noiseOverlap + 1, TRAIN_ELEMENTS - 1,
                            K_LIBRARY_FAST_MATH));
    assert(rendered_matches(held.enh.PHIl + 1, want_model.PHIl + 1, 56, K_LIBRARY_FAST_MATH));
    assert(rendered_matches(held.enh.PSIl + 1, want_model.PSIl + 1, 56, K_LIBRARY_FAST_MATH));
    assert(!same_samples(held.enh.noiseOverlap, twin.enh.noiseOverlap, TRAIN_ELEMENTS));
    assert_same_but_train(&held.enh, &twin.enh, what);
    assert_same_but_train(&held.cur, &twin.cur, what);
    (void)clean_frame(after, voiced, &held);
    (void)clean_frame(twin_after, voiced, &twin);
    assert(!same_samples(after, twin_after, 160));
}

/*
 * After each kind of frame, and from the initial state, the b0 124 frame is
 * the held synthesis and leaves what its twin leaves: the committed history,
 * the mark, the unvoiced generator's seed and overlap, the low cut's tracker,
 * the pulsed-state words and the pulse train, and so the frames after it,
 * sample for sample. A frame of the pulsed state before it plays its pulse in
 * the b0 124 frame's first interval in both (the pattern belongs to the last
 * frame's own model, not to the copy held at mid-frame).
 */
static void
test_null_frame_is_the_held_synthesis(void) {
    static const enum lead leads[] = {LEAD_VOICED, LEAD_UNVOICED, LEAD_PULSED, LEAD_RESET};

    static const char* const names[] = {"after voice", "after an unvoiced frame", "after a pulsed frame", "from reset"};
    char null[49], loud[49];
    struct triple base;
    null_bits(null);
    pack_voice(loud, 124, 0);
    for (size_t i = 0; i < sizeof(leads) / sizeof(leads[0]); ++i) {
        lead_in(leads[i], &base);
        check_null_frame_held(&base, null, LEAVES_THE_SAME, names[i]);
        check_null_frame_held(&base, loud, LEAVES_THE_SAME, names[i]);
    }
    /* A voiced model of the low bands alone before it. */
    char low[49];
    float out[160];
    lead_in(LEAD_RESET, &base);
    pack_voice(low, 40, 8);
    for (int f = 0; f < 8; ++f) {
        (void)clean_frame(out, low, &base);
    }
    check_null_frame_held(&base, null, LEAVES_THE_SAME, "after a frame voiced in its low bands");
    check_null_frame_held(&base, loud, LEAVES_THE_SAME, "after a frame voiced in its low bands");

    /* The pulse the pulsed frame's own model emits sounds in the b0 124
     * frame's first interval, held or not. With that pulse suppressed (the
     * stored word saying that the frame's mid-frame model had emitted one,
     * which no frame of this code stores) the first 80 samples are others, in
     * the frame and in its twin alike. */
    lead_in(LEAD_PULSED, &base);
    assert(float_is_zero(base.enh.noiseOverlap[MBE_PULSED_SLOT]));
    for (int unheld = 0; unheld < 2; ++unheld) {
        struct triple emits = base, silenced = base;
        float with_pulse[160], without[160];
        silenced.enh.noiseOverlap[MBE_PULSED_SLOT] = MBE_PULSED_EMITTED;
        if (unheld) {
            emits.prev.Vl[0] |= WORD_FRAME_MUTED;
            silenced.prev.Vl[0] |= WORD_FRAME_MUTED;
        }
        (void)clean_frame(with_pulse, loud, &emits);
        (void)clean_frame(without, loud, &silenced);
        assert(!same_samples(with_pulse, without, 80));
    }
    puts("b0 124: the synthesis of its model with the last synthesized model at mid-frame");
}

static int
has_voiced_band(const mbe_parms* mp) {
    int voiced = 0;
    for (int l = 1; l <= mp->L; ++l) {
        voiced |= mp->Vl[l] == 1;
    }
    return voiced;
}

/*
 * The case where the held frame's pulse train is not its twin's
 * (docs/dvsi-parity.md, "D-STAR b0 124"), not measured on a unit: the last
 * synthesized model is voiced only in a band that covers no 500 Hz column
 * (harmonic 3 alone, a caller's state: no D-STAR decode leaves it): without
 * the hold the train starts afresh, with it the harmonic sounds on through
 * the first half and the train runs on. There the frame is the held
 * synthesis, the train it leaves is that synthesis's, everything else it
 * leaves is its twin's, and the voiced frame after follows the train.
 *
 * The b0 124 model under an error rate of 0.08, where TIA-102.BABA's adaptive
 * smoothing voiced its bands (and the train then differed from the twin's),
 * is not voiced by D-STAR's smoothing (docs/dvsi-parity.md, "Rate 33 and
 * D-STAR: adaptive smoothing voices no band"): after a voiced frame, after an
 * unvoiced one and on a quiet frame it is the held synthesis and leaves what
 * its twin leaves; after a single tone's lost frame it plays its twin's
 * samples too (the first half silent), and leaves what the twin leaves.
 */
static void
test_null_frame_keeps_the_train_it_played(void) {
    struct triple base;
    char null[49], loud[49];
    null_bits(null);
    pack_voice(loud, 124, 0);
    lead_in(LEAD_VOICED, &base);
    for (int l = 1; l <= 56; ++l) {
        base.enh.Vl[l] = (l == 3);
    }
    check_null_frame_held(&base, null, LEAVES_ITS_TRAIN, "after a model voiced at harmonic 3 alone");
    struct triple held = base, twin = base;
    float out[160];
    twin.prev.Vl[0] |= WORD_FRAME_MUTED;
    (void)clean_frame(out, null, &held);
    (void)clean_frame(out, null, &twin);
    assert(!float_is_zero(held.enh.noiseOverlap[0]) && float_is_zero(twin.enh.noiseOverlap[0]));

    /* Under an error rate of 0.08 and a low smoothing energy, where
     * TIA-102.BABA's adaptive smoothing voiced bands of the b0 124 model,
     * D-STAR's voices none (docs/dvsi-parity.md, "Rate 33 and D-STAR: adaptive
     * smoothing voices no band"): after a voiced frame, after one with no
     * voiced band and on a quiet frame (the lowest gain index), the frame
     * renders with no voiced band and is the held synthesis, its samples
     * differing from its twin's, and everything it leaves is its twin's, as
     * in the streams without the errors. */
    char quiet[49];
    pack_voice(quiet, 124, 0);
    put_b2(quiet, 0);

    static const struct {
        enum lead lead;
        float energy;
        int quiet;
        const char* what;
    } smoothed[3] = {
        {LEAD_VOICED, 10000.0f, 0, "a b0 124 model under errors, after a voiced one"},
        {LEAD_UNVOICED, 10000.0f, 0, "a b0 124 model under errors, after an unvoiced one"},
        {LEAD_UNVOICED, 1.0f, 1, "a quiet b0 124 model under errors, after an unvoiced one"},
    };

    for (int c = 0; c < 3; ++c) {
        lead_in(smoothed[c].lead, &base);
        base.prev.errorRate = 0.08f;
        base.enh.localEnergy = smoothed[c].energy;
        held = base;
        (void)clean_frame(out, smoothed[c].quiet ? quiet : loud, &held);
        assert(!has_voiced_band(&held.enh) && held.enh.L == 14);
        check_null_frame_held(&base, smoothed[c].quiet ? quiet : loud, LEAVES_THE_SAME, smoothed[c].what);
    }

    /* After a single tone and a lost frame (the tone's tail, then the silent
     * model the lost frame leaves) the frame holds a silent model: its first
     * half is silent, and, its own model unvoiced under the errors too, it
     * plays and leaves exactly what its twin does, and so do the frames after. */
    char tone[49], lost[49];
    pack_tone(tone, 126, 32, 180);
    lost_bits(lost);
    lead_in(LEAD_VOICED, &base);
    (void)clean_frame(out, tone, &base);
    (void)clean_frame(out, tone, &base);
    (void)clean_frame(out, lost, &base);
    assert(base.prev.Vl[0] == 0 && base.prev.repeatCount == 1);
    base.prev.errorRate = 0.08f;
    base.enh.localEnergy = 10000.0f;
    held = base;
    twin = base;
    twin.prev.Vl[0] |= WORD_FRAME_MUTED;
    float twin_out[160];
    const unsigned flags = clean_frame(out, loud, &held);
    (void)clean_frame(twin_out, loud, &twin);
    assert(
        (flags & (MBE_PROCESS_FLAG_TONE | MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_REPEAT | MBE_PROCESS_FLAG_MUTE))
        == 0u);
    assert(!has_voiced_band(&held.enh) && held.enh.L == 14);
    for (int n = 0; n < 80; ++n) {
        assert(float_is_zero(out[n]) && float_is_zero(twin_out[n]));
    }
    assert_same_pcm(out, twin_out, 160, "a b0 124 model under errors, after a tone's lost frame");
    assert(mbe_frame_mark(&held.cur) == MBE_FRAME_MARK_PITCH_ABSENT
           && mbe_frame_mark(&held.prev) == MBE_FRAME_MARK_PITCH_ABSENT
           && mbe_frame_mark(&held.enh) == MBE_FRAME_MARK_PITCH_ABSENT);
    assert_same_triple(&held, &twin, "a b0 124 model under errors, after a tone's lost frame");
    char voiced[49];
    pack_voice(voiced, 44, 15);
    for (int f = 0; f < 3; ++f) {
        float after[160], twin_after[160];
        (void)clean_frame(after, voiced, &held);
        (void)clean_frame(twin_after, voiced, &twin);
        assert_same_pcm(after, twin_after, 160, "the frames after it");
        assert_same_triple(&held, &twin, "the frames after it");
    }
    puts("b0 124: the train of the pulses the held frame played goes on");
}

/* A frame from `s` with a given result, through the parameter-bit path. */
static unsigned
result_frame(float out[160], const char d[49], struct triple* s, const mbe_process_result* result) {
    mbe_process_result r = *result;
    assert_status_ok(mbe_processAmbe2400Dataf(out, &r, d, &s->cur, &s->prev, &s->enh));
    return r.flags;
}

/*
 * A b0 124 frame that does not hold the frame before: from the states `base`
 * and with `result`, it plays as its twin with the frame before forged as
 * muted, sample for sample from sample `from` on (a frame that leaves a tone
 * plays the tone's tail over its first 80 samples, which the forged word
 * silences; the hold would move the second half too), with the same flags, and
 * leaves the twin's states. Compared bit for bit in every build: the two runs
 * differ in one stored bit that this frame reads for the hold alone.
 * Mutation: the condition that keeps this frame from holding removed (the
 * frame then is the held synthesis, which its twin is not).
 */
static void
check_null_frame_not_held(const struct triple* base, const char test[49], const mbe_process_result* result, int from,
                          const char* what) {
    struct triple plain = *base, twin = *base;
    float out[160], twin_out[160];
    twin.prev.Vl[0] |= WORD_FRAME_MUTED;
    mbe_setThreadRngSeed(1);
    const unsigned flags = result_frame(out, test, &plain, result);
    mbe_setThreadRngSeed(1);
    const unsigned twin_flags = result_frame(twin_out, test, &twin, result);
    assert(flags == twin_flags);
    assert_same_pcm(out + from, twin_out + from, (size_t)160 - (size_t)from, what);
    assert_same_triple(&plain, &twin, what);
}

/*
 * Where a b0 124 frame does not hold the frame before:
 *  - right after a tone, at any volume, 0 included, and after a stored word
 *    of a tone D-STAR plays (the speech before the tone was not the last
 *    thing heard): it starts from a silent last frame, its twin too (the
 *    forged mute bit leaves the tone held), and the two agree from sample 80
 *    on (test_null_frame_after_tone());
 *  - right after the repeat limit's mute, where the silent copy the mute left
 *    stands in for the frame before (no start from the history, its twin
 *    alike: test_null_frame_after_repeat_limit());
 *  - right after frames the error level muted, the library's own mute and
 *    not a forged word: the first frame the level lets through is the
 *    synthesis without the mark, as rendered here from the same states;
 *  - with an uncorrectable C0 word, by hard or soft decisions: a lost frame;
 *  - with one state object in two roles, in every pairing.
 * A lost frame that repeats a b0 124 model is not held either: it is a
 * repeat. A stored tone word whose index D-STAR does not play is no tone: the
 * frame holds, as after the same stream without the word.
 */
static void
test_null_frame_unheld_cases(void) {
    static const int volumes[] = {180, 0};
    struct triple base;
    char null[49], tone[49], lost[49];
    float out[160];
    mbe_process_result clean, bad;
    null_bits(null);
    lost_bits(lost);
    make_result(&clean, 0);
    for (size_t v = 0; v < sizeof(volumes) / sizeof(volumes[0]); ++v) {
        pack_tone(tone, 126, 32, volumes[v]);
        lead_in(LEAD_VOICED, &base);
        (void)clean_frame(out, tone, &base);
        (void)clean_frame(out, tone, &base);
        check_null_frame_not_held(&base, null, &clean, 80, "right after a tone");
        /* The same word, forged on a history that played no tone. */
        lead_in(LEAD_VOICED, &base);
        base.prev.Vl[0] = (1 << 16) | (volumes[v] << 8) | 32;
        check_null_frame_not_held(&base, null, &clean, 80, "after a stored word of a tone D-STAR plays");
    }
    lead_in(LEAD_VOICED, &base);
    base.prev.Vl[0] = (1 << 16) | (180 << 8) | 255;
    check_null_frame_held(&base, null, LEAVES_THE_SAME, "after a stored word of no tone");

    lead_in(LEAD_VOICED, &base);
    for (int f = 0; f < 5; ++f) {
        (void)clean_frame(out, lost, &base);
    }
    assert(base.prev.repeatCount >= MBE_MAX_FRAME_REPEATS);
    check_null_frame_not_held(&base, null, &clean, 0, "right after the repeat limit's mute");

    /* Hard-decision voice frames that each report three corrections in both
     * of their Golay words, the most a frame that still plays can report (the
     * counts come in with the result, as a frame decoder gives them), raise
     * the error level until it mutes, and thirty more of them take it well
     * over the limit; clean frames then stay muted while it decays, up to the
     * last one before a clean frame comes out unmuted. */
    char voiced[49];
    mbe_process_result noisy;
    unsigned flags = 0u;
    int muted_clean_frames = 0;
    pack_voice(voiced, 40, 15);
    make_result_c0(&noisy, 3, 3);
    lead_in(LEAD_VOICED, &base);
    for (int f = 0; f < 400 && (flags & MBE_PROCESS_FLAG_MUTE) == 0u; ++f) {
        flags = result_frame(out, voiced, &base, &noisy);
    }
    assert((flags & MBE_PROCESS_FLAG_MUTE) != 0u);
    for (int f = 0; f < 30; ++f) {
        flags = result_frame(out, voiced, &base, &noisy);
        assert((flags & MBE_PROCESS_FLAG_MUTE) != 0u);
    }
    for (int f = 0;; ++f) {
        struct triple probe = base;
        assert(f < 400);
        if ((clean_frame(out, null, &probe) & MBE_PROCESS_FLAG_MUTE) == 0u) {
            break;
        }
        flags = clean_frame(out, voiced, &base);
        assert((flags & MBE_PROCESS_FLAG_MUTE) != 0u);
        ++muted_clean_frames;
    }
    assert(muted_clean_frames >= 1);
    assert((base.prev.Vl[0] & WORD_FRAME_MUTED) != 0 && base.prev.repeatCount == 0);
    struct triple released = base;
    float want_unheld[160], want_held[160];
    flags = clean_frame(out, null, &released);
    assert(
        (flags & (MBE_PROCESS_FLAG_TONE | MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_REPEAT | MBE_PROCESS_FLAG_MUTE))
        == 0u);
    render_voice_frame(want_unheld, &released.prev, &base.enh, 0, NULL);
    render_voice_frame(want_held, &released.prev, &base.enh, 1, NULL);
    assert(rendered_matches(out, want_unheld, 160, K_LIBRARY_FAST_MATH));
    /* And the two renderings are far apart on this frame: their difference is
     * over a tenth of the held one's level. */
    float apart[160];
    for (int n = 0; n < 160; ++n) {
        apart[n] = want_held[n] - want_unheld[n];
    }
    assert(span_rms(apart, 160) > 0.1 * span_rms(want_held, 160));

    /* A lost frame that repeats a b0 124 model is a repeat, not a b0 124
     * frame: the model in the current state is the null model, and the frame's
     * class alone says that it is not this frame's own. With a last
     * synthesized model that a held rendering and an unheld one tell apart
     * (voiced at harmonic 3 alone, as a caller's state can hold it), the lost
     * frame plays as its twin. */
    lead_in(LEAD_VOICED, &base);
    (void)clean_frame(out, null, &base);
    for (int l = 1; l <= 56; ++l) {
        base.enh.Vl[l] = (l == 3);
    }
    check_null_frame_not_held(&base, lost, &clean, 0, "a lost frame that repeats a b0 124 model");

    lead_in(LEAD_VOICED, &base);
    make_uncorrectable_result(&bad, 4);
    check_null_frame_not_held(&base, null, &bad, 0, "with an uncorrectable C0 word");
    bad.flags |= MBE_PROCESS_FLAG_SOFT_INPUT;
    check_null_frame_not_held(&base, null, &bad, 0, "with an uncorrectable C0 word, soft decisions");

    /* One object in two roles: cur and last (the tolerated one state), cur and
     * history, history and last, and all three. Every arrangement plays as its
     * twin and leaves the twin's states, but the twin tells a held frame from
     * an unheld one in the third alone (the history as the last synthesized
     * frame). With the current model as the last synthesized frame too (the
     * first, and all three) the model a hold would keep at mid-frame is the
     * frame's own, so the two renderings are one: those two rest on the
     * predicate's table (test_null_frame_hold_conditions()). With the current
     * model as the history (the second) the frame's own word replaces the
     * forged bit before the rule reads it, and that pairing is told by its
     * level, below. */
    for (int alias = 0; alias < 4; ++alias) {
        struct triple plain, twin;
        float twin_out[160];
        lead_in(LEAD_VOICED, &plain);
        twin = plain;
        mbe_parms* const p_prev = (alias == 1 || alias == 3) ? &plain.cur : &plain.prev;
        mbe_parms* const p_last = (alias == 0 || alias == 3) ? &plain.cur : ((alias == 2) ? p_prev : &plain.enh);
        mbe_parms* const t_prev = (alias == 1 || alias == 3) ? &twin.cur : &twin.prev;
        mbe_parms* const t_last = (alias == 0 || alias == 3) ? &twin.cur : ((alias == 2) ? t_prev : &twin.enh);
        mbe_process_result r = clean, tr = clean;
        t_prev->Vl[0] |= WORD_FRAME_MUTED;
        assert_status(mbe_processAmbe2400Dataf(out, &r, null, &plain.cur, p_prev, p_last), 0);
        assert_status(mbe_processAmbe2400Dataf(twin_out, &tr, null, &twin.cur, t_prev, t_last), 0);
        assert(r.flags == tr.flags);
        assert_same_pcm(out, twin_out, 160, "one state object in two roles");
        assert_same_triple(&plain, &twin, "one state object in two roles");
    }
    /* The current model as the history too, the last synthesized frame apart:
     * an unheld frame falls from its first sample (its first 80 samples lie
     * 3.6 dB under the last 80 before it here), where a held one stays at the
     * level of the frame before through its first half (within 1 dB with
     * three states, test_null_frame_holds_the_frame_before()). */
    struct triple s;
    float before[160];
    mbe_initMbeParms(&s.cur, &s.prev, &s.enh);
    for (int f = 0; f < 8; ++f) {
        (void)clean_frame(before, voiced, &s);
    }
    mbe_process_result r = clean;
    assert_status(mbe_processAmbe2400Dataf(out, &r, null, &s.cur, &s.cur, &s.enh), 0);
    assert((r.flags & (MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_REPEAT | MBE_PROCESS_FLAG_MUTE)) == 0u);
    assert(span_rms(before + 80, 80) > 100.0);
    assert(20.0 * log10(span_rms(out, 80) / span_rms(before + 80, 80)) < -2.0);
    puts("b0 124: after a tone or the repeat limit, as a lost frame, or with aliased states, not held");
}

/*
 * Where the rule applies without a measurement of DVSI's decoder behind it
 * (docs/dvsi-parity.md), pinned as the library's behaviour:
 *  - after an audible repeat of voice, the repeated model is held;
 *  - in a run of b0 124 frames, each holds the one before;
 *  - after a lost frame that followed a single-frequency tone, the model
 *    before is silent (the tone's tail, then silence), so the frame's first
 *    half is silent whether or not it holds, and it plays as its twin;
 *  - a lost frame after a dual-frequency tone keeps the tone and its word, so
 *    the frame after it does not hold;
 *  - from the initial state the first 80 samples do not depend on the frame's
 *    gain, as on a ThumbDV's 16-sample levels, where before the rule they
 *    carried it.
 * After the held frame, lost frames up to the repeat limit's fade and mute,
 * and the voice after them, play as after its twin.
 */
static void
test_null_frame_held_cases(void) {
    struct triple base;
    char null[49], loud[49], lost[49], tone[49], voiced[49];
    float out[160], twin_out[160];
    mbe_process_result clean;
    null_bits(null);
    lost_bits(lost);
    pack_voice(loud, 124, 0);
    pack_voice(voiced, 44, 15);
    make_result(&clean, 0);

    lead_in(LEAD_VOICED, &base);
    (void)clean_frame(out, lost, &base);
    assert(base.prev.repeatCount == 1);
    check_null_frame_held(&base, null, LEAVES_THE_SAME, "after an audible repeat");

    lead_in(LEAD_VOICED, &base);
    (void)clean_frame(out, loud, &base);
    check_null_frame_held(&base, loud, LEAVES_THE_SAME, "the second frame of a run");

    pack_tone(tone, 126, 32, 180);
    lead_in(LEAD_VOICED, &base);
    (void)clean_frame(out, tone, &base);
    (void)clean_frame(out, tone, &base);
    (void)clean_frame(out, lost, &base);
    assert(base.prev.Vl[0] == 0 && base.prev.repeatCount == 1);
    struct triple ruled;
    const int ruled_class = decoded_for_rule(&base, null, &ruled);
    assert(ruled_class == 0);
    assert(mbe_ambe2400_null_frame_holds(0, 0, &ruled.cur, &ruled.prev, &ruled.enh) == 1);
    check_null_frame_not_held(&base, null, &clean, 0, "after a lost frame that followed a single tone");
    (void)clean_frame(out, null, &base);
    for (int n = 0; n < 80; ++n) {
        assert(float_is_zero(out[n]));
    }

    pack_tone(tone, 126, 134, 180);
    lead_in(LEAD_VOICED, &base);
    (void)clean_frame(out, tone, &base);
    (void)clean_frame(out, tone, &base);
    (void)clean_frame(out, lost, &base);
    assert((base.prev.Vl[0] & (1 << 16)) != 0);
    check_null_frame_not_held(&base, null, &clean, 80, "after a lost frame that kept a dual tone");

    /* From the initial state: three gains, one first half. */
    static const int gains[] = {12, 34, 59};
    /* Zero-initialised: MSVC (C4701) cannot see that the first pass fills it. */
    float first[160] = {0};
    for (size_t g = 0; g < sizeof(gains) / sizeof(gains[0]); ++g) {
        lead_in(LEAD_RESET, &base);
        put_b2(loud, gains[g]);
        (void)clean_frame(out, loud, &base);
        if (g == 0) {
            memcpy(first, out, sizeof(first));
        }
        assert_same_pcm(out, first, 80, "the first half of a b0 124 frame from reset, by gain");
        assert((g == 0) || !same_samples(out + 80, first + 80, 80));
    }

    /* Lost frames and voice after a held frame, against the same after its twin. */
    struct triple held, twin;
    lead_in(LEAD_VOICED, &held);
    twin = held;
    twin.prev.Vl[0] |= WORD_FRAME_MUTED;
    (void)clean_frame(out, null, &held);
    (void)clean_frame(twin_out, null, &twin);
    assert(!same_samples(out, twin_out, 160));
    for (int f = 0; f < 8; ++f) {
        const char* d = (f < 5) ? lost : voiced;
        mbe_setThreadRngSeed(1);
        (void)clean_frame(out, d, &held);
        mbe_setThreadRngSeed(1);
        (void)clean_frame(twin_out, d, &twin);
        assert_same_pcm(out, twin_out, 160, "frames after a held b0 124 frame");
        assert_same_triple(&held, &twin, "states after a held b0 124 frame");
    }
    puts("b0 124: held after a repeat, in a run and from reset; what follows is as after its twin");
}

/* Frame bits with a reliability for every bit. */
static void
soft_frame_at(const char fr[4][24], mbe_soft_bit soft[4][24], uint8_t reliability) {
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 24; ++j) {
            soft[i][j].bit = (uint8_t)fr[i][j];
            soft[i][j].reliability = reliability;
        }
    }
}

/*
 * The decisions around the rule, by entry point and by kind of decision.
 *  - Every entry point plays the held frame: the parameter-bit, hard-frame and
 *    soft-frame paths (clean bits at reliability 255, 1 and 0, the highest,
 *    the lowest that is a confidence and "unknown"), in float and 16-bit, give
 *    one frame and leave one state.
 *  - A frame the error level mutes is heard by nobody and renders as before
 *    the rule: a hard-decision frame at a stored error level over the mute's
 *    plays the mute noise and leaves its twin's states, where its
 *    soft-decision twin from the same states, which the level does not mute,
 *    holds. The frame before is a model voiced at harmonic 3 alone, after
 *    which a held frame and an unheld one leave different pulse trains, so
 *    the states tell the two apart.
 */
static void
test_null_frame_hold_by_decision(void) {
    struct triple base, s;
    char null[49], d[49], fr[4][24];
    /* Zero-initialised: each path fills the float frame or the 16-bit one,
     * which MSVC (C4701) cannot follow to the comparison of the same one. */
    float want[160], out[160] = {0};
    short pcm[160] = {0}, want_pcm[160];
    mbe_soft_bit soft[4][24];
    mbe_process_result r;
    null_bits(null);
    air_frame(null, fr);
    lead_in(LEAD_VOICED, &base);
    struct triple want_state = base;
    (void)clean_frame(want, null, &want_state);
    to_int16(want, want_pcm);
    for (int path = 0; path < 9; ++path) {
        const int is_pcm = (path % 2) == 0;
        s = base;
        if (path == 0) {
            make_result(&r, 0);
            assert_status(mbe_processAmbe2400Data(pcm, &r, null, &s.cur, &s.prev, &s.enh), 0);
        } else if (path == 1) {
            assert_status(mbe_processAmbe3600x2400Framef(out, &r, (const char (*)[24])fr, d, &s.cur, &s.prev, &s.enh),
                          0);
        } else if (path == 2) {
            assert_status(mbe_processAmbe3600x2400Frame(pcm, &r, (const char (*)[24])fr, d, &s.cur, &s.prev, &s.enh),
                          0);
        } else {
            soft_frame_at((const char (*)[24])fr, soft, (path < 5) ? 255 : ((path < 7) ? 1 : 0));
            if (!is_pcm) {
                assert_status(mbe_processAmbe3600x2400SoftFramef(out, &r, (const mbe_soft_bit(*)[24])soft, d, &s.cur,
                                                                 &s.prev, &s.enh),
                              0);
            } else {
                assert_status(mbe_processAmbe3600x2400SoftFrame(pcm, &r, (const mbe_soft_bit(*)[24])soft, d, &s.cur,
                                                                &s.prev, &s.enh),
                              0);
            }
        }
        if (is_pcm) {
            assert(memcmp(pcm, want_pcm, sizeof(pcm)) == 0);
        } else {
            assert_same_pcm(out, want, 160, "the held frame by entry point");
        }
        assert_same_triple(&s, &want_state, "the held frame's states by entry point");
    }

    /* The frame itself under the error level's mute. */
    lead_in(LEAD_VOICED, &base);
    for (int l = 1; l <= 56; ++l) {
        base.enh.Vl[l] = (l == 3);
    }
    base.prev.PSIl[0] = 600.0f; /* the stored error level, over the mute's 510 after its decay */
    mbe_process_result hard, soft_result;
    make_result(&hard, 0);
    make_result(&soft_result, 0);
    soft_result.flags |= MBE_PROCESS_FLAG_SOFT_INPUT;
    s = base;
    mbe_setThreadRngSeed(1);
    const unsigned hard_flags = result_frame(out, null, &s, &hard);
    assert((hard_flags & MBE_PROCESS_FLAG_MUTE) != 0u);
    assert(float_is_zero(s.enh.noiseOverlap[0]));
    check_null_frame_not_held(&base, null, &hard, 0, "a frame the error level mutes");
    s = base;
    const unsigned soft_flags = result_frame(out, null, &s, &soft_result);
    assert((soft_flags & MBE_PROCESS_FLAG_MUTE) == 0u);
    assert(!float_is_zero(s.enh.noiseOverlap[0]));
    struct triple twin = base;
    float twin_out[160];
    twin.prev.Vl[0] |= WORD_FRAME_MUTED;
    (void)result_frame(twin_out, null, &twin, &soft_result);
    assert(!same_samples(out, twin_out, 160) && float_is_zero(twin.enh.noiseOverlap[0]));
    puts("b0 124: one held frame by every entry point; a frame the error level mutes renders as before");
}

/*
 * The rule reads the decoded model, never the frame's bits a second time. A
 * caller's bit buffer is validated on entry and read by the decoder, which
 * then writes the state; if that buffer overlaps the state (here the 49 bytes
 * lie in the storage of the current model's Ml[1..14], which the decoder
 * writes after it has read every bit), a later read finds other bytes, which
 * need not even be bits. The frame holds, and leaves what it leaves, as with the bits
 * in storage of their own. (A rule that read b0 from the buffer again did not
 * hold here: 1942 against 3078 in the first half's level.)
 */
static void
test_null_frame_bits_in_the_state(void) {
    struct triple apart, inside;
    char null[49];
    float want[160], out[160];
    mbe_process_result r;
    null_bits(null);
    lead_in(LEAD_VOICED, &apart);
    inside = apart;
    (void)clean_frame(want, null, &apart);
    /* From the model's second magnitude on, as bytes of the state. */
    char* const bits = (char*)&inside.cur + offsetof(mbe_parms, Ml) + sizeof(inside.cur.Ml[0]);
    memcpy(bits, null, sizeof(null));
    make_result(&r, 0);
    assert_status(mbe_processAmbe2400Dataf(out, &r, bits, &inside.cur, &inside.prev, &inside.enh), 0);
    assert_same_pcm(out, want, 160, "the frame's bits in the state's storage");
    assert_same_triple(&inside, &apart, "the frame's bits in the state's storage");
    puts("b0 124: the rule does not read the frame's bits after the decode");
}

/* ---- b0 124 after a tone and after the repeat limit's mute (#218) ---- */

/* The last synthesized frame as a b0 124 frame that leaves a tone starts from
 * it: a copy with its amplitudes and its unvoiced overlap cleared, every other
 * field (pitch, voicing, phases, pulse train, noise state) as it stands. */
static mbe_parms
silent_copy(const mbe_parms* last) {
    mbe_parms silent = *last;
    memset(silent.Ml, 0, sizeof(silent.Ml));
    memset(silent.previousUw, 0, sizeof(silent.previousUw));
    return silent;
}

/* The decoded model the frame committed is the one the parameter decoder
 * gives for its bits from the same incoming history: pitch, harmonic count,
 * voicing, gain, the linear amplitudes the synthesis plays and the log2
 * amplitudes, by their bits, and the mark of a b0 124 frame (so a rule that
 * silenced the frame's own model, and not only the last one, fails here). */
static void
assert_commits_its_decode(const struct triple* before, const char d[49], const mbe_parms* committed, const char* what) {
    struct triple t = *before;
    const int frame_class = mbe_decodeAmbe2400Parms(d, &t.cur, &t.prev);
    assert(frame_class == 0);
    assert(committed->L == t.cur.L && committed->repeatCount == 0);
    assert(float_is(committed->w0, t.cur.w0) && float_is(committed->gamma, t.cur.gamma));
    assert(memcmp(&committed->Vl[1], &t.cur.Vl[1], sizeof(t.cur.Vl) - sizeof(t.cur.Vl[0])) == 0);
    assert_same_pcm(&committed->Ml[1], &t.cur.Ml[1], (size_t)t.cur.L, what);
    assert_same_pcm(&committed->log2Ml[1], &t.cur.log2Ml[1], 56, what);
    assert(mbe_frame_mark(committed) == MBE_FRAME_MARK_PITCH_ABSENT);
}

/* Whether two frames are far apart: their difference over `n` samples from
 * `from` is over a tenth of the level of `a` there. */
static int
far_apart(const float* a, const float* b, int from, int n) {
    float d[160] = {0.0f};
    for (int i = 0; i < n; ++i) {
        d[i] = a[from + i] - b[from + i];
    }
    return span_rms(d, n) > 0.1 * span_rms(a + from, n);
}

/*
 * When a b0 124 frame starts from a silent last frame after a tone
 * (mbe_ambe2400_null_frame_after_tone()) and when it does not start from the
 * prediction history after the repeat limit's mute
 * (mbe_ambe2400_null_frame_after_mute()): a decoded voice frame whose model is
 * the one b0 124 decodes to (its pitch by bit pattern and its harmonic count),
 * after a held tone (the caller's validated reading of the word) or after a
 * frame at or past the repeat limit, with three distinct states. Each
 * condition alone decides, and nothing else in the states does: whether the
 * frame before or the frame itself was muted by the error level, the other
 * bits of the words, the other rule's condition. The two pairings of states
 * that no rendered test can tell (the rule's absence there is the rendering
 * before it) rest on this table: the harness of the change compares them.
 */
static void
test_null_frame_after_tone_and_mute_conditions(void) {
    struct triple s, t;
    char null[49], d[49];
    null_bits(null);
    lead_in(LEAD_VOICED, &s);
    const int null_class = decoded_for_rule(&s, null, &t);
    assert(null_class == 0);
    t.prev.repeatCount = MBE_MAX_FRAME_REPEATS;
    assert(mbe_ambe2400_null_frame_after_tone(0, 1, &t.cur, &t.prev, &t.enh) == 1);
    assert(mbe_ambe2400_null_frame_after_mute(0, &t.cur, &t.prev, &t.enh) == 1);
    /* b0 124 alone of the 128 pitch codes. */
    for (int b0 = 0; b0 < 128; ++b0) {
        for (int other = 0; other < 2; ++other) {
            struct triple u;
            pack_voice(d, b0, other ? 15 : 0);
            put_b2(d, other ? 63 : 0);
            const int frame_class = decoded_for_rule(&s, d, &u);
            u.prev.repeatCount = MBE_MAX_FRAME_REPEATS;
            assert(mbe_ambe2400_null_frame_after_tone(frame_class, 1, &u.cur, &u.prev, &u.enh) == (b0 == 124));
            assert(mbe_ambe2400_null_frame_after_mute(frame_class, &u.cur, &u.prev, &u.enh) == (b0 == 124));
        }
    }
    /* A lost frame or a tone, by its class, whatever model stands in cur. */
    static const int classes[] = {MBE_AMBE2400_FRAME_LOST, 32, 128, -1};
    for (size_t k = 0; k < sizeof(classes) / sizeof(classes[0]); ++k) {
        assert(mbe_ambe2400_null_frame_after_tone(classes[k], 1, &t.cur, &t.prev, &t.enh) == 0);
        assert(mbe_ambe2400_null_frame_after_mute(classes[k], &t.cur, &t.prev, &t.enh) == 0);
    }
    /* The null model is its pitch and its harmonic count together. */
    struct triple v = t;
    v.cur.L = 15;
    assert(mbe_ambe2400_null_frame_after_tone(0, 1, &v.cur, &v.prev, &v.enh) == 0);
    assert(mbe_ambe2400_null_frame_after_mute(0, &v.cur, &v.prev, &v.enh) == 0);
    v = t;
    v.cur.w0 = nextafterf(t.cur.w0, 1.0f);
    assert(mbe_ambe2400_null_frame_after_tone(0, 1, &v.cur, &v.prev, &v.enh) == 0);
    assert(mbe_ambe2400_null_frame_after_mute(0, &v.cur, &v.prev, &v.enh) == 0);
    v = t;
    v.cur.w0 = nextafterf(t.cur.w0, 0.0f);
    assert(mbe_ambe2400_null_frame_after_tone(0, 1, &v.cur, &v.prev, &v.enh) == 0);
    assert(mbe_ambe2400_null_frame_after_mute(0, &v.cur, &v.prev, &v.enh) == 0);
    /* After a tone: the word's reading, and only that. */
    assert(mbe_ambe2400_null_frame_after_tone(0, 0, &t.cur, &t.prev, &t.enh) == 0);
    /* After the mute: the repeat count of the frame before, from the limit up. */
    v = t;
    v.prev.repeatCount = MBE_MAX_FRAME_REPEATS - 1;
    assert(mbe_ambe2400_null_frame_after_mute(0, &v.cur, &v.prev, &v.enh) == 0);
    assert(mbe_ambe2400_null_frame_after_tone(0, 1, &v.cur, &v.prev, &v.enh) == 1);
    v.prev.repeatCount = 0;
    assert(mbe_ambe2400_null_frame_after_mute(0, &v.cur, &v.prev, &v.enh) == 0);
    assert(mbe_ambe2400_null_frame_after_tone(0, 1, &v.cur, &v.prev, &v.enh) == 1);
    v.prev.repeatCount = MBE_MAX_FRAME_REPEATS + 5;
    assert(mbe_ambe2400_null_frame_after_mute(0, &v.cur, &v.prev, &v.enh) == 1);
    /* Neither reads the error level's mute bits, the other bits of the words
     * or the counts of the other two states. */
    v = t;
    v.prev.Vl[0] = ~0;
    v.cur.Vl[0] = ~0;
    v.enh.Vl[0] = ~0;
    v.cur.repeatCount = MBE_MAX_FRAME_REPEATS;
    v.enh.repeatCount = MBE_MAX_FRAME_REPEATS;
    assert(mbe_ambe2400_null_frame_after_tone(0, 1, &v.cur, &v.prev, &v.enh) == 1);
    assert(mbe_ambe2400_null_frame_after_mute(0, &v.cur, &v.prev, &v.enh) == 1);
    /* One object in two roles, in any pairing, and in all three. */
    assert(mbe_ambe2400_null_frame_after_tone(0, 1, &t.cur, &t.prev, &t.cur) == 0);
    assert(mbe_ambe2400_null_frame_after_tone(0, 1, &t.cur, &t.cur, &t.enh) == 0);
    assert(mbe_ambe2400_null_frame_after_tone(0, 1, &t.cur, &t.prev, &t.prev) == 0);
    assert(mbe_ambe2400_null_frame_after_tone(0, 1, &t.cur, &t.cur, &t.cur) == 0);
    /* (The current model, as the history too, at the limit: only the pairing decides.) */
    v = t;
    v.cur.repeatCount = MBE_MAX_FRAME_REPEATS;
    assert(mbe_ambe2400_null_frame_after_mute(0, &v.cur, &v.prev, &v.cur) == 0);
    assert(mbe_ambe2400_null_frame_after_mute(0, &v.cur, &v.cur, &v.enh) == 0);
    assert(mbe_ambe2400_null_frame_after_mute(0, &v.cur, &v.prev, &v.prev) == 0);
    assert(mbe_ambe2400_null_frame_after_mute(0, &v.cur, &v.cur, &v.cur) == 0);
    puts("b0 124: from silence after a tone, no resume after the mute, and only then");
}

/*
 * A b0 124 frame right after a tone starts from a silent last frame, as on an
 * AMBE-3003 (#218: after a tone the chip fades the tone out over the null
 * frame's first 80 samples and is silent after; the library played the speech
 * from before the tone in its second half). From the states `base` (a tone
 * held), the frame is the synthesis of the model it decoded against a copy of
 * the last synthesized frame with its amplitudes and unvoiced overlap cleared,
 * the tone's tail fading out over its first 80 samples from the phases the
 * tone left, rendered here through the library's synthesis and tone renderer.
 * It commits its decode, leaves the synthesized model as the last frame, and a
 * lost frame after it repeats it (count 1, no tone). The rendering against the
 * last frame as it stood (the rendering before the rule) is far from it in the
 * second half, and an over-silenced frame fails the exact comparison.
 * Mutations: the rule off (the old speech plays on); the amplitudes left in
 * the copy; the unvoiced overlap left in it (after unvoiced speech).
 */
static void
check_null_frame_after_tone(const struct triple* base, const char null[49], const char tone[49], int index,
                            const char* what) {
    struct triple s = *base;
    float out[160], voice[160], old[160], tail[160], want[160], lost_out[160], lost_want[160];
    mbe_parms model, tone_state = base->prev;
    const mbe_parms silent = silent_copy(&base->enh);
    char lost[49];
    const unsigned flags = clean_frame(out, null, &s);
    assert(
        (flags & (MBE_PROCESS_FLAG_TONE | MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_REPEAT | MBE_PROCESS_FLAG_MUTE))
        == 0u);
    assert_commits_its_decode(base, null, &s.prev, what);
    render_voice_frame(voice, &s.prev, &silent, 0, &model);
    render_voice_frame(old, &s.prev, &base->enh, 0, NULL);
    dstar_path_tone(tail, tone, &tone_state, index);
    for (int n = 0; n < 160; ++n) {
        const float gain = (n >= 80) ? 1.0f : (float)n / 80.0f;
        want[n] = (n >= 80) ? voice[n] : full_scale((gain * voice[n]) + ((1.0f - gain) * tail[n]));
    }
    for (int n = 0; n < 80; ++n) {
        assert_close_sample(out[n], want[n], what, n);
    }
    if (!rendered_matches(out + 80, want + 80, 80, K_LIBRARY_FAST_MATH)) {
        printf("%s: the second half is not the frame's synthesis from a silent last frame\n", what);
        assert(0);
    }
    assert(span_rms(voice + 80, 80) > 0.0);
    assert(far_apart(old, voice, 80, 80));
    assert(mbe_frame_mark(&s.enh) == MBE_FRAME_MARK_PITCH_ABSENT && s.enh.L == model.L);
    if (!K_LIBRARY_FAST_MATH) {
        assert_same_state(&s.enh, &model, what);
    }
    /* The lost frame after it repeats the b0 124 model, at count 1. */
    lost_bits(lost);
    const struct triple after = s;
    const unsigned lost_flags = clean_frame(lost_out, lost, &s);
    /* The whole result: the context flag the clean result came with, and the two the path sets for a loss. */
    assert(lost_flags == (MBE_PROCESS_FLAG_C0_VALID | MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_REPEAT));
    assert(s.cur.repeatCount == 1 && s.prev.repeatCount == 1 && s.prev.L == after.prev.L);
    assert(float_is(s.prev.w0, after.prev.w0));
    render_voice_frame(lost_want, &s.prev, &after.enh, 0, NULL);
    assert(rendered_matches(lost_out, lost_want, 160, K_LIBRARY_FAST_MATH));
}

/*
 * After audible speech and a tone run (single tones at two volumes, 0
 * included, a DTMF and a call-progress tone after voiced speech, and a single
 * tone after unvoiced speech, whose unvoiced overlap the last synthesized
 * frame carries into the tone and the copy clears), the b0 124 frame, at the
 * null frame's gain (b2 4) and at a louder one (b2 46), starts from a silent
 * last frame.
 */
static void
test_null_frame_after_tone(void) {
    static const struct {
        int index;
        int volume;
        enum lead lead;
    } tones[] = {{32, 180, LEAD_VOICED},
                 {32, 0, LEAD_VOICED},
                 {128, 180, LEAD_VOICED},
                 {145, 200, LEAD_VOICED},
                 {32, 180, LEAD_UNVOICED}};

    char null[49], loud[49], tone[49];
    float out[160];
    null_bits(null);
    pack_voice(loud, 124, 0);
    for (size_t k = 0; k < sizeof(tones) / sizeof(tones[0]); ++k) {
        struct triple base;
        pack_tone(tone, 126, tones[k].index, tones[k].volume);
        lead_in(tones[k].lead, &base);
        for (int f = 0; f < 3; ++f) {
            const unsigned flags = clean_frame(out, tone, &base);
            assert((flags & MBE_PROCESS_FLAG_TONE) != 0u);
        }
        if (tones[k].lead == LEAD_UNVOICED) {
            /* The unvoiced overlap the speech left stands in the last synthesized frame. */
            assert(span_rms(base.enh.previousUw, 256) > 0.0);
        }
        check_null_frame_after_tone(&base, null, tone, tones[k].index, "b0 124 after a tone");
        check_null_frame_after_tone(&base, loud, tone, tones[k].index, "b0 124 (b2 46) after a tone");
    }
    puts("b0 124 after a tone: from a silent last frame under the tone's tail");
}

/*
 * The twin of a stream at the repeat limit that takes neither this change's
 * rule nor the start from the history before it: the frame before one under
 * the limit (no rule, no start from the history) and marked muted by the error
 * level (which a voice frame that leaves no tone reads for the hold alone, so
 * no hold either). The b0 124 frame then renders against the last synthesized
 * frame as it stands, the mute's silent copy, as the rule renders it.
 */
static void
off_rules_twin(struct triple* t) {
    t->prev.repeatCount = MBE_MAX_FRAME_REPEATS - 1;
    t->prev.Vl[0] |= WORD_FRAME_MUTED;
}

/*
 * A b0 124 frame right after the repeat limit's mute does not start from the
 * prediction history, as on an AMBE-3003 (#218: after five lost frames the chip
 * plays the null frame almost silent; the library played it out of the history
 * at gain 0.3). From the states `base` (at or past the repeat limit), the
 * frame is the synthesis of the model it decoded against the silent last frame
 * the mute left, as rendered here, and plays and leaves exactly what its twin
 * (off_rules_twin(): neither the rule nor the start from the history) plays
 * and leaves. The start from the
 * history, rendered here, is far from it. It resets the repeat count and
 * commits its decode, and a lost frame after it repeats it at count 1, as
 * after its twin. Mutations: the bypass removed (the frame resumes); the
 * frame not committed or the count not reset (the following loss).
 */
static void
check_null_frame_after_mute(const struct triple* base, const char null[49], const char* what) {
    struct triple s = *base, twin = *base, resumed = *base;
    float out[160], twin_out[160], want[160], from_history[160], lost_out[160], twin_lost[160];
    char lost[49];
    off_rules_twin(&twin);
    assert(base->prev.repeatCount >= MBE_MAX_FRAME_REPEATS);
    const unsigned flags = clean_frame(out, null, &s);
    const unsigned twin_flags = clean_frame(twin_out, null, &twin);
    assert(flags == twin_flags);
    assert(
        (flags & (MBE_PROCESS_FLAG_TONE | MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_REPEAT | MBE_PROCESS_FLAG_MUTE))
        == 0u);
    assert_same_pcm(out, twin_out, 160, what);
    assert_same_triple(&s, &twin, what);
    assert_commits_its_decode(base, null, &s.prev, what);
    render_voice_frame(want, &s.prev, &base->enh, 0, NULL);
    if (!rendered_matches(out, want, 160, K_LIBRARY_FAST_MATH)) {
        printf("%s: the frame is not its synthesis from the silent last frame\n", what);
        assert(0);
    }
    assert(span_rms(want, 160) > 0.0);
    expected_resume_model(&resumed.enh, &base->prev);
    render_voice_frame(from_history, &s.prev, &resumed.enh, 0, NULL);
    assert(far_apart(from_history, want, 0, 160));
    assert(s.cur.repeatCount == 0 && s.prev.repeatCount == 0);
    lost_bits(lost);
    const unsigned lost_flags = clean_frame(lost_out, lost, &s);
    (void)clean_frame(twin_lost, lost, &twin);
    /* The whole result: the context flag the clean result came with, and the two the path sets for a loss. */
    assert(lost_flags == (MBE_PROCESS_FLAG_C0_VALID | MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_REPEAT));
    assert(s.cur.repeatCount == 1 && s.prev.L == MBE_AMBE_SILENCE_L);
    assert_same_pcm(lost_out, twin_lost, 160, what);
    assert_same_triple(&s, &twin, what);
}

/*
 * After audible voiced speech and four or five lost frames (the 4th reaches
 * the repeat limit), the b0 124 frame, at the null frame's gain and at a
 * louder one, does not resume from the history. A b0 124 frame the error
 * level mutes there plays DVSI's AMBE mute noise from the thread's generator
 * (against the generator's own output from the same seed: bit for bit in the
 * IEEE builds, within the references' tolerance under fast-math), commits its
 * decode with the repeat count reset, and leaves what its twin leaves.
 */
static void
test_null_frame_after_repeat_limit(void) {
    char null[49], loud[49], lost[49];
    float out[160];
    null_bits(null);
    pack_voice(loud, 124, 0);
    lost_bits(lost);
    for (int run = 4; run <= 5; ++run) {
        struct triple base;
        lead_in(LEAD_VOICED, &base);
        for (int f = 0; f < run; ++f) {
            (void)clean_frame(out, lost, &base);
        }
        check_null_frame_after_mute(&base, null, "b0 124 after the repeat limit");
        check_null_frame_after_mute(&base, loud, "b0 124 (b2 46) after the repeat limit");

        /* The frame itself muted by the error level (the level the history
         * carries, forged over the threshold, decays to 594 on a clean frame). */
        struct triple muted = base, twin = base;
        float twin_out[160];
        mbe_process_result r;
        muted.prev.PSIl[0] = 600.0f;
        twin.prev.PSIl[0] = 600.0f;
        off_rules_twin(&twin);
        make_result(&r, 0);
        mbe_setThreadRngSeed(3);
        const unsigned flags = result_frame(out, null, &muted, &r);
        mbe_setThreadRngSeed(3);
        const unsigned twin_flags = result_frame(twin_out, null, &twin, &r);
        assert(flags == twin_flags && (flags & MBE_PROCESS_FLAG_MUTE) != 0u);
        float noise[160];
        mbe_setThreadRngSeed(3);
        mbe_synthesizeUniformNoisef(noise, MBE_AMBE_MUTE_NOISE_AMPLITUDE * MBE_SPEECH_OUTPUT_GAIN);
        assert(span_rms(noise, 160) > 0.0);
        if (!rendered_matches(out, noise, 160, K_LIBRARY_FAST_MATH)) {
            printf("a muted b0 124 frame after the repeat limit: not the mute noise\n");
            assert(0);
        }
        struct triple forged = base;
        forged.prev.PSIl[0] = 600.0f;
        assert_commits_its_decode(&forged, null, &muted.prev, "a muted b0 124 frame after the repeat limit");
        assert(muted.cur.repeatCount == 0);
        assert_same_pcm(out, twin_out, 160, "a muted b0 124 frame after the repeat limit");
        assert_same_triple(&muted, &twin, "a muted b0 124 frame after the repeat limit");
    }
    puts("b0 124 after the repeat limit's mute: no start from the history");
}

/* The null frame and the three clean voiced frames after it from `start`,
 * call after call against its twin (off_rules_twin() before the null frame),
 * each from the state its own stream left. */
static void
check_repeat_limit_successors(const struct triple* start, const char null[49], const char voiced[49],
                              const mbe_process_result* noisy, const char* what) {
    float out[160], twin_out[160];
    struct triple s = *start, twin = *start;
    off_rules_twin(&twin);
    for (int f = 0; f < 4; ++f) {
        mbe_process_result r;
        const char* d = (f == 0) ? null : voiced;
        if (f == 0) {
            r = *noisy;
        } else {
            make_result(&r, 0);
        }
        const unsigned flags = result_frame(out, d, &s, &r);
        const unsigned twin_flags = result_frame(twin_out, d, &twin, &r);
        assert(flags == twin_flags && (flags & MBE_PROCESS_FLAG_MUTE) == 0u);
        assert_same_pcm(out, twin_out, 160, what);
        assert_same_triple(&s, &twin, what);
    }
}

/*
 * Consecutive calls after the repeat limit's mute with channel errors: eight
 * unvoiced frames at b0 3 and b2 52, four lost frames and the null frame, each
 * reporting one corrected C0 error and two others, then clean voiced frames.
 * TIA-102.BABA's adaptive smoothing left voiced bands in the silent last frame
 * the mute left and none in the prediction history, so a null frame that no
 * longer starts from the history carried another pulse train; D-STAR's
 * smoothing voices no band (docs/dvsi-parity.md, "Rate 33 and D-STAR:
 * adaptive smoothing voices no band"), and the silent last frame has none
 * (asserted). The stream is compared call after call with its twin,
 * off_rules_twin() before the null frame (neither the rule nor the start from
 * the history): the null frame and the three frames after it play, and leave,
 * what the twin's do, each call from the state its own stream left. So is a
 * copy of the stream whose silent last frame is given every band voiced by
 * the test (a caller's state, as the smoothing left it before), against its
 * own twin. Mutation: the state a frame under the rule leaves changed after
 * its synthesis (its noise overlap cleared), which a twin that took the rule
 * too would share.
 */
static void
test_null_frame_after_repeat_limit_successors(void) {
    char unvoiced[49], lost[49], null[49], voiced[49];
    float out[160];
    struct triple s;
    mbe_process_result noisy;
    pack_voice(unvoiced, 3, 0);
    put_b2(unvoiced, 52);
    lost_bits(lost);
    null_bits(null);
    pack_voice(voiced, 40, 15);
    make_result_c0(&noisy, 1, 2);
    mbe_setThreadRngSeed(1);
    mbe_initMbeParms(&s.cur, &s.prev, &s.enh);
    for (int f = 0; f < 8; ++f) {
        (void)result_frame(out, unvoiced, &s, &noisy);
    }
    for (int f = 0; f < 4; ++f) {
        (void)result_frame(out, lost, &s, &noisy);
    }
    assert(s.prev.repeatCount >= MBE_MAX_FRAME_REPEATS);
    assert(!has_voiced_band(&s.enh) && !has_voiced_band(&s.prev));
    struct triple forged = s;
    for (int l = 1; l <= forged.enh.L; ++l) {
        forged.enh.Vl[l] = 1;
    }
    check_repeat_limit_successors(&s, null, voiced, &noisy, "after the repeat limit, call after call");
    check_repeat_limit_successors(&forged, null, voiced, &noisy,
                                  "after the repeat limit, a voiced silent last frame, call after call");
    puts("b0 124 after the repeat limit's mute: the frames after it, call after call");
}

/*
 * Rate 33's voice frame after a heard silence frame reads the silence model at
 * a fixed gain in its mid-frame mean (MBE_SYNTHESIS_AFTER_SILENCE_FRAME,
 * test_ambe2450_frame_types.c); D-STAR's processor never asks for it. A D-STAR
 * voice frame after a b0 124 frame, whose last synthesized model is forged into
 * what rate 33's rule accepts (15 bands at the silence pitch, a gain of 13, the
 * held mark, no repeat), plays as the same state with a NaN gain, bit for bit.
 */
static void
test_no_rate33_silence_mean(void) {
    char null[49], voice[49];
    float out[160], twin_out[160];
    null_bits(null);
    pack_voice(voice, 40, 15);
    struct triple s;
    lead_in(LEAD_VOICED, &s);
    (void)clean_frame(out, null, &s);
    s.enh.L = MBE_AMBE2450_SILENCE_L;
    s.enh.w0 = MBE_AMBE_SILENCE_W0;
    s.enh.gamma = 13.0f;
    s.enh.repeatCount = 0;
    mbe_set_frame_mark(&s.enh, MBE_FRAME_MARK_PREVIOUS_HELD);
    struct triple twin = s;
    twin.enh.gamma = nanf("");
    mbe_setThreadRngSeed(1);
    (void)clean_frame(out, voice, &s);
    mbe_setThreadRngSeed(1);
    (void)clean_frame(twin_out, voice, &twin);
    for (int n = 0; n < 160; ++n) {
        uint32_t a, b;
        memcpy(&a, &out[n], sizeof(a));
        memcpy(&b, &twin_out[n], sizeof(b));
        assert(a == b);
        (void)a;
        (void)b;
    }
}

/* ---- D-STAR's adaptive smoothing voices no band ---- */

static int
voiced_count(const mbe_parms* mp) {
    int n = 0;
    for (int l = 1; l <= mp->L; ++l) {
        n += mp->Vl[l] == 1;
    }
    return n;
}

/* Whether two floats have one bit pattern. */
static int
same_float_bits(float a, float b) {
    uint32_t x, y;
    memcpy(&x, &a, sizeof(x));
    memcpy(&y, &b, sizeof(y));
    return x == y;
}

/* Eq 111 as the smoothing computes it, step by step in float, from the
 * prior energy of the last synthesized frame and the frame's Rm0: computed
 * here, not by the smoother, so that a fault inside the smoother is no fault
 * of the expectation. Each product and the sum are stored through a volatile
 * float, so that no build of this test fuses them (a build that may contract,
 * or x87 excess precision, would otherwise form something else). */
static float
expected_energy(float prior, float rm0) {
    if (prior < MBE_MIN_LOCAL_ENERGY) {
        prior = MBE_DEFAULT_LOCAL_ENERGY;
    }
    volatile float alpha_part = MBE_ENERGY_SMOOTH_ALPHA * prior;
    volatile float beta_part = MBE_ENERGY_SMOOTH_BETA * rm0;
    volatile float sum = alpha_part + beta_part;
    const float energy = sum;
    return (energy < MBE_MIN_LOCAL_ENERGY) ? MBE_MIN_LOCAL_ENERGY : energy;
}

/* Whether the library's scalar code may fuse eq 111's multiply-adds: where
 * its target has fused multiply-add, natively tuned
 * (MBELIB_TEST_LIBRARY_NATIVE_FMA) or by the flags the test shares with it
 * (__FMA__, __FP_FAST_FMAF, __ARM_FEATURE_FMA); fast-math or a compiler's
 * default contraction fuses nothing without it. The limit: such a build whose
 * compiler does not contract (Debug's -ffp-contract=off on an FMA target, or
 * that flag in a Release build) still accepts the two fused forms. */
#if defined(MBELIB_TEST_LIBRARY_NATIVE_FMA) || defined(__FMA__) || defined(__FP_FAST_FMAF) || defined(__ARM_FEATURE_FMA)
#define K_LIBRARY_MAY_CONTRACT 1
#else
#define K_LIBRARY_MAY_CONTRACT 0
#endif

/* Whether the library's energy is eq 111 from `prior` and `rm0`, bit for bit:
 * as written (expected_energy()) or, where the library may contract it, with
 * one of its two products fused into the sum, the other rounded first. */
static int
energy_is_eq_111(float got, float prior, float rm0) {
    if (same_float_bits(got, expected_energy(prior, rm0))) {
        return 1;
    }
#if K_LIBRARY_MAY_CONTRACT
    const float p = (prior < MBE_MIN_LOCAL_ENERGY) ? MBE_DEFAULT_LOCAL_ENERGY : prior;
    volatile float alpha_part = MBE_ENERGY_SMOOTH_ALPHA * p;
    volatile float beta_part = MBE_ENERGY_SMOOTH_BETA * rm0;
    const float fused[2] = {
        fmaf(MBE_ENERGY_SMOOTH_ALPHA, p, beta_part),
        fmaf(MBE_ENERGY_SMOOTH_BETA, rm0, alpha_part),
    };
    for (int k = 0; k < 2; ++k) {
        if (same_float_bits(got, (fused[k] < MBE_MIN_LOCAL_ENERGY) ? MBE_MIN_LOCAL_ENERGY : fused[k])) {
            return 1;
        }
    }
#endif
    return 0;
}

/* A library float against the same quantity formed another way: bit for bit
 * where `exact`, else within 8 float epsilons of the expected magnitude. */
static int
float_near(float got, float want, int exact) {
    return same_float_bits(got, want)
           || (!exact && fabs((double)got - (double)want) <= 8.0 * (double)FLT_EPSILON * fabs((double)want));
}

static double
magnitude_sum(const mbe_parms* mp) {
    double sum = 0.0;
    for (int l = 1; l <= mp->L; ++l) {
        sum += (double)mp->Ml[l];
    }
    return sum;
}

/* A lead of eight frames at b0 `b0` and voicing b1 (0: no band; 8: the lower
 * bands; 15: every band), b2 `b2`, then the error rate the next frame enters
 * with raised to 0.08 and the smoothing's energy at its floor. */
static void
smoothing_lead(struct triple* s, int b0, int b1, int b2) {
    char d[49];
    float out[160];
    mbe_setThreadRngSeed(1);
    mbe_initMbeParms(&s->cur, &s->prev, &s->enh);
    mbe_ensureAmbeDefaults_common(&s->cur, &s->prev, &s->enh);
    pack_voice(d, b0, b1);
    put_b2(d, b2);
    for (int f = 0; f < 8; ++f) {
        (void)clean_frame(out, d, s);
    }
    s->prev.errorRate = 0.08f;
    s->enh.localEnergy = MBE_MIN_LOCAL_ENERGY;
}

enum smoothing_kind {
    SMOOTHED_VOICE, /* a voice frame (b0 124 and the reserved codes included), heard */
    SMOOTHED_MUTED, /* the same, muted by the error level and synthesized unheard */
    SMOOTHED_LOST,  /* a lost frame (b0 125): the repeat of the last voice frame */
    SMOOTHED_TONE,  /* the first tone frame: the repeated model's speech under the tone */
};

struct smoothing_case {
    const char* what;
    enum smoothing_kind kind;
    int lead_b0, lead_b1, lead_b2; /* the lead (smoothing_lead()) */
    int b0, b1, b2;                /* the frame (SMOOTHED_VOICE, SMOOTHED_MUTED) */
    int unit_scale;                /* the amplitudes under both streams' thresholds: PCM compared */
};

/*
 * The model the synthesis of `c` is handed, as the path makes it from the
 * states before the call (`base`) and after it (`after`): the committed
 * decode of a voice frame (the history the frame leaves), or the last voice
 * frame repeated (the history before) with the call's error state, at repeat
 * count 0 for the speech under a tone (mbe_repeat_load_model()).
 */
static mbe_parms
handed_model(const struct smoothing_case* c, const struct triple* base, const struct triple* after) {
    if (c->kind == SMOOTHED_VOICE || c->kind == SMOOTHED_MUTED) {
        return after->prev;
    }
    mbe_parms model = base->prev;
    model.errorRate = after->prev.errorRate;
    model.errorCountTotal = after->prev.errorCountTotal;
    model.errorCount4 = after->prev.errorCount4;
    /* The repeat's own count (1 for a first lost frame), which the pulsed
     * state's repeat reads; 0 under a tone. */
    model.repeatCount = (c->kind == SMOOTHED_TONE) ? 0 : after->prev.repeatCount;
    return model;
}

static unsigned
smoothing_case_frame(float out[160], const struct smoothing_case* c, struct triple* s) {
    char d[49];
    if (c->kind == SMOOTHED_LOST) {
        lost_bits(d);
    } else if (c->kind == SMOOTHED_TONE) {
        pack_tone(d, 126, 32, 180);
    } else {
        pack_voice(d, c->b0, c->b1);
        put_b2(d, c->b2);
    }
    if (c->kind == SMOOTHED_MUTED) {
        /* The error level, forged over the threshold, decays to 594 on a
         * clean frame: hard decisions mute. */
        s->prev.PSIl[0] = 600.0f;
    }
    mbe_setThreadRngSeed(7);
    return clean_frame(out, d, s);
}

/*
 * What a repeat of `c` plays: the model the smoothing with the voicing kept
 * leaves (`keeping`), synthesized here with no further smoothing against the
 * last synthesized frame before the call, its noise drawn from the current
 * model's generator (the repeat is loaded into a copy of it); a lost frame
 * plays it, and the
 * first tone frame fades it out over its first 80 samples as the tone fades
 * in (the tone from the phases the oracle starts it at). TIA-102.BABA's
 * model (`ordinary`, more bands voiced) plays far from it over those samples.
 */
static void
check_repeat_speech(const float out[160], const struct smoothing_case* c, const struct triple* base,
                    const mbe_parms* keeping, const mbe_parms* ordinary) {
    float speech[160], voiced_more[160];
    mbe_parms model = *keeping, before = base->enh, other = *ordinary, other_before = base->enh;
    model.noiseSeed = base->cur.noiseSeed;
    other.noiseSeed = base->cur.noiseSeed;
    mbe_synthesizeRepeatedSpeechStartf(speech, &model, &before, MBE_VOICED_SYNTHESIS_DVSI, MBE_SYNTHESIS_CONTINUES,
                                       MBE_OUTPUT_LIMITED_FULL_SCALE);
    mbe_synthesizeRepeatedSpeechStartf(voiced_more, &other, &other_before, MBE_VOICED_SYNTHESIS_DVSI,
                                       MBE_SYNTHESIS_CONTINUES, MBE_OUTPUT_LIMITED_FULL_SCALE);
    assert(span_rms(speech, 80) > 0.0 && far_apart(speech, voiced_more, 0, 80));
    if (c->kind == SMOOTHED_LOST) {
        if (!rendered_matches(out, speech, 160, K_LIBRARY_FAST_MATH)) {
            printf("%s: not the repeated model with the voicing kept\n", c->what);
            assert(0);
        }
        return;
    }
    char bits[49];
    float plain[160];
    mbe_parms tone_state = base->cur;
    struct train_oracle train;
    pack_tone(bits, 126, 32, 180);
    oracle_tone_start(&tone_state, &base->prev, &base->enh, 32, &train);
    dstar_path_tone(plain, bits, &tone_state, 32);
    /* Under fast-math the speech rendered here may lie within 8 float
     * epsilons of its peak of the library's (rendered_matches()); the fade
     * carries that bound in the share the speech still has. */
    double peak = 0.0;
    for (int n = 0; n < 80; ++n) {
        peak = running_max(peak, fabs((double)speech[n]));
    }
    const double speech_bound = K_LIBRARY_FAST_MATH ? 8.0 * (double)FLT_EPSILON * peak : 0.0;
    for (int n = 0; n < 160; ++n) {
        const float gain = (n >= 80) ? 1.0f : (float)n / 80.0f;
        const float want = full_scale((gain * plain[n]) + ((1.0f - gain) * speech[n]));
        uint32_t got_bits;
        memcpy(&got_bits, &out[n], sizeof(got_bits));
        const double slack = (1.0 - (double)gain) * speech_bound;
        if ((got_bits & 0x7F800000u) == 0x7F800000u || !(fabs((double)out[n] - (double)want) <= slack)) {
            assert_close_sample(out[n], want, c->what, n);
        }
    }
}

/*
 * D-STAR's adaptive smoothing voices no band (docs/dvsi-parity.md, "Rate 33
 * and D-STAR: adaptive smoothing voices no band"; issue #240): TIA-102.BABA's
 * eqs 112-113 voice every band whose magnitude passes a threshold the error
 * rate sets, and DVSI's D-STAR decoder does not. Each case enters a frame at
 * an error rate of 0.08 with the smoothing's energy at its floor, where the
 * smoothing as TIA-102.BABA specifies it (mbe_applyAdaptiveSmoothingWithRm0Limit(),
 * D-STAR's amplitude limit) voices bands of the model the synthesis is
 * handed, which the case shows first: a voice frame with no voiced band (b0
 * 34), one voiced in its lower bands (b1 8), a reserved code with no voiced
 * band (b0 76), b0 124, a voice frame muted by the error level (synthesized
 * unheard), lost frames repeating a frame voiced in its lower bands and one
 * with no voiced band at b0 76 (the pulsed state's repeat reads the repeat
 * count, 1 here), and
 * the first tone frame after one (the repeated model's speech under the
 * tone). The model the call leaves as the last synthesized frame keeps the
 * voicing it was handed, Vl[1..56], and carries the energy of eq 111
 * (computed here, and clear of the floor and of the incoming energy; by bits,
 * as written or, where the library may contract it, with one product fused:
 * energy_is_eq_111()), and the amplitude threshold and the magnitudes of
 * TIA-102.BABA's smoothing with the voicing kept
 * (mbe_applyAdaptiveSmoothingKeepingVoicing()) and of the ordinary smoothing,
 * whose eqs 115-116 do not read the voicing, by bits (the magnitudes within
 * 8 float epsilons under fast-math). A voice frame's word (Vl[0]) is the
 * decode's, the error level's mute mark set on the muted frame alone. The
 * lost frame plays, and the tone fades out from, the repeated model with the
 * voicing kept, synthesized here (check_repeat_speech()). On
 * the cases whose amplitudes lie under both streams' thresholds (no scaling)
 * the frame and a voiced frame after it play bit for bit as the same stream
 * entering at an error rate of 0, whose smoothing voices nothing. One loud
 * case is scaled by eq 116 (its magnitudes differ from the unscaled ones).
 * Mutations it fails under: the D-STAR rendering taken out of the condition
 * that keeps the voicing (voicing); the reporter's rule, keeping it only on
 * models with no voiced band (the b1 8 frame, its repeat and the tone); the
 * energy update skipped in the smoother, or another Rm0 handed to it
 * (energy); the amplitude limit at the D-STAR call (the scaled case's
 * magnitudes); the speech under the tone not synthesized (the tone case's
 * energy), or synthesized with TIA-102.BABA's voicing and the voicing put
 * back before the model is kept (the tone case's samples); the mute mark
 * cleared on the model synthesized unheard (the muted case's word); a further
 * scale of the magnitudes in the kept-voicing smoother alone (the ordinary
 * smoother's magnitudes); the repeat count left out of the expectation (the
 * b0 76 lost frame's samples).
 */
static void
test_dstar_smoothing_voices_no_band(void) {
    static const struct smoothing_case cases[] = {
        {"b0 34, no voiced band", SMOOTHED_VOICE, 40, 15, 20, 34, 0, 20, 1},
        {"b0 40, b1 8", SMOOTHED_VOICE, 40, 15, 20, 40, 8, 20, 1},
        {"b0 76, no voiced band", SMOOTHED_VOICE, 40, 15, 20, 76, 0, 20, 1},
        {"b0 124", SMOOTHED_VOICE, 40, 15, 20, 124, 0, 20, 1},
        {"b0 34, loud, scaled", SMOOTHED_VOICE, 40, 15, 63, 34, 0, 63, 0},
        {"b0 34, muted by the error level", SMOOTHED_MUTED, 40, 15, 46, 34, 0, 46, 0},
        {"a lost frame after b1 8", SMOOTHED_LOST, 40, 8, 46, 0, 0, 0, 0},
        {"a lost frame after b0 76, no voiced band", SMOOTHED_LOST, 76, 0, 46, 0, 0, 0, 0},
        {"a tone after b1 8", SMOOTHED_TONE, 40, 8, 46, 0, 0, 0, 0},
    };
    int scaled = 0;
    for (size_t k = 0; k < sizeof(cases) / sizeof(cases[0]); ++k) {
        const struct smoothing_case* c = &cases[k];
        struct triple base, held;
        float out[160];
        smoothing_lead(&base, c->lead_b0, c->lead_b1, c->lead_b2);
        held = base;
        const unsigned flags = smoothing_case_frame(out, c, &held);
        const unsigned want = (c->kind == SMOOTHED_MUTED)  ? MBE_PROCESS_FLAG_MUTE
                              : (c->kind == SMOOTHED_LOST) ? (MBE_PROCESS_FLAG_REPEAT | MBE_PROCESS_FLAG_ERASURE)
                              : (c->kind == SMOOTHED_TONE) ? MBE_PROCESS_FLAG_TONE
                                                           : 0u;
        const unsigned kinds =
            MBE_PROCESS_FLAG_TONE | MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_REPEAT | MBE_PROCESS_FLAG_MUTE;
        if ((flags & kinds) != want) {
            printf("%s: flags 0x%x\n", c->what, flags);
            assert(0);
        }
        assert(held.prev.repeatCount == ((c->kind == SMOOTHED_LOST) ? 1 : 0));

        /* The premise, and the expected model. */
        mbe_parms handed = handed_model(c, &base, &held);
        const float rm0 = mbe_spectralAmpEnhanceWithRm0(&handed, MBE_HIGH_BAND_GAIN_AMBE2400);
        mbe_parms ordinary = handed, keeping = handed;
        mbe_applyAdaptiveSmoothingWithRm0Limit(&ordinary, &base.enh, rm0, MBE_AMPLITUDE_LIMIT_SPEC);
        mbe_applyAdaptiveSmoothingKeepingVoicing(&keeping, &base.enh, rm0, MBE_AMPLITUDE_LIMIT_SPEC);
        if (voiced_count(&ordinary) <= voiced_count(&handed)) {
            printf("%s: TIA-102.BABA's smoothing voices no band here (%d of %d)\n", c->what, voiced_count(&ordinary),
                   handed.L);
            assert(0);
        }
        const float energy = expected_energy(base.enh.localEnergy, rm0);
        assert(energy > MBE_MIN_LOCAL_ENERGY && !same_float_bits(energy, base.enh.localEnergy));
        assert(!same_float_bits(energy, expected_energy(base.enh.localEnergy, 2.0f * rm0)));

        /* What the call left. */
        const mbe_parms* left = &held.enh;
        if (left->L != handed.L || memcmp(&left->Vl[1], &handed.Vl[1], sizeof(int) * 56u) != 0) {
            printf("%s: the synthesized model's voicing is not the one it was handed (%d of %d voiced, %d handed)\n",
                   c->what, voiced_count(left), left->L, voiced_count(&handed));
            assert(0);
        }
        assert(energy_is_eq_111(left->localEnergy, base.enh.localEnergy, rm0));
        assert(energy_is_eq_111(keeping.localEnergy, base.enh.localEnergy, rm0));
        /* Eq 115's threshold and eq 116's scale do not read the voicing: the
         * ordinary smoother's, which voices bands, are the same. */
        assert(left->amplitudeThreshold == keeping.amplitudeThreshold);
        assert(left->amplitudeThreshold == ordinary.amplitudeThreshold);
        for (int l = 1; l <= handed.L; ++l) {
            assert(float_near(left->Ml[l], keeping.Ml[l], !K_LIBRARY_FAST_MATH));
            assert(float_near(left->Ml[l], ordinary.Ml[l], !K_LIBRARY_FAST_MATH));
        }
        /* The frame word: the error level's mute mark on the model
         * synthesized unheard, none on one heard. */
        if (c->kind == SMOOTHED_VOICE || c->kind == SMOOTHED_MUTED) {
            assert(left->Vl[0] == handed.Vl[0]);
            assert(((left->Vl[0] & WORD_FRAME_MUTED) != 0) == (c->kind == SMOOTHED_MUTED));
        } else {
            check_repeat_speech(out, c, &base, &keeping, &ordinary);
        }
        const double sum = magnitude_sum(&handed);
        if (sum >= (double)keeping.amplitudeThreshold) {
            /* Eq 116 scaled the magnitudes. */
            ++scaled;
            int moved = 0;
            for (int l = 1; l <= handed.L; ++l) {
                moved |= !same_float_bits(keeping.Ml[l], handed.Ml[l]);
            }
            assert(moved);
            (void)moved;
        }
        if (!c->unit_scale) {
            continue;
        }

        /* The same stream entering at an error rate of 0: the same samples,
         * no scaling in either, and a voiced frame after each the same. */
        struct triple twin = base;
        float twin_out[160];
        twin.prev.errorRate = 0.0f;
        const unsigned twin_flags = smoothing_case_frame(twin_out, c, &twin);
        assert(twin_flags == flags);
        assert(sum < (double)held.enh.amplitudeThreshold && sum < (double)twin.enh.amplitudeThreshold);
        assert_same_pcm(out, twin_out, 160, c->what);
        char next[49];
        pack_voice(next, 44, 15);
        put_b2(next, 14);
        float after[160], twin_after[160];
        (void)clean_frame(after, next, &held);
        (void)clean_frame(twin_after, next, &twin);
        mbe_parms next_model = held.prev;
        (void)mbe_spectralAmpEnhanceWithRm0(&next_model, MBE_HIGH_BAND_GAIN_AMBE2400);
        const double next_sum = magnitude_sum(&next_model);
        assert(next_sum < (double)held.enh.amplitudeThreshold && next_sum < (double)twin.enh.amplitudeThreshold);
        assert(voiced_count(&held.enh) == voiced_count(&twin.enh));
        assert_same_pcm(after, twin_after, 160, "the voiced frame after it");
    }
    assert(scaled >= 1);
    puts("D-STAR's adaptive smoothing voices no band");
}

/*
 * The verdicts that make a D-STAR frame lost before its parameters are
 * decoded (#253): the hard decoder's uncorrectable C0 word, and the soft
 * decoder's rejection, which comes with MBE_PROCESS_FLAG_SOFT_INPUT. A twin of
 * such a frame is a b0 125 lost frame with the same counts and the same flags
 * but the verdict.
 */
static const unsigned k_verdicts[2] = {MBE_PROCESS_FLAG_C0_UNCORRECTABLE, MBE_PROCESS_FLAG_SOFT_REJECTED};
static const unsigned k_verdict_inputs[2] = {0u, MBE_PROCESS_FLAG_SOFT_INPUT};

#define VERDICT_SEQ_MAX 12

/* One stream of test_untrusted_frame_predicts_from_last_good(): its output,
 * float or int16 (as float), and its flags and states after each frame. */
struct verdict_run {
    float pcm[VERDICT_SEQ_MAX][160];
    unsigned flags[VERDICT_SEQ_MAX];
    mbe_parms cur[VERDICT_SEQ_MAX], prev[VERDICT_SEQ_MAX], enh[VERDICT_SEQ_MAX];
};

/*
 * Runs `n` frames of `bits` from the initial state. A frame with `untrusted[f]`
 * set carries the verdict k_verdicts[verdict] and 4 + 3 corrections, or, for
 * the twin (`twin`), is its bits with b0 125 and the same counts, without the
 * verdict; every other frame is clean (k_verdict_inputs[verdict] on all).
 * Through the float or the int16 data function, with three states or one
 * state as cur_mp and prev_mp_enhanced.
 */
static void
run_verdict_stream(const char bits[][49], const char* untrusted, int n, int verdict, int twin, int short_path,
                   int one_state, struct verdict_run* run) {
    mbe_parms cur, prev, enh;
    mbe_parms* last = one_state ? &cur : &enh;
    assert(n <= VERDICT_SEQ_MAX);
    mbe_setThreadRngSeed(3);
    mbe_initMbeParms(&cur, &prev, &enh);
    for (int f = 0; f < n; ++f) {
        mbe_process_result r;
        char d[49];
        memcpy(d, bits[f], sizeof(d));
        if (untrusted[f]) {
            make_result_c0(&r, 4, 3);
            if (twin) {
                put_b0(d, 125);
            } else {
                r.flags |= k_verdicts[verdict];
            }
        } else {
            make_result(&r, 0);
        }
        r.flags |= k_verdict_inputs[verdict];
        if (short_path) {
            short pcm[160];
            assert_status_ok(mbe_processAmbe2400Data(pcm, &r, d, &cur, &prev, last));
            for (int i = 0; i < 160; ++i) {
                run->pcm[f][i] = (float)pcm[i];
            }
        } else {
            assert_status_ok(mbe_processAmbe2400Dataf(run->pcm[f], &r, d, &cur, &prev, last));
        }
        run->flags[f] = r.flags;
        run->cur[f] = cur;
        run->prev[f] = prev;
        run->enh[f] = *last;
    }
}

/* The b0 a frame's parameter bits carry. */
static int
bits_b0(const char d[49]) {
    unsigned b0 = (unsigned char)d[48];
    for (int i = 0; i < 6; ++i) {
        b0 |= (unsigned)(unsigned char)d[i] << (6 - i);
    }
    return (int)b0;
}

/*
 * A stream with frames the decoders did not trust against its twin with b0
 * 125 lost frames in their place, same counts (run_verdict_stream()): every
 * sample and every field of the three states after every frame are the
 * twin's, so the frames after an untrusted frame predict from the last good
 * frame, and nothing of the untrusted frame reaches a state (a decode of it
 * would extend prev_mp's amplitudes above its harmonic count, so a frame of
 * more harmonics than the last good one shows a decode in prev_mp's Ml and
 * log2Ml at once). The flags are the twin's with the verdict, and TONE where
 * the untrusted frame's own bits read b0 126 or 127, as before.
 */
static void
check_verdict_stream(const char bits[][49], const char* untrusted, int n, const char* what) {
    static struct verdict_run got, want;
    for (int verdict = 0; verdict < 2; ++verdict) {
        for (int short_path = 0; short_path < 2; ++short_path) {
            for (int one_state = 0; one_state < 2; ++one_state) {
                char where[160];
                run_verdict_stream(bits, untrusted, n, verdict, 0, short_path, one_state, &got);
                run_verdict_stream(bits, untrusted, n, verdict, 1, short_path, one_state, &want);
                for (int f = 0; f < n; ++f) {
                    snprintf(where, sizeof(where), "%s, %s verdict, %s path, %s, frame %d", what,
                             verdict ? "soft" : "hard", short_path ? "int16" : "float",
                             one_state ? "one state" : "three states", f);
                    assert_same_pcm(got.pcm[f], want.pcm[f], 160, where);
                    assert_same_state(&got.cur[f], &want.cur[f], where);
                    assert_same_state(&got.prev[f], &want.prev[f], where);
                    assert_same_state(&got.enh[f], &want.enh[f], where);
                    assert(((got.cur[f].Vl[0] | got.prev[f].Vl[0] | got.enh[f].Vl[0]) & MBE_AMBE2400_HISTORY_BITS)
                           == 0);
                    if (untrusted[f]) {
                        const unsigned tone = (bits_b0(bits[f]) >= 126) ? MBE_PROCESS_FLAG_TONE : 0u;
                        assert((want.flags[f] & MBE_PROCESS_FLAG_TONE) == 0u);
                        assert(got.flags[f] == (want.flags[f] | k_verdicts[verdict] | tone));
                        assert((got.flags[f] & (MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_REPEAT))
                               == (MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_REPEAT));
                    } else {
                        assert(got.flags[f] == want.flags[f]);
                    }
                }
            }
        }
    }
}

/* Frame `f` of a verdict stream: `kind` V the next voice frame, X voice bits
 * of pitch code `b0` (the untrusted frame), T a single tone (index 32), N the
 * null frame (b0 124). */
static void
verdict_bits(char d[49], const char voice[NVOICE][49], char kind, int b0, int* v) {
    if (kind == 'T') {
        pack_tone(d, 126, 32, 180);
    } else if (kind == 'N') {
        null_bits(d);
    } else {
        memcpy(d, voice[*v % NVOICE], 49);
        *v += 1;
        if (kind == 'X') {
            put_b0(d, b0);
        }
    }
}

/*
 * A frame the decoders did not trust (#253), by hard or soft decisions,
 * through the float and the int16 data functions, with three states and with
 * one state as cur_mp and prev_mp_enhanced, plays and commits as a b0 125 lost
 * frame with the same counts (check_verdict_stream()): the frame after it
 * predicts from the last good frame, by every field of the model it decodes.
 * The untrusted frames are voice bits of 9, 21, 40 and 56 harmonics after
 * voice of 21 to 31 (and of 56 after 9), a tone frame (b0 126, index 32) and a
 * b0 127 frame (TONE set as for any lost frame that reads so); then a loss, a
 * tone and voice; four losses (the repeat limit's mute), voice, the null frame
 * and voice.
 */
static void
test_untrusted_frame_predicts_from_last_good(void) {
    static const struct {
        const char* kinds;
        int b0; /* of each X */
        int lead_b0;
    } streams[] = {
        {"VVVXVV", 0, -1},       {"VVVXVV", 60, -1},     {"VVVXVV", 100, -1},    {"VVVXVV", 123, -1},
        {"VVVXVV", 123, 0},      {"VVVXVV", 126, -1},    {"VVVXVV", 127, -1},    {"VVVXTVV", 100, -1},
        {"VVVXXXXVNV", 123, -1}, {"VVVXXXXXNV", 60, -1}, {"VVVXVXVXXV", 100, 0},
    };

    char voice[NVOICE][49];
    for (size_t k = 0; k < sizeof(streams) / sizeof(streams[0]); ++k) {
        char bits[VERDICT_SEQ_MAX][49], untrusted[VERDICT_SEQ_MAX];
        const int n = (int)strlen(streams[k].kinds);
        int v = 0;
        make_voice(voice);
        for (int f = 0; streams[k].lead_b0 >= 0 && f < NVOICE; ++f) {
            put_b0(voice[f], streams[k].lead_b0);
        }
        for (int f = 0; f < n; ++f) {
            const char kind = streams[k].kinds[f];
            verdict_bits(bits[f], (const char (*)[49])voice, kind, streams[k].b0, &v);
            untrusted[f] = (char)(kind == 'X');
            if (kind == 'X' && streams[k].b0 == 126) {
                pack_tone(bits[f], 126, 32, 180);
            }
        }
        char what[64];
        snprintf(what, sizeof(what), "%s, X at b0 %d", streams[k].kinds, streams[k].b0);
        check_verdict_stream((const char (*)[49])bits, untrusted, n, what);
    }
    /* The case the twin comparison rests on: a frame of 56 harmonics decoded
     * after a model of 9 writes prev_mp's slots 10 to 56 (and slot 0). */
    {
        char lead[49], wide[49];
        mbe_parms cur, prev, enh;
        float out[160];
        make_voice(voice);
        memcpy(lead, voice[0], sizeof(lead));
        put_b0(lead, 0);
        memcpy(wide, voice[1], sizeof(wide));
        put_b0(wide, 123);
        mbe_initMbeParms(&cur, &prev, &enh);
        for (int f = 0; f < 3; ++f) {
            mbe_process_result r;
            make_result(&r, 0);
            assert_status(mbe_processAmbe2400Dataf(out, &r, lead, &cur, &prev, &enh), 0);
        }
        assert(prev.L == 9);
        mbe_parms decoded = cur, written = prev;
        assert_status(mbe_decodeAmbe2400Parms(wide, &decoded, &written), 0);
        assert(decoded.L == 56);
        int moved = 0;
        for (int l = 10; l <= 56; ++l) {
            uint32_t a, b;
            memcpy(&a, &written.log2Ml[l], sizeof(a));
            memcpy(&b, &prev.log2Ml[l], sizeof(b));
            moved |= a != b;
        }
        assert(moved);
    }
    puts("untrusted frames: the frame after one predicts from the last good frame");
}

/*
 * A state that holds a history apart from the repeated model, as the
 * releases from 2.6.3 to 2.6.15 left one after a voice frame with an
 * uncorrectable C0 word (seed_held_history()), short (code 60: 21 harmonics)
 * and long (code 100: 40, whose top bit is bit 24 of the word), still
 * predicts the next good frame from it, with three states and with one: the
 * model that frame commits is, by its bits, the staged decode against the
 * history the word names (prev_mp with the held harmonic count and its
 * log2Ml, no history bits), which differs from the decode against the
 * repeated model; and the frame drops the history bits.
 */
static void
test_seeded_history_predicts_the_next_frame(void) {
    char voice[NVOICE][49];
    make_voice(voice);
    static const int held_b0[2] = {60, 100};
    for (int h = 0; h < 2; ++h) {
        for (int one_state = 0; one_state < 2; ++one_state) {
            char held[49], b125[49];
            mbe_parms cur, prev, enh;
            mbe_parms* last = one_state ? &cur : &enh;
            mbe_process_result r;
            float out[160];
            memcpy(held, voice[4], sizeof(held));
            put_b0(held, held_b0[h]);
            memcpy(b125, voice[4], sizeof(b125));
            put_b0(b125, 125);
            mbe_initMbeParms(&cur, &prev, &enh);
            for (int f = 0; f < 3; ++f) {
                make_result(&r, 0);
                assert_status(mbe_processAmbe2400Dataf(out, &r, voice[f], &cur, &prev, last), 0);
            }
            const mbe_parms cur_before = cur, prev_before = prev;
            make_result(&r, 0);
            assert_status(mbe_processAmbe2400Dataf(out, &r, b125, &cur, &prev, last), 0);
            const mbe_parms unheld_cur = cur, unheld_prev = prev;
            const int count = seed_held_history(held, &cur_before, &prev_before, &cur, &prev, last);
            const int word = prev.Vl[0];
            assert((word & MBE_AMBE2400_HISTORY_HELD) != 0);
            assert(((word >> MBE_AMBE2400_HISTORY_L_SHIFT) & 0x3F) == count);
            assert(((word & MBE_AMBE2400_HISTORY_LONG) != 0) == (h == 1));
            assert(count == (h == 1 ? 40 : 21) && prev.L != count);
            /* The rule, stated on plain states: predict from the held log2Ml
             * at the held count. */
            mbe_parms want = cur, from = prev, plain = unheld_cur, plain_from = unheld_prev;
            from.L = count;
            from.Vl[0] = 0;
            assert_status(mbe_decodeAmbe2400Parms(voice[5], &want, &from), 0);
            assert_status(mbe_decodeAmbe2400Parms(voice[5], &plain, &plain_from), 0);
            make_result(&r, 0);
            assert_status(mbe_processAmbe2400Dataf(out, &r, voice[5], &cur, &prev, last), 0);
            assert(prev.L == want.L && (prev.Vl[0] & MBE_AMBE2400_HISTORY_BITS) == 0);
            assert_same_pcm(&prev.w0, &want.w0, 1, "the pitch after a held history");
            assert(memcmp(&prev.Vl[1], &want.Vl[1], sizeof(int) * (size_t)want.L) == 0);
            assert_same_pcm(&prev.log2Ml[1], &want.log2Ml[1], (size_t)want.L, "the prediction from a held history");
            assert_same_pcm(&prev.Ml[1], &want.Ml[1], (size_t)want.L, "the amplitudes from a held history");
            int differs = 0;
            for (int l = 1; l <= want.L; ++l) {
                uint32_t a, b;
                memcpy(&a, &want.log2Ml[l], sizeof(a));
                memcpy(&b, &plain.log2Ml[l], sizeof(b));
                differs |= a != b;
            }
            assert(differs);
        }
    }
    puts("held history: a state that holds one, short or long, predicts the next frame from it");
}

int
main(void) {
    test_voicing_bands();
    test_classes();
    test_null_frame_is_voice();
    test_b0_124_silence_frame();
    test_lost_plays_as_repeat();
    test_foreign_marks_in_history();
    test_untrusted_frames_commit_nothing();
    test_held_history_plays_the_repeated_model();
    test_mixed_repeat_count();
    test_frame_apis_agree();
    test_zero_volume_tone();
    test_tone_ends_repeat_run();
    test_tone_muted_by_error_rate();
    test_one_state_as_current_and_last();
    test_one_state_held_history();
    test_tone_transitions();
    test_noise_overlap_across_a_tone();
    test_tone_transitions_after_mute();
    test_repeat_limit_mute();
    test_repeat_limit_mute_holds();
    test_error_rate_mute_level();
    test_repeat_limit_under_error_mute();
    test_error_level_mute_on_frames();
    test_repeat_limit_noise_continuity();
    test_tone_frames_hold_noise_generator();
    test_resume_after_repeat_limit();
    test_resume_after_the_other_rendering();
    test_resume_guards();
    test_resume_edge_frames();
    test_all_ones_frame();
    test_loud_held_frame_plays();
    test_c0_uncorrectable_detection();
    test_c0_uncorrectable_plays_lost();
    test_c0_uncorrectable_history_kept();
    test_c0_uncorrectable_history_entry_points();
    test_untrusted_frame_predicts_from_last_good();
    test_seeded_history_predicts_the_next_frame();
    test_corrected_errors_play();
    test_hard_tone_with_corrections();
    test_lost_after_tone();
    test_lost_after_dual_tone();
    test_tone_volume_step();
    test_tone_played_frequencies();
    test_invalid_held_tone();
    test_null_frame_hold_conditions();
    test_null_frame_holds_the_frame_before();
    test_null_frame_is_the_held_synthesis();
    test_null_frame_keeps_the_train_it_played();
    test_null_frame_unheld_cases();
    test_no_rate33_silence_mean();
    test_null_frame_held_cases();
    test_null_frame_hold_by_decision();
    test_null_frame_bits_in_the_state();
    test_null_frame_after_tone_and_mute_conditions();
    test_null_frame_after_tone();
    test_null_frame_after_repeat_limit();
    test_null_frame_after_repeat_limit_successors();
    test_dstar_smoothing_voices_no_band();
    return 0;
}
