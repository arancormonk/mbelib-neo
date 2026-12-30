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
 * @brief D-STAR: the word a held tone leaves in prev_mp, and what ends it.
 *
 * D-STAR keeps a tone it plays in prev_mp's Vl[0] (the index, the volume and
 * the held bit), and the first voice frame after it fades that tone out over
 * its first 80 samples. These tests pin what ends the held tone when another
 * codec's frame runs on the same states (a rate-33 frame ends it, and leaves
 * every other word it finds there as it was), and what a model the AMBE
 * encoders and staged decoders return carries into prev_mp when the caller
 * commits it (no word: the tone is over); the fixed start words every D-STAR
 * tone index starts its oscillators from; and the first voice frame after a
 * tone, which continues the tone's train from the phase of the oscillators
 * the fading tail plays (dstar_tone_train_oracle.h, oracle_exit()), or plays
 * as any voice frame where it does not.
 */

#include <assert.h>
#include <fenv.h>
#include <float.h>
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
/* __GLIBC__, on a C library that has the header (glibc's own place for it). */
#if defined(__has_include)
#if __has_include(<features.h>)
#include <features.h>
#endif
#endif

#include "ambe2400_held_history.h"
#include "ambe3600x2400_internal.h"
#include "dstar_tone_train_oracle.h"
#include "imbe4400_internal.h"
#include "mbe_adaptive.h"
#include "mbe_low_band.h"
#include "mbe_subframe.h"
#include "mbe_tone.h"
#include "mbelib-neo/mbelib.h"
#include "running_extrema.h"

struct triple {
    mbe_parms cur, prev, enh;
};

static void
assert_status(int got, int want) {
    assert(got == want);
}

static void
put_b0(char d[49], int b0) {
    for (int i = 0; i < 6; ++i) {
        d[i] = (char)((b0 >> (6 - i)) & 1);
    }
    d[48] = (char)(b0 & 1);
}

static void
put_b1(char d[49], int b1) {
    for (int i = 0; i < 4; ++i) {
        d[38 + i] = (char)((b1 >> (3 - i)) & 1);
    }
}

static void
put_b2(char d[49], int b2) {
    static const int bits[6] = {6, 7, 8, 9, 42, 43};
    for (int i = 0; i < 6; ++i) {
        d[bits[i]] = (char)((b2 >> (5 - i)) & 1);
    }
}

/* A D-STAR voice frame of pitch code b0 and voicing b1, its envelope bits
 * varied by `seed`. */
static void
pack_voice(char d[49], int b0, int b1, int seed) {
    memset(d, 0, 49);
    put_b0(d, b0);
    put_b2(d, 36 + (seed % 9));
    for (int i = 18; i < 38; ++i) {
        d[i] = (char)(((i * 5) + seed) % 3 == 0);
    }
    put_b1(d, b1);
}

static void
pack_tone(char d[49], int index, int volume) {
    memset(d, 0, 49);
    put_b0(d, 126);
    mbe_ambe2400_set_tone_index(d, index);
    mbe_tone_dstar_set_volume(d, volume);
}

/* Rate 33's frames as 49 parameter bits: a tone frame of ID `id` (u0's first
 * six bits all ones, the tone's amplitude, the ID), and an erasure. */
static void
pack_r33_tone(char d[49], int id) {
    memset(d, 0, 49);
    for (int i = 0; i < 6; ++i) {
        d[i] = 1;
    }
    d[6] = 1;
    for (int i = 0; i < 8; ++i) {
        d[12 + i] = (char)((id >> (7 - i)) & 1);
    }
}

static void
pack_r33_erasure(char d[49]) {
    memset(d, 1, 49);
}

/* Quantizer values b0..b8 of a rate-33 frame packed MSB first into its 49
 * parameter bits (TIA-102.BABA-1 Table 15's positions). */
static void
pack_r33(char d[49], const int b[9]) {
    static const int b0_bits[] = {0, 1, 2, 3, 37, 38, 39};
    static const int b1_bits[] = {4, 5, 6, 7, 35};
    static const int b2_bits[] = {8, 9, 10, 11, 36};
    static const int b3_bits[] = {12, 13, 14, 15, 16, 17, 18, 19, 40};
    static const int b4_bits[] = {20, 21, 22, 23, 41, 42, 43};
    static const int b5_bits[] = {24, 25, 26, 27, 44};
    static const int b6_bits[] = {28, 29, 30, 45};
    static const int b7_bits[] = {31, 32, 33, 46};
    static const int b8_bits[] = {34, 47, 48};
    static const int* const bits[9] = {b0_bits, b1_bits, b2_bits, b3_bits, b4_bits, b5_bits, b6_bits, b7_bits, b8_bits};
    static const int counts[9] = {7, 5, 5, 9, 7, 5, 4, 4, 3};
    memset(d, 0, 49);
    for (int q = 0; q < 9; ++q) {
        for (int i = 0; i < counts[q]; ++i) {
            d[bits[q][i]] = (char)((b[q] >> (counts[q] - 1 - i)) & 1);
        }
    }
}

/* A D-STAR frame through the processing path, with `flags` beside
 * MBE_PROCESS_FLAG_C0_VALID; returns the result's flags. */
static unsigned
dstar_flagged(float out[160], const char d[49], struct triple* t, unsigned flags) {
    mbe_process_result r;
    mbe_initProcessResult(&r);
    r.flags = MBE_PROCESS_FLAG_C0_VALID | flags;
    assert_status(mbe_processAmbe2400Dataf(out, &r, d, &t->cur, &t->prev, &t->enh), 0);
    return r.flags;
}

static void
dstar(float out[160], const char d[49], struct triple* t) {
    (void)dstar_flagged(out, d, t, 0u);
}

static unsigned
r33(float out[160], const char d[49], struct triple* t) {
    mbe_process_result r;
    mbe_initProcessResult(&r);
    const int rc = mbe_processAmbe2450Dataf(out, &r, d, &t->cur, &t->prev, &t->enh);
    assert(rc >= 0);
    (void)rc;
    return r.flags;
}

/* A rate-33 silence frame: b0 124 and V/UV row 17 (a silence row), the other
 * fields 0 (TIA-102.BABA-1 Table 15's positions of b0 and b1). */
static void
pack_r33_silence(char d[49]) {
    static const int b0_bits[7] = {0, 1, 2, 3, 37, 38, 39}, b1_bits[5] = {4, 5, 6, 7, 35};
    memset(d, 0, 49);
    for (int i = 0; i < 7; ++i) {
        d[b0_bits[i]] = (char)((124 >> (6 - i)) & 1);
    }
    for (int i = 0; i < 5; ++i) {
        d[b1_bits[i]] = (char)((17 >> (4 - i)) & 1);
    }
}

/* Whether this build plays tones, as configured: a build without them
 * (NOTONES) gets MBELIB_TEST_NOTONES. */
static int
tones_played(void) {
#ifdef MBELIB_TEST_NOTONES
    return 0;
#else
    return 1;
#endif
}

/* Whether two floats are the same by their bits (copied to integers, not
 * compared as floats). */
static int
same_float(const float* a, const float* b) {
    uint32_t x, y;
    memcpy(&x, a, sizeof(x));
    memcpy(&y, b, sizeof(y));
    return x == y;
}

/* Every sample of two frames finite, told by their bit patterns (an infinity
 * or a NaN matches its own copy by its bits, a NaN fails no comparison as a
 * float, and fast-math builds may fold isfinite() away): a sample that is not
 * fails. */
static void
assert_finite_pcm(const float* got, const float* want, size_t n) {
    for (size_t i = 0; i < n; ++i) {
        uint32_t got_bits, want_bits;
        memcpy(&got_bits, &got[i], sizeof(got_bits));
        memcpy(&want_bits, &want[i], sizeof(want_bits));
        if ((got_bits & 0x7F800000u) == 0x7F800000u || (want_bits & 0x7F800000u) == 0x7F800000u) {
            printf("sample %zu is not finite (bits 0x%08x vs 0x%08x)\n", i, (unsigned)got_bits, (unsigned)want_bits);
            assert(0);
        }
    }
}

/* Two runs of state words the same by their bits, whatever the bits hold
 * (state words are compared as stored, not as samples). */
static int
same_words(const float* a, const float* b, size_t n) {
    for (size_t i = 0; i < n; ++i) {
        if (!same_float(&a[i], &b[i])) {
            return 0;
        }
    }
    return 1;
}

/* Two frames of samples the same by their bits, every sample of both finite
 * (assert_finite_pcm()). */
static int
same_pcm(const float* a, const float* b, size_t n) {
    assert_finite_pcm(a, b, n);
    return same_words(a, b, n);
}

/* Whole parameter sets equal, field by field (floats by their bits; no
 * padding bytes compared). */
static int
same_state(const mbe_parms* a, const mbe_parms* b) {
    int same = a->L == b->L && a->K == b->K && a->swn == b->swn && a->tonePhase == b->tonePhase
               && a->amplitudeThreshold == b->amplitudeThreshold && a->errorCountTotal == b->errorCountTotal
               && a->errorCount4 == b->errorCount4 && a->repeatCount == b->repeatCount;
    for (int l = 0; l < 57; ++l) {
        same = same && a->Vl[l] == b->Vl[l];
    }
    const float* fa[] = {&a->w0, &a->gamma, &a->localEnergy, &a->errorRate, &a->mutingThreshold, &a->noiseSeed};
    const float* fb[] = {&b->w0, &b->gamma, &b->localEnergy, &b->errorRate, &b->mutingThreshold, &b->noiseSeed};
    for (size_t i = 0; i < sizeof(fa) / sizeof(fa[0]); ++i) {
        same = same && same_float(fa[i], fb[i]);
    }
    return same && same_words(a->Ml, b->Ml, 57) && same_words(a->log2Ml, b->log2Ml, 57)
           && same_words(a->PHIl, b->PHIl, 57) && same_words(a->PSIl, b->PSIl, 57)
           && same_words(a->previousUw, b->previousUw, 256) && same_words(a->noiseOverlap, b->noiseOverlap, 96);
}

/* Four voiced D-STAR frames (b0 51, b1 15), then `count` frames of tone
 * `index`, from reset. */
static void
tone_after_voice(struct triple* t, int index, int count) {
    char d[49];
    float out[160];
    mbe_initMbeParms(&t->cur, &t->prev, &t->enh);
    for (int f = 0; f < 4; ++f) {
        pack_voice(d, 51, 15, f);
        dstar(out, d, t);
    }
    pack_tone(d, index, 180);
    for (int f = 0; f < count; ++f) {
        dstar(out, d, t);
    }
}

/* A rate-33 frame between a D-STAR tone and what follows ends the held tone:
 * the stream plays as the same stream with prev_mp's word cleared after the
 * rate-33 frame (a tone after voice holds no mute or history bits), whether
 * D-STAR's voice follows or its tone again. */
static void
test_rate33_frame_ends_a_held_tone(void) {
    static const char* const between[2] = {"a rate-33 tone frame", "a rate-33 erasure"};
    for (int kind = 0; kind < 2; ++kind) {
        for (int next_tone = 0; next_tone < 2; ++next_tone) {
            char r33_d[49], d[49];
            if (kind == 0) {
                pack_r33_tone(r33_d, 70);
            } else {
                pack_r33_erasure(r33_d);
            }
            struct triple got, want;
            float out_got[160], out_want[160];
            tone_after_voice(&got, 32, 4);
            want = got;
            const unsigned flags = r33(out_got, r33_d, &got);
            assert((flags & ((kind == 0) ? MBE_PROCESS_FLAG_TONE : MBE_PROCESS_FLAG_ERASURE)) != 0u);
            (void)r33(out_want, r33_d, &want);
            assert(same_pcm(out_got, out_want, 160));
            assert(got.prev.Vl[0] == 0);
            want.prev.Vl[0] = 0;
            for (int f = 0; f < 3; ++f) {
                if (next_tone && f < 2) {
                    pack_tone(d, 32, 180);
                } else {
                    pack_voice(d, 51, 15, 4 + f);
                }
                dstar(out_got, d, &got);
                dstar(out_want, d, &want);
                if (!same_pcm(out_got, out_want, 160)) {
                    printf("%s, then D-STAR %s: frame %d differs from the cleared word's\n", between[kind],
                           next_tone ? "tone" : "voice", f);
                    assert(0);
                }
            }
        }
    }
    puts("tone exit: a rate-33 frame clears the word of a D-STAR tone it follows");
}

/* The rate-33 frames that leave prev_mp's model as it stands: a tone, an
 * erasure and a silence frame. */
static void
pack_r33_kind(char d[49], int kind) {
    if (kind == 0) {
        pack_r33_tone(d, 70);
    } else if (kind == 1) {
        pack_r33_erasure(d);
    } else {
        pack_r33_silence(d);
    }
}

/* The D-STAR model the voice frame `d` decodes on a copy of `t` (the staged
 * decode, which predicts from prev_mp's history as the processing path does). */
static void
staged_model(mbe_parms* out, const char d[49], const struct triple* t) {
    mbe_parms c = t->cur, p = t->prev;
    assert_status(mbe_decodeAmbe2400Parms(d, &c, &p), 0);
    *out = c;
}

/*
 * Every other word a rate-33 frame meets in prev_mp's Vl[0] it leaves as it
 * was, but for a held D-STAR tone's bits, which it clears where D-STAR's own
 * test takes the word for a held tone and bit 24 (the flag of P25's tone
 * words) is clear: a held D-STAR prediction history, as the releases from
 * 2.6.3 to 2.6.15 left one after a frame with an uncorrectable C0 word
 * (seed_held_history(); its harmonic count, which describes prev_mp's log2Ml:
 * code 40, then code 100 uncorrectable, so prev_mp repeats code 40's model
 * and holds code 100's 40 amplitudes), with a tone held over a history
 * of fewer than 32 harmonics (code 60's: the history stays, the tone goes)
 * and over code 100's (the documented limit: its harmonic count's top bit is
 * bit 24, and the word stays), the error level's mute (alone and with a held
 * tone: the mute stays), a P25 tone model committed by P25's staged decode
 * (b0 189, odd, whose bits a D-STAR reader takes for tone 10: P25's word, as
 * P25 wrote it), and two words with the held bit and an index D-STAR does not
 * play (rate 33's word after its tone ID 160, its model moved into prev_mp,
 * and index 255 in a caller's state). After each, the next D-STAR voice frame
 * (code 75) predicts from the amplitudes and harmonic count the history
 * names, as on the states before the rate-33 frame.
 */
enum held_word {
    WORD_HISTORY,
    WORD_HISTORY_TONE,
    WORD_LONG_HISTORY_TONE,
    WORD_MUTED,
    WORD_MUTED_TONE,
    WORD_P25,
    WORD_R33_TONE,
    WORD_UNPLAYED_INDEX,
    WORDS
};

static const char* const word_names[WORDS] = {
    "a held history",
    "a tone over a held history",
    "a tone over a held history of 32 or more harmonics",
    "the error level's mute",
    "a tone the error level muted",
    "a committed P25 tone model",
    "rate 33's word after its tone ID 160",
    "a held index D-STAR does not play",
};

/* The P25 tone word of the model reach_word() commits (b0 189, l2 19, l1 10). */
#define P25_TONE_WORD ((1 << 24) | (189 << 16) | (19 << 8) | 10)

static void
reach_word(struct triple* t, enum held_word w) {
    char d[49];
    float out[160];
    mbe_initMbeParms(&t->cur, &t->prev, &t->enh);
    for (int f = 0; f < 4; ++f) {
        pack_voice(d, (w == WORD_P25) ? 51 : 40, 15, f);
        dstar(out, d, t);
    }
    if (w == WORD_HISTORY || w == WORD_HISTORY_TONE || w == WORD_LONG_HISTORY_TONE) {
        const mbe_parms cur_before = t->cur, prev_before = t->prev;
        pack_voice(d, (w == WORD_HISTORY_TONE) ? 60 : 100, 15, 4);
        (void)dstar_flagged(out, d, t, MBE_PROCESS_FLAG_C0_UNCORRECTABLE);
        (void)seed_held_history(d, &cur_before, &prev_before, &t->cur, &t->prev, &t->enh);
    }
    if (w == WORD_MUTED || w == WORD_MUTED_TONE) {
        if (w == WORD_MUTED) {
            pack_voice(d, 40, 15, 4);
        } else {
            pack_tone(d, 32, 180);
        }
        t->prev.PSIl[0] = 600.0f;
        mbe_setThreadRngSeed(47);
        const unsigned flags = dstar_flagged(out, d, t, 0u);
        assert((flags & MBE_PROCESS_FLAG_MUTE) != 0u);
        (void)flags;
        t->prev.PSIl[0] = 0.0f;
    }
    if (w == WORD_HISTORY_TONE || w == WORD_LONG_HISTORY_TONE) {
        pack_tone(d, 32, 180);
        for (int f = 0; f < 2; ++f) {
            dstar(out, d, t);
        }
    }
    if (w == WORD_P25) {
        char imbe_d[88];
        float logm[57];
        for (int l = 0; l < 57; ++l) {
            logm[l] = (l == 10 || l == 19) ? 11.0f : 2.0f;
        }
        const unsigned char bands[12] = {0, 0, 1, 1, 1, 1, 1, 1, 0, 0, 1, 0};
        for (int k = 0; k < 2; ++k) {
            mbe_imbe4400_quantize_amplitudes(189, bands, logm, &t->prev, 0, imbe_d);
            const int rc = mbe_decodeImbe4400Parms(imbe_d, &t->cur, &t->prev);
            assert(rc == 0);
            (void)rc;
            mbe_moveMbeParms(&t->cur, &t->prev);
        }
    }
    if (w == WORD_R33_TONE) {
        pack_r33_tone(d, 160);
        (void)r33(out, d, t);
        mbe_moveMbeParms(&t->enh, &t->prev);
    }
    if (w == WORD_UNPLAYED_INDEX) {
        t->prev.Vl[0] = MBE_AMBE2400_TONE_HELD | (0x45 << 8) | 0xFF;
    }
}

static void
test_rate33_frame_keeps_other_words(void) {
    for (int w = 0; w < WORDS; ++w) {
        for (int kind = 0; kind < 3; ++kind) {
            struct triple t;
            reach_word(&t, (enum held_word)w);
            const int before = t.prev.Vl[0];
            const int history = before & MBE_AMBE2400_HISTORY_BITS, muted = before & MBE_AMBE2400_FRAME_MUTED;
            const int tone = before & (MBE_AMBE2400_TONE_HELD | 0xFFFF);
            const int history_l = (history >> MBE_AMBE2400_HISTORY_L_SHIFT) & 0x3F;
            /* Each state reached holds the word it is named for. */
            const int as_named[WORDS] = {
                (history & MBE_AMBE2400_HISTORY_HELD) != 0 && muted == 0 && tone == 0,
                (history & MBE_AMBE2400_HISTORY_HELD) != 0 && history_l < 32 && muted == 0 && (tone & 0xFF) == 32,
                (history & MBE_AMBE2400_HISTORY_HELD) != 0 && history_l >= 32 && muted == 0 && (tone & 0xFF) == 32,
                history == 0 && muted != 0 && tone == 0,
                history == 0 && muted != 0 && (tone & 0xFF) == 32,
                before == P25_TONE_WORD,
                before == 0x000340a0,
                before == 0x000145ff,
            };
            if (!as_named[w]) {
                printf("%s: the state reached holds %08x\n", word_names[w], (unsigned)before);
                assert(0);
            }
            const struct triple saved = t;
            char d[49];
            float out[160];
            pack_r33_kind(d, kind);
            const unsigned flags = r33(out, d, &t);
            const unsigned want_flag = (kind == 0)   ? MBE_PROCESS_FLAG_TONE
                                       : (kind == 1) ? MBE_PROCESS_FLAG_ERASURE
                                                     : MBE_PROCESS_FLAG_SILENCE;
            assert((flags & want_flag) != 0u);
            (void)want_flag;
            (void)flags;
            const int ends_tone = (w == WORD_HISTORY_TONE || w == WORD_MUTED_TONE);
            const int want = ends_tone ? (history | muted) : before;
            if (t.prev.Vl[0] != want) {
                printf("%s, rate-33 frame kind %d: prev_mp's word %08x, wanted %08x\n", word_names[w], kind,
                       (unsigned)t.prev.Vl[0], (unsigned)want);
                assert(0);
            }
            if (w == WORD_P25) {
                continue;
            }
            /* The next voice frame predicts from the history the word names:
             * as the staged decode on the states before the rate-33 frame. */
            mbe_parms predicted;
            pack_voice(d, 75, 15, 9);
            staged_model(&predicted, d, &saved);
            dstar(out, d, &t);
            if (t.prev.L != predicted.L || !same_words(&t.prev.log2Ml[1], &predicted.log2Ml[1], (size_t)predicted.L)) {
                printf("%s, rate-33 frame kind %d: the next frame's prediction differs (L %d, wanted %d)\n",
                       word_names[w], kind, t.prev.L, predicted.L);
                assert(0);
            }
        }
    }
    puts("tone exit: a rate-33 frame leaves every other word of prev_mp, a held history among them");
}

#ifdef FE_UPWARD
/* A P25 lost frame: b0 255, no pitch (the eight bits of b0 set). */
static void
pack_p25_lost(char imbe_d[88]) {
    static const int b0_bits[8] = {0, 1, 2, 3, 4, 5, 85, 86};
    memset(imbe_d, 0, 88);
    for (int i = 0; i < 8; ++i) {
        imbe_d[b0_bits[i]] = 1;
    }
}

/* P25's processing of the frame imbe_d on t, its status checked. */
static void
p25(float out[160], const char imbe_d[88], struct triple* t) {
    mbe_process_result r;
    mbe_initProcessResult(&r);
    const int rc = mbe_processImbe4400Dataf(out, &r, imbe_d, &t->cur, &t->prev, &t->enh);
    assert(rc >= 0);
    (void)rc;
}
#endif

/*
 * The decision to leave P25's word is made on its bits alone, so the reader's
 * rounding mode cannot move it: a P25 tone model committed under
 * round-to-nearest (b0 189), then a rate-33 tone frame processed under
 * FE_UPWARD, where the C library defines it and fesetround() sets it. The
 * word stays P25's, and the next P25 lost frame, the mode restored, plays as
 * on the same states with P25's word put back (the word the frame would have
 * cleared, its D-STAR bits gone, plays otherwise).
 */
static void
test_rate33_keeps_p25_word_in_any_rounding(void) {
    int ran = 0;
#ifdef FE_UPWARD
    struct triple t;
    reach_word(&t, WORD_P25);
    assert(t.prev.Vl[0] == P25_TONE_WORD);
    const int saved = fegetround();
    if (fesetround(FE_UPWARD) == 0) {
        char d[49], imbe_d[88];
        float out[160], ref_out[160], cleared_out[160];
        pack_r33_tone(d, 70);
        const unsigned flags = r33(out, d, &t);
        const int restored = fesetround(saved);
        assert(restored == 0 && (flags & MBE_PROCESS_FLAG_TONE) != 0u);
        (void)restored;
        (void)flags;
        if (t.prev.Vl[0] != P25_TONE_WORD) {
            printf("a rate-33 tone under FE_UPWARD: prev_mp's word %08x, wanted %08x\n", (unsigned)t.prev.Vl[0],
                   (unsigned)P25_TONE_WORD);
            assert(0);
        }
        struct triple ref = t, cleared = t;
        ref.prev.Vl[0] = P25_TONE_WORD;
        cleared.prev.Vl[0] = P25_TONE_WORD & ~(MBE_AMBE2400_TONE_HELD | 0xFFFF);
        pack_p25_lost(imbe_d);
        p25(out, imbe_d, &t);
        p25(ref_out, imbe_d, &ref);
        p25(cleared_out, imbe_d, &cleared);
        assert(same_pcm(out, ref_out, 160) && !same_pcm(ref_out, cleared_out, 160));
        ran = 1;
    }
#endif
    printf("tone exit: a rate-33 frame leaves P25's word in every rounding mode set (%s)\n",
           ran ? "FE_UPWARD run" : "no directed mode settable");
}

/* A rate-33 call the entry point rejects for aliased states writes nothing:
 * the D-STAR word it found stays. */
static void
test_rejected_rate33_call_keeps_the_states(void) {
    for (int arrangement = 0; arrangement < 4; ++arrangement) {
        struct triple t;
        tone_after_voice(&t, 32, 2);
        mbe_parms before[3] = {t.cur, t.prev, t.enh};
        mbe_parms *cur = &t.cur, *prev = &t.prev, *enh = &t.enh;
        if (arrangement == 0) {
            prev = cur;
        } else if (arrangement == 1) {
            enh = cur;
        } else if (arrangement == 2) {
            enh = prev;
        } else {
            prev = cur;
            enh = cur;
        }
        char d[49];
        float out[160];
        pack_r33_tone(d, 70);
        mbe_process_result r;
        mbe_initProcessResult(&r);
        assert_status(mbe_processAmbe2450Dataf(out, &r, d, cur, prev, enh), MBE_STATUS_INVALID_ARGUMENT);
        assert(same_state(&before[0], &t.cur) && same_state(&before[1], &t.prev) && same_state(&before[2], &t.enh));
    }
    puts("tone exit: an aliased rate-33 call leaves the states as they were");
}

/* The producers of a model on (cur_mp, prev_mp) other than the processing
 * paths: both AMBE encoders (on silent input) and the staged D-STAR and
 * rate-33 decodes (a voice frame; rate 33's silence frame too). */
enum producer { ENC_DSTAR, ENC_R33, DEC_DSTAR, DEC_R33, DEC_R33_SILENCE, PRODUCERS };

static const char* const producer_names[PRODUCERS] = {
    "the D-STAR encoder",
    "the rate-33 encoder",
    "the staged D-STAR decode",
    "the staged rate-33 decode",
    "the staged rate-33 decode of a silence frame",
};

static void
produce(enum producer p, mbe_parms* cur, mbe_parms* prev) {
    static const int r33_voice[9] = {60, 5, 20, 200, 90, 17, 11, 3, 6};
    static const int r33_silence[9] = {124, 17, 0, 40, 70, 9, 6, 5, 3};
    const float silent[160] = {0.0f};
    char d[49];
    if (p == ENC_DSTAR) {
        mbe_ambe2400_encoder* enc = mbe_ambe2400EncoderAlloc();
        assert(enc != NULL);
        assert_status(mbe_encodeAmbe2400Parms(enc, silent, d, cur, prev), 0);
        mbe_ambe2400EncoderFree(enc);
    } else if (p == ENC_R33) {
        mbe_ambe2450_encoder* enc = mbe_ambe2450EncoderAlloc();
        assert(enc != NULL);
        assert_status(mbe_encodeAmbe2450Parms(enc, silent, d, cur, prev), 0);
        mbe_ambe2450EncoderFree(enc);
    } else if (p == DEC_DSTAR) {
        pack_voice(d, 51, 15, 9);
        assert_status(mbe_decodeAmbe2400Parms(d, cur, prev), 0);
    } else {
        pack_r33(d, (p == DEC_R33) ? r33_voice : r33_silence);
        assert_status(mbe_decodeAmbe2450Parms(d, cur, prev), MBE_AMBE2450_FRAME_VOICE);
    }
}

/* After a D-STAR tone, each producer's model on (cur_mp, prev_mp) carries no
 * word and leaves prev_mp's held tone as it was. Committed (mbe_moveMbeParms()
 * into prev_mp), the next D-STAR voice frame plays as with prev_mp's word
 * cleared; not committed, prev_mp still holds the tone, and the voice frame
 * fades it out over its first 80 samples (a build without tones fades the
 * voice in from its silent tail alike), there alone different from the
 * cleared word's. Tone 20's components are even harmonics of its fundamental
 * (2), so the voice frame's train starts as after any frame. */
static void
test_produced_models_carry_no_word(void) {
    for (int p = 0; p < PRODUCERS; ++p) {
        for (int commit = 0; commit < 2; ++commit) {
            struct triple got, want;
            tone_after_voice(&got, 20, 3);
            const int held = got.prev.Vl[0];
            assert((held & MBE_AMBE2400_TONE_HELD) != 0 && (held & 0xFF) == 20);
            produce((enum producer)p, &got.cur, &got.prev);
            if (got.cur.Vl[0] != 0 || got.prev.Vl[0] != held) {
                printf("%s: cur_mp's word %08x, prev_mp's %08x (was %08x)\n", producer_names[p],
                       (unsigned)got.cur.Vl[0], (unsigned)got.prev.Vl[0], (unsigned)held);
                assert(0);
            }
            if (commit) {
                mbe_moveMbeParms(&got.cur, &got.prev);
            }
            want = got;
            want.prev.Vl[0] = 0;
            char d[49];
            float out_got[160], out_want[160];
            pack_voice(d, 51, 15, 7);
            dstar(out_got, d, &got);
            dstar(out_want, d, &want);
            assert_finite_pcm(out_got, out_want, 160);
            int first = 160, last = -1;
            for (int n = 0; n < 160; ++n) {
                if (!same_float(&out_got[n], &out_want[n])) {
                    first = (n < first) ? n : first;
                    last = n;
                }
            }
            const int as_wanted = commit ? (last < 0) : (first == 0 && last == 79);
            if (!as_wanted) {
                printf("%s, %s: the voice differs from the cleared word's at samples %d..%d\n", producer_names[p],
                       commit ? "committed" : "not committed", first, last);
                assert(0);
            }
        }
    }
    puts("tone exit: the encoders' and staged decodes' models carry no held tone into prev_mp");
}

/* The start words of index i as mbe_startToneDstar() writes them: swn's
 * bits and tonePhase. Returns 0 for an index with no tone, and in a build
 * without tones for every index, which leave the words as they were. */
static int
start_words(int index, uint32_t* first, uint32_t* second) {
    mbe_parms mp;
    memset(&mp, 0, sizeof(mp));
    const uint32_t sentinel = 0xA5A5A5A5u;
    memcpy(&mp.swn, &sentinel, sizeof(sentinel));
    mp.tonePhase = sentinel;
    mbe_startToneDstar(&mp, index);
    memcpy(first, &mp.swn, sizeof(*first));
    *second = mp.tonePhase;
    unsigned a, b;
    if (!mbe_tone_dstar_played_steps(index, &a, &b) || !tones_played()) {
        /* No tone, or a build without tones: the words are as they were. */
        assert(*first == sentinel && *second == sentinel);
        return 0;
    }
    return 1;
}

/* An FNV-1a hash over each index with a tone and its two start words, and
 * the count of such indices. */
static uint64_t
start_words_hash(int* count) {
    uint64_t hash = UINT64_C(0xcbf29ce484222325);
    *count = 0;
    for (int index = 0; index < 256; ++index) {
        uint32_t first, second;
        if (!start_words(index, &first, &second)) {
            continue;
        }
        const uint32_t words[3] = {(uint32_t)index, first, second};
        for (int w = 0; w < 3; ++w) {
            for (int k = 0; k < 4; ++k) {
                hash ^= (words[w] >> (8 * k)) & 0xFFu;
                hash *= UINT64_C(0x100000001b3);
            }
        }
        ++*count;
    }
    return hash;
}

#define START_WORDS_HASH UINT64_C(0xec2cf5efbe101573)

/* Whether start_words() gives index `index` the two words (want1, want2). */
static int
start_words_are(int index, uint32_t want1, uint32_t want2) {
    uint32_t first, second;
    const int played = start_words(index, &first, &second);
    return played && first == want1 && second == want2;
}

/* The directed rounding modes this C library defines (<fenv.h> may define
 * none of them); each is used only where fesetround() sets it. */
static const int directed_modes[] = {
#ifdef FE_UPWARD
    FE_UPWARD,
#endif
#ifdef FE_DOWNWARD
    FE_DOWNWARD,
#endif
#ifdef FE_TOWARDZERO
    FE_TOWARDZERO,
#endif
    -1,
};

/* The start words are fixed (the table in mbelib.c): every build writes the
 * same, pinned here by their hash and a few words written out, and under each
 * directed rounding mode the C library defines and fesetround() sets (the
 * float computation they were written from moves under each). */
static void
test_start_words_pinned(void) {
    int count;
    const uint64_t hash = start_words_hash(&count);
    if (!tones_played()) {
        /* A build without tones writes no start (mbe_startToneDstar()). */
        assert(count == 0);
        puts("tone exit: no start words in a build without tones");
        return;
    }
    assert(count == 138);
    const int written_out = start_words_are(5, 0x53f47428u, 0u) && start_words_are(32, 0x66202eaau, 0u)
                            && start_words_are(130, 0xb74baa98u, 0xf3e5d957u)
                            && start_words_are(147, 0x81eef25fu, 0xd32e371eu);
    assert(written_out);
    (void)written_out;
    if (hash != START_WORDS_HASH) {
        printf("start words: hash %016llx\n", (unsigned long long)hash);
        assert(0);
    }
    const int saved = fegetround();
    int modes_run = 0;
    for (size_t m = 0; directed_modes[m] != -1; ++m) {
        if (fesetround(directed_modes[m]) != 0) {
            continue;
        }
        const uint64_t moved = start_words_hash(&count);
        const int restored = fesetround(saved);
        assert(restored == 0 && moved == START_WORDS_HASH && count == 138);
        (void)restored;
        ++modes_run;
    }
    printf("tone exit: the start words are pinned, under round-to-nearest and %d directed mode(s)\n", modes_run);
}

/* The start words agree with the float computation they were written from
 * (mbe_startTone()'s tone_start_phase(): the phase of DVSI's high-pass at the
 * component, the steps to sample 0 taken off), computed here as it was. It
 * is expected to agree only where that computation was made: under
 * round-to-nearest, float expressions evaluated in their own type
 * (FLT_EVAL_METHOD 0), no contraction (Debug), the library without fast-math,
 * and glibc's atan and atan2. Elsewhere it says so and checks nothing. */
static void
test_start_words_match_the_float_start(void) {
    const char* skipped = NULL;
#if !defined(FLT_EVAL_METHOD) || FLT_EVAL_METHOD != 0
    skipped = "float expressions are evaluated wider than their type";
#endif
#if !defined(MBELIB_TEST_FP_CONTRACT_OFF)
    skipped = (skipped != NULL) ? skipped : "the build may contract float expressions";
#endif
#ifdef MBELIB_TEST_LIBRARY_FAST_MATH
    skipped = (skipped != NULL) ? skipped : "the library is built with fast-math";
#endif
#ifndef __GLIBC__
    skipped = (skipped != NULL) ? skipped : "not glibc's libm";
#endif
    if (skipped == NULL && fegetround() != FE_TONEAREST) {
        skipped = "the rounding mode is not round-to-nearest";
    }
    if (skipped == NULL && !tones_played()) {
        skipped = "a build without tones";
    }
    if (skipped != NULL) {
        printf("tone exit: start words against the float start: skipped (%s)\n", skipped);
        return;
    }
    int differ = 0;
    for (int index = 0; index < 148; ++index) {
        uint32_t first, second;
        unsigned m1, m2;
        if (!start_words(index, &first, &second) || !mbe_tone_dstar_played_steps(index, &m1, &m2)) {
            continue;
        }
        uint32_t want[2] = {0u, 0u};
        const unsigned steps[2] = {m1, (m2 != 0u && m2 != m1) ? m2 : 0u};
        for (int c = 0; c < 2; ++c) {
            if (steps[c] == 0u) {
                continue;
            }
            const uint32_t step = (uint32_t)(steps[c] << (32 - MBE_TONE_GRID_BITS));
            const float hz = (float)((double)steps[c] * (8000.0 / (double)(1u << MBE_TONE_GRID_BITS)));
            const double turn = 0.5 + ((double)mbe_low_band_dvsi_phase(hz) / (2.0 * M_PI));
            const uint32_t offset = (uint32_t)(uint64_t)floor(((turn - floor(turn)) * 4294967296.0) + 0.5);
            want[c] = offset - (step * (uint32_t)(1 + MBE_PULSE_PEAK));
        }
        if (first != want[0] || second != want[1]) {
            printf("index %d: start words %08x %08x, the float start %08x %08x\n", index, (unsigned)first,
                   (unsigned)second, (unsigned)want[0], (unsigned)want[1]);
            ++differ;
        }
    }
    assert(differ == 0);
    puts("tone exit: the start words are the float start under round-to-nearest");
}

/* ---- the first voice frame after a tone ---- */

/* A voice frame staged on copies of a stream's states, as the D-STAR path
 * renders a heard voice frame (the staged decode, the enhancement, the
 * synthesis against the last synthesized frame), its train started at *begin
 * (mbe_synthesizeSpeechAfterTonef()) or, with begin NULL, as any voice frame.
 * *decoded gets the decoded model. */
static void
staged_voice(float out[160], const char d[49], const struct triple* t, const struct mbe_train_start* begin,
             mbe_parms* decoded) {
    mbe_parms c = t->cur, p = t->prev, e = t->enh;
    assert_status(mbe_decodeAmbe2400Parms(d, &c, &p), 0);
    *decoded = c;
    const float rm0 = mbe_spectralAmpEnhanceWithRm0(&c, MBE_HIGH_BAND_GAIN_AMBE2400);
#ifndef MBELIB_TEST_NOTONES
    if (begin != NULL) {
        mbe_synthesizeSpeechAfterTonef(out, &c, &e, rm0, begin);
        return;
    }
#else
    assert(begin == NULL);
#endif
    mbe_synthesizeSpeechWithPreEnhRm0Startf(out, &c, &e, rm0, MBE_MUTE_NOISE_COMFORT, MBE_VOICED_SYNTHESIS_DVSI,
                                            MBE_AMPLITUDE_LIMIT_SPEC, MBE_SYNTHESIS_CONTINUES,
                                            MBE_OUTPUT_LIMITED_FULL_SCALE);
}

/* `voice` faded in under the held tone's tail, as the D-STAR path plays the
 * first voice frame after a tone: the tone from prev_mp's oscillators at
 * full scale, fading out over the first 80 samples, the blend limited again. */
static void
under_tail(float out[160], const float voice[160], const mbe_parms* prev, int index, int volume) {
    float tail[160] = {0.0f};
    mbe_parms tone;
    memset(&tone, 0, sizeof(tone));
    tone.swn = prev->swn;
    tone.tonePhase = prev->tonePhase;
    mbe_renderToneDstarf(tail, &tone, index, volume, MBE_OUTPUT_LIMITED_FULL_SCALE);
    memcpy(out, voice, 160 * sizeof(float));
    for (int n = 0; n < 80; ++n) {
        const float gain = (float)n / 80.0f;
        out[n] = (gain * out[n]) + ((1.0f - gain) * tail[n]);
    }
    mbe_clipFloatBuffer(out, 80, MBE_OUTPUT_LIMITED_FULL_SCALE);
}

/* Samples alike within 1e-5 of the frame's peak (the largest |want| of the
 * n samples, one 160-sample frame; at least 10), every sample of both
 * frames finite (checked: a sample that is not fails): the builds that rearrange
 * float arithmetic (fast-math) render the same frame a few ulps apart, and a
 * sample where the tail and the voice cancel keeps the error of the parts
 * blended, not of its own small value. Returns the count of samples that are
 * not. */
static int
samples_apart(const float* got, const float* want, int n) {
    /* Both frames finite before the peak and the tolerance (an infinity makes
     * both infinite). */
    assert_finite_pcm(got, want, (size_t)n);
    float peak = 10.0f;
    for (int i = 0; i < n; ++i) {
        peak = running_maxf(peak, fabsf(want[i]));
    }
    const float tolerance = 1e-5f * peak;
    int apart = 0;
    for (int i = 0; i < n; ++i) {
        apart += !(fabsf(got[i] - want[i]) <= tolerance);
    }
    return apart;
}

/* The library's reader of a tone's fundamental phase from mp's oscillators
 * (mbe_toneDstarFundamentalPhase()); a build without tones has none and
 * gives none. */
static int
read_x(const mbe_parms* mp, int index, uint32_t* x) {
#ifdef MBELIB_TEST_NOTONES
    (void)mp;
    (void)index;
    *x = 0u;
    return 0;
#else
    return mbe_toneDstarFundamentalPhase(mp, index, x);
#endif
}

/* A stream to the first voice frame after a tone: four voice frames of code
 * `before` (voicing b1), then `frames` frames of tone `index` at `volume`; the
 * exit frame is a voice frame of code `after` (voicing after_b1). `before` -1:
 * no voice frame, the tone straight after the reset; `before` 124: four voice
 * frames of code `after`, then a b0 124 frame (the null model). */
struct exit_case {
    const char* name;
    int before, before_b1, index, volume, frames, after, after_b1;
    int octave; /* the octave step the oracle gives the exit (checked) */
};

/* Run a case to its exit frame; *entry gets the tone's entry (oracle_train()). */
static void
run_to_exit(const struct exit_case* c, struct triple* t, struct train_oracle* entry) {
    char d[49];
    float out[160];
    mbe_initMbeParms(&t->cur, &t->prev, &t->enh);
    for (int f = 0; c->before >= 0 && f < 4; ++f) {
        if (c->before == 124) {
            pack_voice(d, c->after, 15, f);
        } else {
            pack_voice(d, c->before, c->before_b1, f);
        }
        dstar(out, d, t);
    }
    if (c->before == 124) {
        pack_voice(d, 124, 0, 4);
        dstar(out, d, t);
    }
    /* The oracle's start of the tone (the entry), whose fundamental's phase
     * the library's reader gives back from it. */
    mbe_parms start;
    memset(&start, 0, sizeof(start));
    oracle_tone_start(&start, &t->prev, &t->enh, c->index, entry);
    uint32_t x;
    if (read_x(&start, c->index, &x)) {
        assert(x == (entry->continues ? entry->offset : 0u));
    }
    pack_tone(d, c->index, c->volume);
    for (int f = 0; f < c->frames; ++f) {
        dstar(out, d, t);
    }
}

/*
 * A served exit, by the oracle (oracle_exit(), its X from the entry's offset
 * and the tone frames played): the library's reader gives the same X from the
 * oscillators, the frame plays the staged voice from the oracle's start (and
 * none of the pulses the last speech frame stored) under the tail, the
 * train's stored phase at its end is the oracle's, and the frame
 * differs from what it plays as any voice frame (the case tells D1 apart). A
 * build without tones plays it as any voice frame.
 */
static void
check_served_exit(const struct exit_case* c) {
    struct triple t;
    struct train_oracle entry;
    char d[49];
    float plain[160], ordinary[160], got[160];
    mbe_parms decoded;
    run_to_exit(c, &t, &entry);
    pack_voice(d, c->after, c->after_b1, 7);
    staged_voice(plain, d, &t, NULL, &decoded);
    under_tail(ordinary, plain, &t.prev, c->index, c->volume);
#ifdef MBELIB_TEST_NOTONES
    dstar(got, d, &t);
    assert(samples_apart(got, ordinary, 160) == 0);
#else
    float voice[160], want[160];
    struct exit_oracle e;
    uint32_t x = 0;
    oracle_exit(&entry, c->index, c->frames, &t.enh, &decoded, &e);
    const int read = read_x(&t.prev, c->index, &x);
    if (!e.served || !read || x != e.x || e.octave != c->octave) {
        printf("%s: served %d, X read %d %08x, the oracle's %08x, octave %d (wanted %d)\n", c->name, e.served, read,
               (unsigned)x, (unsigned)e.x, e.octave, c->octave);
        assert(0);
    }
    /* The staged voice from the oracle's start, with none of the pulses the
     * last speech frame before the tone stored (the train starts at the
     * tone's phase: they are no part of it). */
    const struct mbe_train_start begin = {e.phase, e.from};
    struct triple no_pulses = t;
    no_pulses.enh.noiseOverlap[0] = 0.0f;
    staged_voice(voice, d, &no_pulses, &begin, &decoded);
    under_tail(want, voice, &t.prev, c->index, c->volume);
    dstar(got, d, &t);
    const int apart = samples_apart(got, want, 160);
    const float* stored = &t.enh.noiseOverlap[MBE_PULSE_PHASE_SLOT];
    const int in_unit = oracle_unit_phase(stored);
    double gap = 1.0;
    if (in_unit) {
        gap = fabs((double)*stored - oracle_exit_end_phase(&e));
        gap = (gap > 0.5) ? 1.0 - gap : gap;
    }
    const int changed = samples_apart(got, ordinary, 160);
    if (apart != 0 || !in_unit || gap > 1.0e-6 || changed == 0) {
        printf("%s: %d samples off the oracle's exit, stored end phase %08x (%s), %.3g off, %d samples changed\n",
               c->name, apart, (unsigned)oracle_bits(stored), in_unit ? "in [0, 1)" : "outside [0, 1)", gap, changed);
        assert(0);
    }
#endif
}

/*
 * T1 to T5: exits the oracle serves, each rule of the decision on its own:
 * a glide, a halving, a halving the 250 Hz limit stops (the voice's pitch over
 * it), doubling with the voice over 250 Hz (no limit on doubling at the exit:
 * tone 8 after code 0, where a uniform limit would differ), the mid-frame
 * pitch of two codes (tone 139 between codes 12 and 17, both orders: it
 * doubles; tone 141 after code 40; tone 14 from code 52 to code 58, which the
 * renderer's excess of the mean halves and the plain mean would not), the
 * last model with no voiced band, its pitch carried (code 64, the plain mean:
 * the exit's own pitch would double), the fresh entry after speech with no
 * voiced band, a single tone the train glides through from code 64 to code 5
 * (tone 15), and two and three tone frames.
 */
static void
test_served_exits(void) {
    static const struct exit_case cases[] = {
        {"tone 70 after code 33", 33, 15, 70, 180, 3, 33, 15, 0},
        {"tone 8 halved at code 80", 80, 15, 8, 180, 2, 80, 15, 1},
        {"tone 14 at code 33: halving stopped at 250 Hz", 33, 15, 14, 180, 2, 33, 15, 0},
        {"tone 8 doubled at code 0", 0, 15, 8, 180, 2, 0, 15, -1},
        {"tone 139 from code 12 to code 17", 12, 15, 139, 180, 2, 17, 15, -1},
        {"tone 139 from code 17 to code 12", 17, 15, 139, 180, 2, 12, 15, -1},
        {"tone 141 after code 40", 40, 15, 141, 200, 3, 40, 15, -1},
        {"tone 70 after speech with no voiced band", 34, 0, 70, 180, 2, 33, 15, 0},
        {"tone 15 from code 64 to code 5", 64, 15, 15, 180, 1, 5, 15, 0},
        {"tone 32, volume 255", 40, 15, 32, 255, 3, 44, 15, 0},
        {"tone 14 from code 52 to code 58: the excess halves", 52, 15, 14, 180, 2, 58, 15, 1},
        {"tone 5 after code 64 with no voiced band, its pitch carried", 64, 0, 5, 180, 2, 25, 15, 0},
        {"tone 70 straight after the reset, then code 33", -1, 0, 70, 180, 3, 33, 15, 0},
        {"tone 70 after a b0 124 frame, then code 33", 124, 0, 70, 180, 3, 33, 15, 0},
    };
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i) {
        check_served_exit(&cases[i]);
    }
    puts(tones_played() ? "tone exit: the first voice frame continues the tone's train, each rule"
                        : "tone exit: a build without tones plays the voice after a tone as any");
}

#ifndef MBELIB_TEST_NOTONES
/* Whether two binary64 values have the same bits. */
static int
same_double_bits(double a, double b) {
    uint64_t x, y;
    memcpy(&x, &a, sizeof(x));
    memcpy(&y, &b, sizeof(y));
    return x == y;
}

/*
 * T4 end to end, on a bracket: tone 134 (DTMF, fundamental 7968 2^-19 cycle
 * per sample) after code 34 with no voiced band, then voiced code 48 (4980 *
 * 8 / 3 = 13280 2^-19 cycle per sample, on the grid). The mid-frame pitch is
 * the voice's own and the tone's fundamental is 3/5 of it exactly: the
 * brackets are strict, so the train glides from X at the tone's rate (the
 * start specified here, oracle_exit_start() with no step, not the oracle's
 * floating-point decision), and the frame differs from the doubled start a
 * decision on rounded pitches would take.
 */
static void
test_exit_on_a_bracket(void) {
    static const struct exit_case c = {"tone 134 at code 48 after no voiced band", 34, 0, 134, 180, 2, 48, 15, 0};
    struct triple t;
    struct train_oracle entry;
    char d[49];
    float plain[160], voice[160], want[160], doubled[160], got[160];
    mbe_parms decoded;
    run_to_exit(&c, &t, &entry);
    pack_voice(d, c.after, c.after_b1, 7);
    staged_voice(plain, d, &t, NULL, &decoded);
    struct exit_oracle e, twice;
    const int parts = oracle_exit_parts(&entry, c.index, c.frames, &t.enh, &decoded, &e);
    const uint64_t tone = (uint64_t)llround(e.tone), mid = (uint64_t)llround(e.mid);
    const int on_bracket = parts && same_double_bits(e.tone, (double)tone) && same_double_bits(e.mid, (double)mid)
                           && same_double_bits(e.mid, e.own) && tone == 7968u && 5u * tone == 3u * mid;
    assert(on_bracket);
    (void)on_bracket;
    uint32_t x = 0;
    const int read = read_x(&t.prev, c.index, &x);
    assert(read && x == e.x);
    (void)read;
    twice = e;
    oracle_exit_start(&e, 0);
    oracle_exit_start(&twice, -1);
    struct triple no_pulses = t;
    no_pulses.enh.noiseOverlap[0] = 0.0f;
    const struct mbe_train_start glide = {e.phase, e.from}, step = {twice.phase, twice.from};
    staged_voice(voice, d, &no_pulses, &glide, &decoded);
    under_tail(want, voice, &t.prev, c.index, c.volume);
    staged_voice(voice, d, &no_pulses, &step, &decoded);
    under_tail(doubled, voice, &t.prev, c.index, c.volume);
    dstar(got, d, &t);
    const float* stored = &t.enh.noiseOverlap[MBE_PULSE_PHASE_SLOT];
    const int in_unit = oracle_unit_phase(stored);
    double gap = 1.0;
    if (in_unit) {
        gap = fabs((double)*stored - oracle_exit_end_phase(&e));
        gap = (gap > 0.5) ? 1.0 - gap : gap;
    }
    const int apart = samples_apart(got, want, 160), from_doubled = samples_apart(got, doubled, 160);
    if (apart != 0 || !in_unit || gap > 1.0e-6 || from_doubled == 0) {
        printf("%s: %d samples off the glide, %d off the doubled start, stored end phase %08x, %.3g off\n", c.name,
               apart, from_doubled, (unsigned)oracle_bits(stored), gap);
        assert(0);
    }
    puts("tone exit: on a bracket exactly (3/5), the train glides");
}

/*
 * T4 at the stored-pitch limits: tone 139 between codes 12 and 17, either
 * order, the excess of the mid-frame mean 6.61e-7 above 0.4 of the tone's
 * fundamental. The last speech model's stored pitch moved 32 ulps down and
 * up, inside the window its code is recognised in, the exit still doubles:
 * the frame plays the doubled start specified here and not the gliding one,
 * each rendered on the same moved model. At 32 ulps up, between codes 12 and
 * 17, the ratio taken from the stored pitches themselves (the renderer's
 * excess mean of the two floats, rounded to float) falls under 0.4, where a
 * decision on it would glide: the decision is the codes' whole numbers.
 */
static void
test_exit_at_the_pitch_limits(void) {
    static const struct exit_case cases[2] = {
        {"tone 139 from code 12 to code 17", 12, 15, 139, 180, 2, 17, 15, -1},
        {"tone 139 from code 17 to code 12", 17, 15, 139, 180, 2, 12, 15, -1},
    };
    int float_glides = 0;
    for (int i = 0; i < 2; ++i) {
        for (int up = 0; up < 2; ++up) {
            const struct exit_case* c = &cases[i];
            struct triple t;
            struct train_oracle entry;
            char d[49];
            float plain[160], voice[160], glided[160], doubled[160], got[160];
            mbe_parms decoded;
            run_to_exit(c, &t, &entry);
            /* 32 ulps from the code's centre, where the window is measured
             * from (a build may decode the code an ulp or two off it). */
            uint32_t bits;
            double centre_rate;
            int centre_grid, centre_L;
            oracle_centre(c->before, &bits, &centre_rate, &centre_grid, &centre_L);
            bits = up ? bits + 32u : bits - 32u;
            memcpy(&t.enh.w0, &bits, sizeof(bits));
            pack_voice(d, c->after, c->after_b1, 7);
            staged_voice(plain, d, &t, NULL, &decoded);
            struct exit_oracle e, twice;
            const int parts = oracle_exit_parts(&entry, c->index, c->frames, &t.enh, &decoded, &e);
            assert(parts);
            (void)parts;
            const double mid = (double)(float)(sqrt((double)t.enh.w0 * (double)decoded.w0) * (1.0 + 5.0e-5));
            const double ratio = (e.tone / 524288.0) / (mid / (2.0 * M_PI));
            float_glides += (ratio <= 0.4);
            twice = e;
            oracle_exit_start(&e, 0);
            oracle_exit_start(&twice, -1);
            struct triple no_pulses = t;
            no_pulses.enh.noiseOverlap[0] = 0.0f;
            const struct mbe_train_start glide = {e.phase, e.from}, step = {twice.phase, twice.from};
            staged_voice(voice, d, &no_pulses, &glide, &decoded);
            under_tail(glided, voice, &t.prev, c->index, c->volume);
            staged_voice(voice, d, &no_pulses, &step, &decoded);
            under_tail(doubled, voice, &t.prev, c->index, c->volume);
            dstar(got, d, &t);
            const int from_doubled = samples_apart(got, doubled, 160), from_glide = samples_apart(got, glided, 160);
            if (from_doubled != 0 || from_glide == 0) {
                printf("%s, last pitch %s 32 ulps (ratio of the stored pitches %.9f): %d samples off the doubled "
                       "start, %d off the glide\n",
                       c->name, up ? "up" : "down", ratio, from_doubled, from_glide);
                assert(0);
            }
        }
    }
    assert(float_glides >= 1);
    (void)float_glides;
    printf("tone exit: at the stored-pitch limits the exit doubles (%d of 4 ratios of the stored pitches under 0.4)\n",
           float_glides);
}

/* T4: the exit's octave decision at its edges, one unit either side, in
 * small numbers and in 128 bits, plain and with the renderer's excess
 * (a / b = 20001^2 / 20000^2): the ratio of the tone's fundamental to the
 * mid-frame pitch at 2/5, 3/5, 8/5 and 12/5 exactly glides; a unit inside
 * steps. */
static void
test_exit_octave_edges(void) {
    const uint64_t one = 1u, a = UINT64_C(20001) * 20001u, b = UINT64_C(20000) * 20000u;
    /* (t, q): t^2 / q = 4/25, 9/25, 64/25, 144/25 at q = 25. */
    static const unsigned t_small[4] = {2u, 3u, 8u, 12u};
    static const int inside_below[4] = {-1, 0, 1, 0}, inside_above[4] = {0, -1, 0, 1};
    for (int edge = 0; edge < 4; ++edge) {
        const uint64_t t = t_small[edge];
        assert(mbe_ambe2400_exit_octave(t, 25u, one, one) == 0);
        /* q one less: the ratio a little larger. */
        assert(mbe_ambe2400_exit_octave(t, 24u, one, one) == inside_below[edge]);
        assert(mbe_ambe2400_exit_octave(t, 26u, one, one) == inside_above[edge]);
        /* Scaled up: t 2^27 times, q 2^54 times (t under 2^32, the products past 64 bits). */
        const uint64_t big_t = t << 27, big_q = UINT64_C(25) << 54;
        assert(mbe_ambe2400_exit_octave(big_t, big_q, one, one) == 0);
        assert(mbe_ambe2400_exit_octave(big_t, big_q - 1u, one, one) == inside_below[edge]);
        assert(mbe_ambe2400_exit_octave(big_t, big_q + 1u, one, one) == inside_above[edge]);
        /* With the excess: t = t0 20001 m, q = 25 20000^2 m^2 at the edge. */
        const uint64_t m = 3u, ex_t = t * 20001u * m, ex_q = UINT64_C(25) * b * m * m;
        assert(mbe_ambe2400_exit_octave(ex_t, ex_q, a, b) == 0);
        assert(mbe_ambe2400_exit_octave(ex_t, ex_q - 1u, a, b) == inside_below[edge]);
        assert(mbe_ambe2400_exit_octave(ex_t, ex_q + 1u, a, b) == inside_above[edge]);
    }
    puts("tone exit: the octave decision at its edges");
}
#endif

/* T6: a stream whose exit the decision refuses plays as the same stream with
 * the refusal made certain (prev_mp's second oscillator moved: a single tone's
 * is not played, so the tail is the same), from the same state before the exit,
 * bit for bit; and that reference plays as any voice frame under the tail. */
static void
mark_unreadable(struct triple* t) {
    t->prev.tonePhase += 1u;
}

/* The exit frame `d` on a copy of `t` and on a copy with the refusal made
 * certain; returns whether the two outputs and the stored train phases are
 * the same by their bits. */
static int
plays_as_refused(const struct triple* t, const char d[49]) {
    struct triple a = *t, b = *t;
    float out_a[160], out_b[160];
    mark_unreadable(&b);
    dstar(out_a, d, &a);
    dstar(out_b, d, &b);
    return same_pcm(out_a, out_b, 160)
           && same_float(&a.enh.noiseOverlap[MBE_PULSE_PHASE_SLOT], &b.enh.noiseOverlap[MBE_PULSE_PHASE_SLOT]);
}

/* Whether two states hold the same pulse train by their bits: the pulses and
 * the phase (noiseOverlap up to MBE_PULSE_PHASE_SLOT) and the harmonic phases
 * PSIl and PHIl after their first words. */
static int
same_train(const mbe_parms* a, const mbe_parms* b) {
    return same_words(a->noiseOverlap, b->noiseOverlap, MBE_PULSE_PHASE_SLOT + 1)
           && same_words(&a->PSIl[1], &b->PSIl[1], 56) && same_words(&a->PHIl[1], &b->PHIl[1], 56);
}

static void
expect_refused(const struct triple* t, const char d[49]) {
    const int refused = plays_as_refused(t, d);
    assert(refused);
    (void)refused;
}

/*
 * The documented limit, as the library played it before: a held tone over a
 * prediction history of 32 or more harmonics (code 40, then code 100 with an
 * uncorrectable C0 word, whose decode the state holds as the releases from
 * 2.6.3 to 2.6.15 left it: 40 harmonics, whose top bit is bit 24 of the word),
 * then the voice, with a rate-33 tone frame between (which leaves that word)
 * and without one. The exit is refused on bit 24: the voice frame plays as
 * the same state with the refusal made certain, its samples and the train it
 * stores (pulses, phase, PSIl and PHIl) by their bits, and so does the frame
 * after it.
 */
static void
test_long_history_exit_plays_as_before(void) {
    for (int between = 0; between < 2; ++between) {
        struct triple a, b;
        reach_word(&a, WORD_LONG_HISTORY_TONE);
        assert((a.prev.Vl[0] & MBE_AMBE2400_HISTORY_LONG) != 0);
        char d[49];
        float out_a[160], out_b[160];
        if (between) {
            pack_r33_tone(d, 70);
            (void)r33(out_a, d, &a);
            assert(a.prev.Vl[0] == 0x0145b420);
        }
        b = a;
        mark_unreadable(&b);
        for (int f = 0; f < 2; ++f) {
            pack_voice(d, 75, 15, 9 + f);
            dstar(out_a, d, &a);
            dstar(out_b, d, &b);
            if (!same_pcm(out_a, out_b, 160) || !same_train(&a.enh, &b.enh)) {
                printf("a tone over a long history%s: voice frame %d plays otherwise than with the refusal made "
                       "certain\n",
                       between ? ", a rate-33 tone between" : "", f);
                assert(0);
            }
        }
    }
    puts("tone exit: a tone over a history of 32 or more harmonics fades out under the voice, as before");
}

#ifndef MBELIB_TEST_NOTONES
/*
 * The two last models at no code's pitch are recognised by their bits in any
 * rounding mode: the silence pitch is stored and compared as its binary32 bits
 * (MBE_AMBE_SILENCE_W0_BITS), never through a conversion that the mode of the
 * moment rounds (a build with -frounding-math converts a double constant at
 * run time). A tone 70 straight after the reset and after a b0 124 frame (four
 * voice frames of code 33 before it), then a voice frame of code 33 decoded
 * under FE_DOWNWARD and under FE_UPWARD, each where the C library defines it
 * and fesetround() sets it, the stream before it decoded under round-to-nearest
 * and under the same mode: the last speech model holds 0x3E490FDB and the
 * exit is served, the frame playing otherwise than the same state with the
 * refusal made certain, under the same mode.
 */
static void
test_unpitched_exit_in_any_rounding(void) {
    /* Each mode on its own: a C library may define either without the other. */
    static const struct {
        int mode;
        const char* name;
    } modes[] = {
#ifdef FE_DOWNWARD
        {FE_DOWNWARD, "FE_DOWNWARD"},
#endif
#ifdef FE_UPWARD
        {FE_UPWARD, "FE_UPWARD"},
#endif
        {-1, NULL},
    };
    int ran = 0;
    const int saved = fegetround();
    for (int null = 0; null < 2; ++null) {
        for (size_t m = 0; modes[m].name != NULL; ++m) {
            for (int whole = 0; whole < 2; ++whole) {
                if (fesetround(whole ? modes[m].mode : saved) != 0) {
                    continue;
                }
                struct triple t;
                char d[49];
                float out[160];
                mbe_initMbeParms(&t.cur, &t.prev, &t.enh);
                for (int f = 0; null && f < 4; ++f) {
                    pack_voice(d, 33, 15, f);
                    dstar(out, d, &t);
                }
                if (null) {
                    pack_voice(d, 124, 0, 4);
                    dstar(out, d, &t);
                }
                pack_tone(d, 70, 180);
                for (int f = 0; f < 3; ++f) {
                    dstar(out, d, &t);
                }
                const int moved = fesetround(modes[m].mode);
                uint32_t w0_bits = 0u;
                int served = 0;
                if (moved == 0) {
                    memcpy(&w0_bits, &t.enh.w0, sizeof(w0_bits));
                    pack_voice(d, 33, 15, 9);
                    served = !plays_as_refused(&t, d);
                }
                const int restored = fesetround(saved);
                assert(restored == 0);
                (void)restored;
                if (moved != 0) {
                    continue;
                }
                if (w0_bits != 0x3E490FDBu || !served) {
                    printf("tone 70 %s, the voice under %s%s: last pitch %08x, exit %s\n",
                           null ? "after a b0 124 frame" : "after the reset", modes[m].name,
                           whole ? " (the whole stream)" : "", (unsigned)w0_bits, served ? "served" : "refused");
                    assert(0);
                }
                ++ran;
            }
        }
    }
    printf("tone exit: after the reset and after a b0 124 frame the exit is served in every rounding mode set "
           "(%d streams)\n",
           ran);
}
#endif

static void
test_refused_exits(void) {
    static const struct exit_case base = {"tone 70 after code 33", 33, 15, 70, 180, 3, 33, 15, 0};
    struct triple t;
    struct train_oracle entry;
    char d[49];
    float plain[160], ordinary[160], got[160];
    mbe_parms decoded;
    run_to_exit(&base, &t, &entry);
    /* The reference is the voice as any under the tail. */
    {
        struct triple r = t;
        mark_unreadable(&r);
        pack_voice(d, 33, 15, 7);
        staged_voice(plain, d, &r, NULL, &decoded);
        under_tail(ordinary, plain, &r.prev, 70, 180);
        dstar(got, d, &r);
        assert(samples_apart(got, ordinary, 160) == 0);
        /* The tail is the same with the second oscillator moved. */
        float tail_a[160] = {0.0f}, tail_b[160] = {0.0f};
        mbe_parms x = t.prev, y = r.prev;
        mbe_renderToneDstarf(tail_a, &x, 70, 180, MBE_OUTPUT_LIMITED_FULL_SCALE);
        mbe_renderToneDstarf(tail_b, &y, 70, 180, MBE_OUTPUT_LIMITED_FULL_SCALE);
        assert(same_pcm(tail_a, tail_b, 160));
    }
    /* The served control: the same state with a voice frame changes. */
    pack_voice(d, 33, 15, 7);
    const int served_control = plays_as_refused(&t, d);
    assert(served_control == !tones_played());
    (void)served_control;
    /* A repeat (a lost frame), a b0 124 frame, a frame with no voiced band. */
    pack_voice(d, 125, 15, 7);
    expect_refused(&t, d);
    pack_voice(d, 124, 0, 7);
    expect_refused(&t, d);
    pack_voice(d, 33, 0, 7);
    expect_refused(&t, d);
    /* The frame muted by the error level: its mute noise, the train it
     * leaves unheard (the pulses and the phase the next frame continues)
     * and the next frame, the level clear again, as with the refusal made
     * certain. Without the mute the same frame leaves another train (the
     * served control, in a build with tones). */
    for (int muted = 0; muted < 2; ++muted) {
        struct triple a = t, b = t;
        if (muted) {
            a.prev.PSIl[0] = 600.0f;
            b.prev.PSIl[0] = 600.0f;
        }
        mark_unreadable(&b);
        float out_a[160], out_b[160];
        pack_voice(d, 33, 15, 7);
        mbe_setThreadRngSeed(47);
        const unsigned flags = dstar_flagged(out_a, d, &a, 0u);
        mbe_setThreadRngSeed(47);
        (void)dstar_flagged(out_b, d, &b, 0u);
        assert(((flags & MBE_PROCESS_FLAG_MUTE) != 0u) == (muted != 0));
        (void)flags;
        if (!muted) {
            assert(same_train(&a.enh, &b.enh) == !tones_played());
            continue;
        }
        assert(same_pcm(out_a, out_b, 160) && same_train(&a.enh, &b.enh));
        a.prev.PSIl[0] = 0.0f;
        b.prev.PSIl[0] = 0.0f;
        pack_voice(d, 33, 15, 8);
        mbe_setThreadRngSeed(48);
        dstar(out_a, d, &a);
        mbe_setThreadRngSeed(48);
        dstar(out_b, d, &b);
        assert(same_pcm(out_a, out_b, 160));
    }
    /* The last frame stored a pitch the decision does not take: one ulp off
     * the code's (the same code, other bits) and 100 ulps off (no code's). */
    for (int off = 0; off < 2; ++off) {
        struct triple m = t;
        uint32_t bits;
        memcpy(&bits, &m.enh.w0, sizeof(bits));
        bits += (off == 0) ? 1u : 100u;
        memcpy(&m.enh.w0, &bits, sizeof(bits));
        pack_voice(d, 33, 15, 7);
        expect_refused(&m, d);
    }
    /* The last model's harmonic count not its code's. */
    {
        struct triple m = t;
        m.enh.L += 1;
        pack_voice(d, 33, 15, 7);
        expect_refused(&m, d);
    }
    /* The last frame a repeat: a lost frame the tone outlasts (a dual tone),
     * then the voice. */
    {
        static const struct exit_case dual = {"tone 141", 40, 15, 141, 200, 2, 40, 15, -1};
        struct triple m;
        run_to_exit(&dual, &m, &entry);
        float out[160];
        pack_voice(d, 125, 15, 3);
        dstar(out, d, &m);
        assert(m.prev.repeatCount != 0 || m.cur.repeatCount != 0);
        pack_voice(d, 40, 15, 7);
        staged_voice(plain, d, &m, NULL, &decoded);
        under_tail(ordinary, plain, &m.prev, 141, 200);
        dstar(got, d, &m);
        assert(samples_apart(got, ordinary, 160) == 0);
    }
    /* A dual tone's components disagreeing (either moved by one): the voice
     * as any under the tail. Tone 141's first harmonic number is even (X read
     * from the second), tone 131's odd (from the first). */
    for (int which = 0; which < 4; ++which) {
        static const struct exit_case duals[2] = {
            {"tone 141", 40, 15, 141, 200, 3, 40, 15, -1},
            {"tone 131", 40, 15, 131, 200, 3, 40, 15, 0},
        };
        const struct exit_case* dual = &duals[which / 2];
        struct triple m;
        run_to_exit(dual, &m, &entry);
        if ((which & 1) == 0) {
            m.prev.tonePhase += 1u;
        } else {
            m.prev.swn += 1;
        }
        pack_voice(d, 40, 15, 7);
        staged_voice(plain, d, &m, NULL, &decoded);
        under_tail(ordinary, plain, &m.prev, dual->index, 200);
        dstar(got, d, &m);
        assert(samples_apart(got, ordinary, 160) == 0);
    }
    /* Every harmonic number even: a single tone of index 60 (its 4th
     * harmonic) and DTMF index 140; and a held tone not heard (muted by the
     * error level, the level clear again for the exit). */
    static const struct exit_case evens[] = {
        {"tone 60", 33, 15, 60, 180, 3, 33, 15, 0},
        {"tone 20", 33, 15, 20, 180, 2, 33, 15, 0},
        {"tone 140", 40, 15, 140, 200, 2, 40, 15, 0},
    };
    for (size_t i = 0; i < sizeof(evens) / sizeof(evens[0]); ++i) {
        struct triple m;
        run_to_exit(&evens[i], &m, &entry);
        uint32_t x;
        const int read = read_x(&m.prev, evens[i].index, &x);
        assert(!read);
        (void)read;
        pack_voice(d, evens[i].after, 15, 7);
        staged_voice(plain, d, &m, NULL, &decoded);
        under_tail(ordinary, plain, &m.prev, evens[i].index, evens[i].volume);
        dstar(got, d, &m);
        assert(samples_apart(got, ordinary, 160) == 0);
    }
    {
        struct triple m;
        float out[160];
        mbe_initMbeParms(&m.cur, &m.prev, &m.enh);
        for (int f = 0; f < 4; ++f) {
            pack_voice(d, 33, 15, f);
            dstar(out, d, &m);
        }
        pack_tone(d, 70, 180);
        dstar(out, d, &m);
        m.prev.PSIl[0] = 600.0f;
        mbe_setThreadRngSeed(47);
        dstar(out, d, &m);
        m.prev.PSIl[0] = 0.0f;
        pack_voice(d, 33, 15, 7);
        expect_refused(&m, d);
    }
    puts("tone exit: the refused exits play as any voice frame, from the same state");
}

/* T6: aliased states. The whole stream run with two or three of its states as
 * one: its exit plays as with the refusal made certain. */
static void
test_aliased_exits(void) {
    for (int arrangement = 0; arrangement < 4; ++arrangement) {
        float out_a[160], out_b[160];
        for (int ref = 0; ref < 2; ++ref) {
            mbe_parms s[3];
            mbe_initMbeParms(&s[0], &s[1], &s[2]);
            mbe_parms* cur = &s[0];
            mbe_parms* prev = (arrangement == 0 || arrangement == 3) ? &s[0] : &s[1];
            mbe_parms* enh = (arrangement == 1 || arrangement == 3) ? &s[0] : ((arrangement == 2) ? prev : &s[2]);
            char d[49];
            float out[160];
            mbe_process_result r;
            for (int f = 0; f < 8; ++f) {
                if (f < 4) {
                    pack_voice(d, 33, 15, f);
                } else if (f < 7) {
                    pack_tone(d, 70, 180);
                } else {
                    pack_voice(d, 33, 15, 7);
                    if (ref) {
                        prev->tonePhase += 1u;
                    }
                }
                mbe_initProcessResult(&r);
                r.flags = MBE_PROCESS_FLAG_C0_VALID;
                assert_status(mbe_processAmbe2400Dataf(out, &r, d, cur, prev, enh), 0);
            }
            memcpy(ref ? out_b : out_a, out, sizeof(out));
        }
        assert(same_pcm(out_a, out_b, 160));
    }
    puts("tone exit: aliased states play the exit as any voice frame");
}

/* T7: the exit is a function of the three states alone. Two streams
 * interleaved call by call in one thread play as each alone; a stream moved
 * to other storage before its exit plays as if it stayed; a reset stream as a
 * fresh one; and the public tone synthesizer called on its own state between
 * the frames changes nothing. */
static void
test_exit_state_is_the_states(void) {
    static const struct exit_case one = {"tone 70 after code 33", 33, 15, 70, 180, 3, 33, 15, 0};
    static const struct exit_case two = {"tone 141 after code 40", 40, 15, 141, 200, 3, 40, 15, -1};
    struct triple a, b, alone_a, alone_b;
    struct train_oracle entry;
    char d[49];
    float out[160], got_a[160], got_b[160], want_a[160], want_b[160];
    run_to_exit(&one, &alone_a, &entry);
    run_to_exit(&two, &alone_b, &entry);
    pack_voice(d, 33, 15, 7);
    dstar(want_a, d, &alone_a);
    pack_voice(d, 40, 15, 7);
    dstar(want_b, d, &alone_b);
    /* Interleaved. */
    mbe_initMbeParms(&a.cur, &a.prev, &a.enh);
    mbe_initMbeParms(&b.cur, &b.prev, &b.enh);
    for (int f = 0; f < 8; ++f) {
        if (f < 4) {
            pack_voice(d, 33, 15, f);
        } else if (f < 7) {
            pack_tone(d, 70, 180);
        } else {
            pack_voice(d, 33, 15, 7);
        }
        dstar((f == 7) ? got_a : out, d, &a);
        if (f < 4) {
            pack_voice(d, 40, 15, f);
        } else if (f < 7) {
            pack_tone(d, 141, 200);
        } else {
            pack_voice(d, 40, 15, 7);
        }
        dstar((f == 7) ? got_b : out, d, &b);
        /* The public synthesizer on a state of its own. */
        mbe_parms own;
        memset(&own, 0, sizeof(own));
        pack_tone(d, 32, 180);
        mbe_synthesizeTonefdstar(out, d, &own, 32);
    }
    assert(same_pcm(got_a, want_a, 160) && same_pcm(got_b, want_b, 160));
    /* Moved. */
    {
        struct triple* moved = (struct triple*)calloc(1, sizeof(struct triple));
        assert(moved != NULL);
        run_to_exit(&one, &a, &entry);
        memcpy(moved, &a, sizeof(a));
        memset(&a, 0xA5, sizeof(a));
        pack_voice(d, 33, 15, 7);
        dstar(got_a, d, moved);
        assert(same_pcm(got_a, want_a, 160));
        free(moved);
    }
    /* Reset before the exit frame: the voice plays as from a fresh state. */
    {
        struct triple fresh;
        run_to_exit(&one, &a, &entry);
        mbe_initMbeParms(&a.cur, &a.prev, &a.enh);
        mbe_initMbeParms(&fresh.cur, &fresh.prev, &fresh.enh);
        pack_voice(d, 33, 15, 7);
        dstar(got_a, d, &a);
        dstar(want_a, d, &fresh);
        assert(same_pcm(got_a, want_a, 160));
    }
    puts("tone exit: the exit depends on the three states alone");
}

/* T7: another codec's processed frame between the tone and the voice ends
 * the held tone: after a P25 voice frame on the same states the D-STAR voice
 * plays as with prev_mp's word cleared (rate 33's: test_rate33_frame_ends_a_held_tone()). */
static void
test_p25_frame_ends_a_held_tone(void) {
    static const struct exit_case one = {"tone 70 after code 33", 33, 15, 70, 180, 3, 33, 15, 0};
    struct triple got, want;
    struct train_oracle entry;
    char imbe_d[88], d[49];
    float logm[57], out_got[160], out_want[160];
    run_to_exit(&one, &got, &entry);
    for (int l = 0; l < 57; ++l) {
        logm[l] = 3.0f - (0.05f * (float)l);
    }
    unsigned char bands[12];
    memset(bands, 1, sizeof(bands));
    mbe_imbe4400_quantize_amplitudes(60, bands, logm, &got.prev, 0, imbe_d);
    mbe_process_result r;
    mbe_initProcessResult(&r);
    const int rc = mbe_processImbe4400Dataf(out_got, &r, imbe_d, &got.cur, &got.prev, &got.enh);
    assert(rc >= 0);
    (void)rc;
    assert((r.flags & (MBE_PROCESS_FLAG_TONE | MBE_PROCESS_FLAG_REPEAT)) == 0u);
    want = got;
    want.prev.Vl[0] = 0;
    pack_voice(d, 33, 15, 7);
    dstar(out_got, d, &got);
    dstar(out_want, d, &want);
    assert(same_pcm(out_got, out_want, 160));
    puts("tone exit: a P25 frame between ends the held tone");
}

/*
 * The documented limit: a P25 tone model (TIA-102.BABA's tone word: the
 * flag, b0, l2 and l1) decoded on a D-STAR stream's states with
 * mbe_decodeImbe4400Parms() and committed with mbe_moveMbeParms() keeps
 * P25's word, which D-STAR reads, for an odd b0, as a held tone of index l1
 * at volume l2: b0 189, l1 10 and l2 19 hold tone 10, and the next D-STAR
 * voice frame fades that tone out under the voice, as before the exit rule:
 * the word's bit 24 (P25's flag) refuses the exit, so the frame plays as the
 * same state with the refusal made certain, bit for bit.
 * The tone frame's bits are quantized against the state they are decoded on;
 * the first such frame after the D-STAR voice decodes as P25 voice, the second
 * (each committed) as the tone.
 */
static void
test_committed_p25_model_holds_a_tone(void) {
    struct triple t;
    char imbe_d[88], d[49];
    float out[160], logm[57];
    mbe_initMbeParms(&t.cur, &t.prev, &t.enh);
    for (int f = 0; f < 4; ++f) {
        pack_voice(d, 51, 15, f);
        dstar(out, d, &t);
    }
    /* P25 b0 189: 52 harmonics, 12 bands; a tone at harmonics 10 and 19,
     * quantized against the D-STAR state it is decoded on. */
    for (int l = 0; l < 57; ++l) {
        logm[l] = (l == 10 || l == 19) ? 11.0f : 2.0f;
    }
    const unsigned char bands[12] = {0, 0, 1, 1, 1, 1, 1, 1, 0, 0, 1, 0};
    const int word = (1 << 24) | (189 << 16) | (19 << 8) | 10;
    for (int k = 0; k < 2; ++k) {
        mbe_imbe4400_quantize_amplitudes(189, bands, logm, &t.prev, 0, imbe_d);
        const int rc = mbe_decodeImbe4400Parms(imbe_d, &t.cur, &t.prev);
        assert(rc == 0);
        (void)rc;
        if (t.cur.Vl[0] != ((k == 1) ? word : 0)) {
            fprintf(stderr, "staged P25 decode %d: word %08x\n", k, (unsigned)t.cur.Vl[0]);
            assert(0);
        }
        mbe_moveMbeParms(&t.cur, &t.prev);
    }
    assert(t.prev.Vl[0] == word); /* P25's word, as P25 writes it */
    struct triple cleared = t;
    cleared.prev.Vl[0] = 0;
    float got[160], plain[160];
    pack_voice(d, 51, 15, 7);
    dstar(plain, d, &cleared);
#ifndef MBELIB_TEST_NOTONES
    uint32_t x;
    const int read = read_x(&t.prev, 10, &x);
    struct triple ref = t;
    mark_unreadable(&ref);
    float as_any[160];
    dstar(as_any, d, &ref);
    dstar(got, d, &t);
    /* X is read (tone 10 is single, its harmonic 1), but the exit is
     * refused on bit 24: the frame plays as the voice as any under the same
     * tail, and the tail makes it differ from the stream whose word is
     * cleared. */
    assert(read && same_pcm(got, as_any, 160) && same_train(&t.enh, &ref.enh) && !same_pcm(got, plain, 160));
#else
    dstar(got, d, &t);
    (void)plain;
#endif
    puts("tone exit: a committed P25 tone model holds a D-STAR tone (the documented limit)");
}

#ifndef MBELIB_TEST_NOTONES
/* The driver takes a start handed over only into a frame that continues with
 * a voiced own model: from silence, or with no voiced band of its own, the
 * frame renders as with no start; with both, the start moves the train. */
static void
test_driver_takes_start_only_in_voice(void) {
    static const struct exit_case c = {"tone 70 after code 33", 33, 15, 70, 180, 3, 33, 15, 0};
    struct triple t;
    struct train_oracle entry;
    char d[49];
    run_to_exit(&c, &t, &entry);
    pack_voice(d, 33, 15, 7);
    mbe_parms decoded = t.cur, p = t.prev;
    assert_status(mbe_decodeAmbe2400Parms(d, &decoded, &p), 0);
    (void)mbe_spectralAmpEnhanceWithRm0(&decoded, MBE_HIGH_BAND_GAIN_AMBE2400);
    const struct mbe_train_start begin = {0.25, 0.01};
    for (int k = 0; k < 3; ++k) {
        mbe_parms a = decoded, b = decoded;
        const enum mbe_synthesis_start how = (k == 1) ? MBE_SYNTHESIS_FROM_SILENCE : MBE_SYNTHESIS_CONTINUES;
        if (k == 2) {
            for (int l = 1; l <= a.L; ++l) {
                a.Vl[l] = 0;
                b.Vl[l] = 0;
            }
        }
        float out_a[160] = {0.0f}, out_b[160] = {0.0f};
        mbe_synthesize_subframes_from(out_a, &a, &t.enh, NULL, 1.0f, how, MBE_VOICED_SYNTHESIS_DVSI, &begin);
        mbe_synthesize_subframes(out_b, &b, &t.enh, NULL, 1.0f, how, MBE_VOICED_SYNTHESIS_DVSI);
        assert(same_pcm(out_a, out_b, 160) == (k != 0));
    }
    puts("tone exit: the driver takes a start only into a voiced frame that continues");
}
#endif

int
main(void) {
    test_rate33_frame_ends_a_held_tone();
    test_rate33_frame_keeps_other_words();
    test_rate33_keeps_p25_word_in_any_rounding();
    test_rejected_rate33_call_keeps_the_states();
    test_produced_models_carry_no_word();
    test_start_words_pinned();
    test_start_words_match_the_float_start();
    test_served_exits();
#ifndef MBELIB_TEST_NOTONES
    test_exit_octave_edges();
    test_exit_on_a_bracket();
    test_exit_at_the_pitch_limits();
    test_driver_takes_start_only_in_voice();
#endif
    test_refused_exits();
    test_long_history_exit_plays_as_before();
#ifndef MBELIB_TEST_NOTONES
    test_unpitched_exit_in_any_rounding();
#endif
    test_aliased_exits();
    test_exit_state_is_the_states();
    test_p25_frame_ends_a_held_tone();
    test_committed_p25_model_holds_a_tone();
    return 0;
}
