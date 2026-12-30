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
 * @brief Shared golden PCM fixtures: the single-frame synthesis model and
 *        error-free, voice-only AMBE frame sequences.
 *
 * Included by tests/test_golden_pcm.c and tools/gen_golden.c so the pinned
 * hashes and the generator always hash identical input.
 */

#ifndef MBELIB_TESTS_GOLDEN_SEQUENCES_H
#define MBELIB_TESTS_GOLDEN_SEQUENCES_H

#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <string.h>

#include "ambe3600x2400_internal.h"
#include "imbe4400_internal.h"
#include "mbe_adaptive.h"
#include "mbe_subframe.h"
#include "mbe_tone.h"
#include "mbelib-neo/mbelib.h"

#define GOLDEN_AMBE_FRAMES     24
#define GOLDEN_AMBE2450_SEED   0x2450A5A5u
#define GOLDEN_AMBE2400_SEED   0x2400C3C3u
#define GOLDEN_IMBE_FRAMES     24
#define GOLDEN_IMBE_LOUD_SEED  0x4400A5A5u
#define GOLDEN_IMBE_QUIET_SEED 0x44005A5Au
#define GOLDEN_IMBE_TONE_SEED  0x4400C3C3u
#define GOLDEN_IMBE_TONE_FIRST 6
#define GOLDEN_IMBE_TONE_COUNT 8
#define GOLDEN_FNV1A_OFFSET    2166136261u
#define GOLDEN_SYNTH_RNG_SEED  0xC0FFEEu

typedef int (*golden_ambe_process_fn)(float* aout_buf, mbe_process_result* result, const char ambe_d[49],
                                      mbe_parms* cur_mp, mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced);
typedef int (*golden_ambe_process_short_fn)(short* aout_buf, mbe_process_result* result, const char ambe_d[49],
                                            mbe_parms* cur_mp, mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced);

/** A codec's float and int16 parameter-bit entry points. */
struct golden_ambe_codec {
    golden_ambe_process_fn process_float;
    golden_ambe_process_short_fn process_short;
};

/** FNV-1a hashes of a whole decoded sequence (float and int16 PCM) plus its energy. */
struct golden_hashes {
    uint32_t f32;
    uint32_t s16;
    double sumsq; /**< Sum of squared float samples, for sanity bounds. */
};

/** Continue a 32-bit FNV-1a hash over @p len bytes of @p data. */
static inline uint32_t
golden_fnv1a32_update(uint32_t h, const void* data, size_t len) {
    const uint8_t* p = (const uint8_t*)data;
    for (size_t i = 0; i < len; ++i) {
        h ^= p[i];
        h *= 16777619u;
    }
    return h;
}

/** 32-bit FNV-1a hash of @p len bytes of @p data. */
static inline uint32_t
golden_fnv1a32(const void* data, size_t len) {
    return golden_fnv1a32_update(GOLDEN_FNV1A_OFFSET, data, len);
}

static inline uint32_t
golden_xorshift32(uint32_t* state) {
    uint32_t x = *state;
    x ^= x << 13;
    x ^= x >> 17;
    x ^= x << 5;
    *state = x;
    return x;
}

/*
 * Bit 0 carries the b0 MSB for both AMBE 3600x2400 and 3600x2450. Clearing it
 * keeps b0 < 64, which rules out tone, erasure and silence frame types, so the
 * sequence exercises only the voice decode and synthesis path.
 */
static inline void
golden_fill_ambe_voice_frame(char ambe_d[49], uint32_t* state) {
    for (int i = 0; i < 49; ++i) {
        ambe_d[i] = (char)(golden_xorshift32(state) & 1u);
    }
    ambe_d[0] = 0;
}

/**
 * @brief Deterministic single-frame synthesis model for the float/int16 golden hashes.
 *
 * w0 = 0.105 rad with L = 27, the harmonic count the IMBE rule
 * floor(0.9254 * floor(pi / w0 + 0.25)) gives, so every harmonic lies below
 * Nyquist (27 * 0.105 < pi) like the models the decoders produce.
 *
 * @param cur  Output current parameter set.
 * @param prev Output previous parameter set (copy of current).
 */
static inline void
golden_fill_single_frame(mbe_parms* cur, mbe_parms* prev) {
    mbe_parms enh;
    mbe_initMbeParms(cur, prev, &enh);
    cur->w0 = 0.105f;
    cur->L = 27;
    for (int l = 1; l <= cur->L; ++l) {
        cur->Vl[l] = (l % 4) ? 1 : 0;
        cur->Ml[l] = 0.035f + 0.0015f * (float)l;
        cur->PHIl[l] = (float)l * 0.03f;
        cur->PSIl[l] = (float)l * 0.02f;
    }
    *prev = *cur;
}

/**
 * @brief Decode an error-free voice-only AMBE sequence and hash its PCM.
 *
 * The float hash covers the float entry point's output, the int16 hash what
 * the codec's own int16 entry point returns (which rounds to nearest on the
 * AMBE paths, unlike mbe_floattoshort()). Each pass starts from a freshly
 * initialized and seeded state and decodes the same frames.
 * @return 0 on success, or the negative status returned by an entry point.
 */
static inline int
golden_hash_ambe_voice_sequence(const struct golden_ambe_codec* codec, uint32_t seed, struct golden_hashes* out) {
    mbe_parms cur;
    mbe_parms prev;
    mbe_parms prev_enh;
    float pcm_f[160];
    short pcm_s[160];
    char ambe_d[49];

    out->f32 = GOLDEN_FNV1A_OFFSET;
    out->s16 = GOLDEN_FNV1A_OFFSET;
    out->sumsq = 0.0;
    for (int pass = 0; pass < 2; ++pass) {
        uint32_t state = seed;
        mbe_setThreadRngSeed(GOLDEN_SYNTH_RNG_SEED);
        mbe_initMbeParms(&cur, &prev, &prev_enh);
        for (int f = 0; f < GOLDEN_AMBE_FRAMES; ++f) {
            golden_fill_ambe_voice_frame(ambe_d, &state);
            int rc = (pass == 0) ? codec->process_float(pcm_f, NULL, ambe_d, &cur, &prev, &prev_enh)
                                 : codec->process_short(pcm_s, NULL, ambe_d, &cur, &prev, &prev_enh);
            if (rc < 0) {
                return rc;
            }
            if (pass == 0) {
                for (int i = 0; i < 160; ++i) {
                    out->sumsq += (double)pcm_f[i] * (double)pcm_f[i];
                }
                out->f32 = golden_fnv1a32_update(out->f32, pcm_f, sizeof(pcm_f));
            } else {
                out->s16 = golden_fnv1a32_update(out->s16, pcm_s, sizeof(pcm_s));
            }
        }
    }
    return 0;
}

/*
 * P25 (IMBE 4400) voice frames of random bits at a pitch code under 208 (b0's
 * bits 0..5, 85 and 86), drawn again until the frame's decoded mean log2
 * magnitude (the public parameter decoder on the sequence's own history) lies
 * on the wanted side: quiet under -1.85, where P25's quiet-frame gain plays it
 * lower, loud over -1.5, where it does not. The bits are a function of the
 * seed alone: the history is the decoder's, which no synthesis touches.
 */
static inline int
golden_fill_imbe_voice_frame(char imbe_d[88], uint32_t* state, int quiet, mbe_parms* history) {
    for (int attempt = 0; attempt < 1000; ++attempt) {
        for (int i = 0; i < 88; ++i) {
            imbe_d[i] = (char)(golden_xorshift32(state) & 1u);
        }
        /* b0 = bits 0..5, 85, 86, MSB first: clear bit 0 and bit 1 so b0 < 64, a voice pitch. */
        imbe_d[0] = 0;
        imbe_d[1] = 0;
        mbe_parms cur = *history, prev = *history;
        if (mbe_decodeImbe4400Parms(imbe_d, &cur, &prev) != 0 || cur.L < 1 || cur.L > 56) {
            continue;
        }
        double sum = 0.0;
        for (int l = 1; l <= cur.L; ++l) {
            sum += (double)cur.log2Ml[l];
        }
        const double x = sum / (double)cur.L;
        if (quiet ? (x < -1.85) : (x > -1.5)) {
            *history = cur;
            return 0;
        }
    }
    return -1;
}

/**
 * @brief Decode an error-free P25 voice sequence, quiet or loud, through the
 *        IMBE 4400 data path and hash its PCM (float and int16 entry points).
 *
 * With provoice nonzero the frames go through the same entry points tagged
 * MBE_PROCESS_FLAG_PROVOICE, as ProVoice's frame paths hand them on.
 * @return 0 on success, -1 if no frame could be drawn, or the negative status
 *         an entry point returned.
 */
static inline int
golden_hash_imbe_voice_sequence(uint32_t seed, int quiet, int provoice, struct golden_hashes* out) {
    mbe_parms cur;
    mbe_parms prev;
    mbe_parms prev_enh;
    float pcm_f[160];
    short pcm_s[160];
    char imbe_d[88];

    out->f32 = GOLDEN_FNV1A_OFFSET;
    out->s16 = GOLDEN_FNV1A_OFFSET;
    out->sumsq = 0.0;
    for (int pass = 0; pass < 2; ++pass) {
        uint32_t state = seed;
        mbe_parms history, scratch;
        mbe_initMbeParms(&scratch, &history, &prev_enh);
        mbe_setThreadRngSeed(GOLDEN_SYNTH_RNG_SEED);
        mbe_initMbeParms(&cur, &prev, &prev_enh);
        for (int f = 0; f < GOLDEN_IMBE_FRAMES; ++f) {
            if (golden_fill_imbe_voice_frame(imbe_d, &state, quiet, &history) != 0) {
                return -1;
            }
            mbe_process_result result;
            mbe_initProcessResult(&result);
            if (provoice) {
                result.flags |= MBE_PROCESS_FLAG_PROVOICE;
            }
            int rc = (pass == 0) ? mbe_processImbe4400Dataf(pcm_f, &result, imbe_d, &cur, &prev, &prev_enh)
                                 : mbe_processImbe4400Data(pcm_s, &result, imbe_d, &cur, &prev, &prev_enh);
            if (rc < 0) {
                return rc;
            }
            if (pass == 0) {
                for (int i = 0; i < 160; ++i) {
                    out->sumsq += (double)pcm_f[i] * (double)pcm_f[i];
                }
                out->f32 = golden_fnv1a32_update(out->f32, pcm_f, sizeof(pcm_f));
            } else {
                out->s16 = golden_fnv1a32_update(out->s16, pcm_s, sizeof(pcm_s));
            }
        }
    }
    return 0;
}

/**
 * @brief A P25 dial-tone frame (the call-progress row of harmonics 4 and 5
 *        whose group holds pitch code b0: 143's for 141) at pitch code b0, quantized against the decoder's
 *        history: log2 amplitude 3 at the two harmonics and -2.5 elsewhere, so
 *        the tone passes and the frame lies under the quiet-frame gain's knee
 *        (an intermediate gain).
 * @return 0 on success, -1 if the table holds no such row.
 */
static inline int
golden_fill_imbe_dial_frame(char imbe_d[88], int b0, mbe_parms* history) {
    int i = 0, row_b0, b1, l1, l2;
    while (mbe_imbe4400_tone_row(i, &row_b0, &b1, &l1, &l2)
           && !(mbe_imbe4400_tone_row_progress(i) == 1 && l1 == 4 && l2 == 5 && (row_b0 + 40) / 4 == (b0 + 40) / 4)) {
        ++i;
    }
    if (!mbe_imbe4400_tone_row(i, &row_b0, &b1, &l1, &l2) || (row_b0 + 40) / 4 != (b0 + 40) / 4) {
        return -1;
    }
    float logm[57];
    unsigned char bands[12] = {0};
    for (int l = 0; l < 57; ++l) {
        logm[l] = (l == l1 || l == l2) ? 3.0f : -2.5f;
    }
    /* The code's band count, from a decode of the code with no voiced band. */
    mbe_imbe4400_quantize_amplitudes(b0, bands, logm, history, 0, imbe_d);
    mbe_parms cur = *history, prev = *history;
    if (mbe_decodeImbe4400Parms(imbe_d, &cur, &prev) != 0 || cur.K < 1 || cur.K > 12) {
        return -1;
    }
    for (int band = 1; band <= cur.K; ++band) {
        bands[band - 1] = (unsigned char)(((unsigned)b1 >> (cur.K - band)) & 1u);
    }
    mbe_imbe4400_quantize_amplitudes(b0, bands, logm, history, 0, imbe_d);
    cur = *history;
    prev = *history;
    if (mbe_decodeImbe4400Parms(imbe_d, &cur, &prev) != 0) {
        return -1;
    }
    *history = cur;
    return 0;
}

/**
 * @brief Decode a P25 sequence with a genuine call-progress tone and hash its
 *        PCM (float and int16 entry points): GOLDEN_IMBE_TONE_FIRST quiet voice
 *        frames, GOLDEN_IMBE_TONE_COUNT dial-tone frames at pitch code 141 (of
 *        the dial row's group, 143's), then quiet voice to GOLDEN_IMBE_FRAMES.
 *        The tone must play as a tone model under the quiet-frame gain by its
 *        last frame.
 * @return 0 on success, -1 if a frame could not be drawn or the tone did not
 *         play, or the negative status an entry point returned.
 */
static inline int
golden_hash_imbe_tone_sequence(uint32_t seed, struct golden_hashes* out) {
    mbe_parms cur;
    mbe_parms prev;
    mbe_parms prev_enh;
    float pcm_f[160];
    short pcm_s[160];
    char imbe_d[88];

    out->f32 = GOLDEN_FNV1A_OFFSET;
    out->s16 = GOLDEN_FNV1A_OFFSET;
    out->sumsq = 0.0;
    for (int pass = 0; pass < 2; ++pass) {
        uint32_t state = seed;
        mbe_parms history, scratch;
        mbe_initMbeParms(&scratch, &history, &prev_enh);
        mbe_setThreadRngSeed(GOLDEN_SYNTH_RNG_SEED);
        mbe_initMbeParms(&cur, &prev, &prev_enh);
        for (int f = 0; f < GOLDEN_IMBE_FRAMES; ++f) {
            const int tone = f >= GOLDEN_IMBE_TONE_FIRST && f < GOLDEN_IMBE_TONE_FIRST + GOLDEN_IMBE_TONE_COUNT;
            if ((tone ? golden_fill_imbe_dial_frame(imbe_d, 141, &history)
                      : golden_fill_imbe_voice_frame(imbe_d, &state, 1, &history))
                != 0) {
                return -1;
            }
            mbe_process_result result;
            mbe_initProcessResult(&result);
            int rc = (pass == 0) ? mbe_processImbe4400Dataf(pcm_f, &result, imbe_d, &cur, &prev, &prev_enh)
                                 : mbe_processImbe4400Data(pcm_s, &result, imbe_d, &cur, &prev, &prev_enh);
            if (rc < 0) {
                return rc;
            }
            if (f == GOLDEN_IMBE_TONE_FIRST + GOLDEN_IMBE_TONE_COUNT - 1) {
                double gain = 1.0;
                if (mbe_frame_mark(&prev_enh) != MBE_FRAME_MARK_TONE || mbe_imbe4400_quiet_gain(&history, &gain) != 1
                    || !(gain < 1.0 && gain > 0.25)) {
                    return -1;
                }
            }
            if (pass == 0) {
                for (int i = 0; i < 160; ++i) {
                    out->sumsq += (double)pcm_f[i] * (double)pcm_f[i];
                }
                out->f32 = golden_fnv1a32_update(out->f32, pcm_f, sizeof(pcm_f));
            } else {
                out->s16 = golden_fnv1a32_update(out->s16, pcm_s, sizeof(pcm_s));
            }
        }
    }
    return 0;
}

/*
 * D-STAR transitions a b0 124 frame's rules leave as they were (#218), from
 * constructed frames: the hashes were taken from the library before those rules
 * (71dfaeb) and pin the paths around them.
 * Each is GOLDEN_DSTAR_TRANSITION_FRAMES (14) frames; the voiced frames after
 * the transition are b0 44 on even frame numbers and b0 40 on odd ones (b1 15,
 * b2 46):
 *  - tone after unvoiced speech: frames 0-7 at b0 34 with no voiced band, 8-10
 *    tone frames (index 32, volume 180), 11-13 voiced; every frame hashed;
 *  - null after speech: frames 0-7 voiced (b0 40, b1 15), 8 the D-STAR null
 *    frame (held: the frame before stands at its mid-frame), 9-13 voiced; every
 *    frame hashed;
 *  - voice after a tone: frames 0-7 voiced, 8-10 tone frames, 11 a voiced frame
 *    whose last 80 samples are hashed (its first 80 carry the tone's fading
 *    tail), 12-13 voiced; frames 0-10 and the first 80 samples of 11 are not
 *    hashed (a tone entered after voiced speech starts as a fresh pulse train,
 *    which may change).
 */
enum golden_dstar_transition {
    GOLDEN_DSTAR_TONE_AFTER_UNVOICED,
    GOLDEN_DSTAR_NULL_AFTER_SPEECH,
    GOLDEN_DSTAR_VOICE_AFTER_TONE,
    GOLDEN_DSTAR_TRANSITIONS
};

#define GOLDEN_DSTAR_TRANSITION_FRAMES 14

/** A D-STAR voice frame of pitch code b0, voicing b1 and gain index b2, fixed spectral bits. */
static inline void
golden_dstar_voice(char ambe_d[49], int b0, int b1, int b2) {
    static const int b2_bits[6] = {6, 7, 8, 9, 42, 43};
    for (int i = 0; i < 49; ++i) {
        ambe_d[i] = 0;
    }
    for (int i = 0; i < 6; ++i) {
        ambe_d[i] = (char)((b0 >> (6 - i)) & 1);
        ambe_d[b2_bits[i]] = (char)((b2 >> (5 - i)) & 1);
    }
    ambe_d[48] = (char)(b0 & 1);
    for (int i = 18; i < 38; ++i) {
        ambe_d[i] = (char)((i * 5) % 3 == 0);
    }
    for (int i = 0; i < 4; ++i) {
        ambe_d[38 + i] = (char)((b1 >> (3 - i)) & 1);
    }
}

/**
 * @brief Frame @p f of a D-STAR transition sequence, and the first of its
 *        samples hashed (160: none).
 * @return 0, or -1 if the null frame does not decode.
 */
static inline int
golden_dstar_transition_frame(enum golden_dstar_transition which, int f, char ambe_d[49], int* first_hashed) {
    static const unsigned char null_frame[9] = {0x9E, 0x8D, 0x32, 0x88, 0x26, 0x1A, 0x3F, 0x61, 0xE8};
    *first_hashed = 0;
    if (f < 8) {
        golden_dstar_voice(ambe_d, (which == GOLDEN_DSTAR_TONE_AFTER_UNVOICED) ? 34 : 40,
                           (which == GOLDEN_DSTAR_TONE_AFTER_UNVOICED) ? 0 : 15, 46);
        *first_hashed = (which == GOLDEN_DSTAR_VOICE_AFTER_TONE) ? 160 : 0;
        return 0;
    }
    if (which == GOLDEN_DSTAR_NULL_AFTER_SPEECH && f == 8) {
        char fr[4][24];
        mbe_process_result result;
        if (mbe_decodeDStarDVData(null_frame, fr) != 0
            || mbe_decodeAmbe3600x2400Frame((const char (*)[24])fr, ambe_d, &result) < 0) {
            return -1;
        }
        return 0;
    }
    if (which != GOLDEN_DSTAR_NULL_AFTER_SPEECH && f < 11) {
        for (int i = 0; i < 49; ++i) {
            ambe_d[i] = 0;
        }
        for (int i = 0; i < 6; ++i) {
            ambe_d[i] = (char)((126 >> (6 - i)) & 1);
        }
        mbe_ambe2400_set_tone_index(ambe_d, 32);
        mbe_tone_dstar_set_volume(ambe_d, 180);
        *first_hashed = (which == GOLDEN_DSTAR_VOICE_AFTER_TONE) ? 160 : 0;
        return 0;
    }
    golden_dstar_voice(ambe_d, (f % 2 == 0) ? 44 : 40, 15, 46);
    if (which == GOLDEN_DSTAR_VOICE_AFTER_TONE && f == 11) {
        *first_hashed = 80;
    }
    return 0;
}

/**
 * @brief Decode a D-STAR transition sequence (float, then int16 entry point,
 *        each from a fresh, seeded state) and hash the samples it names.
 * @return 0 on success, -1 if a frame could not be built, or the negative
 *         status an entry point returned.
 */
static inline int
golden_hash_dstar_transition(enum golden_dstar_transition which, struct golden_hashes* out) {
    mbe_parms cur;
    mbe_parms prev;
    mbe_parms prev_enh;
    float pcm_f[160];
    short pcm_s[160];
    char ambe_d[49];

    out->f32 = GOLDEN_FNV1A_OFFSET;
    out->s16 = GOLDEN_FNV1A_OFFSET;
    out->sumsq = 0.0;
    for (int pass = 0; pass < 2; ++pass) {
        mbe_setThreadRngSeed(GOLDEN_SYNTH_RNG_SEED);
        mbe_initMbeParms(&cur, &prev, &prev_enh);
        for (int f = 0; f < GOLDEN_DSTAR_TRANSITION_FRAMES; ++f) {
            int first = 0;
            if (golden_dstar_transition_frame(which, f, ambe_d, &first) != 0) {
                return -1;
            }
            int rc = (pass == 0) ? mbe_processAmbe2400Dataf(pcm_f, NULL, ambe_d, &cur, &prev, &prev_enh)
                                 : mbe_processAmbe2400Data(pcm_s, NULL, ambe_d, &cur, &prev, &prev_enh);
            if (rc < 0) {
                return rc;
            }
            if (first >= 160) {
                continue;
            }
            const size_t n = (size_t)(160 - first);
            if (pass == 0) {
                for (int i = first; i < 160; ++i) {
                    out->sumsq += (double)pcm_f[i] * (double)pcm_f[i];
                }
                out->f32 = golden_fnv1a32_update(out->f32, &pcm_f[first], n * sizeof(pcm_f[0]));
            } else {
                out->s16 = golden_fnv1a32_update(out->s16, &pcm_s[first], n * sizeof(pcm_s[0]));
            }
        }
    }
    return 0;
}

/*
 * The transition each D-STAR sequence is about, the window that builds which
 * do not compare the hashes check against a reference: the three tone frames
 * after unvoiced speech (frames 8 to 10, 480 samples), the null frame after
 * speech (frame 8, 160), and the voiced frame after the tone from its sample
 * 80 on (frame 11, 80); its RMS per block of GOLDEN_DSTAR_BLOCK samples of the
 * float entry point's output, in double.
 */
#define GOLDEN_DSTAR_BLOCK      20
#define GOLDEN_DSTAR_WINDOW_MAX 480
#define GOLDEN_DSTAR_BLOCKS_MAX (GOLDEN_DSTAR_WINDOW_MAX / GOLDEN_DSTAR_BLOCK)

/** The first frame of a sequence's window, its frame count and its first sample. */
static inline void
golden_dstar_window(enum golden_dstar_transition which, int* first_frame, int* frames, int* first_sample) {
    *first_frame = (which == GOLDEN_DSTAR_VOICE_AFTER_TONE) ? 11 : 8;
    *frames = (which == GOLDEN_DSTAR_TONE_AFTER_UNVOICED) ? 3 : 1;
    *first_sample = (which == GOLDEN_DSTAR_VOICE_AFTER_TONE) ? 80 : 0;
}

/**
 * @brief The block RMS of a D-STAR sequence's transition window, from a fresh,
 *        seeded state through the float entry point.
 * @param rms    Receives up to GOLDEN_DSTAR_BLOCKS_MAX values.
 * @param blocks Receives their count.
 * @return 0, -1 if a frame could not be built, or the negative status an entry
 *         point returned.
 */
static inline int
golden_dstar_window_rms(enum golden_dstar_transition which, double rms[GOLDEN_DSTAR_BLOCKS_MAX], int* blocks) {
    mbe_parms cur;
    mbe_parms prev;
    mbe_parms prev_enh;
    float pcm_f[160];
    char ambe_d[49];
    double window[GOLDEN_DSTAR_WINDOW_MAX];
    int first_frame, frames, first_sample, n = 0;

    golden_dstar_window(which, &first_frame, &frames, &first_sample);
    mbe_setThreadRngSeed(GOLDEN_SYNTH_RNG_SEED);
    mbe_initMbeParms(&cur, &prev, &prev_enh);
    for (int f = 0; f < first_frame + frames; ++f) {
        int unused = 0;
        if (golden_dstar_transition_frame(which, f, ambe_d, &unused) != 0) {
            return -1;
        }
        int rc = mbe_processAmbe2400Dataf(pcm_f, NULL, ambe_d, &cur, &prev, &prev_enh);
        if (rc < 0) {
            return rc;
        }
        for (int i = (f >= first_frame) ? first_sample : 160; i < 160 && n < GOLDEN_DSTAR_WINDOW_MAX; ++i) {
            window[n++] = (double)pcm_f[i];
        }
    }
    *blocks = n / GOLDEN_DSTAR_BLOCK;
    for (int b = 0; b < *blocks; ++b) {
        double sum = 0.0;
        for (int i = 0; i < GOLDEN_DSTAR_BLOCK; ++i) {
            sum += window[b * GOLDEN_DSTAR_BLOCK + i] * window[b * GOLDEN_DSTAR_BLOCK + i];
        }
        rms[b] = sqrt(sum / (double)GOLDEN_DSTAR_BLOCK);
    }
    return 0;
}

/*
 * Constructed streams around the late pulses of the pulsed state (#231).
 *
 * D-STAR (golden_hash_dstar_late_pulse(), GOLDEN_LATE_PULSE_FRAMES frames,
 * every frame hashed): frames 0-5 voiced (b0 40 and 44 alternating, b1 15, b2
 * 46), 6 a b0 117 frame with no voiced band (b1 0, b2 46), 7 a b0 34 frame with
 * none (b2 30), 8 b0 117 again (b2 50), 9-13 five lost frames (b0 125): the
 * pulse playing on past its interval, the follower's pair channels, the
 * repeats of a coded frame and the repeat limit's fade after them. Its hashes
 * are the library's with those rules.
 *
 * P25 (golden_hash_imbe_late_pulse()): P25's counterparts of the D-STAR codes
 * the rules act on, b0 176, 177 and 181 (both patterns pulsed), 133 (own
 * pattern alone) and 139 (mid-frame pattern alone), each a frame with no voiced
 * band after two default-code frames (b0 25) for the first, its code read by
 * the validity counter (checked: the read flag the frame stores), then a b0 25
 * frame (`lost` 0) or two lost frames (b0 220, no usable pitch code; `lost` 1).
 * Amplitudes drawn from the seed and quantized against the decoder's own
 * history. The rules act in D-STAR's rendering alone, so these hashes are the
 * library's before them (ae52647).
 */
#define GOLDEN_LATE_PULSE_FRAMES 14
#define GOLDEN_IMBE_LATE_SEED    0x4400B1B1u

/** Frame @p f of the D-STAR late-pulse stream. */
static inline void
golden_dstar_late_pulse_frame(int f, char ambe_d[49]) {
    if (f < 6) {
        golden_dstar_voice(ambe_d, (f % 2 == 0) ? 40 : 44, 15, 46);
    } else if (f == 6 || f == 8) {
        golden_dstar_voice(ambe_d, 117, 0, (f == 6) ? 46 : 50);
    } else if (f == 7) {
        golden_dstar_voice(ambe_d, 34, 0, 30);
    } else {
        golden_dstar_voice(ambe_d, 125, 0, 0);
    }
}

/**
 * @brief Decode the D-STAR late-pulse stream (float, then int16 entry point,
 *        each from a fresh, seeded state) and hash every sample.
 * @return 0 on success, or the negative status an entry point returned.
 */
static inline int
golden_hash_dstar_late_pulse(struct golden_hashes* out) {
    mbe_parms cur;
    mbe_parms prev;
    mbe_parms prev_enh;
    float pcm_f[160];
    short pcm_s[160];
    char ambe_d[49];

    out->f32 = GOLDEN_FNV1A_OFFSET;
    out->s16 = GOLDEN_FNV1A_OFFSET;
    out->sumsq = 0.0;
    for (int pass = 0; pass < 2; ++pass) {
        mbe_setThreadRngSeed(GOLDEN_SYNTH_RNG_SEED);
        mbe_initMbeParms(&cur, &prev, &prev_enh);
        for (int f = 0; f < GOLDEN_LATE_PULSE_FRAMES; ++f) {
            golden_dstar_late_pulse_frame(f, ambe_d);
            int rc = (pass == 0) ? mbe_processAmbe2400Dataf(pcm_f, NULL, ambe_d, &cur, &prev, &prev_enh)
                                 : mbe_processAmbe2400Data(pcm_s, NULL, ambe_d, &cur, &prev, &prev_enh);
            if (rc < 0) {
                return rc;
            }
            if (pass == 0) {
                for (int i = 0; i < 160; ++i) {
                    out->sumsq += (double)pcm_f[i] * (double)pcm_f[i];
                }
                out->f32 = golden_fnv1a32_update(out->f32, pcm_f, sizeof(pcm_f));
            } else {
                out->s16 = golden_fnv1a32_update(out->s16, pcm_s, sizeof(pcm_s));
            }
        }
    }
    return 0;
}

/** P25 parameter bits of pitch code b0 with no voiced band, log2 amplitudes drawn in [3.5, 6.5] from @p state,
 *  quantized against @p history; or, for b0 220, a lost frame (no usable pitch code). The history then takes the
 *  frame's decode (a lost frame leaves it). */
static inline void
golden_fill_imbe_late_frame(char imbe_d[88], int b0, uint32_t* state, mbe_parms* history) {
    static const int b0_bits[8] = {0, 1, 2, 3, 4, 5, 85, 86};
    if (b0 == 220) {
        for (int i = 0; i < 88; ++i) {
            imbe_d[i] = 0;
        }
        for (int i = 0; i < 8; ++i) {
            imbe_d[b0_bits[i]] = (char)((b0 >> (7 - i)) & 1);
        }
        return;
    }
    const unsigned char bands[12] = {0};
    float logm[57] = {0.0f};
    for (int l = 1; l < 57; ++l) {
        logm[l] = 3.5f + (3.0f * (float)(golden_xorshift32(state) % 1024u) / 1023.0f);
    }
    mbe_imbe4400_quantize_amplitudes(b0, bands, logm, history, 0, imbe_d);
    mbe_parms cur = *history, prev = *history;
    if (mbe_decodeImbe4400Parms(imbe_d, &cur, &prev) == 0) {
        *history = cur;
    }
}

/**
 * @brief Decode a P25 late-pulse stream (float, then int16 entry point, each
 *        from a fresh, seeded state) and hash every sample.
 * @return 0 on success, -1 if a code frame's code was not read, or the
 *         negative status an entry point returned.
 */
static inline int
golden_hash_imbe_late_pulse(int lost, struct golden_hashes* out) {
    static const int codes[5] = {176, 177, 181, 133, 139};
    mbe_parms cur;
    mbe_parms prev;
    mbe_parms prev_enh;
    float pcm_f[160];
    short pcm_s[160];
    char imbe_d[88];
    int sequence[2 + 5 * 3];
    int frames = 0;

    sequence[frames++] = 25;
    sequence[frames++] = 25;
    for (int c = 0; c < 5; ++c) {
        sequence[frames++] = codes[c];
        sequence[frames++] = lost ? 220 : 25;
        if (lost) {
            sequence[frames++] = 220;
        }
    }
    out->f32 = GOLDEN_FNV1A_OFFSET;
    out->s16 = GOLDEN_FNV1A_OFFSET;
    out->sumsq = 0.0;
    for (int pass = 0; pass < 2; ++pass) {
        uint32_t state = GOLDEN_IMBE_LATE_SEED + (uint32_t)lost;
        mbe_parms history, scratch;
        mbe_initMbeParms(&scratch, &history, &prev_enh);
        mbe_setThreadRngSeed(GOLDEN_SYNTH_RNG_SEED);
        mbe_initMbeParms(&cur, &prev, &prev_enh);
        for (int f = 0; f < frames; ++f) {
            golden_fill_imbe_late_frame(imbe_d, sequence[f], &state, &history);
            mbe_process_result result;
            mbe_initProcessResult(&result);
            int rc = (pass == 0) ? mbe_processImbe4400Dataf(pcm_f, &result, imbe_d, &cur, &prev, &prev_enh)
                                 : mbe_processImbe4400Data(pcm_s, &result, imbe_d, &cur, &prev, &prev_enh);
            if (rc < 0) {
                return rc;
            }
            if (sequence[f] >= 128 && sequence[f] <= 183) {
                /* The read flag the frame stores: exactly 1.0f, by its bits. */
                uint32_t read_bits;
                memcpy(&read_bits, &prev_enh.noiseOverlap[MBE_PULSED_READ_SLOT], sizeof(read_bits));
                if (read_bits != UINT32_C(0x3F800000)) {
                    return -1;
                }
            }
            if (pass == 0) {
                for (int i = 0; i < 160; ++i) {
                    out->sumsq += (double)pcm_f[i] * (double)pcm_f[i];
                }
                out->f32 = golden_fnv1a32_update(out->f32, pcm_f, sizeof(pcm_f));
            } else {
                out->s16 = golden_fnv1a32_update(out->s16, pcm_s, sizeof(pcm_s));
            }
        }
    }
    return 0;
}

/** The AMBE 3600x2450 and D-STAR entry points the golden sequences decode with. */
static const struct golden_ambe_codec golden_ambe2450_codec = {mbe_processAmbe2450Dataf, mbe_processAmbe2450Data};
static const struct golden_ambe_codec golden_ambe2400_codec = {mbe_processAmbe2400Dataf, mbe_processAmbe2400Data};

#endif /* MBELIB_TESTS_GOLDEN_SEQUENCES_H */
