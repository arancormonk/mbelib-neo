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
 * @brief Where each path's output clips: D-STAR, P25 and AMBE 3600x2450 at
 *        int16 full scale, as DVSI's decoders clip; ProVoice, the public
 *        synthesizers and mbe_floattoshort() at 0.95 of full scale.
 *
 * Loud streams of each of the three codecs (voiced speech driven past full
 * scale, and a loud tone), through every entry point of theirs (data, hard
 * frame and soft frame, float and 16-bit), with the same parameter bits:
 *  - the float entry points give the same samples, every one within the
 *    float scale's full-scale bounds, 32767 / 7 = 4681 and the float nearest
 *    -32768 / 7, -4681.14306640625; the stream reaches both bounds, and passes
 *    the old limit (0.95 of full scale, (32767 * 0.95) / 7);
 *  - the 16-bit entry points give, on every sample, the float sample scaled by
 *    7, rounded to nearest (halves away from zero) and saturated at int16's
 *    range, computed here; the stream reaches +32767 and -32768 (not -32767).
 * ProVoice on the P25 loud speech's bits (its flag through the IMBE 4400 data
 * path), the public tone synthesizers on the loud tones' bits, the public
 * speech synthesizer on a loud model and mbe_floattoshort() on the loud
 * streams' float samples stay at the old limit and reach it: float within
 * +-(32767 * 0.95) / 7, 16-bit truncated within +-31128.
 * That a stream which stays under the old limit comes out byte for byte as
 * before is pinned by test_golden_pcm (its D-STAR, AMBE 3600x2450 and P25
 * sequences stay under it), the order of a mix and its limit on rate 33 by
 * test_ambe2450_frame_types, and the 16-bit conversion's edges by
 * test_pcm_rounding.
 */

#include <assert.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "ambe3600x2400_internal.h"
#include "imbe4400_internal.h"
#include "mbe_adaptive.h"
#include "mbe_tone.h"
#include "mbelib-neo/mbelib.h"
#include "running_extrema.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define FRAMES       24
#define UPPER        4681.0f
#define LOWER        (-4681.14306640625f)
/* The old limit, (32767 * 0.95) / 7 with each step rounded to float, as the
 * float it is (0x458af79a): the expression itself is a wider value where a
 * build evaluates float constants in double or long double
 * (FLT_EVAL_METHOD 1 or 2 with constants evaluated to that format), one the
 * library's limited samples lie above. test_headroom_value() derives it. */
#define HEADROOM     4446.9501953125f
#define HEADROOM_PCM 31128

static uint32_t rng_state;

static uint32_t
rnd(void) {
    rng_state ^= rng_state << 13;
    rng_state ^= rng_state >> 17;
    rng_state ^= rng_state << 5;
    return rng_state;
}

/* An assertion that names its caller's line on stderr (the assert itself
 * names this function's), so a failure in a log says which check failed. */
static void
require_at(int condition, int line) {
    if (!condition) {
        fprintf(stderr, "test_output_clip: check failed at line %d\n", line);
    }
    assert(condition);
    (void)condition;
}

#define require(condition) require_at((condition), __LINE__)

static int
same_float(float a, float b) {
    uint32_t x, y;
    memcpy(&x, &a, sizeof(x));
    memcpy(&y, &b, sizeof(y));
    return x == y;
}

/* The scaled sample 7 x as a float (stored, so that x87 keeps no excess). */
static double
scaled(float x) {
    volatile float s = x * 7.0f;
    return (double)s;
}

/* 7 x rounded to nearest, halves away from zero, saturated at int16's range,
 * in double (exact for a float under 2^52; anything larger saturates). */
static short
nearest16(float x) {
    const double s = scaled(x);
    const double r = (s < 0.0) ? -floor(0.5 - s) : floor(s + 0.5);
    return (short)((r > 32767.0) ? 32767 : ((r < -32768.0) ? -32768 : (int)r));
}

/* mbe_floattoshort()'s conversion: 7 x limited to +-(32767 * 0.95), then
 * truncated toward zero. */
static short
truncated16(float x) {
    const double limit = (double)(32767.0f * 0.95f);
    const double s = scaled(x);
    const double v = (s > limit) ? limit : ((s < -limit) ? -limit : s);
    return (short)(int)v;
}

/* HEADROOM is (32767 * 0.95) / 7 formed in float, each step stored, so
 * that no excess precision survives it. */
static void
test_headroom_value(void) {
    volatile float product = 32767.0f;
    product = product * 0.95f;
    volatile float quotient = product;
    quotient = quotient / 7.0f;
    const float value = quotient;
    require(same_float(value, HEADROOM));
}

/* ---- parameter bits ---- */

static void
dstar_put(char d[49], int b0, int b2) {
    static const int b2_bits[6] = {6, 7, 8, 9, 42, 43};
    for (int i = 0; i < 6; ++i) {
        d[i] = (char)((b0 >> (6 - i)) & 1);
        d[b2_bits[i]] = (char)((b2 >> (5 - i)) & 1);
    }
    d[48] = (char)(b0 & 1);
}

/* Loud D-STAR speech: the largest gain index, every band voiced. */
static void
dstar_speech(char d[49], int f) {
    for (int i = 0; i < 49; ++i) {
        d[i] = (char)(rnd() & 1u);
    }
    dstar_put(d, 40 + (f % 20), 63);
    d[38] = d[39] = d[40] = d[41] = 1;
}

/* A D-STAR DTMF tone (index 130) at the largest volume. */
static void
dstar_tone(char d[49], int f) {
    (void)f;
    memset(d, 0, 49);
    dstar_put(d, 126, 0);
    mbe_ambe2400_set_tone_index(d, 130);
    mbe_tone_dstar_set_volume(d, 255);
}

/* Bit positions of b0..b8 in the AMBE 3600x2450 parameter vector. */
static const int r33_b0[] = {0, 1, 2, 3, 37, 38, 39};
static const int r33_b1[] = {4, 5, 6, 7, 35};
static const int r33_b2[] = {8, 9, 10, 11, 36};

static void
put_field(char d[49], const int* bits, int count, int value) {
    for (int i = 0; i < count; ++i) {
        d[bits[i]] = (char)((value >> (count - 1 - i)) & 1);
    }
}

/* Loud rate-33 speech: the largest gain index, V/UV row 0 (every band
 * voiced), the spectral fields drawn at random. */
static void
r33_speech(char d[49], int f) {
    for (int i = 0; i < 49; ++i) {
        d[i] = (char)(rnd() & 1u);
    }
    put_field(d, r33_b0, 7, 30 + ((f * 7) % 60));
    put_field(d, r33_b1, 5, 0);
    put_field(d, r33_b2, 5, 31);
}

static void
put_bits(char d[49], int pos, int value, int n) {
    for (int i = 0; i < n; ++i) {
        d[pos + i] = (char)((value >> (n - 1 - i)) & 1);
    }
}

/* A rate-33 tone frame (TIA-102.BABA-1 Table 10 layout): ID 32 (a single
 * tone) at AD 127. */
static void
r33_tone(char d[49], int f) {
    const int id = 32, ad = 127;
    (void)f;
    memset(d, 0, 49);
    put_bits(d, 0, 63, 6);
    put_bits(d, 6, ad >> 1, 6);
    put_bits(d, 12, id, 8);
    put_bits(d, 20, id >> 4, 4);
    put_bits(d, 24, id, 4);
    put_bits(d, 28, id >> 1, 7);
    put_bits(d, 35, id, 1);
    put_bits(d, 36, id, 8);
    put_bits(d, 44, ad, 1);
    put_bits(d, 45, 0, 4);
}

/* L and K of P25 pitch code b0 (TIA-102.BABA eqs 46-48). */
static int
p25_harmonics(int b0, int* K) {
    const float w0 = (float)(4 * M_PI) / (float)((float)b0 + 39.5);
    const int L = (int)(0.9254 * (int)((M_PI / w0) + 0.25));
    *K = (L < 37) ? (L + 2) / 3 : 12;
    return L;
}

/* A P25 frame sequence's history: each frame is quantized against the model
 * the frame before decodes to. */
static mbe_parms p25_history;

static void
p25_frame(char imbe_d[88], int b0, unsigned word, const float logm[57]) {
    int K;
    (void)p25_harmonics(b0, &K);
    unsigned char bands[12] = {0};
    for (int band = 1; band <= K; ++band) {
        bands[band - 1] = (unsigned char)((word >> (K - band)) & 1u);
    }
    mbe_imbe4400_quantize_amplitudes(b0, bands, logm, &p25_history, 0, imbe_d);
    mbe_parms cur = p25_history, prev = p25_history;
    require(mbe_decodeImbe4400Parms(imbe_d, &cur, &prev) == 0);
    p25_history = cur;
}

/* Loud P25 speech: b0 80, every band voiced, the first six harmonics at log2
 * magnitude 14 and the rest at 6. */
static void
p25_speech(char imbe_d[88], int f) {
    float logm[57];
    (void)f;
    for (int l = 0; l < 57; ++l) {
        logm[l] = (l >= 1 && l <= 6) ? 14.0f : 6.0f;
    }
    p25_frame(imbe_d, 80, 0xFFFu, logm);
}

/* A P25 DTMF 1 tone sent as voice frames (b0 53, voicing word 1110000,
 * harmonics 4 and 7 at log2 magnitude 15, the rest at 2). */
static void
p25_tone(char imbe_d[88], int f) {
    float logm[57];
    (void)f;
    for (int l = 0; l < 57; ++l) {
        logm[l] = (l == 4 || l == 7) ? 15.0f : 2.0f;
    }
    p25_frame(imbe_d, 53, 0x70u, logm);
}

/* ---- entry points ---- */

enum codec { DSTAR, R33, P25, PROVOICE_DATA };

enum entry { DATA, FRAME, SOFT, ENTRIES };

static void
soft_of(const char* bits, mbe_soft_bit* soft, int n) {
    for (int i = 0; i < n; ++i) {
        soft[i].bit = (uint8_t)bits[i];
        soft[i].reliability = 255;
    }
}

/* One frame of parameter bits `d` through codec `c`'s entry point `e`, float
 * (pcm NULL) or 16-bit. */
static void
play(enum codec c, enum entry e, const char* d, float* out, short* pcm, mbe_parms s[3]) {
    mbe_process_result r;
    mbe_initProcessResult(&r);
    int rc = -1;
    if (c == DSTAR || c == R33) {
        char fr[4][24], ad[49];
        mbe_soft_bit soft[4][24];
        require(((c == DSTAR) ? mbe_encodeAmbe3600x2400Frame(d, fr) : mbe_encodeAmbe3600x2450Frame(d, fr)) == 0);
        for (int row = 0; row < 4; ++row) {
            soft_of(fr[row], soft[row], 24);
        }
        if (c == DSTAR) {
            if (e == DATA) {
                rc = pcm ? mbe_processAmbe2400Data(pcm, &r, d, &s[0], &s[1], &s[2])
                         : mbe_processAmbe2400Dataf(out, &r, d, &s[0], &s[1], &s[2]);
            } else if (e == FRAME) {
                rc = pcm ? mbe_processAmbe3600x2400Frame(pcm, &r, (const char (*)[24])fr, ad, &s[0], &s[1], &s[2])
                         : mbe_processAmbe3600x2400Framef(out, &r, (const char (*)[24])fr, ad, &s[0], &s[1], &s[2]);
            } else {
                rc = pcm ? mbe_processAmbe3600x2400SoftFrame(pcm, &r, (const mbe_soft_bit(*)[24])soft, ad, &s[0], &s[1],
                                                             &s[2])
                         : mbe_processAmbe3600x2400SoftFramef(out, &r, (const mbe_soft_bit(*)[24])soft, ad, &s[0],
                                                              &s[1], &s[2]);
            }
        } else {
            if (e == DATA) {
                rc = pcm ? mbe_processAmbe2450Data(pcm, &r, d, &s[0], &s[1], &s[2])
                         : mbe_processAmbe2450Dataf(out, &r, d, &s[0], &s[1], &s[2]);
            } else if (e == FRAME) {
                rc = pcm ? mbe_processAmbe3600x2450Frame(pcm, &r, (const char (*)[24])fr, ad, &s[0], &s[1], &s[2])
                         : mbe_processAmbe3600x2450Framef(out, &r, (const char (*)[24])fr, ad, &s[0], &s[1], &s[2]);
            } else {
                rc = pcm ? mbe_processAmbe3600x2450SoftFrame(pcm, &r, (const mbe_soft_bit(*)[24])soft, ad, &s[0], &s[1],
                                                             &s[2])
                         : mbe_processAmbe3600x2450SoftFramef(out, &r, (const mbe_soft_bit(*)[24])soft, ad, &s[0],
                                                              &s[1], &s[2]);
            }
        }
    } else {
        char fr[8][23], pd[88];
        mbe_soft_bit soft[8][23];
        require(mbe_encodeImbe7200x4400Frame(d, fr) == 0);
        for (int row = 0; row < 8; ++row) {
            soft_of(fr[row], soft[row], 23);
        }
        if (c == PROVOICE_DATA) {
            r.flags |= MBE_PROCESS_FLAG_PROVOICE;
            rc = pcm ? mbe_processImbe4400Data(pcm, &r, d, &s[0], &s[1], &s[2])
                     : mbe_processImbe4400Dataf(out, &r, d, &s[0], &s[1], &s[2]);
        } else if (e == DATA) {
            rc = pcm ? mbe_processImbe4400Data(pcm, &r, d, &s[0], &s[1], &s[2])
                     : mbe_processImbe4400Dataf(out, &r, d, &s[0], &s[1], &s[2]);
        } else if (e == FRAME) {
            rc = pcm ? mbe_processImbe7200x4400Frame(pcm, &r, (const char (*)[23])fr, pd, &s[0], &s[1], &s[2])
                     : mbe_processImbe7200x4400Framef(out, &r, (const char (*)[23])fr, pd, &s[0], &s[1], &s[2]);
        } else {
            rc = pcm ? mbe_processImbe7200x4400SoftFrame(pcm, &r, (const mbe_soft_bit(*)[23])soft, pd, &s[0], &s[1],
                                                         &s[2])
                     : mbe_processImbe7200x4400SoftFramef(out, &r, (const mbe_soft_bit(*)[23])soft, pd, &s[0], &s[1],
                                                          &s[2]);
        }
    }
    require(rc >= 0);
    require((r.flags & MBE_PROCESS_FLAG_MUTE) == 0u);
}

/* A stream: FRAMES frames of parameter bits, and their output through every
 * entry point. */
struct stream {
    char bits[FRAMES][88];
    float out[ENTRIES][FRAMES][160];
    short pcm[ENTRIES][FRAMES][160];
};

static struct stream stream_buffer;

static void
play_stream(struct stream* st, enum codec c, int entries) {
    for (int e = 0; e < entries; ++e) {
        mbe_parms f[3], p[3];
        mbe_initMbeParms(&f[0], &f[1], &f[2]);
        mbe_initMbeParms(&p[0], &p[1], &p[2]);
        for (int k = 0; k < FRAMES; ++k) {
            play(c, (enum entry)e, st->bits[k], st->out[e][k], NULL, f);
            play(c, (enum entry)e, st->bits[k], NULL, st->pcm[e][k], p);
        }
    }
}

struct reach {
    int upper, lower, past_old, pcm_upper, pcm_lower, pcm_minus_32767;
};

/* The float samples within the full-scale bounds and alike through every entry
 * point, the 16-bit ones the float ones rounded and saturated here. */
static struct reach
check_full_scale(const struct stream* st, const char* what) {
    struct reach r = {0, 0, 0, 0, 0, 0};
    for (int k = 0; k < FRAMES; ++k) {
        for (int n = 0; n < 160; ++n) {
            const float x = st->out[DATA][k][n];
            for (int e = 1; e < ENTRIES; ++e) {
                if (!same_float(st->out[e][k][n], x) || st->pcm[e][k][n] != st->pcm[DATA][k][n]) {
                    printf("%s: entry %d frame %d sample %d differs from the data path\n", what, e, k, n);
                    require(0);
                }
            }
            if (!(x <= UPPER && x >= LOWER)) {
                printf("%s: frame %d sample %d: %.9g beyond full scale\n", what, k, n, (double)x);
                require(0);
            }
            const short want = nearest16(x);
            if (st->pcm[DATA][k][n] != want) {
                printf("%s: frame %d sample %d: 16-bit %d, the float %.9g gives %d\n", what, k, n, st->pcm[DATA][k][n],
                       (double)x, want);
                require(0);
            }
            r.upper += same_float(x, UPPER);
            r.lower += same_float(x, LOWER);
            r.past_old += fabsf(x) > HEADROOM;
            r.pcm_upper += want == 32767;
            r.pcm_lower += want == -32768;
            r.pcm_minus_32767 += want == -32767;
        }
    }
    printf("%s: %d samples past the old limit, %d at +32767 (float 32767 / 7), %d at -32768 (float -32768 / 7)\n", what,
           r.past_old, r.pcm_upper, r.pcm_lower);
    require(r.upper > 0 && r.lower > 0 && r.past_old > 0 && r.pcm_upper > 0 && r.pcm_lower > 0);
    return r;
}

static void
fill(struct stream* st, void (*gen)(char*, int), uint32_t seed) {
    rng_state = seed;
    for (int k = 0; k < FRAMES; ++k) {
        memset(st->bits[k], 0, sizeof(st->bits[k]));
        gen(st->bits[k], k);
    }
}

/* The float samples of `frames` frames within the old limit and reaching it
 * on each side; mbe_floattoshort() on them within +-31128, reaching both. */
static void
check_headroom(const float x[][160], int frames, const char* what) {
    int upper = 0, lower = 0, pcm_upper = 0, pcm_lower = 0;
    for (int k = 0; k < frames; ++k) {
        short pcm[160];
        mbe_floattoshort(x[k], pcm);
        for (int j = 0; j < 160; ++j) {
            const float v = x[k][j];
            require(fabsf(v) <= HEADROOM);
            upper += same_float(v, HEADROOM);
            lower += same_float(v, -HEADROOM);
            require(pcm[j] == truncated16(v) && pcm[j] >= -HEADROOM_PCM && pcm[j] <= HEADROOM_PCM);
            pcm_upper += pcm[j] == HEADROOM_PCM;
            pcm_lower += pcm[j] == -HEADROOM_PCM;
        }
    }
    printf("%s: %d samples at +(32767 * 0.95) / 7, %d at -(32767 * 0.95) / 7\n", what, upper, lower);
    require(upper > 0 && lower > 0 && pcm_upper > 0 && pcm_lower > 0);
}

static void
test_codec(enum codec c, void (*gen)(char*, int), uint32_t seed, const char* what) {
    struct stream* st = &stream_buffer;
    fill(st, gen, seed);
    play_stream(st, c, ENTRIES);
    (void)check_full_scale(st, what);
    /* mbe_floattoshort() on the same float samples: the old limit. */
    int pcm_upper = 0, pcm_lower = 0;
    for (int k = 0; k < FRAMES; ++k) {
        short pcm[160];
        mbe_floattoshort(st->out[DATA][k], pcm);
        for (int n = 0; n < 160; ++n) {
            require(pcm[n] == truncated16(st->out[DATA][k][n]));
            pcm_upper += pcm[n] == HEADROOM_PCM;
            pcm_lower += pcm[n] == -HEADROOM_PCM;
        }
    }
    require(pcm_upper > 0 && pcm_lower > 0);
}

/* ProVoice on the P25 loud speech's bits, through the IMBE 4400 data path
 * with its flag: the old limit, and truncation. */
static void
test_provoice(void) {
    struct stream* st = &stream_buffer;
    mbe_parms a, b;
    mbe_initMbeParms(&p25_history, &a, &b);
    fill(st, p25_speech, 1u);
    mbe_parms f[3], p[3];
    mbe_initMbeParms(&f[0], &f[1], &f[2]);
    mbe_initMbeParms(&p[0], &p[1], &p[2]);
    int upper = 0, lower = 0;
    for (int k = 0; k < FRAMES; ++k) {
        play(PROVOICE_DATA, DATA, st->bits[k], st->out[0][k], NULL, f);
        play(PROVOICE_DATA, DATA, st->bits[k], NULL, st->pcm[0][k], p);
        for (int n = 0; n < 160; ++n) {
            const float x = st->out[0][k][n];
            require(fabsf(x) <= HEADROOM);
            require(st->pcm[0][k][n] == truncated16(x));
            upper += same_float(x, HEADROOM);
            lower += same_float(x, -HEADROOM);
        }
    }
    printf("provoice: %d samples at +(32767 * 0.95) / 7, %d at -(32767 * 0.95) / 7\n", upper, lower);
    require(upper > 0 && lower > 0);
}

/* ---- D-STAR's mixes ---- */

static int tones_sound(void);

/* One D-STAR frame through the float and the 16-bit data entry points from
 * twin states, the mute noise's generator seeded alike. */
static void
dstar_twin_frame(const char d[49], mbe_parms f[3], mbe_parms p[3], uint32_t seed, float out[160], short pcm[160]) {
    mbe_process_result r;
    mbe_initProcessResult(&r);
    mbe_setThreadRngSeed(seed);
    require(mbe_processAmbe2400Dataf(out, &r, d, &f[0], &f[1], &f[2]) >= 0);
    mbe_initProcessResult(&r);
    mbe_setThreadRngSeed(seed);
    require(mbe_processAmbe2400Data(pcm, &r, d, &p[0], &p[1], &p[2]) >= 0);
}

/* A mixed frame's samples within the full-scale bounds and its 16-bit twin
 * their conversion; returns how many of samples [0, span) pass the old limit
 * by more than 1 (more than the mute noise can add: 0.75 / 7). */
static int
check_mix(const float out[160], const short pcm[160], int span, const char* what) {
    int past = 0;
    for (int n = 0; n < 160; ++n) {
        if (!(out[n] <= UPPER && out[n] >= LOWER) || pcm[n] != nearest16(out[n])) {
            printf("%s: sample %d %.9g, 16-bit %d\n", what, n, (double)out[n], pcm[n]);
            require(0);
        }
        past += (n < span) && (fabsf(out[n]) > HEADROOM + 1.0f);
    }
    return past;
}

/* The three states of a D-STAR stream after one loud voice frame (its
 * unvoiced overlap as the frame leaves it; dstar_loud_overlap() installs the
 * caller's huge one). */
static void
dstar_loud_start(mbe_parms s[3], const char voice[49]) {
    float out[160];
    mbe_process_result r;
    mbe_initMbeParms(&s[0], &s[1], &s[2]);
    mbe_initProcessResult(&r);
    require(mbe_processAmbe2400Dataf(out, &r, voice, &s[0], &s[1], &s[2]) >= 0);
}

/* A caller's huge unvoiced overlap (`value`, +-1e7) in the last synthesized
 * frame, which drives the next frame's output past full scale. */
static void
dstar_loud_overlap(mbe_parms s[3], float value) {
    for (int i = 0; i < 256; ++i) {
        s[2].previousUw[i] = value;
    }
}

/* Whether this build plays AMBE tones, from the build option (NOTONES), not
 * from what the renderers do. */
static int
tones_built(void) {
#ifdef MBELIB_TEST_NOTONES
    return 0;
#else
    return 1;
#endif
}

/* The voice frame after a loud tone (D-STAR index `index` at volume 255)
 * under the tone's fading tail, past full scale (the overlap of `sign`). The tone's tail is
 * rendered here from the phases the tone left (the library's renderer
 * unlimited, the test's own full-scale limit): at sample 0 the voice has no
 * weight and the frame's sample is that tail's sample, bit for bit. Returns 1
 * when that sample lies past the old limit (a tail limited there would not
 * give it). */
static int
dstar_tail_case(const char voice[49], int index, float sign, uint32_t seed) {
    char tone[49];
    memset(tone, 0, 49);
    dstar_put(tone, 126, 0);
    mbe_ambe2400_set_tone_index(tone, index);
    mbe_tone_dstar_set_volume(tone, 255);
    mbe_parms f[3], p[3];
    float out[160], tail[160];
    short pcm[160];
    dstar_loud_start(f, voice);
    dstar_loud_overlap(f, sign * 1e7f);
    memcpy(p, f, sizeof(p));
    dstar_twin_frame(tone, f, p, seed, out, pcm);
    dstar_twin_frame(tone, f, p, seed, out, pcm);
    mbe_parms phases;
    memset(&phases, 0, sizeof(phases));
    phases.swn = f[1].swn;
    phases.tonePhase = f[1].tonePhase;
    mbe_renderToneDstarf(tail, &phases, index, 255, MBE_OUTPUT_UNLIMITED);
    const float t0 = (tail[0] > UPPER) ? UPPER : ((tail[0] < LOWER) ? LOWER : tail[0]);
    dstar_twin_frame(voice, f, p, seed, out, pcm);
    (void)check_mix(out, pcm, 80, "dstar voice under a tone's tail");
    require(same_float(out[0], t0));
    return fabsf(t0) > HEADROOM + 1.0f;
}

/*
 * D-STAR's mixes limited after the sum, each driven past full scale by a
 * caller's overlap of +1e7 and of -1e7, over 64 seeds of the mute noise: the
 * repeat limit's fade of the last frame under the mute noise (the 4th lost
 * frame, the float and the 16-bit streams each with its own history from the
 * loud frame on), a tone's first frame (index 6 at volume 255) fading in over
 * the repeat of the last frame, and the voice frame after a loud tone fading
 * in under the tail of a tone past full scale (indices 5 and 7, whose tails
 * start past the upper and the lower rail). Every sample within the bounds and its 16-bit
 * twin its conversion; the fade and the tone over speech reaching past the
 * old limit by more than the noise could add (a fade left at the old limit
 * does not), and the tail's first sample the tail at full scale
 * (dstar_tail_case()).
 */
static void
test_dstar_mixes(void) {
    char voice[49], lost[49], tone[49];
    memset(voice, 0, 49);
    dstar_put(voice, 40, 63);
    voice[38] = voice[39] = voice[40] = voice[41] = 1;
    memset(lost, 0, 49);
    dstar_put(lost, 125, 0);
    memset(tone, 0, 49);
    dstar_put(tone, 126, 0);
    mbe_ambe2400_set_tone_index(tone, 6);
    mbe_tone_dstar_set_volume(tone, 255);
    int fade_past = 0, enter_past = 0, tail_past = 0;
    for (int s = 0; s < 2; ++s) {
        const float sign = (s == 0) ? 1.0f : -1.0f;
        for (uint32_t seed = 1; seed <= 64; ++seed) {
            mbe_parms f[3], p[3];
            float out[160];
            short pcm[160];
            /* The repeat limit's fade: three lost frames, then the 4th. */
            dstar_loud_start(f, voice);
            memcpy(p, f, sizeof(p));
            for (int k = 0; k < 3; ++k) {
                dstar_twin_frame(lost, f, p, seed, out, pcm);
            }
            dstar_loud_overlap(f, sign * 1e7f);
            dstar_loud_overlap(p, sign * 1e7f);
            dstar_twin_frame(lost, f, p, seed, out, pcm);
            fade_past += check_mix(out, pcm, 80, "dstar repeat-limit fade");
            /* A tone's first frame over the repeat. */
            dstar_loud_start(f, voice);
            dstar_loud_overlap(f, sign * 1e7f);
            memcpy(p, f, sizeof(p));
            dstar_twin_frame(tone, f, p, seed, out, pcm);
            enter_past += check_mix(out, pcm, 80, "dstar tone over speech");
            /* The voice after a tone, under its tail. */
            /* Index 5's tail starts above the upper rail, 7's under the lower. */
            if (tones_built()) {
                tail_past += dstar_tail_case(voice, 5, sign, seed) + dstar_tail_case(voice, 7, sign, seed);
            }
        }
    }
    printf("dstar mixes: samples past the old limit by more than 1, repeat-limit fade %d, tone over speech %d; "
           "tails starting past it %d of %d\n",
           fade_past, enter_past, tail_past, tones_built() ? 256 : 0);
    require(fade_past > 0 && enter_past > 0 && (!tones_built() || tail_past == 256));
}

/* In a build without AMBE tones (NOTONES) the D-STAR and rate-33 tone streams
 * play no tone through any entry point: every 16-bit sample 0, every float
 * sample under half a 16-bit step, but for the first 80 samples of the first
 * tone frame, which fade out a repeat of the frame before in both codecs. */
static void
test_tones_silent(void) {
    struct stream* st = &stream_buffer;
    for (int c = 0; c < 2; ++c) {
        fill(st, (c == 0) ? dstar_tone : r33_tone, 1u);
        play_stream(st, (c == 0) ? DSTAR : R33, ENTRIES);
        for (int e = 0; e < ENTRIES; ++e) {
            for (int k = 0; k < FRAMES; ++k) {
                /* A tone's first frame fades the repeat of the last frame
                 * (the initial state's) out over its first 80 samples. */
                for (int n = (k == 0) ? 80 : 0; n < 160; ++n) {
                    require(fabsf(st->out[e][k][n]) < 0.5f / 7.0f && st->pcm[e][k][n] == 0);
                }
            }
        }
    }
    puts("tones: this build plays no AMBE tone (NOTONES): the tone streams are silent at 16 bits");
}

/* Whether this build plays tones: one built with NOTONES renders them as
 * silence, on every path. */
static int
tones_sound(void) {
    char d[49];
    float out[160];
    mbe_parms phases;
    memset(&phases, 0, sizeof(phases));
    r33_tone(d, 0);
    mbe_synthesizeTonef(out, d, &phases);
    float peak = 0.0f;
    for (int n = 0; n < 160; ++n) {
        peak = running_maxf(peak, fabsf(out[n]));
    }
    return peak > 1000.0f;
}

/* The public tone synthesizers on the loud tones' bits: the old limit. */
static void
test_public_tones(void) {
    char d[49];
    float out[4][160];
    mbe_parms tone;

    r33_tone(d, 0);
    memset(&tone, 0, sizeof(tone));
    for (int k = 0; k < 4; ++k) {
        mbe_synthesizeTonef(out[k], d, &tone);
    }
    check_headroom((const float (*)[160])out, 4, "mbe_synthesizeTonef()");

    dstar_tone(d, 0);
    memset(&tone, 0, sizeof(tone));
    for (int k = 0; k < 4; ++k) {
        mbe_synthesizeTonefdstar(out[k], d, &tone, 130);
    }
    check_headroom((const float (*)[160])out, 4, "mbe_synthesizeTonefdstar()");
}

/* The public speech synthesizer driven past the limit: the old limit. */
static void
test_public_speech(void) {
    float out[4][160];

    /* The TIA-102.BABA synthesis (mbe_synthesizeSpeechf(), float, and
     * mbe_synthesizeSpeech(), 16-bit) of the P25 loud speech's last decoded
     * model: eq 116 holds its amplitudes' sum under the threshold, so the
     * frame is driven past the limit by a caller's unvoiced overlap instead,
     * huge finite samples of either sign in its previousUw (which plays as
     * stored, test_subframe_synthesis). */
    mbe_parms prev, unused;
    mbe_initMbeParms(&p25_history, &prev, &unused);
    char imbe_d[88];
    for (int k = 0; k < 8; ++k) {
        p25_speech(imbe_d, k);
    }
    const mbe_parms model = p25_history;
    mbe_initMbeParms(&prev, &unused, &unused);
    for (int k = 0; k < 4; ++k) {
        mbe_parms c = model;
        if (k >= 2) {
            for (int n = 128; n < 256; n += 7) {
                prev.previousUw[n] = ((n / 7) % 2 == 0) ? 1e6f : -1e6f;
            }
        }
        mbe_parms cs = c, ps = prev;
        short pcm[160];
        mbe_setThreadRngSeed(7u);
        mbe_synthesizeSpeechf(out[k], &c, &prev);
        mbe_setThreadRngSeed(7u);
        mbe_synthesizeSpeech(pcm, &cs, &ps);
        for (int n = 0; n < 160; ++n) {
            require(pcm[n] == truncated16(out[k][n]));
        }
    }
    check_headroom((const float (*)[160])out, 4, "mbe_synthesizeSpeechf()");
}

int
main(void) {
    /* Unbuffered: the diagnostics printed before a failed check reach the log
     * on a C library that buffers a piped stdout fully (MSVC's), where the
     * abort would drop them. */
    setvbuf(stdout, NULL, _IONBF, 0);
    test_headroom_value();
    test_codec(DSTAR, dstar_speech, 197975u, "dstar speech");
    const int tones = tones_built();
    /* A build with tones plays them (a renderer silenced there fails). */
    require(tones_sound() == tones);
    if (tones) {
        test_codec(DSTAR, dstar_tone, 1u, "dstar tone");
    }
    test_codec(R33, r33_speech, 777u, "rate 33 speech");
    if (tones) {
        test_codec(R33, r33_tone, 1u, "rate 33 tone");
    }
    mbe_parms a, b;
    mbe_initMbeParms(&p25_history, &a, &b);
    test_codec(P25, p25_speech, 1u, "p25 speech");
    mbe_initMbeParms(&p25_history, &a, &b);
    test_codec(P25, p25_tone, 1u, "p25 tone");
    test_provoice();
    if (tones) {
        test_public_tones();
    } else {
        test_tones_silent();
    }
    test_dstar_mixes();
    test_public_speech();
    puts("output clip: D-STAR, P25 and rate 33 at int16 full scale through every entry point; ProVoice, the public "
         "synthesizers and mbe_floattoshort() at 0.95 of full scale");
    return 0;
}
