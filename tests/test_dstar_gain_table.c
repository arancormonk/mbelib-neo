// SPDX-License-Identifier: GPL-2.0-or-later AND ISC
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 *
 * Gain table from mbelib (https://github.com/szechyjs/mbelib), ISC license:
 * Copyright (C) 2010 mbelib Author
 * GPG Key ID: 0xEA5EFE2C (9E7A 5527 9CDC EBF7 BF1B  D772 4F98 E863 EA5E FE2C)
 * Permission notice and disclaimer: docs/upstream-mbelib-attribution.md
 */

/*
 * D-STAR's gain table AmbePlusDg[64] (docs/dvsi-parity.md, "D-STAR gain"):
 * gamma = 2 Dg[b2] - 0.09, the decoder and the encoder reading one table.
 *
 * - The table: the 32 even entries pinned by bit pattern to the values the
 *   library has always had (each a multiple of 1/4096 to six decimals), every
 *   odd entry the even entry before it plus 0.068 within the float rounding of
 *   its six-decimal literal and pinned by bit pattern to that literal, and the
 *   64 entries strictly increasing (entry 63 above entry 62).
 * - The decoder: gamma for all 64 values of the field through the public
 *   parameter decoder, on a constructed frame after two histories, against
 *   2 Dg[b2] - 0.09 formed here from this test's own copy of the table.
 * - The encoder: the shared gain quantizer with D-STAR's tables picks, at
 *   every level of both tables, the index nearest by this test's copy of the
 *   new levels and plays that level; at the new levels of entries 3, 5, 61 and
 *   63 the old levels would pick 2, 4, 60 and 62 (found by enumeration), and
 *   at every odd index the two tables' levels differ. Then the public encoder
 *   over a level sweep, its bits decoded by the public decoder: gamma equal by
 *   bit pattern on every frame, and every odd index from 1 to 53 sent, so an
 *   encoder that quantized against other levels than the decoder plays fails.
 * - D-STAR's own gain step (mbe_ambe2400_enc_quantize_gain(), which the
 *   encoder calls): its 0.5 log2 L table; the review's private input (L 21,
 *   gamma(-1) 0, mean_a 0x4107cc6c) at 62, the four targets beside the 62/63
 *   midpoint on their own sides, a target above the top level, below the
 *   first, 1e8 and a NaN at their stated indices, in every build; beside each
 *   of the 63 midpoints at every L, the shared quantizer and the pinned
 *   decision equal where the build evaluates float arithmetic as written
 *   (FLT_EVAL_METHOD 0, no fast-math in the library) and the platform's
 *   0.5 log2f(L), which the shared quantizer reads, is the table's (under
 *   glibc every L), counted elsewhere.
 * - Exact where: the table against the double log2() rounded to float, by
 *   bits everywhere; against this platform's log2f() by bits under glibc,
 *   within one float step elsewhere (MSVC's and macOS's libm cannot be run
 *   here).
 * - The public encoder on PCM well above the 62/63 midpoint (+-0.1, target
 *   0.167 above it in table units) sends 63 with its gamma; the review's
 *   public input, whose target lies within the builds' analysis differences
 *   of the midpoint, is printed, not required.
 */
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h> /* also defines __GLIBC__ with glibc (the log2f() comparisons below) */
#include <string.h>
/* IWYU pragma: no_include <features.h> (glibc's own header; __GLIBC__ comes with <stdio.h>, and other C libraries
 * have no such header) */

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include "ambe3600x2400_const.h"
#include "ambe_encoder.h"
#include "mbelib-neo/mbelib.h"

/* The 32 even entries, as the library has had them since before this change
 * (literals as in ambe3600x2400_const.h, converted to float alike). */
static const float even_entries[32] = {0.000000, 0.215088, 0.590088, 0.879395, 1.092285, 1.236572, 1.376465, 1.516357,
                                       1.669189, 1.803223, 1.943359, 2.092041, 2.248535, 2.399902, 2.568115, 2.732910,
                                       2.885010, 3.014893, 3.131348, 3.268311, 3.407471, 3.548340, 3.684814, 3.829834,
                                       3.985352, 4.144043, 4.302734, 4.478027, 4.650635, 4.851074, 5.071777, 5.352783};

/* The 32 odd entries: the even entry before plus 0.068, to six decimals. */
static const float odd_entries[32] = {0.068000, 0.283088, 0.658088, 0.947395, 1.160285, 1.304572, 1.444465, 1.584357,
                                      1.737189, 1.871223, 2.011359, 2.160041, 2.316535, 2.467902, 2.636115, 2.800910,
                                      2.953010, 3.082893, 3.199348, 3.336311, 3.475471, 3.616340, 3.752814, 3.897834,
                                      4.053352, 4.212043, 4.370734, 4.546027, 4.718635, 4.919074, 5.139777, 5.420783};

/* The odd entries the library had before (the even entry before plus 0.5495
 * of the step to the next, entry 63 repeating 62), for the encoder case. */
static const float old_odd_entries[32] = {
    0.118200, 0.421167, 0.749075, 0.996388, 1.171577, 1.313450, 1.453342, 1.600346, 1.742847, 1.880234, 2.025067,
    2.178042, 2.331718, 2.492343, 2.658677, 2.816496, 2.956386, 3.078890, 3.206615, 3.344785, 3.484885, 3.623339,
    3.764509, 3.915298, 4.072560, 4.231251, 4.399066, 4.572883, 4.760785, 4.972361, 5.226203, 5.352783};

#define DSTAR_GAIN_CONSTANT 0.068

static int failures;

static void
fail(const char* what, int index, double got, double want) {
    printf("FAIL %s: index %d: %.9g, expected %.9g\n", what, index, got, want);
    failures++;
}

static uint32_t
float_bits(float x) {
    uint32_t u;
    memcpy(&u, &x, sizeof(u));
    return u;
}

static int
float_bits_equal(float a, float b) {
    return float_bits(a) == float_bits(b);
}

static float
table_entry(int k) {
    return (k % 2 == 0) ? even_entries[k / 2] : odd_entries[k / 2];
}

static float
old_table_entry(int k) {
    return (k % 2 == 0) ? even_entries[k / 2] : old_odd_entries[k / 2];
}

/* gamma as the decoder forms it: one float product (exact: times 2) and one
 * float sum, stored, with the offset the float nearest -0.09 (stored too: the
 * constant -0.09f is -0.09 itself where float constants are evaluated wider). */
static float
expected_gamma(float dg) {
    volatile float twice = 2.0f * dg;
    volatile float offset = -0.09f;
    volatile float gamma = twice + offset;
    return gamma;
}

/* Half a float step at x: the most a six-decimal literal moves on conversion. */
static double
half_ulp(float x) {
    return 0.5 * ((double)nextafterf(x, FLT_MAX) - (double)x);
}

static void
test_table_structure(void) {
    for (int k = 0; k < 32; k++) {
        const int even = 2 * k;
        if (!float_bits_equal(AmbePlusDg[even], even_entries[k])) {
            fail("even entry", even, AmbePlusDg[even], even_entries[k]);
        }
        /* A multiple of 1/4096 to six decimals: within 4096 * 0.5e-6 of a whole number of steps. */
        const double steps = (double)even_entries[k] * 4096.0;
        if (fabs(steps - floor(steps + 0.5)) > (4096.0 * 0.5e-6) + 1e-6) {
            fail("even entry off the 1/4096 grid", even, steps, floor(steps + 0.5));
        }
        const int odd = even + 1;
        if (!float_bits_equal(AmbePlusDg[odd], odd_entries[k])) {
            fail("odd entry", odd, AmbePlusDg[odd], odd_entries[k]);
        }
        /* The literal is the decimal even entry plus 0.068 exactly; each float
         * lies within half a step of its decimal. */
        const double offset = (double)AmbePlusDg[odd] - (double)AmbePlusDg[even];
        const double bound = half_ulp(AmbePlusDg[odd]) + half_ulp(AmbePlusDg[even]);
        if (!(fabs(offset - DSTAR_GAIN_CONSTANT) <= bound)) {
            fail("odd entry less the even entry before", odd, offset, DSTAR_GAIN_CONSTANT);
        }
    }
    for (int k = 0; k < 63; k++) {
        if (!(AmbePlusDg[k] < AmbePlusDg[k + 1])) {
            fail("table not increasing", k, AmbePlusDg[k], AmbePlusDg[k + 1]);
        }
    }
    printf("D-STAR gain table: 32 even entries pinned, 32 odd entries the even entry before plus %.3f, increasing\n",
           DSTAR_GAIN_CONSTANT);
}

/* gamma for every b2 through mbe_decodeAmbe2400Parms(), after two histories. */
static void
test_decoded_gain(void) {
    static const int b0_bits[7] = {0, 1, 2, 3, 4, 5, 48};
    static const int b2_bits[6] = {6, 7, 8, 9, 42, 43};
    static const float histories[2] = {-2.0f, 10.6f};
    for (int b2 = 0; b2 < 64; b2++) {
        for (int h = 0; h < 2; h++) {
            char ambe_d[49] = {0};
            for (int k = 0; k < 7; k++) {
                ambe_d[b0_bits[k]] = (char)((30 >> (6 - k)) & 1); /* a voice pitch */
            }
            for (int k = 0; k < 6; k++) {
                ambe_d[b2_bits[k]] = (char)((b2 >> (5 - k)) & 1);
            }
            mbe_parms cur, prev, enh;
            mbe_initMbeParms(&cur, &prev, &enh);
            prev.gamma = histories[h];
            const int status = mbe_decodeAmbe2400Parms(ambe_d, &cur, &prev);
            if (status != 0) {
                fail("decode status", b2, status, 0);
                continue;
            }
            const float want = expected_gamma(table_entry(b2));
            if (!float_bits_equal(cur.gamma, want)) {
                fail("decoded gamma", b2, cur.gamma, want);
            }
        }
    }
    puts("D-STAR decoder: gamma = 2 Dg[b2] - 0.09 for all 64 indices, by bit pattern");
}

static int
nearest_index(float target, int old_table) {
    int best = 0;
    float best_err = FLT_MAX;
    for (int c = 0; c < 64; c++) {
        const float err = fabsf((old_table ? old_table_entry(c) : table_entry(c)) - target);
        if (err < best_err) {
            best_err = err;
            best = c;
        }
    }
    return best;
}

/* A frame of 20 harmonics whose gain target is gamma_raw (as the encoder test's gain_frame()). */
static void
gain_frame(struct ambe_enc_frame* q, float gamma_raw) {
    memset(q, 0, sizeof(*q));
    q->L = 20;
    const float mean = gamma_raw - (0.5f * log2f(20.0f));
    for (int l = 1; l <= q->L; l++) {
        q->a[l] = mean + (0.05f * ((float)l - 10.5f));
    }
    ambe_enc_mean_amplitude(q);
}

static void
quantize_at(const struct ambe_enc_tables* t, const mbe_parms* prev, float level, int* index_differs) {
    struct ambe_enc_frame q;
    gain_frame(&q, expected_gamma(level));
    ambe_enc_quantize_gain(&q, t, prev);
    const int want = nearest_index(level, 0);
    if (q.b[2] != want) {
        fail("encoder index", want, q.b[2], want);
        return;
    }
    if (!float_bits_equal(q.gamma_q, expected_gamma(table_entry(want)))) {
        fail("encoder level", want, q.gamma_q, expected_gamma(table_entry(want)));
    }
    if (nearest_index(level, 1) != want) {
        (*index_differs)++;
    }
}

static void
test_encoder_levels(void) {
    const struct ambe_enc_tables* t = mbe_ambe2400_enc_tables();
    /* The encoder's copy of the table (its own translation unit's), entry by entry. */
    if (t->dg_count != 64) {
        fail("encoder table size", 0, t->dg_count, 64);
        return;
    }
    for (int k = 0; k < 64; k++) {
        if (!float_bits_equal(t->dg[k], table_entry(k))) {
            fail("encoder table entry", k, t->dg[k], table_entry(k));
        }
    }
    mbe_parms cur, prev, enh;
    mbe_initMbeParms(&cur, &prev, &enh);
    int differs = 0, level_differs = 0;
    for (int k = 0; k < 64; k++) {
        quantize_at(t, &prev, table_entry(k), &differs);
        quantize_at(t, &prev, old_table_entry(k), &differs);
        level_differs += !float_bits_equal(table_entry(k), old_table_entry(k));
    }
    /* The named case: entry 61's new level, 5.139777, is 0.068 from entry 60
     * and 0.086426 from the old entry 61, so the old levels send 60. */
    if (nearest_index(odd_entries[30], 1) != 60 || nearest_index(odd_entries[30], 0) != 61) {
        fail("index 61's case", 61, nearest_index(odd_entries[30], 1), 60);
    }
    if (differs != 4 || level_differs != 32) {
        fail("levels whose nearest old index differs", differs, level_differs, 32);
    }
    printf(
        "D-STAR encoder: each level quantized to the new table's nearest index (%d of 128 targets would take another "
        "index on the old levels, %d of 64 levels differ)\n",
        differs, level_differs);
}

/* The public encoder over a level sweep, decoded by the public decoder. */
static void
test_encoder_decoder_gamma(void) {
    enum { FRAMES = 400 };

    mbe_ambe2400_encoder* enc = mbe_ambe2400EncoderAlloc();
    if (enc == NULL) {
        fail("encoder allocation", 0, 0, 1);
        return;
    }
    mbe_parms e_cur, e_prev, e_enh, d_cur, d_prev, d_enh;
    mbe_initMbeParms(&e_cur, &e_prev, &e_enh);
    mbe_initMbeParms(&d_cur, &d_prev, &d_enh);
    static short pcm[160];
    int seen[64] = {0};
    double phase = 0.0;
    for (int f = 0; f < FRAMES; f++) {
        /* A 15-harmonic voice at 150 Hz, its level rising 60 dB over the sweep. */
        const double amp = 30000.0 * pow(10.0, (-60.0 + (60.0 * f / (FRAMES - 1))) / 20.0);
        for (int i = 0; i < 160; i++) {
            double v = 0.0;
            phase += 2.0 * M_PI * 150.0 / 8000.0;
            for (int h = 1; h <= 15; h++) {
                v += sin(h * phase) / h;
            }
            pcm[i] = (short)lrint(amp * v / 3.4);
        }
        char d[49];
        memset(d, 0, sizeof(d));
        const int r = mbe_encodeAmbe2400ParmsShort(enc, pcm, d, &e_cur, &e_prev);
        if (r != 0) {
            fail("encode status", f, r, 0);
            break;
        }
        const int b2 = (d[6] << 5) | (d[7] << 4) | (d[8] << 3) | (d[9] << 2) | (d[42] << 1) | d[43];
        const int dr = mbe_decodeAmbe2400Parms(d, &d_cur, &d_prev);
        if (dr == 0) {
            seen[b2] = 1;
            if (!float_bits_equal(d_cur.gamma, e_cur.gamma)) {
                fail("encoder and decoder gamma", b2, e_cur.gamma, d_cur.gamma);
            }
            if (!float_bits_equal(d_cur.gamma, expected_gamma(table_entry(b2)))) {
                fail("decoded gamma of the encoder's bits", b2, d_cur.gamma, expected_gamma(table_entry(b2)));
            }
        } else if (dr < 0) {
            fail("decode status", f, dr, 0);
        }
        mbe_moveMbeParms(&d_cur, &d_prev);
        mbe_moveMbeParms(&e_cur, &e_prev);
    }
    mbe_ambe2400EncoderFree(enc);
    /* The odd indices the sweep sends: every odd index from 1 to 53 (measured in the ten local configurations,
     * alike in each), each required; 55 to 63 lie above its top level. */
    int odd = 0, missing = 0;
    for (int k = 1; k < 64; k += 2) {
        odd += seen[k];
        if (!seen[k] && k <= 53) {
            fail("an odd index the sweep sends", k, 0, 1);
            missing++;
        }
    }
    printf("D-STAR encoder and decoder: gamma equal on %d frames, %d distinct odd indices sent:", FRAMES, odd);
    for (int k = 1; k < 64; k += 2) {
        if (seen[k]) {
            printf(" %d", k);
        }
    }
    printf("%s\n", missing ? " (some required index missing)" : "");
}

/* Whether this build evaluates float arithmetic as written (no fast-math in the library, FLT_EVAL_METHOD 0):
 * there the shared quantizer and D-STAR's pinned decision must agree on every target the sweep below forms. */
#if FLT_EVAL_METHOD == 0 && !defined(MBELIB_TEST_LIBRARY_FAST_MATH)
static const int ieee_build = 1;
#else
static const int ieee_build = 0;
#endif

static float
from_bits(uint32_t u) {
    float x;
    memcpy(&x, &u, sizeof(x));
    return x;
}

static float
stored(float x) {
    volatile float s = x;
    return s;
}

/* D-STAR's target, as its pinned decision forms it in IEEE float arithmetic, gamma(-1) 0: (mean_a + 0.5 log2 L
 * + 0.09) / 2, each step stored, 0.5 log2 L from the decision's own table (mbe_ambe2400_enc_half_log2(), glibc's
 * correctly rounded values), not this platform's log2f(), which the table makes the decision independent of. */
static float
dstar_target(float mean_a, int L) {
    const float gamma_raw = stored(mean_a + mbe_ambe2400_enc_half_log2(L));
    return stored(stored(gamma_raw - (-0.09f)) / 2.0f);
}

/* b2 from D-STAR's own gain step (mbe_ambe2400_enc_quantize_gain(), which the encoder calls) for a frame of L
 * harmonics, all at log2 amplitude mean_a, after gamma(-1) prev_gamma. */
static int
dstar_gain_index(float mean_a, int L, float prev_gamma, float* gamma_q) {
    struct ambe_enc_frame q;
    memset(&q, 0, sizeof(q));
    q.L = L;
    for (int l = 1; l <= L; l++) {
        q.a[l] = mean_a;
    }
    q.mean_a = mean_a;
    mbe_parms cur, prev, enh;
    mbe_initMbeParms(&cur, &prev, &enh);
    prev.gamma = prev_gamma;
    mbe_ambe2400_enc_quantize_gain(&q, &prev);
    if (gamma_q != NULL) {
        *gamma_q = q.gamma_q;
    }
    return q.b[2];
}

/* The same frame through the shared quantizer alone. */
static int
shared_gain_index(float mean_a, int L) {
    struct ambe_enc_frame q;
    memset(&q, 0, sizeof(q));
    q.L = L;
    for (int l = 1; l <= L; l++) {
        q.a[l] = mean_a;
    }
    q.mean_a = mean_a;
    mbe_parms cur, prev, enh;
    mbe_initMbeParms(&cur, &prev, &enh);
    ambe_enc_quantize_gain(&q, mbe_ambe2400_enc_tables(), &prev);
    return q.b[2];
}

/* Whether the platform's log2f() is glibc's, whose values at L 1..56 the table holds (correctly rounded). */
#if defined(__GLIBC__)
static const int glibc_libm = 1;
#else
static const int glibc_libm = 0;
#endif

/* 0.5 log2f(L) as the shared quantizer forms it with this platform's libm. */
static float
platform_half_log2(int L) {
    return stored(0.5f * stored(log2f((float)L)));
}

/* Whether this platform's 0.5 log2f(L) is the table's entry, by bits. */
static int
platform_matches_table(int L) {
    return float_bits_equal(mbe_ambe2400_enc_half_log2(L), platform_half_log2(L));
}

/* Whether b is a or one of its neighbouring floats. */
static int
within_one_step(float a, float b) {
    return float_bits_equal(nextafterf(a, FLT_MAX), b) || float_bits_equal(nextafterf(a, -FLT_MAX), b);
}

/* The table of 0.5 log2 L the pinned decision reads: by bits against the double log2() rounded to float
 * everywhere (a correctly rounded double result rounded once); against this platform's log2f() by bits under
 * glibc and within one float step elsewhere (another libm may be a step off at some L, the library still right:
 * the table is what makes the decision independent of the libm), the L that differ counted. */
static void
test_half_log2_table(void) {
    int platform_differs = 0;
    for (int L = 1; L <= 56; L++) {
        const float lib = mbe_ambe2400_enc_half_log2(L);
        const float exact = (float)(0.5 * log2((double)L));
        if (!float_bits_equal(lib, exact)) {
            fail("0.5 log2 L table against the double log2()", L, lib, exact);
        }
        const float libm = platform_half_log2(L);
        if (!float_bits_equal(lib, libm)) {
            platform_differs++;
            if (glibc_libm || !within_one_step(lib, libm)) {
                fail("0.5 log2 L table against this platform's log2f()", L, lib, libm);
            }
        }
    }
    printf("D-STAR encoder: 0.5 log2 L for L 1..56 equal to the correctly rounded value; this platform's 0.5 log2f(L) "
           "differs at %d L (%s)\n",
           platform_differs, glibc_libm ? "glibc: required 0" : "not glibc: one float step allowed");
}

/* The 62/63 midpoint and the rules, through D-STAR's own gain step. */
static void
test_pinned_boundary(void) {
    /* The review's inputs: L 21, gamma(-1) 0, mean_a 0x4107cc6c (target just under the midpoint). */
    float gq = 0.0f;
    const int review = dstar_gain_index(from_bits(0x4107cc6cu), 21, 0.0f, &gq);
    if (review != 62 || !float_bits_equal(gq, expected_gamma(table_entry(62)))) {
        fail("the review's private input (62)", review, gq, expected_gamma(table_entry(62)));
    }
    /* The two targets on each side of the midpoint (5.38678312301635742 in table units, exact in binary64): the
     * mean_a whose stored target is each of the four floats nearest it, found by stepping mean_a. */
    const double mid = 0.5 * ((double)table_entry(62) + (double)table_entry(63));
    const float below = nextafterf((float)mid, 0.0f);
    const float target_floats[4] = {nextafterf(below, 0.0f), below, nextafterf(below, FLT_MAX),
                                    nextafterf(nextafterf(below, FLT_MAX), FLT_MAX)};
    int found = 0;
    float m = from_bits(0x4107cc6cu - 64u);
    for (int step = 0; step < 256 && found < 4; step++, m = nextafterf(m, FLT_MAX)) {
        const float t = dstar_target(m, 21);
        for (int k = 0; k < 4; k++) {
            if (float_bits_equal(t, target_floats[k])) {
                const int want = ((double)t > mid) ? 63 : 62;
                const int got = dstar_gain_index(m, 21, 0.0f, NULL);
                if (got != want) {
                    fail("a target beside the 62/63 midpoint", got, (double)t, mid);
                }
                found++;
            }
        }
    }
    if (found != 4) {
        fail("targets found beside the midpoint", found, found, 4);
    }

    /* By rule: above the top level, below the first, a huge target, a NaN. */
    static const struct {
        uint32_t mean_a;
        int want;
        const char* what;
    } rules[] = {{0x41100000u /* 9.0 */, 63, "above the top level"},
                 {0xC0A00000u /* -5.0 */, 0, "below the first level"},
                 {0x4CBEBC20u /* 1e8 */, 63, "a huge target"},
                 {0x7FC00000u /* NaN */, 0, "a NaN"}};

    for (size_t k = 0; k < sizeof(rules) / sizeof(rules[0]); k++) {
        const int got = dstar_gain_index(from_bits(rules[k].mean_a), 21, 0.0f, &gq);
        if (got != rules[k].want || !float_bits_equal(gq, expected_gamma(table_entry(rules[k].want)))) {
            fail(rules[k].what, got, gq, rules[k].want);
        }
    }
    printf("D-STAR encoder: the review's input sends 62, four targets beside the 62/63 midpoint on their sides, "
           "above the top level 63, below the first 0, 1e8 63, NaN 0\n");
}

/* Near every midpoint, at every harmonic count: the shared quantizer and D-STAR's pinned decision (exactly equal
 * where the build evaluates as written; counted elsewhere). */
static void
test_pinned_agrees(void) {
    long n = 0, differ = 0, n_other = 0, differ_other = 0;
    for (int L = 1; L <= 56; L++) {
        /* Only where the shared quantizer's 0.5 log2f(L) is the table's can the two be required to agree. */
        const int same_table = platform_matches_table(L);
        for (int c = 0; c < 63; c++) {
            const double mid = 0.5 * ((double)table_entry(c) + (double)table_entry(c + 1));
            /* mean_a whose target is near the midpoint: 2 mid - 0.09 - 0.5 log2 L. */
            float m = (float)((2.0 * mid) - 0.09 - (0.5 * log2((double)L)));
            for (int k = 0; k < 32; k++) {
                m = nextafterf(m, -FLT_MAX);
            }
            for (int k = 0; k < 65; k++, m = nextafterf(m, FLT_MAX)) {
                const int d = shared_gain_index(m, L) != dstar_gain_index(m, L, 0.0f, NULL);
                if (same_table) {
                    n++;
                    differ += d;
                } else {
                    n_other++;
                    differ_other += d;
                }
            }
        }
    }
    if (ieee_build && differ != 0) {
        fail("the shared and the pinned decision", (int)differ, (double)differ, 0);
    }
    printf("D-STAR encoder: shared and pinned decisions differ on %ld of %ld targets beside the 63 midpoints at the L "
           "where this platform's 0.5 log2f(L) is the table's (%s), and on %ld of %ld at the other L (counted)\n",
           differ, n, ieee_build ? "required 0 in this build" : "counted only in this build", differ_other, n_other);
}

/* +-A on a 32-bit generator's top bit, the frame the review built: s = 1664525 s + 1013904223 from 7. */
static void
review_frame(float* x, float a) {
    uint32_t s = 7u;
    for (int i = 0; i < 160; i++) {
        s = (1664525u * s) + 1013904223u;
        x[i] = ((s & 0x80000000u) != 0u) ? a : -a;
    }
}

static int
wire_b2(const char* d) {
    return (d[6] << 5) | (d[7] << 4) | (d[8] << 3) | (d[9] << 2) | (d[42] << 1) | d[43];
}

/* The same frame several times through the public encoder; b2 of each, decoded gamma of the last. */
static void
encode_repeated(float a, int frames, int* b2, float* gamma) {
    mbe_ambe2400_encoder* enc = mbe_ambe2400EncoderAlloc();
    if (enc == NULL) {
        fail("encoder allocation", 0, 0, 1);
        return;
    }
    mbe_parms e_cur, e_prev, e_enh, d_cur, d_prev, d_enh;
    mbe_initMbeParms(&e_cur, &e_prev, &e_enh);
    mbe_initMbeParms(&d_cur, &d_prev, &d_enh);
    float x[160];
    review_frame(x, a);
    for (int f = 0; f < frames; f++) {
        char d[49];
        memset(d, 0, sizeof(d));
        const int r = mbe_encodeAmbe2400Parms(enc, x, d, &e_cur, &e_prev);
        if (r != 0) {
            fail("encode status", f, r, 0);
            break;
        }
        const int dr = mbe_decodeAmbe2400Parms(d, &d_cur, &d_prev);
        if (dr != 0) {
            fail("decode status", f, dr, 0);
            break;
        }
        b2[f] = wire_b2(d);
        *gamma = d_cur.gamma;
        mbe_moveMbeParms(&e_cur, &e_prev);
        mbe_moveMbeParms(&d_cur, &d_prev);
    }
    mbe_ambe2400EncoderFree(enc);
}

/* Index 63 on the wire from public PCM well above the 62/63 midpoint; and what this build sends for the review's
 * input, whose target lies within the builds' analysis differences of the midpoint (printed, not required). */
static void
test_public_index_63(void) {
    int b2[8] = {-1, -1, -1, -1, -1, -1, -1, -1};
    float gamma = 0.0f;
    encode_repeated(0.1f, 8, b2, &gamma);
    for (int f = 3; f < 8; f++) {
        if (b2[f] != 63) {
            fail("public input above the midpoint: wire index", f, b2[f], 63);
        }
    }
    if (!float_bits_equal(gamma, expected_gamma(table_entry(63)))) {
        fail("public input above the midpoint: decoded gamma", 63, gamma, expected_gamma(table_entry(63)));
    }
    int r[4] = {-1, -1, -1, -1};
    float rg = 0.0f;
    encode_repeated(from_bits(0x3da26c50u), 4, r, &rg);
    printf("D-STAR encoder: +-0.1 PCM sends 63 on frames 4..8; the review's input (+-0x3da26c50, four frames) "
           "sends %d %d %d %d in this build\n",
           r[0], r[1], r[2], r[3]);
}

int
main(void) {
    test_table_structure();
    test_decoded_gain();
    test_encoder_levels();
    test_encoder_decoder_gamma();
    test_half_log2_table();
    test_pinned_boundary();
    test_pinned_agrees();
    test_public_index_63();
    if (failures != 0) {
        printf("%d failure(s)\n", failures);
        return 1;
    }
    puts("ALL OK");
    return 0;
}
