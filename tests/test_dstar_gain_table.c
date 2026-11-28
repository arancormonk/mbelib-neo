// SPDX-License-Identifier: GPL-2.0-or-later
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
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
 *   bit pattern on every frame, and at least MIN_ODD_INDICES distinct odd
 *   indices sent, so an encoder that quantized against other levels than the
 *   decoder plays fails.
 */
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include "ambe3600x2400_const.h"
#include "ambe3600x2400_internal.h"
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
#define MIN_ODD_INDICES     8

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
 * float sum, stored. */
static float
expected_gamma(float dg) {
    volatile float twice = 2.0f * dg;
    volatile float gamma = twice + (-0.09f);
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
        if (!float_bits_equal(AmbePlusDg[2 * k], even_entries[k])) {
            fail("even entry", 2 * k, AmbePlusDg[2 * k], even_entries[k]);
        }
        /* A multiple of 1/4096 to six decimals: within 4096 * 0.5e-6 of a whole number of steps. */
        const double steps = (double)even_entries[k] * 4096.0;
        if (fabs(steps - floor(steps + 0.5)) > (4096.0 * 0.5e-6) + 1e-6) {
            fail("even entry off the 1/4096 grid", 2 * k, steps, floor(steps + 0.5));
        }
        const int odd = (2 * k) + 1;
        if (!float_bits_equal(AmbePlusDg[odd], odd_entries[k])) {
            fail("odd entry", odd, AmbePlusDg[odd], odd_entries[k]);
        }
        /* The literal is the decimal even entry plus 0.068 exactly; each float
         * lies within half a step of its decimal. */
        const double offset = (double)AmbePlusDg[odd] - (double)AmbePlusDg[2 * k];
        const double bound = half_ulp(AmbePlusDg[odd]) + half_ulp(AmbePlusDg[2 * k]);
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
    if (fabsf(q.gamma_q - expected_gamma(table_entry(want))) > 1e-5f) {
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
    int odd = 0;
    for (int k = 1; k < 64; k += 2) {
        odd += seen[k];
    }
    if (odd < MIN_ODD_INDICES) {
        fail("distinct odd indices sent", odd, odd, MIN_ODD_INDICES);
    }
    printf("D-STAR encoder and decoder: gamma equal on %d frames, %d distinct odd indices sent\n", FRAMES, odd);
}

int
main(void) {
    test_table_structure();
    test_decoded_gain();
    test_encoder_levels();
    test_encoder_decoder_gamma();
    if (failures != 0) {
        printf("%d failure(s)\n", failures);
        return 1;
    }
    puts("ALL OK");
    return 0;
}
