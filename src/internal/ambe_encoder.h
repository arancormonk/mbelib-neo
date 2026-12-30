// SPDX-License-Identifier: GPL-2.0-or-later
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 *
 * Copyright (C) 2026 Rhizomatica
 * Author: Rafael Diniz <rafael@rhizomatica.org>
 */

/**
 * @file
 * @brief Spectral amplitude quantization and FEC shared by the AMBE encoders
 *        (private API).
 *
 * D-STAR (AMBE 3600x2400) and AMBE+2 (3600x2450) quantize spectral amplitudes
 * the same way (TIA-102.BABA-1 4.3): a gain step against half the previous
 * gain, a prediction residual against the previous frame's log2 amplitudes,
 * four block DCTs, the PRBA vector and the higher-order coefficients, whose six
 * vectors are then refined together (ambe_enc_search.c). Only the
 * tables, their sizes and the prediction coefficient differ, so each codec
 * passes a struct ambe_enc_tables. Both also share the 72-bit frame's FEC.
 */
#ifndef MBELIB_NEO_INTERNAL_AMBE_ENCODER_H
#define MBELIB_NEO_INTERNAL_AMBE_ENCODER_H

#include "mbelib-neo/mbelib.h"

/** One codec's quantizer tables, as its decoder dequantizes them. */
struct ambe_enc_tables {
    const float* dg; /* gain steps */
    int dg_count;
    /* Decoded gain = dg_scale * dg[b2] + dg_offset + dg_history * gamma(-1):
     * AMBE+2 1, 0, 0.5 (TIA-102.BABA-1 eq 26); D-STAR's absolute 2, -0.09, 0. */
    float dg_scale;
    float dg_offset;
    float dg_history;
    const float (*prba24)[3];
    const float (*prba58)[4];
    const float (*hoc[4])[4]; /* b5..b8 */
    int hoc_rows[4];
    int hoc_step[4];        /* row stride: D-STAR's b8 reaches only even rows */
    const int (*lmprbl)[4]; /* block lengths by L */
    float rho;              /* prediction coefficient */
    int fit_floor_gain;     /* see ambe_enc_quantize_gain() */
};

/** Per-frame quantization workspace; no inter-frame state. */
struct ambe_enc_frame {
    const struct ambe_dct_cache* cache;
    float p[57];            /* interpolated previous log2 amplitudes */
    float a[57];            /* target log2 amplitudes, less 0.5 log2 L */
    float Tl[57], Tl_q[57]; /* prediction residual and its reconstruction */
    float Cik[5][18], Cik_q[5][18], Gm[9];
    int Ji[5], L, b[9];
    float f0q, gamma_q, mean_a, mean_p;
};

/* Mean of a[1..L] into mean_a. */
void ambe_enc_mean_amplitude(struct ambe_enc_frame* q);

/*
 * b2: the gain level nearest the frame's gamma (for AMBE+2 the step nearest
 * gamma - gamma(-1) / 2, TIA-102.BABA-1 eqs 9-10), and gamma_q. With
 * fit_floor_gain, a frame whose target lies below the lowest level has its
 * envelope flattened toward the level that level can play
 * (mbe_encoder_fit_floor()). Every index is priced at its uncapped level:
 * rate 33's step (mbe_ambe2450_enc_quantize_gain()) decides again where its
 * decoder's gain cap reaches a candidate, and D-STAR's
 * (mbe_ambe2400_enc_quantize_gain()) pins the decision for every build.
 */
void ambe_enc_quantize_gain(struct ambe_enc_frame* q, const struct ambe_enc_tables* t, const mbe_parms* prev_mp);

/* Prediction residual Tl against the decoder's previous log2 amplitudes. */
void ambe_enc_prediction(struct ambe_enc_frame* q, const struct ambe_enc_tables* t, const mbe_parms* prev_mp);

/*
 * b3..b8: block DCTs, the PRBA vector and the higher-order coefficients, each
 * vector the row nearest its own target (TIA-102.BABA-1 4.3.1, 4.3.2;
 * ambe_enc_quantize_nearest()), then the six refined together
 * (ambe_enc_refine()).
 */
void ambe_enc_quantize_residual(struct ambe_enc_frame* q, const struct ambe_enc_tables* t);

/* The nearest-row search alone: Ji, Cik, Gm and b3..b8. */
void ambe_enc_quantize_nearest(struct ambe_enc_frame* q, const struct ambe_enc_tables* t);

/*
 * Refine b3..b8 (from ambe_enc_quantize_nearest()) together, lowering the
 * error of the decoder's mean-removed residual against Tl's, weighted per
 * harmonic by min(10, max(0.1, 2^((a_l - mean_a) / 2))): two passes over b3..b8,
 * each index the receivable row that lowers the error most with the others
 * held (ambe_enc_search.c). Needs cache, L, Ji, Tl, a, mean_a and b.
 */
void ambe_enc_refine(struct ambe_enc_frame* q, const struct ambe_enc_tables* t);

/*
 * The decoder's residual is linear in 23 coefficients: G2..G8 of the PRBA
 * vectors (0..6), then C(i,3..6) of block i's higher-order vector
 * (7 + 4 (i - 1) + k - 3; those above min(Ji, 6) are 0). Exposed for the tests:
 * ambe_enc_coefficients() reads them from the codebooks for b3..b8, and
 * ambe_enc_model_residual() is the residual less its mean over l = 1..L that
 * the refinement models.
 */
#define AMBE_ENC_COEFFS 23
void ambe_enc_coefficients(const struct ambe_enc_tables* t, const int b[9], const int Ji[5], float x[AMBE_ENC_COEFFS]);
void ambe_enc_model_residual(const int Ji[5], int L, const float x[AMBE_ENC_COEFFS], float residual[57]);

/* Nearest codebook row; private kernel shared with the numerical tests.
 * width > 0, rows > 0, step > 0, and 0 <= used <= width. */
int ambe_enc_nearest(const float* table, int width, int rows, int step, const float* target, int used);

/*
 * The 72-bit frame of 49 parameter bits: C0 as (23,12) Golay plus even parity,
 * C1 as (23,12) Golay scrambled by the sequence seeded from C0's data, and C2
 * and C3 unprotected, in the plane layout the decoders read. Returns the
 * scrambled even parity of C1's codeword, which D-STAR sends in place of
 * ambe_d[24].
 */
int ambe_enc_fec(const char ambe_d[49], char ambe_fr[4][24]);

/*
 * AMBE+2 steps exposed for the tests (ambe3600x2450_enc.c). b0 is a voice
 * pitch code (0..119) and m and a are indexed by harmonic 1..L of its
 * mbe_ambe2450_harmonic_count().
 *
 * mbe_ambe2450_quantize_vuv: b1 for amplitudes m and the band decisions of
 * mbe_analysis_band_voicing() (TIA-102.BABA-1 4.2).
 * mbe_ambe2450_quantize_amplitudes: b2..b8 for log2 amplitudes a in the
 * decoder's domain (its log2Ml, eq 8 less 0.5 log2 L) against prev_mp, and
 * all 49 bits packed.
 */
/* D-STAR's and AMBE+2's quantizer tables (ambe3600x2400_enc.c,
 * ambe3600x2450_enc.c), exposed for the tests. */
const struct ambe_enc_tables* mbe_ambe2400_enc_tables(void);
const struct ambe_enc_tables* mbe_ambe2450_enc_tables(void);

/* D-STAR's gain step (ambe3600x2400_enc.c): ambe_enc_quantize_gain() with
 * D-STAR's tables, then b2 decided again alike in every build for the same
 * mean_a, L and gamma(-1), and gamma_q formed from it. */
void mbe_ambe2400_enc_quantize_gain(struct ambe_enc_frame* q, const mbe_parms* prev_mp);
/* The 0.5 log2(L) the decision above reads (L clamped to 1..56), for the tests. */
float mbe_ambe2400_enc_half_log2(int L);

/* Rate 33's gain step (ambe3600x2450_enc.c): where the decoder's gain cap is
 * out of reach, ambe_enc_quantize_gain() with rate 33's tables; where it is in
 * reach, rate 33's own step among the levels the decoder plays (b2, gamma_q the
 * played level, the floor fit against the lowest played level). */
void mbe_ambe2450_enc_quantize_gain(struct ambe_enc_frame* q, const mbe_parms* prev_mp);

int mbe_ambe2450_quantize_vuv(int b0, const float m[57], const unsigned char bands[12]);
void mbe_ambe2450_quantize_amplitudes(int b0, int b1, const float a[57], const mbe_parms* prev_mp, char ambe_d[49]);

#endif /* MBELIB_NEO_INTERNAL_AMBE_ENCODER_H */
