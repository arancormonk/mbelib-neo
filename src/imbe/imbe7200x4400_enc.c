// SPDX-License-Identifier: GPL-2.0-or-later
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 *
 * Copyright (C) 2026 Rhizomatica
 * Author: Rafael Diniz <rafael@rhizomatica.org>
 */

/**
 * @file
 * @brief IMBE 7200x4400 (P25 Phase 1 full rate) speech encoder.
 *
 * Quantizes the speech model of mbe_speech_analysis.c as TIA-102.BABA chapter
 * 6 describes (equation numbers below refer to it), against the tables
 * mbe_decodeImbe4400Parms() dequantizes with:
 *
 *  - b0 from the refined fundamental (eq 45), except that a frame with no
 *    voiced band goes out at b0 127 (below); L and K as the decoder derives
 *    them from b0 (eqs 46-48), which equal the analysis' (eqs 31, 34) at the
 *    refined fundamental.
 *  - b1 from the band V/UV decisions of 5.2 (eq 49).
 *  - Spectral amplitudes by the estimator of each band's decision (5.3, eqs 43
 *    and 44), then the prediction residual (eqs 52-55), six block DCTs and
 *    the gain vector (eqs 58-61), and the quantizers of eqs 62-64.
 *  - The synchronization bit of 6.5 (eq 80).
 *
 * A frame whose mean log2 amplitude lies below the gain table's lowest level
 * is flattened toward that level (mbe_encoder_fit_floor()), as D-STAR's are;
 * quantizing it as is would play a quiet tone tens of dB too loud.
 *
 * TIA-102.BABA has no tone frames. A tone is sent as DVSI's P25 encoder sends
 * it, as voice frames at its row's pitch code and voicing word in the
 * decoder's tone table, on the frames the tone detector and tracker the AMBE
 * encoders share (mbe_tone_track()) give it, with one trailing frame after a
 * dual tone that no tone follows (imbe_enc_tone_frame(); docs/dvsi-parity.md,
 * "The IMBE encoder's tone frames").
 *
 * The prediction is the decoder's, which reads log2 M_0(-1) as log2 M_1(-1)
 * where eq 56 sets M_0(-1) = 1. DVSI's decoder predicts the same way: decoding
 * DVSI's P25 test vectors with eq 56 plays 0-250 Hz about 0.8 dB further from
 * DVSI's output on every development and validation vector. The encoder
 * predicts as the decoders it is heard through do.
 */

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "imbe4400_internal.h"
#include "imbe7200x4400_const.h"
#include "mbe_ecc.h"
#include "mbe_encoder.h"
#include "mbe_math.h"
#include "mbe_result.h"
#include "mbe_speech_analysis.h"
#include "mbe_tone_detect.h"
#include "mbe_validation.h"
#include "mbelib-neo/mbelib.h"

#define IMBE_ENC_MAX_B0    207 /* 6.1: b0 208..255 are not voice frames */

/*
 * Level: IMBE_ENC_MAG_SCALE scales the analysis amplitudes so the decoded
 * level matches DVSI's encoding of the same input, both decoded by this
 * library: the median, over DVSI's P25 development vectors, of the level that
 * puts our encoding at DVSI's (as AMBE2400_ENC_MAG_SCALE for D-STAR). The
 * median rests on the decoder it was measured with: DVSI's low band moved it
 * from -0.148 to -0.112 dB; the scale was left as it is (changing it changes
 * the encoder's bits).
 */
#define IMBE_ENC_MAG_SCALE 1.06f

struct mbe_imbe4400_encoder {
    struct mbe_encoder_frontend fe;
    unsigned char bands_prev[MBE_ANALYSIS_BANDS]; /* last speech frame's band decisions, eq 37 */
    int sync;                                     /* this frame's synchronization bit, eq 80 */
    struct mbe_tone_tracker tones;                /* the AMBE encoders' tone timing (mbe_tone_track()) */
    int trail_id; /* the DTMF, KNOX or call-progress tone the last frame sent, else -1 */
};

void
mbe_imbe4400EncoderReset(mbe_imbe4400_encoder* enc) {
    if (enc == NULL) {
        return;
    }
    mbe_encoder_frontend_reset(&enc->fe);
    memset(enc->bands_prev, 0, sizeof(enc->bands_prev));
    enc->sync = 0;
    mbe_tone_tracker_reset(&enc->tones);
    enc->trail_id = -1;
}

mbe_imbe4400_encoder*
mbe_imbe4400EncoderAlloc(void) {
    mbe_imbe4400_encoder* enc = calloc(1, sizeof(*enc));
    if (enc == NULL) {
        return NULL;
    }
    if (mbe_encoder_frontend_open(&enc->fe) != 0) {
        free(enc);
        return NULL;
    }
    mbe_imbe4400EncoderReset(enc);
    return enc;
}

void
mbe_imbe4400EncoderFree(mbe_imbe4400_encoder* enc) {
    if (enc != NULL) {
        mbe_encoder_frontend_close(&enc->fe);
        free(enc);
    }
}

/* One frame's quantizer values and workspace. */
struct imbe_enc_frame {
    int L;
    int K;
    int b[58];      /* b0..b(L+1) */
    float logm[57]; /* log2 M_l */
    float Tl[57];   /* prediction residual, eq 54 */
    float C[7][11]; /* block DCT coefficients C[i][k], eq 60 */
    float G[7];     /* transformed gain vector, eq 61 */
};

/* eq 45 for the refined fundamental f0 (cycles per sample), within 6.1's range. */
static int
imbe_enc_pitch(float f0) {
    long b0 = lround(floor((2.0 / (double)f0) - 39.0)); /* 4 pi / w0 with w0 = 2 pi f0 */
    return (int)((b0 < 0) ? 0 : ((b0 > IMBE_ENC_MAX_B0) ? IMBE_ENC_MAX_B0 : b0));
}

/* b0, and L and K as the decoder derives them (eqs 46-48); every voice code
 * 0..207 gives L 9..56. */
static void
imbe_enc_set_pitch(struct imbe_enc_frame* q, int b0) {
    q->b[0] = (b0 < 0) ? 0 : ((b0 > IMBE_ENC_MAX_B0) ? IMBE_ENC_MAX_B0 : b0);
    float w0 = (float)(4 * M_PI) / ((float)q->b[0] + 39.5f);
    int L = (int)(0.9254 * (int)((M_PI / w0) + 0.25));
    q->L = (L < 9) ? 9 : ((L > 56) ? 56 : L);
    q->K = (q->L < 37) ? (q->L + 2) / 3 : 12;
}

/* eq 55, as the decoder evaluates it. */
static float
imbe_enc_rho(int L) {
    if (L <= 15) {
        return 0.4f;
    }
    if (L <= 24) {
        return (0.03f * (float)L) - 0.05f;
    }
    return 0.7f;
}

/* eqs 52-54 against the decoder's previous log2 amplitudes, with its edge
 * values (log2 M_0(-1) = log2 M_1(-1); eq 57 above the previous L: no upper
 * tap above the slots that hold the previous top amplitude, whether the
 * count rises or not, as in the decoder). */
static void
imbe_enc_residual(struct imbe_enc_frame* q, const mbe_parms* prev_mp) {
    const int prev_L = mbe_clamp_harmonic_count(prev_mp->L);
    const float rho = imbe_enc_rho(q->L);
    float prev[57];
    float interp[57];
    memcpy(prev, prev_mp->log2Ml, sizeof(prev));
    for (int l = prev_L + 1; l <= q->L; l++) {
        prev[l] = prev[prev_L];
    }
    prev[0] = prev[1];
    int top = mbe_prediction_top(prev_L, q->L);
    if (top > MBE_MAX_HARMONIC_BANDS) {
        top = MBE_MAX_HARMONIC_BANDS;
    }

    float sum = 0.0f;
    for (int l = 1; l <= q->L; l++) {
        float flokl = mbe_prediction_position(prev_L, q->L, l);
        int intkl = (int)flokl;
        float deltal = flokl - (float)intkl;
        const int upper = (intkl < top) ? intkl + 1 : intkl;
        interp[l] = ((1.0f - deltal) * prev[intkl]) + (deltal * prev[upper]);
        sum += interp[l];
    }
    sum *= rho / (float)q->L;
    for (int l = 1; l <= q->L; l++) {
        q->Tl[l] = q->logm[l] - (rho * interp[l]) + sum;
    }
}

/*
 * The cosines of eqs 60 and 61, cos(pi (k - 1)(j - 1/2) / J), for the block
 * lengths J of Annex J, 1 to 10 (eq 61 is J 6): for each J in turn, for each k
 * from 1 to J, the values at j 1 to J. They are what double arithmetic gives
 * for the expression from left to right, with a correctly rounded cos(): in the
 * last places not the exact values.
 */
static const double imbe_enc_dct_cos[385] = {
    1.0000000000000000,      1.0000000000000000,     1.0000000000000000,     0.70710678118654757,
    -0.70710678118654746,    1.0000000000000000,     1.0000000000000000,     1.0000000000000000,
    0.86602540378443871,     6.123233995736766e-17,  -0.86602540378443871,   0.50000000000000011,
    -1.0000000000000000,     0.50000000000000011,    1.0000000000000000,     1.0000000000000000,
    1.0000000000000000,      1.0000000000000000,     0.92387953251128674,    0.38268343236508984,
    -0.38268343236508973,    -0.92387953251128674,   0.70710678118654757,    -0.70710678118654746,
    -0.70710678118654768,    0.70710678118654735,    0.38268343236508984,    -0.92387953251128685,
    0.92387953251128652,     -0.38268343236508989,   1.0000000000000000,     1.0000000000000000,
    1.0000000000000000,      1.0000000000000000,     1.0000000000000000,     0.95105651629515353,
    0.58778525229247314,     6.123233995736766e-17,  -0.58778525229247303,   -0.95105651629515353,
    0.80901699437494745,     -0.30901699437494734,   -1.0000000000000000,    -0.30901699437494756,
    0.80901699437494734,     0.58778525229247314,    -0.95105651629515353,   -1.8369701987210297e-16,
    0.95105651629515364,     -0.58778525229247292,   0.30901699437494745,    -0.80901699437494756,
    1.0000000000000000,      -0.80901699437494723,   0.30901699437494701,    1.0000000000000000,
    1.0000000000000000,      1.0000000000000000,     1.0000000000000000,     1.0000000000000000,
    1.0000000000000000,      0.96592582628906831,    0.70710678118654757,    0.25881904510252074,
    -0.25881904510252063,    -0.70710678118654746,   -0.9659258262890682,    0.86602540378443871,
    6.123233995736766e-17,   -0.86602540378443871,   -0.86602540378443882,   -1.8369701987210297e-16,
    0.86602540378443837,     0.70710678118654757,    -0.70710678118654746,   -0.70710678118654791,
    0.70710678118654735,     0.70710678118654768,    -0.70710678118654791,   0.50000000000000011,
    -1.0000000000000000,     0.50000000000000011,    0.50000000000000056,    -1.0000000000000000,
    0.49999999999999911,     0.25881904510252074,    -0.70710678118654791,   0.9659258262890682,
    -0.96592582628906831,    0.70710678118654779,    -0.25881904510252163,   1.0000000000000000,
    1.0000000000000000,      1.0000000000000000,     1.0000000000000000,     1.0000000000000000,
    1.0000000000000000,      1.0000000000000000,     0.97492791218182362,    0.7818314824680298,
    0.43388373911755818,     6.123233995736766e-17,  -0.43388373911755806,   -0.78183148246802947,
    -0.97492791218182373,    0.90096886790241915,    0.22252093395631445,    -0.62348980185873348,
    -1.0000000000000000,     -0.62348980185873371,   0.22252093395631334,    0.90096886790241937,
    0.7818314824680298,      -0.43388373911755806,   -0.97492791218182373,   -1.8369701987210297e-16,
    0.97492791218182351,     0.4338837391175584,     -0.78183148246802958,   0.62348980185873359,
    -0.90096886790241903,    -0.22252093395631459,   1.0000000000000000,     -0.22252093395631409,
    -0.90096886790242003,    0.62348980185873459,    0.43388373911755818,    -0.97492791218182373,
    0.78183148246802969,     3.0616169978683831e-16, -0.78183148246803003,   0.97492791218182351,
    -0.43388373911755762,    0.22252093395631445,    -0.62348980185873371,   0.90096886790241959,
    -1.0000000000000000,     0.90096886790241892,    -0.62348980185873304,   0.22252093395631373,
    1.0000000000000000,      1.0000000000000000,     1.0000000000000000,     1.0000000000000000,
    1.0000000000000000,      1.0000000000000000,     1.0000000000000000,     1.0000000000000000,
    0.98078528040323043,     0.83146961230254524,    0.55557023301960229,    0.19509032201612833,
    -0.19509032201612819,    -0.55557023301960196,   -0.83146961230254535,   -0.98078528040323043,
    0.92387953251128674,     0.38268343236508984,    -0.38268343236508973,   -0.92387953251128674,
    -0.92387953251128685,    -0.38268343236509034,   0.38268343236509,       0.92387953251128652,
    0.83146961230254524,     -0.19509032201612819,   -0.98078528040323043,   -0.55557023301960218,
    0.55557023301960184,     0.98078528040323043,    0.19509032201612878,    -0.83146961230254512,
    0.70710678118654757,     -0.70710678118654746,   -0.70710678118654768,   0.70710678118654735,
    0.70710678118654768,     -0.70710678118654668,   -0.70710678118654713,   0.70710678118654657,
    0.55557023301960229,     -0.98078528040323043,   0.1950903220161283,     0.83146961230254546,
    -0.83146961230254512,    -0.19509032201612803,   0.98078528040323065,    -0.55557023301960151,
    0.38268343236508984,     -0.92387953251128685,   0.92387953251128652,    -0.38268343236508989,
    -0.38268343236509056,    0.92387953251128674,    -0.92387953251128641,   0.38268343236508956,
    0.19509032201612833,     -0.55557023301960218,   0.83146961230254546,    -0.98078528040323065,
    0.98078528040323043,     -0.83146961230254501,   0.55557023301960151,    -0.19509032201612858,
    1.0000000000000000,      1.0000000000000000,     1.0000000000000000,     1.0000000000000000,
    1.0000000000000000,      1.0000000000000000,     1.0000000000000000,     1.0000000000000000,
    1.0000000000000000,      0.98480775301220802,    0.86602540378443871,    0.64278760968653936,
    0.34202014332566882,     6.123233995736766e-17,  -0.34202014332566849,   -0.64278760968653936,
    -0.86602540378443849,    -0.98480775301220802,   0.93969262078590843,    0.50000000000000011,
    -0.1736481776669303,     -0.7660444431189779,    -1.0000000000000000,    -0.76604444311897835,
    -0.17364817766693033,    0.49999999999999933,    0.93969262078590843,    0.86602540378443871,
    6.123233995736766e-17,   -0.86602540378443849,   -0.8660254037844386,    -1.8369701987210297e-16,
    0.86602540378443882,     0.86602540378443904,    3.0616169978683831e-16, -0.86602540378443882,
    0.76604444311897801,     -0.49999999999999978,   -0.93969262078590843,   0.17364817766692997,
    1.0000000000000000,      0.17364817766693133,    -0.93969262078590843,   -0.50000000000000133,
    0.76604444311897824,     0.64278760968653936,    -0.86602540378443849,   -0.34202014332566855,
    0.98480775301220802,     3.0616169978683831e-16, -0.98480775301220813,   0.34202014332566794,
    0.86602540378443915,     -0.64278760968653958,   0.50000000000000011,    -1.0000000000000000,
    0.49999999999999933,     0.49999999999999972,    -1.0000000000000000,    0.50000000000000067,
    0.50000000000000144,     -1.0000000000000000,    0.50000000000000044,    0.34202014332566882,
    -0.8660254037844386,     0.98480775301220802,    -0.64278760968653847,   -4.2862637970157361e-16,
    0.64278760968653914,     -0.98480775301220824,   0.8660254037844386,     -0.34202014332566594,
    0.17364817766693041,     -0.50000000000000044,   0.76604444311897812,    -0.93969262078590865,
    1.0000000000000000,      -0.93969262078590776,   0.76604444311897812,    -0.49999999999999722,
    0.173648177666931,       1.0000000000000000,     1.0000000000000000,     1.0000000000000000,
    1.0000000000000000,      1.0000000000000000,     1.0000000000000000,     1.0000000000000000,
    1.0000000000000000,      1.0000000000000000,     1.0000000000000000,     0.98768834059513777,
    0.8910065241883679,      0.70710678118654757,    0.4539904997395468,     0.15643446504023092,
    -0.15643446504023059,    -0.45399049973954669,   -0.70710678118654746,   -0.89100652418836779,
    -0.98768834059513766,    0.95105651629515353,    0.58778525229247314,    6.123233995736766e-17,
    -0.58778525229247303,    -0.95105651629515353,   -0.95105651629515375,   -0.58778525229247325,
    -1.8369701987210297e-16, 0.58778525229247292,    0.95105651629515353,    0.8910065241883679,
    0.15643446504023092,     -0.70710678118654746,   -0.98768834059513777,   -0.45399049973954692,
    0.45399049973954664,     0.98768834059513766,    0.70710678118654768,    -0.15643446504022968,
    -0.89100652418836734,    0.80901699437494745,    -0.30901699437494734,   -1.0000000000000000,
    -0.30901699437494756,    0.80901699437494734,    0.80901699437494812,    -0.30901699437494712,
    -1.0000000000000000,     -0.30901699437494784,   0.80901699437494712,    0.70710678118654757,
    -0.70710678118654746,    -0.70710678118654768,   0.70710678118654735,    0.70710678118654768,
    -0.70710678118654791,    -0.70710678118654846,   0.70710678118654657,    0.70710678118654724,
    -0.70710678118654779,    0.58778525229247314,    -0.95105651629515353,   -1.8369701987210297e-16,
    0.95105651629515364,     -0.58778525229247292,   -0.58778525229247347,   0.95105651629515342,
    5.5109105961630896e-16,  -0.95105651629515431,   0.58778525229247114,    0.4539904997395468,
    -0.98768834059513777,    0.70710678118654735,    0.15643446504023203,    -0.89100652418836768,
    0.89100652418836801,     -0.15643446504022945,   -0.70710678118654735,   0.98768834059513744,
    -0.45399049973954686,    0.30901699437494745,    -0.80901699437494756,   1.0000000000000000,
    -0.80901699437494723,    0.30901699437494701,    0.30901699437494962,    -0.80901699437494778,
    1.0000000000000000,      -0.8090169943749469,    0.30901699437494656,    0.15643446504023092,
    -0.45399049973954692,    0.70710678118654768,    -0.89100652418836768,   0.98768834059513799,
    -0.98768834059513777,    0.8910065241883679,     -0.70710678118654635,   0.45399049973954675,
    -0.15643446504022895};

/* The values of block length J (1..10) and coefficient k (1..J). */
static const double*
imbe_enc_dct_row(int J, int k) {
    /* where the values of J start: the squares of the lengths before it, summed */
    static const short first[11] = {0, 0, 1, 5, 14, 30, 55, 91, 140, 204, 285};
    return &imbe_enc_dct_cos[first[J] + ((k - 1) * J)];
}

double
mbe_imbe4400_dct_cos(int J, int k, int j) {
    return imbe_enc_dct_row(J, k)[j - 1];
}

/* eqs 58-61: the six block DCTs, Annex J block lengths, and the 6-point DCT
 * of their first coefficients. */
static void
imbe_enc_transform(struct imbe_enc_frame* q) {
    const int L9 = q->L - 9;
    int l = 1;
    for (int i = 1; i <= 6; i++) {
        const int J = ImbeJi[L9][i - 1];
        for (int k = 1; k <= J; k++) {
            const double* row = imbe_enc_dct_row(J, k);
            double sum = 0.0;
            for (int j = 1; j <= J; j++) {
                sum += (double)q->Tl[l + j - 1] * row[j - 1];
            }
            q->C[i][k] = (float)(sum / (double)J);
        }
        l += J;
    }
    for (int m = 1; m <= 6; m++) {
        const double* row = imbe_enc_dct_row(6, m);
        double sum = 0.0;
        for (int i = 1; i <= 6; i++) {
            sum += (double)q->C[i][1] * row[i - 1];
        }
        q->G[m] = (float)(sum / 6.0);
    }
}

/* eqs 62-63: a uniform quantizer of `bits` bits and step `step`, whose cells
 * the decoder reconstructs at step * (b - 2^(bits-1) + 0.5). */
static int
imbe_enc_uniform(float value, int bits, float step) {
    const long half = 1L << (bits - 1);
    double cell = floor((double)value / (double)step);
    if (cell < (double)-half) {
        return 0;
    }
    if (cell >= (double)half) {
        return (int)((2 * half) - 1);
    }
    return (int)((long)cell + half);
}

/* 6.3.1 and 6.3.2: b2 (Annex E), b3..b7 (Annex F) and b8..b(L+1) (Annex G),
 * in the order [C(1,2), ..., C(1,J1), ..., C(6,2), ..., C(6,J6)] of eq 64. */
static void
imbe_enc_quantize(struct imbe_enc_frame* q) {
    const int L9 = q->L - 9;
    int best = 0;
    for (int i = 1; i < 64; i++) {
        if (fabsf(B2[i] - q->G[1]) < fabsf(B2[best] - q->G[1])) {
            best = i;
        }
    }
    q->b[2] = best;
    for (int m = 3; m <= 7; m++) {
        q->b[m] = imbe_enc_uniform(q->G[m - 1], (int)ba[L9][m - 3][0], ba[L9][m - 3][1]);
    }
    int m = 8;
    for (int i = 1; i <= 6; i++) {
        for (int k = 2; k <= ImbeJi[L9][i - 1]; k++, m++) {
            int bits = hoba[L9][m - 8];
            q->b[m] = (bits > 0) ? imbe_enc_uniform(q->C[i][k], bits, quantstep[bits - 1] * standdev[k - 2]) : 0;
        }
    }
}

/* The 88 bits in the order mbe_decodeImbe4400Parms() reads them: b0 at 0..5
 * and 85..86, the bit order table for 6..84, and the synchronization bit. */
static void
imbe_enc_pack(const struct imbe_enc_frame* q, int sync, char imbe_d[88]) {
    static const int b0_positions[8] = {0, 1, 2, 3, 4, 5, 85, 86};
    const int L9 = q->L - 9;
    for (int i = 0; i < 8; i++) {
        imbe_d[b0_positions[i]] = (char)((q->b[0] >> (7 - i)) & 1);
    }
    for (int i = 6; i < 85; i++) {
        imbe_d[i] = (char)((q->b[bo[L9][i - 6][0]] >> bo[L9][i - 6][1]) & 1);
    }
    imbe_d[87] = (char)sync;
}

void
mbe_imbe4400_prediction_residual(int b0, const float logm[57], const mbe_parms* prev_mp, float Tl[57]) {
    struct imbe_enc_frame q;
    memset(&q, 0, sizeof(q));
    imbe_enc_set_pitch(&q, b0);
    memcpy(q.logm, logm, sizeof(q.logm));
    imbe_enc_residual(&q, prev_mp);
    memcpy(Tl, q.Tl, sizeof(q.Tl));
}

void
mbe_imbe4400_transform_residual(int L, const float Tl[57], float C[7][11], float G[7]) {
    struct imbe_enc_frame q;
    memset(&q, 0, sizeof(q));
    q.L = L;
    memcpy(q.Tl, Tl, sizeof(q.Tl));
    imbe_enc_transform(&q);
    memcpy(C, q.C, sizeof(q.C));
    memcpy(G, q.G, sizeof(q.G));
}

void
mbe_imbe4400_quantize_amplitudes(int b0, const unsigned char bands[12], const float logm[57], const mbe_parms* prev_mp,
                                 int sync, char imbe_d[88]) {
    struct imbe_enc_frame q;
    memset(&q, 0, sizeof(q));
    imbe_enc_set_pitch(&q, b0);
    for (int k = 1; k <= q.K; k++) {
        q.b[1] |= bands[k - 1] << (q.K - k); /* eq 49 */
    }
    memcpy(q.logm, logm, sizeof(q.logm));
    imbe_enc_residual(&q, prev_mp);
    imbe_enc_transform(&q);
    imbe_enc_quantize(&q);
    imbe_enc_pack(&q, sync, imbe_d);
}

/*
 * A frame sent with no voiced band (every bit of b1 0) carries one fixed pitch
 * code, b0 127 (37 harmonics), instead of the tracked pitch, with every
 * amplitude the unvoiced estimate of eq 44 on that code's harmonic grid. Eq 45
 * codes every frame's own pitch, but this library's decoder reads the pitch
 * code of such a frame: b0 128..183 end the voicing of the frame before where
 * the frame starts, any other code lets that voicing last through the frame's
 * first 10 ms in the bands whose 500 Hz column, or the column 250 Hz higher, it
 * covers; DVSI's decoder is inferred to read b0 127
 * so from its decodes of DVSI's vectors at b0 25, the one code outside that
 * range its encoder sends on such frames (no P25 measurement on hardware
 * exists). The tracked pitch of noise is arbitrary, so it said either at
 * random; b0 127, the last code below that range, always says the latter
 * (docs/dvsi-parity.md, "Encoder pitch code of unvoiced frames").
 */
#define IMBE_ENC_UNVOICED_B0 127

static void
imbe_enc_unvoiced_grid(const struct mbe_encoder_frontend* fe, struct imbe_enc_frame* q,
                       const unsigned char bands[MBE_ANALYSIS_BANDS], struct mbe_analysis_result* res) {
    for (int k = 1; k <= q->K; k++) {
        if (bands[k - 1]) {
            return;
        }
    }
    imbe_enc_set_pitch(q, IMBE_ENC_UNVOICED_B0);
    mbe_analysis_measure_at(&fe->tables, &fe->analysis, 2.0f / ((float)q->b[0] + 39.5f), res); /* eq 46 */
}

/*
 * One quantization of a frame: logm (L of b0's code) with mean `mean`,
 * flattened toward the gain table's floor where the mean lies under B2[0],
 * quantized against prev_mp and decoded by the public decoder, on a private
 * copy of the history, into cur_mp. Returns 0 or a negative MBE_STATUS_* value.
 */
static int
imbe_enc_send(int b0, const unsigned char bands[12], float logm[57], float mean, const mbe_parms* prev_mp, int sync,
              char imbe_d[88], mbe_parms* cur_mp) {
    struct imbe_enc_frame q;
    memset(&q, 0, sizeof(q));
    imbe_enc_set_pitch(&q, b0);
    /* G1 (eq 61) carries the mean log2 amplitude, and the gain table's lowest
     * level is the floor under it. */
    if (mean < B2[0]) {
        (void)mbe_encoder_fit_floor(logm, q.L, mean, B2[0]);
    }
    mbe_imbe4400_quantize_amplitudes(b0, bands, logm, prev_mp, sync, imbe_d);

    /* The decoder's update, on a private copy of the caller's history. */
    mbe_parms history = *prev_mp;
    const int status = mbe_decodeImbe4400Parms(imbe_d, cur_mp, &history);
    if (status != 0) {
        return (status < 0) ? status : MBE_STATUS_INVALID_ARGUMENT;
    }
    return 0;
}

/* log2 amplitudes of harmonics 1..L from the analysis, each band by its
 * decision, scaled to the decoder's level; returns their mean. */
static float
imbe_enc_log_amplitudes(const struct mbe_analysis_result* res, int L, const unsigned char bands[12], float logm[57]) {
    float mean = 0.0f;
    for (int l = 1; l <= L; l++) {
        int voiced = bands[mbe_analysis_band_of(l) - 1];
        float m = IMBE_ENC_MAG_SCALE * (voiced ? res->voiced_magnitude[l] : res->noise_magnitude[l]);
        logm[l] = log2f(m + 1e-12f);
        mean += logm[l];
    }
    return mean / (float)L;
}

static int
imbe_enc_speech(mbe_imbe4400_encoder* enc, struct mbe_analysis_result* res, char imbe_d[88], mbe_parms* cur_mp,
                const mbe_parms* prev_mp) {
    struct imbe_enc_frame q;
    unsigned char bands[MBE_ANALYSIS_BANDS];
    float logm[57] = {0};
    memset(&q, 0, sizeof(q));
    imbe_enc_set_pitch(&q, imbe_enc_pitch(res->f0));
    mbe_analysis_band_voicing(res, q.L, enc->bands_prev, bands);
    imbe_enc_unvoiced_grid(&enc->fe, &q, bands, res);
    const float mean = imbe_enc_log_amplitudes(res, q.L, bands, logm);
    const int status = imbe_enc_send(q.b[0], bands, logm, mean, prev_mp, enc->sync, imbe_d, cur_mp);
    if (status < 0) {
        return status;
    }
    memcpy(enc->bands_prev, bands, sizeof(enc->bands_prev));
    mbe_analysis_commit_voiced(&enc->fe.analysis, bands, MBE_ANALYSIS_BANDS);
    return 0;
}

/*
 * A tone frame's levels, calibrated on DVSI's P25 encodings of its 52 tone
 * vectors (docs/dvsi-parity.md, "The IMBE encoder's tone frames"): the tone
 * harmonics' magnitude over the detector's amplitude (peak per component on
 * the 16-bit scale; a pair's geometric mean), each the median over the steady
 * tone frames of the library's decoded tone level from its own encoding over
 * the same from DVSI's encoding brought to 1: 0.517 for a single tone and
 * 0.515 for a pair, which their frames' spread cannot tell apart (one level,
 * 0.516, serves both), and 0.549 for call progress, its played level (times the
 * decoder's quiet-frame gain). The other harmonics' share of it starts at
 * DVSI's decoded others' median share on its steady frames for a pair (0.0212;
 * a single tone's 0.0012 leaves a decoded share of 0.0024, DVSI's 0.0026) and
 * doubles up to the ceiling until a trial's decoded tone level lies within
 * IMBE_ENC_TONE_TOLERANCE of its target, either side, the trial nearest its
 * target of all the shares tried sent: on codes of many harmonics a lone pair
 * at DVSI's own share is not reached. A call-progress frame's share is 0.1, its
 * start and ceiling both: at DVSI's 0.0133 this library's decoder plays the
 * dial tone's two components about 4 dB apart.
 */
static const float imbe_enc_tone_level[3] = {0.516f, 0.516f, 0.549f}; /* single, DTMF or KNOX, call progress */
static const float imbe_enc_tone_share[3] = {0.0012f, 0.0212f, 0.1f};
static const float imbe_enc_tone_share_ceiling[3] = {0.0012f, 0.05f, 0.1f};
/* 1 dB in log2: a decoded tone level within it of the target, either side, is
 * reached. */
#define IMBE_ENC_TONE_TOLERANCE 0.166096f
/* Quantizations of a tone frame at one share: the first, then five each
 * corrected by the decoded tone level's error (how far the quantizer reaches
 * a lone harmonic depends on its block and on the prediction; on DVSI's tone
 * vectors three passes left the first frames of a pair's runs 4.0 dB under
 * DVSI's decoded level and six 1.7 dB, the steady frames' spread 3.3 and
 * 2.1 dB). */
#define IMBE_ENC_TONE_PASSES    6

/* A tone frame's log2 amplitudes: the tone harmonics l1 and l2 at the
 * detector's amplitude times the kind's level (0 single, 1 DTMF or KNOX, 2
 * call progress), every other harmonic at `share` of it. Returns the mean. */
static float
imbe_enc_tone_amplitudes(float amplitude, int L, int l1, int l2, int kind, float share, float logm[57]) {
    const float a = imbe_enc_tone_level[kind] * amplitude;
    const float other = log2f((share * a) + 1e-12f);
    float mean = 0.0f;
    for (int l = 1; l <= L; l++) {
        logm[l] = (l == l1 || l == l2) ? log2f(a + 1e-12f) : other;
        mean += logm[l];
    }
    return mean / (float)L;
}

/* The best tone-frame trial so far: its bits, its decoded model and its
 * decoded tone level's error against its target (log2). */
struct imbe_enc_tone_best {
    int found;
    float err;
    char bits[88];
    mbe_parms model;
};

/* A decoded magnitude the tone level may be read from: a positive normal
 * float, by its bits (a history the encoder admits can still overflow a
 * harmonic). */
static int
imbe_enc_magnitude_usable(const float* m) {
    uint32_t bits;
    memcpy(&bits, m, sizeof(bits));
    return bits >= UINT32_C(0x00800000) && bits <= UINT32_C(0x7F7FFFFF);
}

/*
 * A tone frame's quantization at one share: up to IMBE_ENC_TONE_PASSES
 * passes, each from the same history, the tone harmonics' targets moved after
 * each by the error of the decoded tone level (the rms of the decoded
 * magnitudes at l1 and l2) against the first target, the correction halved
 * each time a pass lands on the other side of the target from the pass before
 * (a full correction can step past the levels the quantizer reaches and
 * oscillate between two of them). A trial counts only if its returned model
 * is one the encoder may return (mbe_encoder_model_valid()) and both tone
 * magnitudes are usable; a trial that is not ends the passes at this share,
 * at the first such trial, its error unknown. Each trial whose error lies
 * nearer zero than the best so far (of every share tried) becomes the best:
 * a share's trials can all end outside the tolerance, and the best may come
 * from an earlier share. Returns 0 or a negative MBE_STATUS_* value.
 */
static int
imbe_enc_tone_passes(int b0, const unsigned char bands[12], float logm[57], float mean, int l1, int l2, int L,
                     const mbe_parms* prev_mp, int sync, const mbe_parms* start, struct imbe_enc_tone_best* best) {
    const float target = logm[l1]; /* both tone harmonics carry one level */
    float step = 1.0f, prev_err = 0.0f;
    for (int pass = 0; pass < IMBE_ENC_TONE_PASSES; pass++) {
        float work[57];
        char bits[88];
        mbe_parms model = *start;
        memcpy(work, logm, sizeof(work));
        const int status = imbe_enc_send(b0, bands, work, mean, prev_mp, sync, bits, &model);
        if (status < 0) {
            return status;
        }
        if (!mbe_encoder_model_valid(&model) || !imbe_enc_magnitude_usable(&model.Ml[l1])
            || !imbe_enc_magnitude_usable(&model.Ml[l2])) {
            return 0;
        }
        const double power =
            0.5 * (((double)model.Ml[l1] * (double)model.Ml[l1]) + ((double)model.Ml[l2] * (double)model.Ml[l2]));
        const float err = target - (float)(0.5 * log2(power));
        if (!best->found || fabsf(err) < fabsf(best->err)) {
            best->found = 1;
            best->err = err;
            memcpy(best->bits, bits, sizeof(bits));
            best->model = model;
        }
        if (pass > 0 && err * prev_err < 0.0f) {
            step *= 0.5f; /* the last correction stepped past the target */
        }
        prev_err = err;
        logm[l1] += step * err;
        if (l2 != l1) {
            logm[l2] += step * err;
        }
        mean += ((l2 != l1) ? 2.0f : 1.0f) * step * err / (float)L;
    }
    return 0;
}

/*
 * A tone sent as a P25 voice frame, as DVSI's P25 encoder sends it
 * (docs/dvsi-parity.md, "The IMBE encoder's tone frames"): the pitch code and
 * voicing word of the tone's row in the decoder's table
 * (mbe_imbe4400_tone_row_of_id()); the two tone harmonics at the kind's level
 * of the detector's amplitude and every other harmonic at a share of it
 * (imbe_enc_tone_level[], imbe_enc_tone_share[],
 * imbe_enc_tone_share_ceiling[]). Each share, from the kind's first, doubled
 * up to the ceiling, is quantized in up to IMBE_ENC_TONE_PASSES passes from
 * one history (imbe_enc_tone_passes()); the share stops rising once a trial
 * lies within IMBE_ENC_TONE_TOLERANCE of the target, either side, or at the
 * ceiling, where every trial can still lie outside it, and the trial nearest
 * the target of all the shares tried is sent. With no usable trial the call
 * fails. A call-progress tone model takes the decoder's quiet-frame gain, but
 * on the histories the encoder's own decoded frames leave no call-progress
 * frame the tracker takes decodes with its mean under the gain's knee
 * (test_imbe7200_encoder's test_progress_over_the_knee_on_own_histories()), so
 * none is raised; a caller's extreme history can bring one under it, and the
 * decoder then plays it lower by the gain, as a call-progress tone model or,
 * where its take test refuses the frame, as speech. The trailing frame, the
 * one after a DTMF, KNOX or call-progress tone that no tone follows, keeps the
 * row's code and word once, its amplitudes quantized toward the gain table's
 * lowest level (a target: the decoded log2 magnitudes lie near it, not on it),
 * as DVSI's trailing frames decode: with the tracker's hold, the tone frames
 * and the trailing frame replace the first frames of whatever follows the
 * tone, speech included (a dial tone ending with frame 69 sends its trailing
 * frame on frame 72, the analysis' frame by then all speech). The speech
 * analysis' band decisions (bands_prev) stay the last speech frame's.
 */
static int
imbe_enc_tone_frame(const mbe_imbe4400_encoder* enc, int tone_id, float amplitude, int trailing, char imbe_d[88],
                    mbe_parms* cur_mp, const mbe_parms* prev_mp) {
    int b0 = 0, b1 = 0, l1 = 0, l2 = 0, progress = 0;
    if (!mbe_imbe4400_tone_row_of_id(tone_id, &b0, &b1, &l1, &l2, &progress)) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    struct imbe_enc_frame q;
    unsigned char bands[MBE_ANALYSIS_BANDS] = {0};
    memset(&q, 0, sizeof(q));
    imbe_enc_set_pitch(&q, b0);
    for (int k = 1; k <= q.K; k++) {
        bands[k - 1] = (unsigned char)((b1 >> (q.K - k)) & 1);
    }
    if (trailing) {
        /* Silence: every amplitude flattened to the gain table's lowest level. */
        float logm[57] = {0};
        for (int l = 1; l <= q.L; l++) {
            logm[l] = log2f(1e-12f);
        }
        return imbe_enc_send(b0, bands, logm, logm[1], prev_mp, enc->sync, imbe_d, cur_mp);
    }
    const int kind = (tone_id <= 122) ? 0 : (progress ? 2 : 1);
    struct imbe_enc_tone_best best;
    memset(&best, 0, sizeof(best));
    float share = imbe_enc_tone_share[kind];
    for (;;) {
        float work[57] = {0};
        const float mean = imbe_enc_tone_amplitudes(amplitude, q.L, l1, l2, kind, share, work);
        const int status = imbe_enc_tone_passes(b0, bands, work, mean, l1, l2, q.L, prev_mp, enc->sync, cur_mp, &best);
        if (status < 0) {
            return status;
        }
        if ((best.found && fabsf(best.err) <= IMBE_ENC_TONE_TOLERANCE) || share >= imbe_enc_tone_share_ceiling[kind]) {
            break;
        }
        share = fminf(2.0f * share, imbe_enc_tone_share_ceiling[kind]);
    }
    if (!best.found) {
        /* No trial gives a model the encoder may return (a caller's history
         * that overflows it): the call fails as any frame on a history it
         * cannot code, the context and cur_mp rolled back (imbe_d already
         * written). */
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    memcpy(imbe_d, best.bits, sizeof(best.bits));
    *cur_mp = best.model;
    return 0;
}

static int
imbe_encode(mbe_imbe4400_encoder* enc, const float* samples, char imbe_d[88], mbe_parms* cur_mp,
            const mbe_parms* prev_mp) {
    struct mbe_analysis_result res;
    int status = mbe_encoder_frontend_analyze(&enc->fe, samples, &res);
    if (status < 0) {
        return status;
    }
    struct mbe_tone_detection tone;
    status = mbe_tone_track(&enc->tones, enc->fe.fft,
                            mbe_analysis_span(&enc->fe.analysis, MBE_TONE_SPAN, MBE_TONE_OFFSET), &tone);
    if (status < 0) {
        return status;
    }
    const int tone_row = (status > 0) && mbe_imbe4400_tone_row_of_id(tone.id, NULL, NULL, NULL, NULL, NULL);
    if (tone_row) {
        status = imbe_enc_tone_frame(enc, tone.id, tone.amplitude, 0, imbe_d, cur_mp, prev_mp);
    } else if (status == 0 && enc->trail_id >= 0) {
        status = imbe_enc_tone_frame(enc, enc->trail_id, 0.0f, 1, imbe_d, cur_mp, prev_mp);
    } else {
        status = imbe_enc_speech(enc, &res, imbe_d, cur_mp, prev_mp);
    }
    if (status < 0) {
        return status;
    }
    if (!mbe_encoder_model_valid(cur_mp)) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    enc->trail_id = (tone_row && tone.id >= 128) ? tone.id : -1;
    enc->sync ^= 1;
    return 0;
}

int
mbe_encodeImbe4400Parms(mbe_imbe4400_encoder* enc, const float* samples, char imbe_d[88], mbe_parms* cur_mp,
                        const mbe_parms* prev_mp) {
    if (enc == NULL || samples == NULL || imbe_d == NULL || cur_mp == NULL || prev_mp == NULL || cur_mp == prev_mp
        || !mbe_encoder_samples_valid(samples) || !mbe_encoder_history_valid(prev_mp)) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    /* A frame that fails (a history whose model would overflow) leaves the
     * context and cur_mp as they were: the analysis, the tracker and the band
     * decisions are rolled back (trail_id is written only after a frame
     * succeeds); imbe_d may already hold the frame's bits. */
    enc->fe.saved = enc->fe.analysis;
    const struct mbe_tone_tracker saved_tones = enc->tones;
    unsigned char saved_bands[MBE_ANALYSIS_BANDS];
    memcpy(saved_bands, enc->bands_prev, sizeof(saved_bands));
    mbe_parms out = *cur_mp;
    int status = imbe_encode(enc, samples, imbe_d, &out, prev_mp);
    if (status < 0) {
        enc->fe.analysis = enc->fe.saved;
        enc->tones = saved_tones;
        memcpy(enc->bands_prev, saved_bands, sizeof(saved_bands));
        return status;
    }
    *cur_mp = out;
    return 0;
}

int
mbe_encodeImbe4400ParmsShort(mbe_imbe4400_encoder* enc, const short* samples, char imbe_d[88], mbe_parms* cur_mp,
                             const mbe_parms* prev_mp) {
    float float_buf[MBE_ENCODER_SAMPLES];

    if (samples == NULL) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    mbe_encoder_short_to_float(samples, float_buf);
    return mbe_encodeImbe4400Parms(enc, float_buf, imbe_d, cur_mp, prev_mp);
}

/* Chapter 7: u0..u3 (12 bits each) as (23,12) Golay codes, u4..u6 (11 bits
 * each) as (15,11) Hamming codes and u7 (7 bits) unprotected, then vectors
 * 1..6 modulated by the sequence seeded from u0 (eqs 84-94), as
 * mbe_demodulateImbe7200x4400Data() removes it. */
int
mbe_encodeImbe7200x4400Frame(const char imbe_d[88], char imbe_fr[8][23]) {
    unsigned short pr[115];
    unsigned short seed = 0;

    if (imbe_d == NULL || imbe_fr == NULL) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    int bit_status = mbe_validate_bits(imbe_d, 88u);
    if (bit_status < 0) {
        return bit_status;
    }
    char d[88];
    memcpy(d, imbe_d, sizeof(d)); /* the caller's bits may share the frame's memory */
    memset(imbe_fr, 0, 8 * sizeof(imbe_fr[0]));
    for (int i = 0; i < 4; i++) {
        mbe_golay2312_encode(d + ((size_t)12 * (size_t)i), imbe_fr[i]);
    }
    for (int i = 0; i < 3; i++) {
        mbe_hamming1511_encode(d + 48 + ((size_t)11 * (size_t)i), imbe_fr[4 + i]);
    }
    for (int j = 0; j < 7; j++) {
        imbe_fr[7][6 - j] = d[81 + j];
    }

    for (int j = 22; j >= 11; j--) {
        seed = (unsigned short)((seed << 1) | (unsigned short)imbe_fr[0][j]);
    }
    pr[0] = (unsigned short)(16 * seed);
    for (int i = 1; i < 115; i++) {
        pr[i] = (unsigned short)((173u * pr[i - 1] + 13849u) & 0xFFFFu);
    }
    int k = 1;
    for (int i = 1; i < 7; i++) {
        for (int j = (i < 4) ? 22 : 14; j >= 0; j--) {
            imbe_fr[i][j] = (char)(imbe_fr[i][j] ^ (pr[k++] >> 15));
        }
    }
    return 0;
}
