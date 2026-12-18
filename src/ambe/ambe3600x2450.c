// SPDX-License-Identifier: GPL-2.0-or-later
/*
 * Copyright (C) 2025 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 *
 * Copyright (C) 2010 mbelib Author
 * GPG Key ID: 0xEA5EFE2C (9E7A 5527 9CDC EBF7 BF1B  D772 4F98 E863 EA5E FE2C)
 *
 * Portions were originally under the ISC license; this mbelib-neo
 * distribution is provided under GPL-2.0-or-later. See LICENSE for details.
 */

/**
 * @file
 * @brief AMBE 3600x2450 parameter decode, ECC, and synthesis hooks.
 */

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "ambe3600x2400_internal.h"
#include "ambe3600x2450_const.h"
#include "ambe3600x2450_internal.h"
#include "ambe_common.h"
#include "mbe_adaptive.h"
#include "mbe_compiler.h"
#include "mbe_low_band.h"
#include "mbe_math.h"
#include "mbe_p25_tone_model.h"
#include "mbe_pcm_convert.h"
#include "mbe_pulsed.h"
#include "mbe_repeat.h"
#include "mbe_result.h"
#include "mbe_subframe.h"
#include "mbe_tone.h"
#include "mbe_unvoiced_fft.h"
#include "mbe_validation.h"
#include "mbelib-neo/mbelib.h"

/*
 * Bit positions of b0..b8 in ambe_d, most significant first, -1 ending each
 * field: TIA-102.BABA-1 5.1 Tables 5-8 as DVSI's AMBE-3000 applies them.
 * u3's bits 8..5 (ambe_d 40..43) carry b4(2), b4(1), b4(0) and then b3(0);
 * the v1.0.5 text of Table 8 prints b3(0) first. DVSI's rate-34 frames carry
 * the same 49-bit vector as this decoder reads, and with this assignment
 * DVSI's own re-quantizations of a decoded model pick the PRBA vectors this
 * library's quantizer picks (84-91% exact against 8-34% with the printed one).
 */
static const signed char ambe2450_layout[9][10] = {
    {0, 1, 2, 3, 37, 38, 39, -1},
    {4, 5, 6, 7, 35, -1},
    {8, 9, 10, 11, 36, -1},
    {12, 13, 14, 15, 16, 17, 18, 19, 43, -1},
    {20, 21, 22, 23, 40, 41, 42, -1},
    {24, 25, 26, 27, 44, -1},
    {28, 29, 30, 45, -1},
    {31, 32, 33, 46, -1},
    {34, 47, 48, -1},
};

/* Quantizer value b<field> from ambe_d. */
static int
ambe2450_field(const char* ambe_d, int field) {
    int value = 0;
    for (int j = 0; ambe2450_layout[field][j] >= 0; j++) {
        value = (value << 1) | (ambe_d[(int)ambe2450_layout[field][j]] & 1);
    }
    return value;
}

void
mbe_ambe2450_unpack(const char ambe_d[49], int b[9]) {
    for (int i = 0; i < 9; i++) {
        b[i] = ambe2450_field(ambe_d, i);
    }
}

void
mbe_ambe2450_pack(const int b[9], char ambe_d[49]) {
    for (int i = 0; i < 9; i++) {
        int width = 0;
        while (ambe2450_layout[i][width] >= 0) {
            width++;
        }
        for (int j = 0; j < width; j++) {
            ambe_d[(int)ambe2450_layout[i][j]] = (char)((b[i] >> (width - 1 - j)) & 1);
        }
    }
}

/**
 * @brief Thread-local cache for AMBE DCT cosine coefficients.
 *
 * Pre-computes the cosine terms used in the Ri inverse DCT and per-block
 * inverse DCT loops to eliminate repeated cosf() calls per frame.
 *
 * Ri DCT: cosf(M_PI * (m-1) * (i-0.5) / 8) for m=1..8, i=1..8
 * Per-block IDCT: cosf(M_PI * (k-1) * (j-0.5) / ji) for ji=1..17, j=1..ji, k=1..ji
 */
struct ambe2450_dct_cache {
    int inited;
    float ri_cos[9][9];         /* [m][i] for m=1..8, i=1..8 (index 0 unused) */
    float idct_cos[18][18][18]; /* [ji][j][k] for ji=1..17, j=1..ji, k=1..ji */
};

static MBE_THREAD_LOCAL struct ambe2450_dct_cache ambe2450_cache = {0};

/**
 * @brief Initialize or return the thread-local AMBE 2450 DCT cache.
 *
 * Fills the cosine tables on first use. Because the cache is thread-local,
 * no locking is required.
 *
 * @return Pointer to the initialized cache.
 */
static struct ambe2450_dct_cache*
ambe2450_get_dct_cache(void) {
    if (ambe2450_cache.inited) {
        return &ambe2450_cache;
    }

    /* Fill Ri DCT cosine table: cosf(M_PI * (m-1) * (i-0.5) / 8) */
    for (int m = 1; m <= 8; m++) {
        for (int i = 1; i <= 8; i++) {
            ambe2450_cache.ri_cos[m][i] = cosf((M_PI * (float)(m - 1) * ((float)i - 0.5f)) / 8.0f);
        }
    }

    /* Fill per-block IDCT cosine table: cosf(M_PI * (k-1) * (j-0.5) / ji) */
    for (int ji = 1; ji <= 17; ji++) {
        for (int j = 1; j <= ji; j++) {
            for (int k = 1; k <= ji; k++) {
                ambe2450_cache.idct_cos[ji][j][k] = cosf((M_PI * (float)(k - 1) * ((float)j - 0.5f)) / (float)ji);
            }
        }
    }

    ambe2450_cache.inited = 1;
    return &ambe2450_cache;
}

static int
ambe2450_read_tone_id(const char ambe_d[49]) {
    int id1 = 0;
    /* AMBE tone ID1 is U1[0..7] (bits 12..19 in ambe_d), not the full 12-bit U1 field. */
    for (int i = 12; i < 20; i++) {
        id1 = (id1 << 1) | (int)ambe_d[i];
    }
    return id1;
}

/* The tone amplitude field AD: the low six bits of U0, then bit 4 of U3. */
static int
ambe2450_read_tone_ad(const char ambe_d[49]) {
    int ad = 0;
    for (int i = 6; i < 12; i++) {
        ad = (ad << 1) | (int)ambe_d[i];
    }
    return (ad << 1) | (int)ambe_d[44];
}

/**
 * @brief Print AMBE 2450 parameter bits to stderr (debug aid).
 * @param ambe_d AMBE parameter bits (49).
 */
void
mbe_dumpAmbe2450Data(const char* ambe_d) {

    int i;
    const char* ambe;

    ambe = ambe_d;
    for (i = 0; i < 49; i++) {
        fprintf(stderr, "%i", *ambe);
        ambe++;
    }
    fprintf(stderr, " ");
}

/**
 * @brief Print raw AMBE 3600x2450 frame bitplanes to stderr.
 * @param ambe_fr Frame as 4x24 bitplanes.
 */
void
mbe_dumpAmbe3600x2450Frame(const char ambe_fr[4][24]) {

    int j;

    // c0
    fprintf(stderr, "ambe_fr c0: ");
    for (j = 23; j >= 0; j--) {
        fprintf(stderr, "%i", ambe_fr[0][j]);
    }
    fprintf(stderr, " ");
    // c1
    fprintf(stderr, "ambe_fr c1: ");
    for (j = 22; j >= 0; j--) {
        fprintf(stderr, "%i", ambe_fr[1][j]);
    }
    fprintf(stderr, " ");
    // c2
    fprintf(stderr, "ambe_fr c2: ");
    for (j = 10; j >= 0; j--) {
        fprintf(stderr, "%i", ambe_fr[2][j]);
    }
    fprintf(stderr, " ");
    // c3
    fprintf(stderr, "ambe_fr c3: ");
    for (j = 13; j >= 0; j--) {
        fprintf(stderr, "%i", ambe_fr[3][j]);
    }
    fprintf(stderr, " ");
}

/**
 * @brief Apply ECC to AMBE 3600x2450 C0 and update in-place.
 * @param ambe_fr Frame as 4x24 bitplanes.
 * @return Bit errors corrected or detected in C0, parity bits included
 *         (TIA-102.BABA-1 5.5): 0..3, or 4 when the extended parity reveals
 *         an uncorrectable pattern.
 */
int
mbe_eccAmbe3600x2450C0(char ambe_fr[4][24]) {
    int ret = mbe_validate_bits((const char*)ambe_fr, (size_t)4u * 24u);
    if (ret < 0) {
        return ret;
    }
    return mbe_eccAmbe3600C0Counted_common(ambe_fr);
}

/**
 * @brief Apply ECC to AMBE 3600x2450 data and pack parameter bits.
 * @param ambe_fr Frame as 4x24 bitplanes.
 * @param ambe_d  Output parameter bits (49).
 * @return Bit errors corrected in C1, parity bits included (TIA-102.BABA-1 5.5).
 */
int
mbe_eccAmbe3600x2450Data(char ambe_fr[4][24], char* ambe_d) {
    if (!ambe_d) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    int ret = mbe_validate_bits((const char*)ambe_fr, (size_t)4u * 24u);
    if (ret < 0) {
        return ret;
    }
    return mbe_eccAmbe3600DataCounted_common(ambe_fr, ambe_d);
}

int
mbe_ambe2450_harmonic_voiced(const int row[8], int l, float f0) {
    const float column = mbe_round_to_float((float)l * 16.0f * f0);
    int own = (int)column;
    int above = (int)mbe_round_to_float(column + 0.5f);
    own = (own > 7) ? 7 : own;
    above = (above > 7) ? 7 : above;
    return row[own] | row[above];
}

/* The mark of a voice frame of V/UV row b1: the mid-frame voicing of rows 13,
 * 15 and 17 (ambe3600x2450_internal.h), none for any other row. */
static enum mbe_frame_mark
ambe2450_vuv_mark(int b1) {
    switch (b1) {
        case MBE_AMBE2450_VUV_LATE_ONSET: return MBE_FRAME_MARK_LATE_ONSET;
        case MBE_AMBE2450_VUV_MID_COLUMNS_0_1: return MBE_FRAME_MARK_MID_COLUMNS_0_1;
        case MBE_AMBE2450_VUV_MID_COLUMN_0: return MBE_FRAME_MARK_MID_COLUMN_0;
        default: return MBE_FRAME_MARK_NONE;
    }
}

/* The frame's voicing, and its mark: a silence frame is marked
 * MBE_FRAME_MARK_PREVIOUS_HELD (ambe2450_set_silence_model()), a voice frame
 * by its row (ambe2450_vuv_mark()), and a voice frame of V/UV rows 18 to 31,
 * rate 33's form of the pulsed state, carries the word of its row and pitch
 * code instead (mbe_set_pulsed_row_word(); docs/dvsi-parity.md, "Rate 33: the
 * pulsed rows"), which the rate-33 rendering alone reads. */
static void
ambe2450_decode_vuv(const char* ambe_d, mbe_parms* cur_mp, int L, float f0, int silence, int b0) {
    int b1 = ambe2450_field(ambe_d, 1);

    if (!silence && b1 >= MBE_PULSED_ROW_FIRST) {
        const struct mbe_pulsed_row word = {b1, b0, 0};
        mbe_set_pulsed_row_word(cur_mp, &word);
    } else {
        mbe_set_frame_mark(cur_mp, silence ? MBE_FRAME_MARK_PREVIOUS_HELD : ambe2450_vuv_mark(b1));
    }
    for (int l = 1; l <= L; l++) {
        if (silence == 0) {
            cur_mp->Vl[l] = mbe_ambe2450_harmonic_voiced(AmbeVuv[b1], l, f0);
        }
#ifdef AMBE_DEBUG
        fprintf(stderr, "Vl[%i]:%i\n", l, cur_mp->Vl[l]);
#endif
    }
#ifdef AMBE_DEBUG
    fprintf(stderr, "\nb0:%i w0:%f L:%i b1:%i\n", b0, cur_mp->w0, L, b1);
#endif
}

static void
ambe2450_decode_ri(const char* ambe_d, float Ri[9]) {
    float Gm[9];
    Gm[1] = 0;

    int b3 = ambe2450_field(ambe_d, 3);
    Gm[2] = AmbePRBA24[b3][0];
    Gm[3] = AmbePRBA24[b3][1];
    Gm[4] = AmbePRBA24[b3][2];

    int b4 = ambe2450_field(ambe_d, 4);
    Gm[5] = AmbePRBA58[b4][0];
    Gm[6] = AmbePRBA58[b4][1];
    Gm[7] = AmbePRBA58[b4][2];
    Gm[8] = AmbePRBA58[b4][3];

#ifdef AMBE_DEBUG
    fprintf(stderr, "b3: %i Gm[2]: %f Gm[3]: %f Gm[4]: %f b4: %i Gm[5]: %f Gm[6]: %f Gm[7]: %f Gm[8]: %f\n", b3, Gm[2],
            Gm[3], Gm[4], b4, Gm[5], Gm[6], Gm[7], Gm[8]);
#endif

    const struct ambe2450_dct_cache* cache = ambe2450_get_dct_cache();
    for (int i = 1; i <= 8; i++) {
        float sum = 0;
        for (int m = 1; m <= 8; m++) {
            int am = (m == 1) ? 1 : 2;
            sum = sum + ((float)am * Gm[m] * cache->ri_cos[m][i]);
        }
        Ri[i] = sum;
#ifdef AMBE_DEBUG
        fprintf(stderr, "R%i: %f ", i, Ri[i]);
#endif
    }
#ifdef AMBE_DEBUG
    fprintf(stderr, "\n");
#endif
}

static void
ambe2450_decode_cik(const char* ambe_d, int L, const float Ri[9], float Cik[5][18], int Ji[5]) {
    const float rconst = ((float)1 / ((float)2 * M_SQRT2));
    Cik[1][1] = (float)0.5 * (Ri[1] + Ri[2]);
    Cik[1][2] = rconst * (Ri[1] - Ri[2]);
    Cik[2][1] = (float)0.5 * (Ri[3] + Ri[4]);
    Cik[2][2] = rconst * (Ri[3] - Ri[4]);
    Cik[3][1] = (float)0.5 * (Ri[5] + Ri[6]);
    Cik[3][2] = rconst * (Ri[5] - Ri[6]);
    Cik[4][1] = (float)0.5 * (Ri[7] + Ri[8]);
    Cik[4][2] = rconst * (Ri[7] - Ri[8]);

    int b5 = ambe2450_field(ambe_d, 5);
    int b6 = ambe2450_field(ambe_d, 6);
    int b7 = ambe2450_field(ambe_d, 7);
    int b8 = ambe2450_field(ambe_d, 8);

    Ji[1] = AmbeLmprbl[L][0];
    Ji[2] = AmbeLmprbl[L][1];
    Ji[3] = AmbeLmprbl[L][2];
    Ji[4] = AmbeLmprbl[L][3];
#ifdef AMBE_DEBUG
    fprintf(stderr, "Ji[1]: %i Ji[2]: %i Ji[3]: %i Ji[4]: %i\n", Ji[1], Ji[2], Ji[3], Ji[4]);
    fprintf(stderr, "b5: %i b6: %i b7: %i b8: %i\n", b5, b6, b7, b8);
#endif

    for (int k = 3; k <= Ji[1]; k++) {
        if (k > 6) {
            Cik[1][k] = 0;
        } else {
            Cik[1][k] = AmbeHOCb5[b5][k - 3];
#ifdef AMBE_DEBUG
            fprintf(stderr, "C1,%i: %f ", k, Cik[1][k]);
#endif
        }
    }
    for (int k = 3; k <= Ji[2]; k++) {
        if (k > 6) {
            Cik[2][k] = 0;
        } else {
            Cik[2][k] = AmbeHOCb6[b6][k - 3];
#ifdef AMBE_DEBUG
            fprintf(stderr, "C2,%i: %f ", k, Cik[2][k]);
#endif
        }
    }
    for (int k = 3; k <= Ji[3]; k++) {
        if (k > 6) {
            Cik[3][k] = 0;
        } else {
            Cik[3][k] = AmbeHOCb7[b7][k - 3];
#ifdef AMBE_DEBUG
            fprintf(stderr, "C3,%i: %f ", k, Cik[3][k]);
#endif
        }
    }
    for (int k = 3; k <= Ji[4]; k++) {
        if (k > 6) {
            Cik[4][k] = 0;
        } else {
            Cik[4][k] = AmbeHOCb8[b8][k - 3];
#ifdef AMBE_DEBUG
            fprintf(stderr, "C4,%i: %f ", k, Cik[4][k]);
#endif
        }
    }
#ifdef AMBE_DEBUG
    fprintf(stderr, "\n");
#endif
}

static void
ambe2450_inverse_dct_tl(float Cik[5][18], const int Ji[5], float Tl[57]) {
    const struct ambe2450_dct_cache* cache = ambe2450_get_dct_cache();
    int l = 1;
    for (int i = 1; i <= 4; i++) {
        int ji = Ji[i];
        for (int j = 1; j <= ji; j++) {
            float sum = 0;
            for (int k = 1; k <= ji; k++) {
                int ak = (k == 1) ? 1 : 2;
#ifdef AMBE_DEBUG
                fprintf(stderr, "j: %i Cik[%i][%i]: %f ", j, i, k, Cik[i][k]);
#endif
                sum = sum + ((float)ak * Cik[i][k] * cache->idct_cos[ji][j][k]);
            }
            Tl[l] = sum;
#ifdef AMBE_DEBUG
            fprintf(stderr, "Tl[%i]: %f\n", l, Tl[l]);
#endif
            l++;
        }
    }
}

static void
ambe2450_update_spectral_amplitudes(mbe_parms* cur_mp, mbe_parms* prev_mp, const float Tl[57], float unvc) {
    int intkl[57] = {0};
    float flokl[57] = {0.0f};
    float deltal[57] = {0.0f};
    int prev_L = mbe_clamp_harmonic_count(prev_mp->L);
    cur_mp->L = mbe_clamp_harmonic_count(cur_mp->L);

    if (cur_mp->L > prev_L) {
        for (int l = prev_L + 1; l <= cur_mp->L; l++) {
            prev_mp->Ml[l] = prev_mp->Ml[prev_L];
            prev_mp->log2Ml[l] = prev_mp->log2Ml[prev_L];
        }
    }
    prev_mp->log2Ml[0] = prev_mp->log2Ml[1];
    prev_mp->Ml[0] = prev_mp->Ml[1];
    /* TIA-102.BABA-1 eq 45: no upper tap above the slots that hold the
     * previous top amplitude. Both counts are clamped above, so the limit is
     * within the array; the bound is stated where the taps are indexed. */
    int top = mbe_prediction_top(prev_L, cur_mp->L);
    if (top > MBE_MAX_HARMONIC_BANDS) {
        top = MBE_MAX_HARMONIC_BANDS;
    }

    float Sum43 = 0;
    for (int l = 1; l <= cur_mp->L; l++) {
        flokl[l] = mbe_prediction_position(prev_L, cur_mp->L, l);
        intkl[l] = (int)flokl[l];
#ifdef AMBE_DEBUG
        fprintf(stderr, "flok%i: %f, intk%i: %i ", l, flokl[l], l, intkl[l]);
#endif
        deltal[l] = flokl[l] - (float)intkl[l];
#ifdef AMBE_DEBUG
        fprintf(stderr, "delta%i: %f ", l, deltal[l]);
#endif
        /* The next slot, or the lower tap itself where the next slot would
         * lie past the slots that hold the previous top amplitude. */
        const int upper = (intkl[l] < top) ? intkl[l] + 1 : intkl[l];
        Sum43 = Sum43 + ((((float)1 - deltal[l]) * prev_mp->log2Ml[intkl[l]]) + (deltal[l] * prev_mp->log2Ml[upper]));
    }
    Sum43 = (((float)0.65 / (float)cur_mp->L) * Sum43);
#ifdef AMBE_DEBUG
    fprintf(stderr, "\n");
    fprintf(stderr, "Sum43: %f\n", Sum43);
#endif

    float Sum42 = 0;
    for (int l = 1; l <= cur_mp->L; l++) {
        Sum42 += Tl[l];
    }
    Sum42 = Sum42 / (float)cur_mp->L;
    float BigGamma = cur_mp->gamma - (0.5f * log2f((float)cur_mp->L)) - Sum42;

    for (int l = 1; l <= cur_mp->L; l++) {
        const int upper = (intkl[l] < top) ? intkl[l] + 1 : intkl[l];
        float c1 = ((float)0.65 * ((float)1 - deltal[l]) * prev_mp->log2Ml[intkl[l]]);
        float c2 = ((float)0.65 * deltal[l] * prev_mp->log2Ml[upper]);
        cur_mp->log2Ml[l] = Tl[l] + c1 + c2 - Sum43 + BigGamma;
        if (cur_mp->Vl[l] == 1) {
            cur_mp->Ml[l] = exp2f(cur_mp->log2Ml[l]);
        } else {
            cur_mp->Ml[l] = unvc * exp2f(cur_mp->log2Ml[l]);
        }
#ifdef AMBE_DEBUG
        fprintf(stderr, "flokl[%i]: %f, intkl[%i]: %i ", l, flokl[l], l, intkl[l]);
        fprintf(stderr, "deltal[%i]: %f ", l, deltal[l]);
        fprintf(stderr, "prev_mp->log2Ml[%i]: %f\n", l, prev_mp->log2Ml[intkl[l]]);
        fprintf(stderr, "BigGamma: %f c1: %f c2: %f Sum43: %f Tl[%i]: %f log2Ml[%i]: %f Ml[%i]: %f\n", BigGamma, c1, c2,
                Sum43, l, Tl[l], l, cur_mp->log2Ml[l], l, cur_mp->Ml[l]);
#endif
    }
}

static int
ambe2450_decode_b0(const char* ambe_d) {
    return ambe2450_field(ambe_d, 0);
}

/** TIA-102.BABA-1 7: the frame is a tone frame when the first six bits of u0 equal 63. */
static int
ambe2450_is_tone_frame(const char* ambe_d) {
    for (int i = 0; i < 6; i++) {
        if (ambe_d[i] != 1) {
            return 0;
        }
    }
    return 1;
}

/**
 * Independent local consistency check over the redundant tone fields in
 * TIA-102.BABA-1 7.2 Table 10 (the spec leaves checking to the decoder):
 * the last four bits of u3 are 0, or u1's trailing copy of ID(7..4) matches.
 */
static int
ambe2450_tone_fields_consistent(const char* bits) {
    if ((bits[45] | bits[46] | bits[47] | bits[48]) == 0) {
        return 1;
    }
    for (int i = 0; i < 4; ++i) {
        if (bits[12 + i] != bits[20 + i]) {
            return 0;
        }
    }
    return 1;
}

/** A verified tone frame: the tone identifier (7) plus consistent redundant fields. */
static int
ambe2450_tone_verified(const char* ambe_d) {
    return ambe2450_is_tone_frame(ambe_d) && ambe2450_tone_fields_consistent(ambe_d);
}

/**
 * 7.3: a tone index the decoder can output. Table 9 also lists ID 255 as a
 * tone of zero amplitude; DVSI's decoder does not play it as a tone but as a
 * lost frame, as it does any unusable index (measurements of an AMBE-3000R
 * published with mbevocoder: ID 255 and ID 200 play as lost frames). This
 * decoder follows DVSI (docs/dvsi-parity.md, "Rate 33 lost frames and
 * tones"): ID 255 is an erasure.
 */
static int
ambe2450_tone_id_usable(const char* ambe_d) {
    return mbe_tone_id_is_valid(ambe2450_read_tone_id(ambe_d));
}

/*
 * The lowest V/UV row (b1) a silence frame plays with. Table 4 types a frame
 * by b0 alone (124 and 125 silence), and 4.2 has the encoder send b1 = 0 with
 * a silence frame; DVSI's decoder plays b0 124 and 125 as silence only with
 * b1 16 to 23 and as a lost frame with b1 0 to 15 (an AMBE-3003's reports on
 * issue #219, all 32 values of b1 after speech for both codes; DVSI's
 * channel-error vectors). Rows 24 to 31 are a case apart: with b0 124 or 125
 * they set the first six bits of u0, the tone identifier, and are classified
 * as tone frames, or erasures by their tone fields, before b0 is read.
 * docs/dvsi-parity.md, "Rate 33 silence frames".
 */
#define AMBE2450_SILENCE_FIRST_ROW 16

/**
 * Frame type from the parameter bits alone. A tone frame (7) is recognised
 * before b0: its other bits follow Table 10, not Tables 5-8, so its b0 reads
 * 120-127 (a single tone can read as silence). A tone frame whose index is
 * invalid (Table 9) or the zero-amplitude ID 255 (ambe2450_tone_id_usable()),
 * or whose redundant fields disagree, is an erasure (7.3).
 * Otherwise b0 gives the type (4.1 Table 4), but for b0 124 and 125 with a
 * V/UV row under AMBE2450_SILENCE_FIRST_ROW, which DVSI's decoder plays as a
 * lost frame: an erasure. b0 126/127 without the tone identifier cannot be
 * decoded as a tone and is an erasure too.
 */
static int
ambe2450_classify_frame(const char* ambe_d) {
    if (ambe2450_is_tone_frame(ambe_d)) {
        return (ambe2450_tone_fields_consistent(ambe_d) && ambe2450_tone_id_usable(ambe_d))
                   ? MBE_AMBE2450_FRAME_TONE
                   : MBE_AMBE2450_FRAME_ERASURE;
    }
    const int b0 = ambe2450_decode_b0(ambe_d);
    if (b0 < 120) {
        return MBE_AMBE2450_FRAME_VOICE;
    }
    if ((b0 == 124) || (b0 == 125)) {
        return (ambe2450_field(ambe_d, 1) >= AMBE2450_SILENCE_FIRST_ROW) ? MBE_AMBE2450_FRAME_SILENCE
                                                                         : MBE_AMBE2450_FRAME_ERASURE;
    }
    return MBE_AMBE2450_FRAME_ERASURE;
}

/*
 * Silence frames (b0 124 and 125 with V/UV row b1 16 to 23,
 * AMBE2450_SILENCE_FIRST_ROW; DVSI's encoder sends 124, and 125 is taken to
 * play as it does). TIA-102.BABA-1 4.1 eqs 1-3 give w0 = 2*pi/32, L = 14
 * and every band unvoiced, the spectral amplitudes decoded like a voice
 * frame's (4.4); the spec says nothing of how the frame joins the one before.
 * DVSI's decoder plays the frame on 15 bands at that pitch, its amplitudes a
 * further factor 0.2046 (13.8 dB) down, and plays the previous frame's model
 * (pitch, harmonic count, voicing, amplitudes) through the first 10 ms of the
 * silence frame, crossfading to the silence model over the second; the pulse
 * train runs on through one silence frame into a voiced frame after it. This
 * decoder follows DVSI (docs/dvsi-parity.md, "Rate 33 silence frames"): the
 * residual is reconstructed on 15 bands (block lengths AmbeLmprbl[15]) and
 * predicted from the history at 15 bands' taps, by the voice frame's law; the
 * extra factor scales Ml alone (log2Ml carries none of it); and the frame is
 * marked MBE_FRAME_MARK_PREVIOUS_HELD, whose rules in the synthesizer hold
 * the previous model to mid-frame and run the train on. A silence frame still
 * never becomes the prediction history (4.3). D-STAR's b0 124 keeps
 * MBE_AMBE_SILENCE_L; rate 33's MBE_AMBE2450_SILENCE_L is in ambe_common.h.
 */
#define MBE_AMBE2450_SILENCE_GAIN 0.2046f

static void
ambe2450_set_silence_model(mbe_parms* cur_mp, int* L, float* f0, int* silence) {
    *silence = 1;
    *f0 = 1.0f / 32.0f;
    cur_mp->w0 = MBE_AMBE_SILENCE_W0;
    *L = MBE_AMBE2450_SILENCE_L;
    cur_mp->L = *L;
    for (int l = 1; l <= *L; l++) {
        cur_mp->Vl[l] = 0;
    }
}

/*
 * The fundamental each voice pitch code plays (docs/dvsi-parity.md, "Rate 33:
 * pitch"), in steps of 2^-19 cycle per sample, the pitch the decoder stores;
 * the law (mbe_ambe2450_f0()) stays each code's nominal pitch, which the
 * harmonic count, the decoded voicing of each harmonic and the encoder read.
 * Every entry is the value of the series law floor(2^19 2^-(I+1) T5(u ln 2) +
 * 0.62), u = 1 - r / 4096, I 4096 + r = round(17705.62 + 90.2838 b0), T5 the
 * series of e^x cut after x^5 (a description of the values found by scanning,
 * not DVSI's arithmetic), but codes 78 and 116 (7956 and 4452 where the law
 * gives 7957 and 4453). The comments' letters say what evidence stands behind
 * each value, not how it was chosen: A, a run reading (DVSI's mean
 * fundamental over runs of 20 or more frames of the one code in DVSI's
 * pulse-train vectors, from the slope of its train's delay against the
 * library's: within 0.083 step of the entry, code 53 reading 11658.082, every
 * other within 0.022); B, one regression of the train's delay at each frame's
 * end on each code's exposure over every voiced stretch of the 13 vectors,
 * within 0.2 step of a whole number in that fit; C, a speech estimate (frames
 * between two voice frames of one code, development and validation vectors)
 * within about a step: on the library's decode the estimates lie from -0.66
 * (code 41) to +0.73 (code 16) step of the entries, which are not all the
 * nearest whole numbers to them, and one step either way by correlation
 * changed none; D, the series law's value, no measurement deciding it (the
 * speech estimator reads six of them, 19 to 22, 29 and 42, and by the class C
 * rule none changes: docs/dvsi-parity.md, "Rate 33: pitch"). No log-linear law comes within 1.8
 * steps of all 95 entries of classes A to C (the least largest absolute step
 * error; minimising the largest log error instead leaves 3.08 steps).
 */
static const unsigned short ambe2450_played_steps[MBE_AMBE2450_PITCH_CODES] = {
    26199, 25803, 25413, 25029, 24647, 24274, 23907, 23542, 23186, 22836, /*   0 DDDDDDDDDA */
    22491, 22147, 21812, 21483, 21154, 20835, 20520, 20209, 19901, 19600, /*  10 DDDDDDCDDD */
    19304, 19009, 18721, 18438, 18160, 17882, 17612, 17346, 17081, 16822, /*  20 DDDCCCCACD */
    16568, 16316, 16067, 15824, 15585, 15347, 15115, 14887, 14662, 14438, /*  30 CCCCCCACCC */
    14220, 14005, 13791, 13583, 13377, 13175, 12974, 12778, 12585, 12392, /*  40 CCDCCABBBB */
    12205, 12021, 11839, 11658, 11482, 11308, 11136, 10967, 10801, 10638, /*  50 ABBABABBAB */
    10476, 10317, 10161, 10008, 9855,  9706,  9559,  9413,  9271,  9131,  /*  60 AAABBAABAA */
    8993,  8855,  8721,  8590,  8458,  8331,  8205,  8080,  7956,  7836,  /*  70 AAAABBAABA */
    7718,  7600,  7485,  7372,  7261,  7150,  7042,  6935,  6829,  6726,  /*  80 AAABAABAAA */
    6625,  6524,  6425,  6328,  6232,  6137,  6044,  5953,  5863,  5773,  /*  90 AAAAAAAAAA */
    5686,  5600,  5514,  5431,  5349,  5268,  5188,  5109,  5032,  4955,  /* 100 AAAAAAAABB */
    4880,  4806,  4734,  4661,  4591,  4522,  4452,  4385,  4319,  4254,  /* 110 AAAAAABDDC */
};

/*
 * The pitch voice code b0 (0..119) stores: *f0 the code's nominal fundamental
 * (cycles per sample, the law), which the harmonic count and the decoded voicing
 * read, and *w0 the one it plays, 2 pi N / 2^19 for the table's N, formed in
 * double and rounded to float once. One body, not inlined, so that nothing
 * that asks a code's played pitch can round it otherwise. Every entry's 2 pi N
 * / 2^19 lies far enough from a float's rounding edge (docs/dvsi-parity.md)
 * that any build's double arithmetic, x87's wider one and fast-math's reordering
 * included, rounds it to the same float.
 */
MBE_NOINLINE void
mbe_ambe2450_code_pitch(int b0, float* f0, float* w0) {
    *f0 = mbe_ambe2450_f0(b0);
    *w0 = mbe_round_to_float((float)((2.0 * M_PI * (double)ambe2450_played_steps[b0]) / 524288.0));
}

/*
 * V/UV rows 18-31 (Annex B: every band unvoiced, as row 16). DVSI's decoder
 * plays them on a band grid that spans 3.58 kHz (the published AMBE-3000R
 * measurement, mbevocoder's docs/decoder-quality.md "Unvoiced rows 18-31: the
 * band grid") and decodes their magnitudes on 56 bands, w0 = 2.81f / 56.0f
 * radians per sample, whatever the pitch code: an AMBE-3003's rows 18 to 31
 * and DVSI's vectors bear that out (docs/dvsi-parity.md, "Rate 33: V/UV
 * vectors", issue #219). The pitch code gives only the pulse time of the
 * pulsed rows. The grid's w0 is the model's pitch like any other: the
 * unvoiced factor 0.2046 / sqrt(w0) is taken from it, and it enters the
 * history; the 56 bands are the L of the block lengths, the reconstruction and
 * the prediction (4.4), so the next frame reads a history of 56 bands. Row 17
 * keeps the coded pitch. The encoder never sends these rows (4.2).
 */
#define MBE_AMBE2450_GRID_FIRST_ROW 18
#define MBE_AMBE2450_GRID_BANDS     56
/* The grid's w0, 2.81f / 56.0f as IEEE single-precision arithmetic forms it
 * (the float 2.81f divided by 56 and rounded to nearest): 0.050178569 radians
 * per sample, binary32 0x3D4D880B. Fixed as a bit pattern, so that every
 * build stores the one value a saved grid model is compared with by bits:
 * x87 arithmetic, which divides 2.81f in extended precision, would round the
 * quotient to 0x3D4D880C. */
#define MBE_AMBE2450_GRID_W0_BITS   UINT32_C(0x3D4D880B)

/*
 * The band-grid model: its harmonic count, MBE_AMBE2450_GRID_BANDS, and w0 of
 * the bit pattern MBE_AMBE2450_GRID_W0_BITS. One body, not inlined, serves the
 * decode and mbe_ambe2450_pulsed_row_model(), which asks whether a model
 * carrying a pulsed-row word is the grid model.
 */
static MBE_NOINLINE void
ambe2450_grid_model(int* L, float* w0) {
    const uint32_t bits = MBE_AMBE2450_GRID_W0_BITS;
    *L = MBE_AMBE2450_GRID_BANDS;
    memcpy(w0, &bits, sizeof(*w0));
}

int
mbe_ambe2450_pulsed_row_model(float w0, int L, int b0) {
    int grid_L;
    float grid_w0;
    uint32_t bits, grid_bits;
    if (b0 < 0 || b0 >= MBE_PULSED_ROW_CODES) {
        return 0;
    }
    ambe2450_grid_model(&grid_L, &grid_w0);
    memcpy(&bits, &w0, sizeof(bits));
    memcpy(&grid_bits, &grid_w0, sizeof(grid_bits));
    return L == grid_L && bits == grid_bits;
}

static int
ambe2450_setup_frame_model(const char* ambe_d, mbe_parms* cur_mp, int* b0, int* L, float* f0, int* silence) {
    const int kind = ambe2450_classify_frame(ambe_d);
    *silence = 0;
    *b0 = ambe2450_decode_b0(ambe_d);
#ifdef AMBE_DEBUG
    fprintf(stderr, "Frame type %d b0 = %d\n", kind, *b0);
#endif

    if (kind == MBE_AMBE2450_FRAME_SILENCE) {
        ambe2450_set_silence_model(cur_mp, L, f0, silence);
    } else if (kind == MBE_AMBE2450_FRAME_VOICE) {
        mbe_ambe2450_code_pitch(*b0, f0, &cur_mp->w0);
        *L = mbe_ambe2450_harmonic_count(*b0);
        cur_mp->L = *L;
        if (ambe2450_field(ambe_d, 1) >= MBE_AMBE2450_GRID_FIRST_ROW) {
            ambe2450_grid_model(L, &cur_mp->w0);
            cur_mp->L = *L;
            *f0 = cur_mp->w0 / (2.0f * (float)M_PI);
        }
    }
    return kind;
}

/*
 * The largest gain DVSI's rate-33 decoder plays and carries: gamma(0) =
 * min(13, Dg[b2] + 0.5 gamma(-1)), the capped value the next frame's
 * recursion reads (docs/dvsi-parity.md, "Rate 33: the gain cap"; a departure
 * from TIA-102.BABA-1, whose recursion has no cap). What DVSI's decoder
 * computes is not known; its output shows it: on DVSI's decodes of the 523
 * measured half-frames of the development and validation vectors whose decoded
 * gamma is 12.0 or more (`lvl` 425, `dam_10ov` 98), the level of DVSI's decode
 * over the library's follows the deficit the capped recursion predicts, with
 * its memory (a deficit that about halves from frame to frame once the
 * overload ends), at an rms error of the log2 level of 0.0466 at 13.0 against
 * 0.2562 with no cap (0.0462 at 12.99, the least of a 0.01 grid); capping the
 * played gain alone (0.0760) or the history alone (0.0962) fits worse. Every
 * voice frame that decodes a gain here takes it, the ordinary voice rows and
 * the band-grid rows 18 to 31, and so the history the next frame reads is
 * capped. A silence frame, which is never the history, plays the sum
 * uncapped from a non-negative history up to the cap (ambe2450_silence_gain(),
 * as an AMBE-3003 plays it, issue #219) and takes the cap only from a
 * history above it (a caller's). Tone frames decode no gain.
 */
#define AMBE2450_GAIN_CAP      13.0f
#define AMBE2450_GAIN_CAP_BITS UINT32_C(0x41500000) /* 13.0f */

/*
 * The gain a frame stores, from the recursion's sum: rounded to float first
 * (so that x87 cannot compare an unrounded sum), then decided on its bit
 * pattern (so that fast-math cannot fold the test): a positive value above
 * 13.0f, +infinity included, becomes 13.0f; a NaN (either sign) and every value
 * at or under 13.0, negative values and -infinity included, stay as they are,
 * as before the cap (an untrusted prev_mp->gamma otherwise does what it did).
 * Not inlined: the rate-33 encoder's gain decision calls this one body for the
 * levels the decoder plays (ambe3600x2450_enc.c), so the two cannot drift
 * apart.
 */
MBE_NOINLINE float
mbe_ambe2450_capped_gain(float sum) {
    const float gamma = mbe_round_to_float(sum);
    uint32_t bits;
    memcpy(&bits, &gamma, sizeof(bits));
    return (bits > AMBE2450_GAIN_CAP_BITS && bits <= UINT32_C(0x7F800000)) ? AMBE2450_GAIN_CAP : gamma;
}

/*
 * The gain a silence frame plays (docs/dvsi-parity.md, "Rate 33: the gain
 * cap"): the recursion's sum Dg[b2] + 0.5 gamma(-1), uncapped, where the
 * history is a non-negative float up to the cap, 13.0f, decided on its stored
 * bit pattern (the sum is then at most Dg[31] + 6.5, 13.374496). Every
 * history a decode leaves is at most 13; a negative one is legal too (b2 0
 * from the initial history of 0 leaves -2), and it takes
 * mbe_ambe2450_capped_gain(), which leaves its sum, under 13, as it is. A
 * silence frame is never the history (4.3), so the history the next frame
 * reads stays capped. An AMBE-3003 (issue #219) plays silence frames at b2 31
 * after a capped history 2.02 dB over the library's capped decode (measured);
 * the sum lies 2.25 dB over the capped level (calculated), which leaves the
 * library 0.23 dB over the unit there, as it lies 0.17 to 0.35 dB over it in
 * the seven other conditions measured. Every other history (a caller's above
 * 13, infinite or NaN) takes mbe_ambe2450_capped_gain() as any frame does, so
 * that an untrusted history cannot reach the synthesis uncapped. Takes the
 * history as its bit pattern, so that the decision reads no float.
 */
static float
ambe2450_silence_gain(float dg, uint32_t history_bits) {
    float history;
    memcpy(&history, &history_bits, sizeof(history));
    if (history_bits <= AMBE2450_GAIN_CAP_BITS) {
        return mbe_round_to_float(dg + (0.5f * history));
    }
    return mbe_ambe2450_capped_gain(dg + (0.5f * history));
}

/*
 * The voice frame after a heard silence frame (docs/dvsi-parity.md, "Rate 33:
 * the frame after a silence frame"; issue #219). Its mid-frame model meets the
 * silence model and its own in the log domain (read_mid_bands_by_position() in
 * mbe_subframe.c), and the silence model's level there follows its decoded
 * gain, which after loud speech or at a high b2 lies far over what DVSI's
 * decoder plays at that point. DVSI's decoder plays the frame as if the silence
 * model entered the mean at a fixed gain: its magnitudes and its phase source
 * both read at AMBE2450_SILENCE_MEAN_GAIN in place of the model's own gain. Not
 * in TIA-102.BABA-1, which knows no mid-frame model. A fit, not a known
 * constant: on DVSI's three DTX vectors (clean_dtx, dam_dtx, noisy_dtx) and its
 * two 10% channel-error vectors, over the 57 voice frames this library plays
 * right after a heard silence frame, the pooled residual against DVSI's decode
 * is least at 3.5 on a 0.5 grid (0.0517, against 0.1531 without the rule; 4
 * gives about 0.00002 more), the three DTX files' own optima lying from 3.5 to
 * 5.5, and every DTX file nearer DVSI's decode from 2.5 to 6; against the input
 * speech those frames' log-spectral distance rises in each DTX file (on
 * noisy_dtx and dam_dtx DVSI's own decode lies further from the input than this
 * library's did before the rule; docs/dvsi-parity.md gives the figures). An
 * AMBE-3003's frame levels after b2 0, 1, 12 and 31 silence frames agree within
 * a few tenths of a dB but cannot tell this form from a cap on the gain or a
 * fixed level. A silence model repeated for a lost frame or kept through a mute
 * or a tone, and a voice frame that is not heard, keep the ordinary mean:
 * DVSI's vectors hold no such case to compare with. So does a caller's silence
 * model any band of which lies outside what a decode writes (the bounds below):
 * the rule fails closed.
 */
#define AMBE2450_SILENCE_MEAN_GAIN        3.5
/* The bounds of a silence frame's decoded gain, Dg[b2] + 0.5 gamma(-1) over a
 * history from -4 (the floor 2 Dg[0] that b2-0 frames approach) to 13 (the
 * cap): 13.374496f (Dg[31] + 6.5) and -4.0f, as bit patterns. The shift,
 * 3.5 - gamma, then lies in [-9.874496, 7.5]. */
#define AMBE2450_SILENCE_GAIN_TOP_BITS    UINT32_C(0x4155FDF0)
#define AMBE2450_SILENCE_GAIN_BOTTOM_BITS UINT32_C(0x40800000) /* the magnitude of -4.0f */
/*
 * The bounds of a silence frame's decoded log2Ml (4.4, eqs 40-45, in
 * ambe2450_update_spectral_amplitudes()), derived from the quantizer tables in
 * binary64: a frame's log2Ml has the mean gamma - 0.5 log2 L over its bands
 * (the prediction's own mean is subtracted), and each band lies within the
 * frame's range of that mean; the range is at most 2 max|T_l| + 0.65 times the
 * history's, with max|T_l| <= 18.147724 from the PRBA and HOC tables (|R_i| <=
 * 6.136766, every cosine at most 1), so at most 2 x 18.147724 / 0.35 =
 * 103.701278 for every frame decoded from the initial history (range 0). For
 * a silence frame (L 15, gamma in [-4.0, 13.374496]) that is [-109.654724,
 * 115.122329], here rounded outward to [-110, 116]; with the shift the
 * phase source then stays far inside the phase reading's +-1000, which so
 * reads the shifted value unclamped.
 */
#define AMBE2450_SILENCE_LOG2_TOP_BITS    UINT32_C(0x42E80000) /* 116.0f */
#define AMBE2450_SILENCE_LOG2_BOTTOM_BITS UINT32_C(0x42DC0000) /* the magnitude of -110.0f */
/*
 * The magnitudes a shift keeps positive, normal and finite: with the shift in
 * [-9.874496, 7.5], every Ml in [2^-116, 2^120] moves to within [2^-125.874496,
 * 2^127.5], inside the normal floats (2^-126 .. FLT_MAX, about 2^128). A
 * decoded silence model's Ml, the unvoiced factor (about 0.095 at its pitch)
 * times 2^log2Ml times the enhancement's bounded weights, lies inside it.
 */
#define AMBE2450_SILENCE_ML_BOTTOM_BITS   UINT32_C(0x05800000) /* 2^-116 */
#define AMBE2450_SILENCE_ML_TOP_BITS      UINT32_C(0x7B800000) /* 2^120 */

/* Whether a stored float lies in [-bottom, top], from its bit pattern:
 * non-negative floats order as their bit patterns do, negative ones by the
 * bits under the sign; NaNs and infinities lie past both bounds. */
static int
ambe2450_bits_within(const float* x, uint32_t bottom_magnitude_bits, uint32_t top_bits) {
    uint32_t bits;
    memcpy(&bits, x, sizeof(bits));
    return (bits <= top_bits)
           || ((bits >= UINT32_C(0x80000000)) && ((bits & UINT32_C(0x7FFFFFFF)) <= bottom_magnitude_bits));
}

/* Whether every band of a silence model lies where a decode puts it, so that
 * the shifted model is one too: log2Ml within [-110, 116] and Ml within
 * [2^-116, 2^120], both by bit pattern. */
static int
ambe2450_silence_bands_decoded(const mbe_parms* mp) {
    for (int l = 1; l <= MBE_AMBE2450_SILENCE_L; l++) {
        uint32_t ml;
        memcpy(&ml, &mp->Ml[l], sizeof(ml));
        if (!ambe2450_bits_within(&mp->log2Ml[l], AMBE2450_SILENCE_LOG2_BOTTOM_BITS, AMBE2450_SILENCE_LOG2_TOP_BITS)
            || ml < AMBE2450_SILENCE_ML_BOTTOM_BITS || ml > AMBE2450_SILENCE_ML_TOP_BITS) {
            return 0;
        }
    }
    return 1;
}

int
mbe_ambe2450_silence_mean_shift(const mbe_parms* mp, double* shift) {
    if (mp->L != MBE_AMBE2450_SILENCE_L || !mbe_ambe_is_silence_w0(mp)) {
        return 0;
    }
    if (!ambe2450_bits_within(&mp->gamma, AMBE2450_SILENCE_GAIN_BOTTOM_BITS, AMBE2450_SILENCE_GAIN_TOP_BITS)
        || !ambe2450_silence_bands_decoded(mp)) {
        return 0;
    }
    *shift = AMBE2450_SILENCE_MEAN_GAIN - (double)mp->gamma;
    return 1;
}

/**
 * @brief Internal AMBE 2450 frame classification and parameter decode.
 *
 * Unlike the public wrapper, tells silence frames apart from voice frames.
 * It writes cur_mp between its reads of the bits, so it is never handed a
 * caller's buffer.
 *
 * @param bits    Demodulated AMBE parameter bits (49) as an entry point has
 *                taken them (mbe_take_bits()): its own validated copy, in
 *                storage this decode does not write.
 * @param cur_mp  Output: current frame parameters (voice and silence frames).
 *                Not null.
 * @param prev_mp In/out: last valid voice frame (prediction history). Not
 *                null.
 * @return An MBE_AMBE2450_FRAME_* value, never a status error: those are the
 *         entry point's.
 */
static int
mbe_decodeAmbe2450ParmsInternal(const char bits[49], mbe_parms* cur_mp, mbe_parms* prev_mp) {

    int b0, b2, L = 0;
    float f0 = 0.0f, Cik[5][18], Tl[57] = {0}, Ri[9];
    int silence = 0;
    int Ji[5];
    float deltaGamma;
    float unvc;
    /* The history's gain, its stored representation copied once before cur_mp
     * is written (the public wrapper accepts cur_mp == prev_mp), and as bytes:
     * a frame that decodes no model loads no float from it (under x87 a load
     * of a signalling NaN raises the invalid-operation flag). */
    uint32_t history_bits;
    memcpy(&history_bits, &prev_mp->gamma, sizeof(history_bits));

#ifdef AMBE_DEBUG
    fprintf(stderr, "\n");
#endif

    const int kind = ambe2450_setup_frame_model(bits, cur_mp, &b0, &L, &f0, &silence);
    if ((kind != MBE_AMBE2450_FRAME_VOICE) && (kind != MBE_AMBE2450_FRAME_SILENCE)) {
        return kind;
    }

    unvc = (float)0.2046 / sqrtf(cur_mp->w0);
    if (silence) {
        unvc *= MBE_AMBE2450_SILENCE_GAIN;
    }

    // decode V/UV parameters
    ambe2450_decode_vuv(bits, cur_mp, L, f0, silence, b0);

    // decode gain vector
    // load b2 from the bits
    b2 = ambe2450_field(bits, 2);

    deltaGamma = AmbeDg[b2];
    if (silence) {
        cur_mp->gamma = ambe2450_silence_gain(deltaGamma, history_bits);
    } else {
        float history;
        memcpy(&history, &history_bits, sizeof(history));
        cur_mp->gamma = mbe_ambe2450_capped_gain(deltaGamma + ((float)0.5 * history));
    }
#ifdef AMBE_DEBUG
    fprintf(stderr, "b2: %i, deltaGamma: %f gamma: %f\n", b2, deltaGamma, cur_mp->gamma);
#endif

    // decode PRBA/HOC vectors and inverse DCT
    ambe2450_decode_ri(bits, Ri);
    ambe2450_decode_cik(bits, L, Ri, Cik, Ji);
    ambe2450_inverse_dct_tl(Cik, Ji, Tl);

    // determine log2Ml by applying ci,j to previous log2Ml
    ambe2450_update_spectral_amplitudes(cur_mp, prev_mp, Tl, unvc);

    return kind;
}

/*
 * The decode with one object as both models (the public wrapper accepts
 * cur_mp == prev_mp): the prediction reads the history as it came in, from a
 * copy taken before the object is written (its harmonic count, its log2
 * magnitudes), so that the frame decodes as into separate models. The eq
 * 44-45 edge values are written to the copy; element 0 of log2Ml and Ml, which
 * the frame's own model does not write, is copied back to the object, as an
 * in-place decode wrote it before. Both copies are byte copies (memcpy), so
 * that no float is loaded from the caller's state before the frame is
 * classified (under x87 a structure assignment can load Ml[0] and log2Ml[0],
 * and a signalling NaN there raises the invalid-operation flag on a frame that
 * decodes nothing). Not inlined, so that the copy's storage is
 * on this function's stack alone and a decode into separate models keeps its
 * own frame as it was.
 */
static MBE_NOINLINE int
ambe2450_decode_in_place(const char bits[49], mbe_parms* mp) {
    mbe_parms history;
    memcpy(&history, mp, sizeof(history));
    const int kind = mbe_decodeAmbe2450ParmsInternal(bits, mp, &history);
    if (kind == MBE_AMBE2450_FRAME_VOICE || kind == MBE_AMBE2450_FRAME_SILENCE) {
        memcpy(&mp->log2Ml[0], &history.log2Ml[0], sizeof(mp->log2Ml[0]));
        memcpy(&mp->Ml[0], &history.Ml[0], sizeof(mp->Ml[0]));
    }
    return kind;
}

/**
 * @brief Decode AMBE 2450 parameters from demodulated bitstream.
 * @param ambe_d  Demodulated AMBE parameter bits (49).
 * @param cur_mp  Output: current frame parameters.
 * @param prev_mp In/out: last valid voice frame (prediction history).
 * @return MBE_AMBE2450_FRAME_VOICE for a decoded model (voice or silence, as
 *         in 2.1), MBE_AMBE2450_FRAME_ERASURE, MBE_AMBE2450_FRAME_TONE, or a
 *         negative MBE_STATUS_* code.
 */
int
mbe_decodeAmbe2450Parms(const char* ambe_d, mbe_parms* cur_mp, mbe_parms* prev_mp) {
    /* The caller's bits, taken once (mbe_take_bits()): ambe_d is not read after this. */
    char bits[49];
    int ret;

    if (!cur_mp || !prev_mp) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    ret = mbe_take_bits(ambe_d, bits, sizeof(bits));
    if (ret < 0) {
        return ret;
    }
    const int kind = (cur_mp == prev_mp) ? ambe2450_decode_in_place(bits, cur_mp)
                                         : mbe_decodeAmbe2450ParmsInternal(bits, cur_mp, prev_mp);
    if (kind == MBE_AMBE2450_FRAME_VOICE || kind == MBE_AMBE2450_FRAME_SILENCE) {
        /* A decoded model carries no word of an earlier frame: another codec's
         * (a D-STAR held tone) would otherwise go with it into prev_mp when
         * the caller commits it. The processing path writes 0 there too, and
         * the encoder's model is this decode's. */
        cur_mp->Vl[0] = 0;
    }
    return (kind == MBE_AMBE2450_FRAME_SILENCE) ? MBE_AMBE2450_FRAME_VOICE : kind;
}

/**
 * @brief Classify AMBE 2450 parameter bits without decoding them.
 * @param ambe_d Demodulated AMBE parameter bits (49).
 * @return An MBE_AMBE2450_FRAME_* value, or a negative MBE_STATUS_* code.
 */
int
mbe_classifyAmbe2450Frame(const char ambe_d[49]) {
    const int ret = mbe_validate_bits(ambe_d, 49u);
    if (ret < 0) {
        return ret;
    }
    return ambe2450_classify_frame(ambe_d);
}

/**
 * @brief Demodulate interleaved AMBE 3600x2450 data in-place.
 * @param ambe_fr Frame as 4x24 bitplanes (modified).
 */
int
mbe_demodulateAmbe3600x2450Data(char ambe_fr[4][24]) {
    int ret = mbe_validate_bits((const char*)ambe_fr, (size_t)4u * 24u);
    if (ret < 0) {
        return ret;
    }
    mbe_demodulateAmbe3600Data_common(ambe_fr);
    return 0;
}

int
mbe_decodeAmbe3600x2450Frame(const char ambe_fr[4][24], char ambe_d[49], mbe_process_result* result) {
    char fr[4][24];
    int c0_errors;
    int protected_errors;
    int ret;

    if (result) {
        mbe_initProcessResult(result);
    }
    if (!ambe_d) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    ret = mbe_validate_bits((const char*)ambe_fr, (size_t)4u * 24u);
    if (ret < 0) {
        return ret;
    }

    memcpy(fr, ambe_fr, sizeof(fr));
    c0_errors = mbe_eccAmbe3600x2450C0(fr);
    ret = mbe_demodulateAmbe3600x2450Data(fr);
    if (ret < 0) {
        return ret;
    }
    protected_errors = mbe_eccAmbe3600x2450Data(fr, ambe_d);

    if (result) {
        result->c0_errors = c0_errors;
        result->protected_errors = protected_errors;
        result->total_errors = c0_errors + protected_errors;
        result->flags = MBE_PROCESS_FLAG_C0_VALID;
    }
    return c0_errors + protected_errors;
}

int
mbe_decodeAmbe3600x2450SoftFrame(const mbe_soft_bit ambe_fr[4][24], char ambe_d[49], mbe_process_result* result) {
    mbe_soft_bit fr[4][24];
    int c0_errors;
    int protected_errors;
    int ret;

    if (result) {
        mbe_initProcessResult(result);
    }
    if (!ambe_d) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    ret = mbe_validate_soft_bits((const mbe_soft_bit*)ambe_fr, (size_t)4u * 24u);
    if (ret < 0) {
        return ret;
    }

    memcpy(fr, ambe_fr, sizeof(fr));
    /* C0 is an extended Golay (24,12) word; C1 has no parity cell here, as
     * fr[2][10] is a parameter bit (part of b5). A frame whose words
     * contradict too much of what was received plays as a lost frame
     * (MBE_PROCESS_FLAG_SOFT_REJECTED; docs/dvsi-parity.md, "December 2026:
     * damaged frames with soft decisions"). */
    struct mbe_ambe_soft_words words;
    mbe_eccAmbe3600SoftFrame_common((const mbe_soft_bit(*)[24])fr, 0, ambe_d, &words);
    c0_errors = words.errors[0];
    protected_errors = words.errors[1];

    if (result) {
        result->c0_errors = c0_errors;
        result->protected_errors = protected_errors;
        result->total_errors = c0_errors + protected_errors;
        result->flags = MBE_PROCESS_FLAG_SOFT_INPUT | MBE_PROCESS_FLAG_C0_VALID
                        | (words.lost ? MBE_PROCESS_FLAG_SOFT_REJECTED : 0u);
    }
    return c0_errors + protected_errors;
}

static int
ambe2450_prepare_process(mbe_process_result* result, const char ambe_d[49], char bits[49], mbe_parms* cur_mp,
                         mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced, int* total_errors, int* c0_errors,
                         int* c0_errors_valid) {
    int ret;

    if (!cur_mp || !prev_mp || !prev_mp_enhanced || !total_errors || !c0_errors || !c0_errors_valid) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    ret = mbe_result_resolve_total_errors(result, total_errors);
    if (ret < 0) {
        return ret;
    }
    /* Before the first write to the result or the states: the path reads `bits` from here on. */
    ret = mbe_take_bits(ambe_d, bits, 49u);
    if (ret < 0) {
        return ret;
    }

    *c0_errors_valid = (result && ((result->flags & MBE_PROCESS_FLAG_C0_VALID) != 0u));
    *c0_errors = *c0_errors_valid ? result->c0_errors : 0;
    mbe_result_prepare_synthesis(result, *total_errors);

    /* Normalize generic (IMBE) init state to the initial AMBE model. */
    mbe_ensureAmbeDefaults_common(cur_mp, prev_mp, prev_mp_enhanced);

    /* Set AMBE-specific muting threshold (9.6% vs IMBE's 8.75%). */
    cur_mp->mutingThreshold = MBE_MUTING_THRESHOLD_AMBE;

    cur_mp->errorCountTotal = *total_errors;
    cur_mp->errorCount4 = 0; /* AMBE has no Hamming cosets */
    /* Each product and the sum rounded by itself, so every build stores the
     * same rate and mutes on the same frames (mbe_math.h). */
    cur_mp->errorRate = mbe_round_to_float(mbe_separate_product(0.95f, prev_mp->errorRate)
                                           + mbe_separate_product(0.001064f, (float)cur_mp->errorCountTotal));
    return 0;
}

static int
ambe2450_repeat_required(const char ambe_d[49], int total_errors, int c0_errors, int c0_errors_valid) {
    if (c0_errors_valid) {
        /* With the 5.5 counts a frame repeats only when C0 shows four errors
         * (detected, uncorrectable). DVSI's AMBE-3000 does not apply eq
         * 57-58's second condition (eps0 >= 2 and epsT >= 6): under channel
         * errors its output repeats where eps0 is 4 and not where only that
         * condition holds, and following it puts the frames it plays closer
         * to both DVSI's output and the input speech. */
        return c0_errors >= 4;
    }

    /* Dataf callers pass parameter bits only (no C0 context); keep the 2.1
     * heuristic, which also outputs a verified tone with fewer than 6 errors. */
    if (ambe2450_tone_verified(ambe_d) && (total_errors < 6)) {
        return 0;
    }
    return (total_errors > 3);
}

/*
 * AMBE 3600x2450 frame handling follows TIA-102.BABA-1 (Half-Rate Vocoder
 * Addendum). The caller-owned triplet carries the spec's two notions of
 * "previous frame":
 *  - prev_mp is the last valid voice frame: the prediction history (L, gamma,
 *    log2Ml; 4.3; 4.4.1 eq 26; 4.4.3 eqs 43-45) plus the per-frame decoder
 *    values below, which advance on every frame.
 *  - prev_mp_enhanced is the last synthesized frame and the frame-repeat
 *    source (5.6 eqs 59-64: w0, L, K, v, enhanced M).
 * Invalid frames never commit history. At frame start, cur_mp's noise state
 * equals prev_mp_enhanced's; every path below preserves that.
 *
 * Not in TIA-102.BABA-1, which does not say what a mute or a tone leaves the
 * frames after it: DVSI's decoder silences its output there, not its model
 * (docs/dvsi-parity.md, "Rate 33 mutes"). prev_mp_enhanced keeps the model
 * the decoder would have played (the "kept model"): through a mute each valid
 * voice or silence frame's own model, enhanced and smoothed as if it were
 * synthesized, and an invalid frame's repeated one; through a tone the last
 * speech model before it. Only its unvoiced overlap is cleared. The otherwise
 * unused Vl[0] of prev_mp_enhanced (Vl is indexed from 1) holds a word that
 * says what the last frame left:
 *  - AMBE2450_TONE_HELD with the tone's ID (bits 0-7) and AD (bits 8-14): a
 *    tone is sounding;
 *  - AMBE2450_STARTS_AFRESH: the kept model was not heard at the end of the
 *    last frame (a mute or a tone came), so the next frame synthesized starts
 *    from silence. A held tone always comes with it.
 * The word is read and cleared at a frame's start (ambe2450_take_snapshot());
 * each branch of ambe2450_process_frame() produces the frame's output and the
 * word it leaves, which is written after the frame's last move of a parameter
 * set, so that it never travels with a model; cur_mp->Vl[0] is 0 on the way
 * out.
 */
#define AMBE2450_TONE_FADE     80
#define AMBE2450_TONE_HELD     (1 << 16)
#define AMBE2450_STARTS_AFRESH (1 << 17)

/* What the last frame left, read at a frame's start. */
struct ambe2450_snapshot {
    int held;            /* a tone is sounding: id and ad are its fields */
    int afresh;          /* the next frame synthesized starts from silence */
    int after_silence;   /* the last frame was a heard silence frame */
    int id;              /* tone ID (Table 9) */
    int ad;              /* tone amplitude field */
    int swn;             /* tone oscillator phases at the frame's start */
    uint32_t tone_phase; /* (the state cur_mp carries) */
};

/* The word is read here alone, and a held tone counts only with an ID rate 33
 * plays (the test a tone frame's ID passes, ambe2450_tone_id_usable()): a
 * decoder leaves no other, and any other a caller's state holds is no held
 * tone (its start-afresh bit still counts), so the next tone frame starts as
 * a tone after a frame that was not one, and no tail, tone repeat or mute
 * fade reads it. Whether the last frame was a heard silence frame is read here
 * too, from what each kind of frame leaves: a heard silence frame (also one
 * rising from silence after a mute or a tone) leaves its model, marked
 * MBE_FRAME_MARK_PREVIOUS_HELD, with a repeat count of 0 and no word; a repeat
 * of that model leaves a count of 1 to 3, a silence frame the error rate muted
 * or the repeat limit's mute the start-afresh bit, a tone over it the held
 * tone. No new word: a triplet saved by an earlier release after a heard
 * silence frame reads as one. The model itself is checked where its gain is
 * read (mbe_ambe2450_silence_mean_shift()). */
static void
ambe2450_take_snapshot(const mbe_parms* cur_mp, mbe_parms* prev_mp_enhanced, struct ambe2450_snapshot* in) {
    const int stored = prev_mp_enhanced->Vl[0];
    in->id = stored & 0xFF;
    in->ad = (stored >> 8) & 0x7F;
    in->held = (stored & AMBE2450_TONE_HELD) != 0 && mbe_tone_id_is_valid(in->id);
    in->afresh = in->held || ((stored & AMBE2450_STARTS_AFRESH) != 0);
    in->after_silence = !in->afresh && (mbe_frame_mark(prev_mp_enhanced) == MBE_FRAME_MARK_PREVIOUS_HELD)
                        && (prev_mp_enhanced->repeatCount == 0);
    in->swn = cur_mp->swn;
    in->tone_phase = cur_mp->tonePhase;
    prev_mp_enhanced->Vl[0] = 0;
}

/* Whether the stream has synthesized or muted a frame: DVSI's noise
 * generator then holds a 16-bit state, where a fresh stream holds a negative
 * one (read as bits, see dvsi_noise_state()). */
static int
ambe2450_has_played(const mbe_parms* prev_mp_enhanced) {
    uint32_t bits;
    memcpy(&bits, &prev_mp_enhanced->noiseSeed, sizeof(bits));
    return bits <= UINT32_C(0x477FFF00); /* 65535.0f */
}

/* The kept model's unvoiced overlap: nothing it could overlap was played. */
static void
ambe2450_clear_overlap(mbe_parms* cur_mp, mbe_parms* prev_mp_enhanced) {
    memset(cur_mp->previousUw, 0, sizeof(cur_mp->previousUw));
    memset(prev_mp_enhanced->previousUw, 0, sizeof(prev_mp_enhanced->previousUw));
}

/*
 * A frame's output in two parts (docs/dvsi-parity.md, "Rate 33: the
 * high-pass over time"): `speech` (the synthesized frames, fades and the mute
 * noise), which the processor runs through DVSI's filter over time, and `tone`
 * (zero unless a tone sounds), added after the filter, so that a tone plays as
 * it is rendered, with the filter's phase at its start (mbe_startToneAmbe2450())
 * as before. Both unlimited: the processor limits their sum once.
 */
struct ambe2450_output {
    float* speech;
    float* tone;
};

/*
 * The tone the last frame left sounding, going on from its phases, over the
 * frame's first AMBE2450_TONE_FADE samples as it fades out: (1 - n / 80)
 * tail[n], into the tone part (zero before).
 */
static void
ambe2450_add_tone_tail(float* aout_buf, const struct ambe2450_snapshot* in) {
    float tail[160];
    mbe_parms tone;
    memset(&tone, 0, sizeof(tone));
    tone.swn = in->swn;
    tone.tonePhase = in->tone_phase;
    mbe_renderToneAmbe2450f(tail, &tone, in->id, in->ad, MBE_OUTPUT_UNLIMITED);
    for (int n = 0; n < AMBE2450_TONE_FADE; ++n) {
        aout_buf[n] += (1.0f - ((float)n / (float)AMBE2450_TONE_FADE)) * tail[n];
    }
}

/*
 * The frame after a mute or a tone starts from silence. TIA-102.BABA-1 does
 * not say how. DVSI's decoder synthesizes the first frame heard again from
 * the model it kept in the ordinary way, with two differences: the kept model
 * itself is not played (the first subframe rises from silence to the
 * mid-frame model, which is the ordinary one between the kept model and the
 * frame's own; no unvoiced overlap comes from before), and the pulse train
 * starts anew at the frame's start (MBE_SYNTHESIS_FROM_SILENCE): its first
 * pulse sounds there when the mid-frame model has a voiced band, and a V/UV
 * row 15 frame, whose first half voices none, launches its first at sample
 * 80 (what DVSI's decoder plays for rows 13, 15 and 17 here was not
 * measured; docs/dvsi-parity.md, "Rate 33: rows 13, 15 and 17"). A silence
 * frame, whose hold continues what was heard, does not hold the kept model,
 * which was not: it rises from silence to its own model. On DVSI's
 * dam_e10_hd the frames leaving a mute follow DVSI's decode at a median
 * correlation of 0.95 / 0.95 / 0.95 (first half, second half, next frame)
 * this way, against 0.00 / 0.04 / 0.02 for a fade-in from nothing, and over
 * the first frames after the tones of DVSI's 52 rate-33 tone vectors the mean
 * absolute level error falls from 0.58 to 0.37 dB (docs/dvsi-parity.md, "Rate
 * 33 frames after a mute or a tone").
 */
static enum mbe_synthesis_start
ambe2450_start(int afresh) {
    return afresh ? MBE_SYNTHESIS_FROM_SILENCE : MBE_SYNTHESIS_CONTINUES;
}

/* How a valid frame that is heard starts: a voice frame right after a heard
 * silence frame reads that silence model at a fixed gain in its mid-frame
 * mean (AMBE2450_SILENCE_MEAN_GAIN); every other frame as ambe2450_start(). */
static enum mbe_synthesis_start
ambe2450_heard_start(const struct ambe2450_snapshot* in, int silence) {
    return (!silence && in->after_silence) ? MBE_SYNTHESIS_AFTER_SILENCE_FRAME : ambe2450_start(in->afresh);
}

/* Enhance and synthesize a decoded frame, unlimited (the processor filters
 * and limits the frame's whole output once), then make it the last
 * synthesized frame. */
static void
ambe2450_synthesize_decoded(float* aout_buf, mbe_parms* cur_mp, mbe_parms* prev_mp_enhanced,
                            enum mbe_synthesis_start start) {
    float pre_enh_rm0 = mbe_spectralAmpEnhanceWithRm0(cur_mp, MBE_HIGH_BAND_GAIN_AMBE2450);
    mbe_synthesizeSpeechWithPreEnhRm0Startf(aout_buf, cur_mp, prev_mp_enhanced, pre_enh_rm0, MBE_MUTE_NOISE_SPEC,
                                            MBE_VOICED_SYNTHESIS_DVSI_AMBE2450, MBE_AMPLITUDE_LIMIT_NONE, start,
                                            MBE_OUTPUT_UNLIMITED);
    mbe_moveMbeParms(cur_mp, prev_mp_enhanced);
}

/*
 * The first muted frame after a frame that was heard: DVSI's decoder plays the
 * last frame once more, fading out linearly over the first 80 samples
 * (dam_e10_hd), as a repeat of it toward a silent copy of itself fades out over
 * the first subframe (as ambe2400_mute_repeat_limit() renders D-STAR's). Only
 * scratch copies are synthesized; `faded` receives the state the fade leaves.
 * Its repeat count is 0: the synthesis core mutes a model at the repeat limit.
 * The silent copy carries no frame mark: it is no decoded frame, and the last
 * frame's mark would act on the fade's mid-frame model (a silence frame's
 * would hold the last model there at full level, moving the fade into the
 * second subframe), so the mid-frame model is the ordinary one between the
 * last model and silence, whatever kind of frame the last one was. Its PHIl[0]
 * reaches nothing kept (ambe2450_keep_last() copies phases from element 1).
 * The fade is left unlimited, as every part of the frame is.
 */
static void
ambe2450_fade_out_last(float* aout_buf, const mbe_parms* cur_mp, const mbe_parms* prev_mp_enhanced, mbe_parms* faded) {
    mbe_parms last = *prev_mp_enhanced;
    *faded = *cur_mp;
    mbe_repeat_load_model(faded, prev_mp_enhanced);
    memset(faded->Ml, 0, sizeof(faded->Ml));
    mbe_set_frame_mark(faded, MBE_FRAME_MARK_NONE);
    faded->repeatCount = 0;
    mbe_synthesizeRepeatedSpeechStartf(aout_buf, faded, &last, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450,
                                       MBE_SYNTHESIS_CONTINUES, MBE_OUTPUT_UNLIMITED);
}

/*
 * A muted frame that is not a valid voice or silence frame keeps the last
 * synthesized model (with this frame's error accounting), its pulse state and
 * harmonic phases moved on by the fade when there was one; else the noise
 * generator runs one frame on its own.
 */
static void
ambe2450_keep_last(mbe_parms* cur_mp, mbe_parms* prev_mp_enhanced, const mbe_parms* faded) {
    mbe_repeat_load_model(cur_mp, prev_mp_enhanced);
    if (faded != NULL) {
        cur_mp->noiseSeed = faded->noiseSeed;
        memcpy(cur_mp->noiseOverlap, faded->noiseOverlap, sizeof(cur_mp->noiseOverlap));
        memcpy(&cur_mp->PSIl[1], &faded->PSIl[1], sizeof(cur_mp->PSIl) - sizeof(cur_mp->PSIl[0]));
        memcpy(&cur_mp->PHIl[1], &faded->PHIl[1], sizeof(cur_mp->PHIl) - sizeof(cur_mp->PHIl[0]));
    } else {
        mbe_dvsi_noise_skip_frame(cur_mp);
    }
    mbe_moveMbeParms(cur_mp, prev_mp_enhanced);
}

/*
 * 5.7: mute (the error rate above 0.096, or the 4th consecutive invalid
 * frame). TIA-102.BABA-1 bypasses synthesis for uniform noise in [-5, 5].
 * DVSI's decoder plays its noise at an rms of about 0.6 (MBE_AMBE_MUTE_NOISE_AMPLITUDE,
 * as D-STAR's), and over the first muted frame after a heard one the last
 * frame fading out (ambe2450_fade_out_last()), or the tone left sounding
 * fading out under unfaded noise; later muted frames, and a mute before
 * anything was played, are the noise alone (docs/dvsi-parity.md, "Rate 33
 * mutes"). Its model goes on: a valid voice or silence frame (`own_model`)
 * becomes the kept model as an unheard synthesis of it leaves it, enhanced and
 * smoothed; any other keeps the last one. DVSI's noise generator runs one
 * frame. The noise is written to the speech part with the fade added over
 * the 80 samples it covers (the fade renders nothing after them), the tail to
 * the tone part. Returns the word the frame leaves.
 */
static int
ambe2450_mute(const struct ambe2450_output* out, mbe_process_result* result, const struct ambe2450_snapshot* in,
              int own_model, mbe_parms* cur_mp, mbe_parms* prev_mp_enhanced) {
    const int fading = !in->held && !in->afresh && ambe2450_has_played(prev_mp_enhanced);
    mbe_parms faded;

    mbe_result_set_flag(result, MBE_PROCESS_FLAG_MUTE);
    mbe_synthesizeUniformNoisef(out->speech, MBE_AMBE_MUTE_NOISE_AMPLITUDE * MBE_SPEECH_OUTPUT_GAIN);
    if (fading) {
        float fade[160];
        ambe2450_fade_out_last(fade, cur_mp, prev_mp_enhanced, &faded);
        for (int n = 0; n < AMBE2450_TONE_FADE; ++n) {
            out->speech[n] += fade[n];
        }
    } else if (in->held) {
        ambe2450_add_tone_tail(out->tone, in);
    }
    if (own_model) {
        float unheard[160];
        ambe2450_synthesize_decoded(unheard, cur_mp, prev_mp_enhanced, ambe2450_start(in->afresh));
    } else {
        ambe2450_keep_last(cur_mp, prev_mp_enhanced, fading ? &faded : NULL);
    }
    ambe2450_clear_overlap(cur_mp, prev_mp_enhanced);
    return AMBE2450_STARTS_AFRESH;
}

/*
 * A repeat of the last synthesized model (5.6 step 2). The mid-frame voicing
 * of V/UV rows 13, 15 and 17 belongs to a decoded frame, between the frame
 * before it and its own model: a frame that repeats one plays the repeated
 * model's own voicing through, from that model to itself, so the row's mark
 * does not go with the repeated model (any other mark does). A repeated model
 * of V/UV rows 18 to 31 plays the state of its last subframe again: a word of
 * rows 18 to 25 (either form) becomes the held form, which the rate-33
 * rendering plays with the row's own mask in both halves, each model emitting
 * its pulse at the own pulse's position relative to its point; a word of rows
 * 26 to 31, whose own mask pulses nothing, is cleared (docs/dvsi-parity.md,
 * "Rate 33: the pulsed rows": observed on six lost frames of DVSI's
 * hard-decision channel-error vectors, rows 19, 26 and 27; the held position
 * of rows 24 and 25 is the rule's extension, not observed). This is the second
 * place the word is read (the rate-33 rendering is the first), and it acts on
 * the word only where the loaded model is the band-grid model of the word's
 * code (mbe_ambe2450_pulsed_row_model(), the decoder's own grid function): on
 * any other model a caller's value in PHIl[0] is no word, and the repeat leaves
 * it as it stands, as it did before the word existed, so that no caller state
 * on a model that fails this grid test (pitch by bit pattern, harmonic count)
 * comes back changed. Voicing is not tested here: a caller's pulsed-row model
 * with a voiced band (rate 33's adaptive smoothing voices none) keeps its word
 * in the enhanced model, its repeat takes the held form, and the rendering
 * refuses a word on a voiced model either way. So on the grid model of its code a caller's word is read
 * whatever the voicing: given the held form or cleared, while the samples and
 * slot 37 are those of the stream without it. Not in
 * TIA-102.BABA-1, which knows no mid-frame model.
 */
static void
ambe2450_load_repeat(mbe_parms* cur_mp, const mbe_parms* prev_mp_enhanced) {
    struct mbe_pulsed_row word;
    mbe_repeat_load_model(cur_mp, prev_mp_enhanced);
    if (mbe_pulsed_row_word(cur_mp, &word)) {
        if (!mbe_ambe2450_pulsed_row_model(cur_mp->w0, cur_mp->L, word.b0)) {
            return;
        }
        word.held = 1;
        if (word.row <= MBE_PULSED_ROW_OWN_LAST) {
            mbe_set_pulsed_row_word(cur_mp, &word);
        } else {
            mbe_set_frame_mark(cur_mp, MBE_FRAME_MARK_NONE);
        }
        return;
    }
    const enum mbe_frame_mark mark = mbe_frame_mark(cur_mp);
    if (mark == MBE_FRAME_MARK_LATE_ONSET || mark == MBE_FRAME_MARK_MID_COLUMNS_0_1
        || mark == MBE_FRAME_MARK_MID_COLUMN_0) {
        mbe_set_frame_mark(cur_mp, MBE_FRAME_MARK_NONE);
    }
}

/**
 * 5.6 steps 2-3: synthesize the repeated model as-is (no re-enhancement and
 * no adaptive smoothing, which could change its voicing and amplitudes).
 * After a mute or a tone the kept model is repeated from silence. Returns the
 * word the frame leaves.
 */
static int
ambe2450_repeat(float* aout_buf, const struct ambe2450_snapshot* in, mbe_parms* cur_mp, mbe_parms* prev_mp_enhanced) {
    /* Step 2 repeats the previous frame's model, enhanced amplitudes included
     * (eqs 59-64), so synthesis continues its WOLA and phase state. */
    ambe2450_load_repeat(cur_mp, prev_mp_enhanced);
    mbe_synthesizeRepeatedSpeechStartf(aout_buf, cur_mp, prev_mp_enhanced, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450,
                                       ambe2450_start(in->afresh), MBE_OUTPUT_UNLIMITED);
    mbe_moveMbeParms(cur_mp, prev_mp_enhanced);
    return 0;
}

/*
 * A lost frame while a tone sounds. TIA-102.BABA-1 5.6 repeats the last
 * synthesized frame's model, and says nothing of a tone. DVSI's decoder
 * repeats the frame last played, a tone included (measurements of an
 * AMBE-3000R published with mbevocoder: a lost frame after a tone replays the
 * tone; docs/dvsi-parity.md, "Rate 33 lost frames and tones"). Like any
 * repeat, the tone goes on at its level for up to three lost frames, the
 * repeat count running, and the fourth, the repeat limit's mute, fades it out
 * under the mute noise (ambe2450_mute()); lost frames inside a tone are not
 * heard. The held tone plays again from the oscillator phases cur_mp carries,
 * as a tone frame advances them; the kept model and the word stay as they
 * are, and the noise generator stands still, as through a tone frame.
 */
static int
ambe2450_repeat_tone(const struct ambe2450_output* out, const struct ambe2450_snapshot* in, mbe_parms* cur_mp) {
    memset(out->speech, 0, 160 * sizeof(*out->speech));
    mbe_renderToneAmbe2450f(out->tone, cur_mp, in->id, in->ad, MBE_OUTPUT_UNLIMITED);
    return AMBE2450_TONE_HELD | AMBE2450_STARTS_AFRESH | (in->ad << 8) | in->id;
}

/**
 * Invalid frame: repeat criteria or erasure (5.6), or a tone frame with an
 * unusable tone index (7.3). The frame is ignored in later processing (5.6
 * step 1); the 4th consecutive invalid frame mutes instead of repeating (5.7).
 * While a tone sounds it is the tone that repeats. Returns the word the frame
 * leaves.
 */
static int
ambe2450_process_invalid(const struct ambe2450_output* out, mbe_process_result* result, unsigned extra_flags,
                         const struct ambe2450_snapshot* in, mbe_parms* cur_mp, mbe_parms* prev_mp,
                         mbe_parms* prev_mp_enhanced) {
    mbe_result_set_flag(result, extra_flags | MBE_PROCESS_FLAG_REPEAT);
    cur_mp->repeatCount = mbe_repeat_next_count(prev_mp->repeatCount);
    mbe_copy_error_state(prev_mp, cur_mp);
    if (mbe_isMaxFrameRepeat(cur_mp) || mbe_requiresMuting(cur_mp)) {
        return ambe2450_mute(out, result, in, 0, cur_mp, prev_mp_enhanced);
    }
    if (in->held) {
        return ambe2450_repeat_tone(out, in, cur_mp);
    }
    return ambe2450_repeat(out->speech, in, cur_mp, prev_mp_enhanced);
}

/**
 * Valid voice or silence frame. A voice frame becomes the prediction history;
 * the encoder updated its predictor on it, so it commits even when the error
 * rate then mutes the output (5.7 does not say either way). A silence frame is
 * synthesized but never used for prediction (4.3; 4.4.1 eq 26; 4.4.3 eq 43):
 * only the per-frame decoder values advance. After a tone the tone's tail
 * fades out over the frame's first 80 samples. Returns the word the frame
 * leaves.
 */
static int
ambe2450_process_valid(const struct ambe2450_output* out, mbe_process_result* result, int silence,
                       const struct ambe2450_snapshot* in, mbe_parms* cur_mp, mbe_parms* prev_mp,
                       mbe_parms* prev_mp_enhanced) {
    cur_mp->repeatCount = 0;
    if (silence) {
        mbe_result_set_flag(result, MBE_PROCESS_FLAG_SILENCE);
        mbe_copy_error_state(prev_mp, cur_mp);
    } else {
        mbe_moveMbeParms(cur_mp, prev_mp);
    }
    if (mbe_requiresMuting(cur_mp)) {
        return ambe2450_mute(out, result, in, 1, cur_mp, prev_mp_enhanced);
    }
    if (!in->held) {
        ambe2450_synthesize_decoded(out->speech, cur_mp, prev_mp_enhanced, ambe2450_heard_start(in, silence));
        return 0;
    }
    ambe2450_synthesize_decoded(out->speech, cur_mp, prev_mp_enhanced, ambe2450_start(in->afresh));
    ambe2450_add_tone_tail(out->tone, in);
    return 0;
}

/*
 * Tone transitions, as DVSI's decoder plays them (docs/dvsi-parity.md, "Rate
 * 33 tone transitions"): a tone fades in linearly over the first
 * AMBE2450_TONE_FADE samples of its first frame while the last frame's speech,
 * synthesized as a repeat of it, fades out (nothing does after a mute); a
 * tone that changes while it sounds, or comes back after lost frames, changes
 * at once; and the last tone goes on through the first AMBE2450_TONE_FADE
 * samples of the frame after it, fading out on top of that frame's output
 * (or of a mute's noise). TIA-102.BABA-1 does not say how a tone frame joins
 * the frames around it. Its phases are the tone state cur_mp carries; a
 * tone's first frame sets them as DVSI's decoder starts a tone after a frame
 * with no voiced band (mbe_startToneAmbe2450()), and its frequencies are the
 * harmonics DVSI's decoder plays (mbe_tone_played_steps()).
 */

/* Gain of the incoming signal at sample n of a transition frame. */
static float
ambe2450_fade_in_gain(int n) {
    return (n >= AMBE2450_TONE_FADE) ? 1.0f : (float)n / (float)AMBE2450_TONE_FADE;
}

/* Crossfade from `outgoing` to the tone in out->tone over the fade span:
 * the outgoing part faded out into out->speech (zero past the span), the
 * tone faded in where it is. */
static void
ambe2450_fade_in_over(const struct ambe2450_output* out, const float* outgoing) {
    memset(out->speech, 0, 160 * sizeof(*out->speech));
    for (int n = 0; n < AMBE2450_TONE_FADE; ++n) {
        const float gain = ambe2450_fade_in_gain(n);
        out->tone[n] = gain * out->tone[n];
        out->speech[n] = (1.0f - gain) * outgoing[n];
    }
}

/* Under a tone's first frame, the last synthesized frame repeated, to be
 * faded out, unlimited. Only scratch
 * copies are synthesized: a tone frame leaves the noise generator and the
 * synthesis state where they stood. */
static void
ambe2450_speech_under_tone(float* speech, const mbe_parms* cur_mp, const mbe_parms* prev_mp_enhanced) {
    mbe_parms repeated = *cur_mp;
    mbe_parms last = *prev_mp_enhanced;
    ambe2450_load_repeat(&repeated, &last);
    repeated.repeatCount = 0;
    mbe_synthesizeRepeatedSpeechStartf(speech, &repeated, &last, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450,
                                       MBE_SYNTHESIS_CONTINUES, MBE_OUTPUT_UNLIMITED);
}

/**
 * Tone frame with a usable index (7.3): output the tone instead of
 * synthesized speech. The prediction history is not touched (4.3), nor the
 * kept model (save its unvoiced overlap), and the noise generator stands
 * still. Returns the word the frame leaves.
 */
static int
ambe2450_process_tone(const struct ambe2450_output* out, mbe_process_result* result, const char ambe_d[49],
                      const struct ambe2450_snapshot* in, mbe_parms* cur_mp, mbe_parms* prev_mp,
                      mbe_parms* prev_mp_enhanced) {
    float speech[160] = {0};

    mbe_result_set_flag(result, MBE_PROCESS_FLAG_TONE);
    cur_mp->repeatCount = 0;
    mbe_copy_error_state(prev_mp, cur_mp);
    if (mbe_requiresMuting(cur_mp)) {
        return ambe2450_mute(out, result, in, 0, cur_mp, prev_mp_enhanced);
    }
    if (!in->held && !in->afresh) {
        ambe2450_speech_under_tone(speech, cur_mp, prev_mp_enhanced);
    }
    if (in->held) {
        memset(out->speech, 0, 160 * sizeof(*out->speech));
        mbe_renderToneAmbe2450f(out->tone, cur_mp, ambe2450_read_tone_id(ambe_d), ambe2450_read_tone_ad(ambe_d),
                                MBE_OUTPUT_UNLIMITED);
    } else {
        /* A tone's first frame fades in over the repeat (or silence). It
         * starts as a fresh pulse train (mbe_startToneAmbe2450()), as
         * DVSI's decoder starts a tone after a frame with no voiced band; after
         * a voiced frame DVSI's decoder continues that frame's train into the
         * tone, which is not modelled. */
        mbe_startToneAmbe2450(cur_mp, ambe2450_read_tone_id(ambe_d));
        mbe_renderToneAmbe2450f(out->tone, cur_mp, ambe2450_read_tone_id(ambe_d), ambe2450_read_tone_ad(ambe_d),
                                MBE_OUTPUT_UNLIMITED);
        ambe2450_fade_in_over(out, speech);
    }
    ambe2450_clear_overlap(cur_mp, prev_mp_enhanced);
    return AMBE2450_TONE_HELD | AMBE2450_STARTS_AFRESH | (ambe2450_read_tone_ad(ambe_d) << 8)
           | ambe2450_read_tone_id(ambe_d);
}

/* A frame the repeat criteria reject before it is classified (5.6). */
#define AMBE2450_FRAME_REJECTED (-1)

/* One dispatch point: each branch gets the snapshot, writes the frame's
 * speech part once (and the tone part where a tone sounds) and returns the
 * word the frame leaves. */
static void
ambe2450_process_frame(const struct ambe2450_output* out, mbe_process_result* result, const char ambe_d[49], int kind,
                       mbe_parms* cur_mp, mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced) {
    struct ambe2450_snapshot in;
    int word;

    ambe2450_take_snapshot(cur_mp, prev_mp_enhanced, &in);
    cur_mp->Vl[0] = 0;
    if (kind == MBE_AMBE2450_FRAME_TONE) {
        word = ambe2450_process_tone(out, result, ambe_d, &in, cur_mp, prev_mp, prev_mp_enhanced);
    } else if (kind == AMBE2450_FRAME_REJECTED) {
        word = ambe2450_process_invalid(out, result, 0u, &in, cur_mp, prev_mp, prev_mp_enhanced);
    } else if (kind == MBE_AMBE2450_FRAME_ERASURE) {
        /* A tone frame with an unusable index is flagged as both. */
        const unsigned tone = ambe2450_is_tone_frame(ambe_d) ? MBE_PROCESS_FLAG_TONE : 0u;
        word = ambe2450_process_invalid(out, result, MBE_PROCESS_FLAG_ERASURE | tone, &in, cur_mp, prev_mp,
                                        prev_mp_enhanced);
    } else {
        word = ambe2450_process_valid(out, result, kind == MBE_AMBE2450_FRAME_SILENCE, &in, cur_mp, prev_mp,
                                      prev_mp_enhanced);
    }
    cur_mp->Vl[0] = 0;
    /* Rate 33 keeps nothing in prev_mp's word and never reads it. A voice
     * frame commits its model there with the word 0; a tone, invalid or
     * silence frame leaves the model as it stands, and the word with it, but
     * for a held D-STAR tone, which no longer sounds after a rate-33 frame:
     * it ends (mbe_ambe2400_end_held_tone(); the history and mute bits stay,
     * as they describe the model). Two bit tests decide it: D-STAR's own test
     * of a held tone (mbe_ambe2400_held_tone(): the flag and an index D-STAR
     * plays) takes the word, and bit 24, the flag of every tone word P25
     * writes (MBE_IMBE4400_TONE_FLAG), is clear, so that a P25 word stays as
     * P25 wrote it. A limit: a held D-STAR tone whose word also holds a
     * prediction history of 32 or more harmonics (the history's top bit is
     * bit 24) stays, and the next D-STAR voice frame fades it out once, as
     * before this test. The processing entry points take three distinct
     * states (an aliased call is rejected before anything is written), so
     * this store and the word below are apart. */
    int held_index, held_volume;
    if (mbe_ambe2400_held_tone(prev_mp, &held_index, &held_volume) && (prev_mp->Vl[0] & MBE_IMBE4400_TONE_FLAG) == 0) {
        mbe_ambe2400_end_held_tone(prev_mp);
    }
    prev_mp_enhanced->Vl[0] = word;
}

/*
 * DVSI's fixed high-pass over time (docs/dvsi-parity.md, "Rate 33: the
 * high-pass over time"). DVSI's rate-33 decoder plays a tail after the speech
 * stops (a silence frame, the repeat limit's fade) that a filter rendered per
 * harmonic cannot: the analog response in magnitude and phase at each
 * harmonic equals a filter over time in steady state, but rings after nothing.
 * The frame's output runs through the filter (mbe_low_band.h, the prewarped
 * bilinear transform), its delays carried from frame to frame in caller state
 * (MBE_HIGHPASS_SLOT); the rendering gives each harmonic and bin the analog
 * response over the filter's (mbe_low_band_dvsi_ratio()), so the cascade's
 * steady state is the analog response, as before.
 */

/* A stored float as the reader takes it: -0 and the subnormals as +0 (a
 * caller's floating-point environment may flush the subnormals to zero). */
static uint32_t
highpass_stored_bits(const float* stored) {
    uint32_t bits;
    memcpy(&bits, stored, sizeof(bits));
    return ((bits & UINT32_C(0x7FFFFFFF)) < UINT32_C(0x00800000)) ? 0u : bits;
}

/* Whether a pair (hi, lo), as normalized bit patterns, is one the writer can
 * leave in any rounding mode: |hi| within `bound` (its bit pattern, at most
 * FLT_MAX's: hi finite), |lo| at most a unit in the last place of hi (hi
 * rounded to nearest leaves at most half of one, rounded up, down or toward
 * zero less than one, and lo rounded in the same mode no more; a lo of 0 when
 * hi is 0, or when that unit lies under the normal range, where the reader
 * takes lo as 0 anyway), which also keeps lo finite. */
static int
highpass_pair_valid(uint32_t hi, uint32_t lo, uint32_t bound) {
    const uint32_t hi_abs = hi & UINT32_C(0x7FFFFFFF);
    const uint32_t lo_abs = lo & UINT32_C(0x7FFFFFFF);
    if (hi_abs > bound) {
        return 0;
    }
    const uint32_t exponent = hi_abs >> 23;
    if (exponent <= 23u) {
        return lo_abs == 0u;
    }
    return lo_abs <= ((exponent - 23u) << 23);
}

/* Whether @p mp holds a tuple the reader takes (the subframe mark, each pair
 * valid), its delays in @p delay. */
static int
highpass_tuple(const mbe_parms* mp, double delay[3]) {
    static const uint32_t bounds[3] = {MBE_HIGHPASS_S1_BOUND_BITS, MBE_HIGHPASS_Z1_BOUND_BITS,
                                       MBE_HIGHPASS_Z2_BOUND_BITS};
    if (!mbe_subframe_state_is_marked(mp)) {
        return 0;
    }
    for (int i = 0; i < 3; i++) {
        const uint32_t hi = highpass_stored_bits(&mp->noiseOverlap[MBE_HIGHPASS_SLOT + (2 * i)]);
        const uint32_t lo = highpass_stored_bits(&mp->noiseOverlap[MBE_HIGHPASS_SLOT + (2 * i) + 1]);
        if (!highpass_pair_valid(hi, lo, bounds[i])) {
            return 0;
        }
        float hi_value, lo_value;
        memcpy(&hi_value, &hi, sizeof(hi_value));
        memcpy(&lo_value, &lo, sizeof(lo_value));
        delay[i] = (double)hi_value + (double)lo_value;
    }
    return 1;
}

void
mbe_ambe2450_highpass_read(const mbe_parms* mp, struct mbe_ambe2450_highpass* state) {
    double delay[3];
    state->s1 = 0.0;
    state->z1 = 0.0;
    state->z2 = 0.0;
    if (highpass_tuple(mp, delay)) {
        state->s1 = delay[0];
        state->z1 = delay[1];
        state->z2 = delay[2];
    }
}

/* A delay as hi, the value rounded to float once, and lo, the rest rounded
 * to float. hi passes through a volatile store, so that no build (fast-math
 * among them) can take (double)hi for the delay and leave lo 0. */
static void
highpass_store_pair(float* slot, double delay) {
    volatile float hi = (float)delay;
    const float stored = hi;
    slot[0] = stored;
    slot[1] = mbe_round_to_float((float)(delay - (double)stored));
}

void
mbe_ambe2450_highpass_write(mbe_parms* mp, const struct mbe_ambe2450_highpass* state) {
    /* Never NULL from the processor; the check keeps the NULL case of
     * mbe_subframe_state_is_marked() off the writes below, which GCC's
     * fast-math LTO build otherwise reads as writes through NULL. */
    if (mp == NULL || state == NULL) {
        return;
    }
    if (!mbe_subframe_state_is_marked(mp)) {
        /* A state no subframe rendering wrote (a fresh stream, one a tone
         * left untouched, another rendering's): its overlap buffers are
         * nothing this rendering plays, cleared before the mark makes them
         * readable. */
        memset(mp->noiseOverlap, 0, sizeof(mp->noiseOverlap));
        memset(mp->previousUw, 0, sizeof(mp->previousUw));
        mbe_subframe_state_mark(mp);
    }
    highpass_store_pair(&mp->noiseOverlap[MBE_HIGHPASS_SLOT], state->s1);
    highpass_store_pair(&mp->noiseOverlap[MBE_HIGHPASS_SLOT + 2], state->z1);
    highpass_store_pair(&mp->noiseOverlap[MBE_HIGHPASS_SLOT + 4], state->z2);
}

void
mbe_ambe2450_highpass_forget(mbe_parms* mp) {
    double delay[3];
    if (mp != NULL && highpass_tuple(mp, delay)) {
        memset(&mp->noiseOverlap[MBE_HIGHPASS_SLOT], 0, MBE_HIGHPASS_SLOTS * sizeof(mp->noiseOverlap[0]));
    }
}

/* The samples as the filter takes them, in place: within the input bound, an
 * infinity as the bound of its sign, a NaN as +0, by the bit pattern alone (no
 * arithmetic, so no rounding mode can make it overflow, and fast-math cannot
 * fold it). One pass of integer selects over the frame, which the compiler
 * can vectorize, apart from the recurrence. */
static void
highpass_bound_inputs(float* samples, int count) {
    for (int n = 0; n < count; n++) {
        uint32_t bits;
        memcpy(&bits, &samples[n], sizeof(bits));
        const uint32_t magnitude = bits & UINT32_C(0x7FFFFFFF);
        const uint32_t bounded = (bits & UINT32_C(0x80000000)) | MBE_HIGHPASS_INPUT_BOUND_BITS;
        bits = (magnitude > UINT32_C(0x7F800000)) ? 0u : ((magnitude > MBE_HIGHPASS_INPUT_BOUND_BITS) ? bounded : bits);
        memcpy(&samples[n], &bits, sizeof(bits));
    }
}

void
mbe_ambe2450_highpass_run(float* samples, int count, struct mbe_ambe2450_highpass* state) {
    double s1 = state->s1;
    double z1 = state->z1;
    double z2 = state->z2;
    highpass_bound_inputs(samples, count);
    for (int n = 0; n < count; n++) {
        const double x = (double)samples[n];
        const double y1 = (MBE_HIGHPASS_B10 * x) + s1;
        s1 = (-MBE_HIGHPASS_B10 * x) - (MBE_HIGHPASS_A11 * y1);
        const double y2 = (MBE_HIGHPASS_B20 * y1) + z1;
        z1 = (-2.0 * MBE_HIGHPASS_B20 * y1) - (MBE_HIGHPASS_A21 * y2) + z2;
        z2 = (MBE_HIGHPASS_B20 * y1) - (MBE_HIGHPASS_A22 * y2);
        samples[n] = (float)y2;
    }
    state->s1 = s1;
    state->z1 = z1;
    state->z2 = z2;
}

static int
mbe_processAmbe2450Dataf_internal(float* aout_buf, mbe_process_result* result, const char ambe_d[49], mbe_parms* cur_mp,
                                  mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced) {
    int kind;
    int c0_errors;
    int c0_errors_valid;
    int total_errors;
    int ret;

    /* Aliased sets would let the kept model or a frame's own model overwrite the history. */
    if (!aout_buf || !mbe_parms_triplet_is_valid(cur_mp, prev_mp, prev_mp_enhanced)) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    /* The caller's bits, taken once (mbe_take_bits()): ambe_d is not read after this. */
    char bits[49];
    ret = ambe2450_prepare_process(result, ambe_d, bits, cur_mp, prev_mp, prev_mp_enhanced, &total_errors, &c0_errors,
                                   &c0_errors_valid);
    if (ret < 0) {
        return ret;
    }
    /* The filter state the last call left, read once: the branches below move
     * whole parameter sets between cur_mp and prev_mp_enhanced. */
    struct mbe_ambe2450_highpass highpass;
    mbe_ambe2450_highpass_read(prev_mp_enhanced, &highpass);

    /* A frame the soft decoder did not trust plays as a lost frame, whatever
     * its bits read as and whatever its counts (docs/dvsi-parity.md, "December
     * 2026: damaged frames with soft decisions"). 5.6: the repeat criteria
     * apply to every frame type, before classification. */
    const int soft_rejected = result && (result->flags & MBE_PROCESS_FLAG_SOFT_REJECTED) != 0u;
    if (soft_rejected || ambe2450_repeat_required(bits, total_errors, c0_errors, c0_errors_valid)) {
        kind = AMBE2450_FRAME_REJECTED;
    } else {
        kind = mbe_decodeAmbe2450ParmsInternal(bits, cur_mp, prev_mp);
    }
    float tone[160] = {0};
    const struct ambe2450_output out = {aout_buf, tone};
    ambe2450_process_frame(&out, result, bits, kind, cur_mp, prev_mp, prev_mp_enhanced);
    /* The speech part through the filter over time (through zeros while a
     * tone plays alone), the tone added, the sum limited once; the filter's
     * state goes with the stream. */
    mbe_ambe2450_highpass_run(aout_buf, 160, &highpass);
    for (int n = 0; n < 160; ++n) {
        aout_buf[n] += tone[n];
    }
    mbe_clipFloatBuffer(aout_buf, 160, MBE_OUTPUT_LIMITED_FULL_SCALE);
    mbe_ambe2450_highpass_write(prev_mp_enhanced, &highpass);
    return result ? result->total_errors : total_errors;
}

/**
 * @brief Process AMBE 2450 parameters into 160 float samples at 8 kHz.
 * @param aout_buf Output buffer of 160 float samples.
 * @param result   Optional in/out status context.
 * @param ambe_d   Demodulated parameter bits (49).
 * @param cur_mp   In/out: current frame parameters (may be enhanced).
 * @param prev_mp  In/out: previous frame parameters.
 * @param prev_mp_enhanced In/out: enhanced previous parameters for continuity.
 */
int
mbe_processAmbe2450Dataf(float* aout_buf, mbe_process_result* result, const char ambe_d[49], mbe_parms* cur_mp,
                         mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced) {
    mbe_process_result local_result;

    if (!result) {
        mbe_initProcessResult(&local_result);
        result = &local_result;
    }
    return mbe_processAmbe2450Dataf_internal(aout_buf, result, ambe_d, cur_mp, prev_mp, prev_mp_enhanced);
}

int
mbe_processAmbe2450Data(short* aout_buf, mbe_process_result* result, const char ambe_d[49], mbe_parms* cur_mp,
                        mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced) {
    float float_buf[160];
    int ret;
    if (!aout_buf) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    ret = mbe_processAmbe2450Dataf(float_buf, result, ambe_d, cur_mp, prev_mp, prev_mp_enhanced);
    if (ret < 0) {
        return ret;
    }
    mbe_floattoshort_nearest(float_buf, aout_buf);
    return ret;
}

/**
 * @brief Process a complete AMBE 3600x2450 frame into float PCM.
 * @param aout_buf Output buffer of 160 float samples.
 * @param result   Optional output status populated by decode and synthesis.
 * @param ambe_fr  Input frame as 4x24 bitplanes.
 * @param ambe_d   Scratch/output parameter bits (49).
 * @param cur_mp,prev_mp,prev_mp_enhanced Parameter state as per Dataf variant.
 */
int
mbe_processAmbe3600x2450Framef(float* aout_buf, mbe_process_result* result, const char ambe_fr[4][24], char ambe_d[49],
                               mbe_parms* cur_mp, mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced) {
    mbe_process_result local_result;
    int ret;
    if (!result) {
        result = &local_result;
    }
    ret = mbe_decodeAmbe3600x2450Frame(ambe_fr, ambe_d, result);
    if (ret < 0) {
        return ret;
    }
    return mbe_processAmbe2450Dataf(aout_buf, result, ambe_d, cur_mp, prev_mp, prev_mp_enhanced);
}

int
mbe_processAmbe3600x2450SoftFramef(float* aout_buf, mbe_process_result* result, const mbe_soft_bit ambe_fr[4][24],
                                   char ambe_d[49], mbe_parms* cur_mp, mbe_parms* prev_mp,
                                   mbe_parms* prev_mp_enhanced) {
    mbe_process_result local_result;
    int ret;
    if (!result) {
        result = &local_result;
    }
    ret = mbe_decodeAmbe3600x2450SoftFrame(ambe_fr, ambe_d, result);
    if (ret < 0) {
        return ret;
    }
    return mbe_processAmbe2450Dataf(aout_buf, result, ambe_d, cur_mp, prev_mp, prev_mp_enhanced);
}

int
mbe_processAmbe3600x2450SoftFrame(short* aout_buf, mbe_process_result* result, const mbe_soft_bit ambe_fr[4][24],
                                  char ambe_d[49], mbe_parms* cur_mp, mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced) {
    float float_buf[160];
    int ret;
    if (!aout_buf) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    ret = mbe_processAmbe3600x2450SoftFramef(float_buf, result, ambe_fr, ambe_d, cur_mp, prev_mp, prev_mp_enhanced);
    if (ret < 0) {
        return ret;
    }
    mbe_floattoshort_nearest(float_buf, aout_buf);
    return ret;
}

/**
 * @brief Process a complete AMBE 3600x2450 frame into 16-bit PCM.
 * @see mbe_processAmbe3600x2450Framef for details.
 */
int
mbe_processAmbe3600x2450Frame(short* aout_buf, mbe_process_result* result, const char ambe_fr[4][24], char ambe_d[49],
                              mbe_parms* cur_mp, mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced) {
    float float_buf[160];
    int ret;

    if (!aout_buf) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    ret = mbe_processAmbe3600x2450Framef(float_buf, result, ambe_fr, ambe_d, cur_mp, prev_mp, prev_mp_enhanced);
    if (ret < 0) {
        return ret;
    }
    mbe_floattoshort_nearest(float_buf, aout_buf);
    return ret;
}
