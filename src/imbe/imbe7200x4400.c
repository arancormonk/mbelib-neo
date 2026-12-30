// SPDX-License-Identifier: GPL-2.0-or-later AND ISC
/*
 * Copyright (C) 2025 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 *
 * Portions from mbelib (https://github.com/szechyjs/mbelib), ISC license:
 * Copyright (C) 2010 mbelib Author
 * GPG Key ID: 0xEA5EFE2C (9E7A 5527 9CDC EBF7 BF1B  D772 4F98 E863 EA5E FE2C)
 * Permission notice and disclaimer: docs/upstream-mbelib-attribution.md
 */

/**
 * @file
 * @brief IMBE 7200x4400 parameter decode, ECC, and synthesis hooks.
 */

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "imbe4400_internal.h"
#include "imbe7200x4400_const.h"
#include "mbe_adaptive.h"
#include "mbe_bitpack.h"
#include "mbe_compiler.h"
#include "mbe_math.h"
#include "mbe_p25_tone_model.h"
#include "mbe_pcm_convert.h"
#include "mbe_pulsed.h"
#include "mbe_repeat.h"
#include "mbe_result.h"
#include "mbe_subframe.h"
#include "mbe_tone.h"
#include "mbe_validation.h"
#include "mbelib-neo/mbelib.h"

/**
 * @brief Thread-local cache for IMBE DCT cosine coefficients.
 *
 * Pre-computes the cosine terms used in the Ri inverse DCT and per-block
 * inverse DCT loops to eliminate repeated cosf() calls per frame.
 *
 * Ri DCT: cosf(M_PI * (m-1) * (i-0.5) / 6) for m=1..6, i=1..6
 * Per-block IDCT: cosf(M_PI * (k-1) * (j-0.5) / ji) for ji=1..10, j=1..ji, k=1..ji
 */
struct imbe_dct_cache {
    int inited;
    float ri_cos[7][7];         /* [m][i] for m=1..6, i=1..6 (index 0 unused) */
    float idct_cos[11][11][11]; /* [ji][j][k] for ji=1..10, j=1..ji, k=1..ji */
};

static MBE_THREAD_LOCAL struct imbe_dct_cache imbe_cache = {0};

/**
 * @brief Initialize or return the thread-local IMBE DCT cache.
 *
 * Fills the cosine tables on first use. Because the cache is thread-local,
 * no locking is required.
 *
 * @return Pointer to the initialized cache.
 */
static struct imbe_dct_cache*
imbe_get_dct_cache(void) {
    if (imbe_cache.inited) {
        return &imbe_cache;
    }

    /* Fill Ri DCT cosine table: cosf(M_PI * (m-1) * (i-0.5) / 6) */
    for (int m = 1; m <= 6; m++) {
        for (int i = 1; i <= 6; i++) {
            imbe_cache.ri_cos[m][i] = cosf((M_PI * (float)(m - 1) * ((float)i - 0.5f)) / 6.0f);
        }
    }

    /* Fill per-block IDCT cosine table: cosf(M_PI * (k-1) * (j-0.5) / ji) */
    for (int ji = 1; ji <= 10; ji++) {
        for (int j = 1; j <= ji; j++) {
            for (int k = 1; k <= ji; k++) {
                imbe_cache.idct_cos[ji][j][k] = cosf((M_PI * (float)(k - 1) * ((float)j - 0.5f)) / (float)ji);
            }
        }
    }

    imbe_cache.inited = 1;
    return &imbe_cache;
}

/* The pitch codes DVSI's P25 encoder gives a frame with no voiced band: b0 25
 * (a period of 32.25 samples, 14 harmonics) for most, and b0 128..183 for the
 * rest. */
#define IMBE_UNVOICED_CODES_FIRST 128
#define IMBE_UNVOICED_CODES_LAST  183
/* The last pitch code of a voice frame. */
#define IMBE_LAST_PITCH_CODE      207

/* Which pitch a decoded pitch code plays (imbe_decode_fundamental()). */
enum imbe_pitch {
    IMBE_PITCH_DVSI,    /* P25: the pitch DVSI's P25 decoder plays for b0, eq 46 on a 2^-19 grid */
    IMBE_PITCH_NOMINAL, /* ProVoice: TIA-102.BABA eq 46 as it stands */
};

/* Eq 46's nominal fundamental of pitch code b0 (0..207), in float: rounded to
 * float here, where the contract names it, as under x87 excess precision the
 * quotient could otherwise reach what follows unrounded (mbe_round_to_float(),
 * mbe_math.h). */
static float
imbe_nominal_fundamental(int b0) {
    return mbe_round_to_float((float)(4 * M_PI) / (float)((float)b0 + 39.5));
}

/*
 * The fundamental DVSI's P25 decoder plays for pitch code b0 (0..207;
 * docs/dvsi-parity.md, "P25 pitch"): eq 46's f0 = 4 / (2 b0 + 79) cycles per
 * sample cut to a grid of 2^-19 cycle, floor(2^21 / (2 b0 + 79)) / 2^19, as a
 * w0 in radians per sample. The grid was found first on its decodes of tones
 * its encoder sends as voice frames (P25 tones sent as voice frames) and then
 * on speech, once the mid-frame pitch (mbe_subframe.c) had been told from a
 * frame's own. The half-octave law this replaces was fitted to the drift of
 * the pulse train over runs at one code, which follows the mean of the pitch
 * played over a frame's two subframes, its own and the mid-frame one: the
 * rendering then took the geometric mean at mid-frame, so at one code both
 * were the law's, while DVSI's decoder plays the grid pitch at the frame's
 * end and the floored parabola at mid-frame. The floor of an integer quotient, then 2 pi times it over
 * 2^19 formed in double and rounded to float once: over the 208 codes that
 * product (with M_PI's double value) lies at least 4.97e-11 of itself from a
 * point halfway between two floats, so double arithmetic, x87's extended one
 * and fast-math's reordering (2 pi / 2^19 is exact) all round it to the same
 * float.
 */
static float
imbe_grid_fundamental(int b0) {
    const double steps = floor(2097152.0 / (double)((2 * b0) + 79));
    return mbe_round_to_float((float)(2.0 * M_PI * steps / 524288.0));
}

/* Eq 47's harmonic count of a nominal fundamental. */
static int
imbe_harmonic_count(float nominal) {
    return (int)(0.9254 * (int)((M_PI / nominal) + 0.25));
}

/*
 * b0 and the fundamental, harmonic count and band count it gives (TIA-102.BABA
 * eqs 46-48). The nominal pitch of eq 46 is computed in float, as this decoder
 * always has (4 pi rounded to float, divided by b0 + 39.5 in float, the
 * quotient rounded to float also where the arithmetic keeps excess
 * precision), and L and K, and with them the bit layout, follow it for every
 * pitch code. The pitch stored for synthesis is the one DVSI's P25 decoder
 * plays, eq 46 on the 2^-19 grid (imbe_grid_fundamental()): from 0 to 2^-19
 * cycle below eq 46's, a relative 0 to 2.26e-4 (b0 201), and the same value
 * for speech and for a tone its encoder sent as voice frames
 * (imbe4400_play_tone(), whose model keeps the pitch of its code). ProVoice
 * (IMBE 7100x4400), which reaches this decoder converted to the 7200 layout,
 * has no DVSI reference and keeps the nominal pitch (`pitch`).
 *
 * The harmonic at or next above 505 Hz (MBE_VOICING_REACH_HZ; ceil(505 Hz /
 * f0)), at which synthesis samples the first edge of the 500 Hz columns P25's
 * rendering reads its voicing in (mbe_subframe.c), is the nominal pitch's for
 * every code. Of the 208 x 14 pairs of code and edge (505 + 500 k Hz, k 0..6,
 * and the same edges 250 Hz lower), the harmonic at or next above the edge at
 * the pitch played differs from the nominal pitch's at 2; every edge lies at least
 * 5.97e-5 of a harmonic from a whole number (b0 152 at 2005 Hz;
 * test_p25_onset_edges in test_subframe_synthesis.c), so float rounding moves
 * none. Discrete steps elsewhere in synthesis (a band edge's transform bin,
 * the mid-frame model's harmonic count, the harmonic where the high-band shelf
 * starts) follow the pitch played.
 *
 * imbe_code_pitch() computes them for pitch code b0 (0..207); it returns 1,
 * with the nominal pitch in *w0 and no L or K, for a harmonic count outside
 * 9..56. One body (not inlined) serves the decode, imbe4400_take_tone(), which
 * asks a tone word's model for the pitch of its code, and the pulsed state's
 * code tests (mbe_imbe4400_pulsed_code(), mbe_imbe4400_pitch_code()), so that
 * they round alike in every build.
 */
static MBE_NOINLINE int
imbe_code_pitch(int b0, enum imbe_pitch pitch, float* w0, int* L, int* K) {
    const float nominal = imbe_nominal_fundamental(b0);
    *w0 = nominal;

    const int harmonics = imbe_harmonic_count(nominal);
    if ((harmonics > 56) || (harmonics < 9)) {
        return 1;
    }
    *L = harmonics;
    *K = (harmonics < 37) ? (int)((float)(harmonics + 2) / (float)3) : 12;
    if (pitch == IMBE_PITCH_DVSI) {
        *w0 = imbe_grid_fundamental(b0);
    }
    return 0;
}

/*
 * The reserved code (b0 128..183, IMBE_UNVOICED_CODES_*) whose pitch w0 is, as
 * mbe_pulsed.h asks: the pitch imbe_code_pitch() gives that code for P25, the
 * function the decode stores it with, compared by bit pattern. The one code
 * that can match is the one nearest 4 pi / w0 - 39.5: the played pitch lies
 * up to a relative 2.26e-4 below eq 46's (imbe_grid_fundamental()), so that
 * quotient lies from 0 to 0.0458 above the code over b0 128..183 (0.0543 at most
 * over all 208 codes, b0 201). w0 is
 * positive and normal, so the quotient is finite; it is bounded before it is
 * converted.
 */
int
mbe_imbe4400_pulsed_code(float w0) {
    const double position = ((4.0 * M_PI) / (double)w0) - 39.5;
    if (!(position > (double)IMBE_UNVOICED_CODES_FIRST - 0.5 && position < (double)IMBE_UNVOICED_CODES_LAST + 0.5)) {
        return -1;
    }
    const int b0 = (int)floor(position + 0.5);
    float pitch;
    int L = 0, K = 0;
    if (imbe_code_pitch(b0, IMBE_PITCH_DVSI, &pitch, &L, &K) != 0) {
        return -1;
    }
    uint32_t want, have;
    memcpy(&want, &pitch, sizeof(want));
    memcpy(&have, &w0, sizeof(have));
    return (want == have) ? b0 - IMBE_UNVOICED_CODES_FIRST : -1;
}

/*
 * The P25 pitch code (b0 0..207) whose pitch w0 is, as mbe_pulsed.h asks: the
 * pitch imbe_code_pitch() gives that code for P25, by bit pattern, or -1. As
 * for mbe_imbe4400_pulsed_code(), the one code that can match is the one
 * nearest 4 pi / w0 - 39.5: over the 208 codes the decoded pitch's quotient
 * lies from 0 to 0.0543 above its own code (b0 201). w0 is positive and normal, so the quotient
 * is finite; it is bounded before it is converted.
 */
int
mbe_imbe4400_pitch_code(float w0) {
    const double position = ((4.0 * M_PI) / (double)w0) - 39.5;
    if (!(position > -0.5 && position < (double)IMBE_LAST_PITCH_CODE + 0.5)) {
        return -1;
    }
    const int b0 = (int)floor(position + 0.5);
    float pitch;
    int L = 0, K = 0;
    if (imbe_code_pitch(b0, IMBE_PITCH_DVSI, &pitch, &L, &K) != 0) {
        return -1;
    }
    uint32_t want, have;
    memcpy(&want, &pitch, sizeof(want));
    memcpy(&have, &w0, sizeof(have));
    return (want == have) ? b0 : -1;
}

static int
imbe_decode_fundamental(const char* imbe_d, enum imbe_pitch pitch, mbe_parms* cur_mp, int* out_b0, int* out_L9) {
    static const unsigned b0_indices[] = {0u, 1u, 2u, 3u, 4u, 5u, 85u, 86u};
    int b0 = mbe_bits_by_index_to_int(imbe_d, b0_indices, sizeof(b0_indices) / sizeof(b0_indices[0]));
    *out_b0 = b0;
    if (b0 > 207) {
#ifdef IMBE_DEBUG
        if ((b0 >= 216) && (b0 <= 219)) {
            fprintf(stderr, "Silence\n");
        } else {
            fprintf(stderr, "Invalid fundamental frequency\n");
        }
#endif
        return 1;
    }

    int L = 0, K = 0;
    const int invalid = imbe_code_pitch(b0, pitch, &cur_mp->w0, &L, &K);
    /* imbe_code_pitch() returns 0 only with L in 9..56; the bound is tested
     * here again, where the bit layout's tables are indexed by L - 9 (a static
     * analyzer does not look into a function that is not inlined). */
    if (invalid || (L > 56) || (L < 9)) {
#ifdef IMBE_DEBUG
        fprintf(stderr, "invalid L at b0 %i\n", b0);
#endif
        return 1;
    }
    cur_mp->L = L;
    cur_mp->K = K;
    *out_L9 = L - 9;

#ifdef IMBE_DEBUG
    fprintf(stderr, "b0:%i L:%i K:%i\n", b0, L, cur_mp->K);
#endif
    return 0;
}

/* Parameter bits 6..84 go to the quantizer value and bit the bit order table
 * names for each: row i - 6 of bo[L9], a (value, bit) pair. */
static void
imbe_read_bit_layout(const char* imbe_d, int L9, char bb[58][12]) {
    for (int i = 6; i < 85; i++) {
        const int value = bo[L9][i - 6][0];
        const int bit = bo[L9][i - 6][1];
        bb[value][bit] = imbe_d[i];
#ifdef IMBE_DEBUG
        fprintf(stderr, "bo1: %i,bo2: %i, ", value, bit);
#endif
    }
}

/*
 * Reads the band voicing, and marks what it tells DVSI's decoder beyond the
 * bands themselves (docs/dvsi-parity.md, "Voiced onsets and offsets" and "P25:
 * the bands that start with the frame"):
 *  - no voiced band, at a pitch code other than the ones DVSI's encoder sends
 *    only with such frames (IMBE_UNVOICED_CODES_*): the voicing of the frame
 *    before it lasts to mid-frame in the bands whose 500 Hz column, or the
 *    column 250 Hz higher, that frame covers (MBE_FRAME_MARK_PITCH_ABSENT;
 *    the pulse train runs on through the frame only when a band is held); at
 *    one of those codes no mark: the synthesizer reads the code from the
 *    model's pitch as the pulsed state (mbe_imbe4400_pulsed_code(),
 *    mbe_pulsed.h), P25's rendering only, while its validity counter allows;
 *  - voiced bands: MBE_FRAME_MARK_ONSET_COLUMNS, which P25's rendering gives
 *    every voiced model it renders but a tone model, after adaptive smoothing
 *    (the model played for a P25 tone sent as voice frames is marked
 *    MBE_FRAME_MARK_TONE instead, imbe4400_play_tone()). It chooses no band
 *    since the mid-frame columns change: P25's reads the mid-frame voicing of
 *    every voiced model but a tone model in 500 Hz columns, whatever its mark
 *    (mbe_subframe.c; docs/dvsi-parity.md,
 *    "D-STAR and P25: mid-frame voicing by columns"), which contains the onset
 *    rule the mark gave before.
 */
static void
imbe_decode_voicing(mbe_parms* cur_mp, int b0, char bb[58][12]) {
    enum mbe_frame_mark mark = MBE_FRAME_MARK_NONE;
    int j = 1;
    int k = cur_mp->K - 1;
    int top = 0;
    for (int i = 1; i <= cur_mp->L; i++) {
        /* Cast via unsigned to avoid sign-extension when 'char' is signed */
        cur_mp->Vl[i] = (int)(unsigned char)bb[1][k];
        if (cur_mp->Vl[i]) {
            top = i;
        }
        if (j == 3) {
            j = 1;
            if (k > 0) {
                k--;
            } else {
                k = 0;
            }
        } else {
            j++;
        }
    }
    if (top == 0) {
        if (b0 < IMBE_UNVOICED_CODES_FIRST || b0 > IMBE_UNVOICED_CODES_LAST) {
            mark = MBE_FRAME_MARK_PITCH_ABSENT;
        }
    } else {
        mark = MBE_FRAME_MARK_ONSET_COLUMNS;
    }
    mbe_set_frame_mark(cur_mp, mark);
}

static void
imbe_decode_gains(char bb[58][12], int L9, float Gm[7]) {
    int b2 = mbe_bits_descending_to_int(bb[2], 5, 0);
    Gm[1] = B2[b2];
#ifdef IMBE_DEBUG
    fprintf(stderr, "b2: %i g1: %e\n", b2, Gm[1]);
#endif

    /* G2..G6 from b3..b7: row i - 2 of ba[L9] holds the field's bits and
     * step (Annex F), as the encoder reads them. */
    for (int i = 2; i < 7; i++) {
        const float bits = ba[L9][i - 2][0];
        const float step = ba[L9][i - 2][1];
        int bm = mbe_bits_descending_to_int(bb[i + 1], (int)bits - 1, 0);
        Gm[i] = (step * ((float)bm - exp2f(bits - 1.0f) + 0.5f));
#ifdef IMBE_DEBUG
        fprintf(stderr, "G%i: %e, %i, ba1: %e, ba2: %e\n", i, Gm[i], bm, bits, step);
#endif
    }
}

static void
imbe_compute_ri(const float Gm[7], float Ri[7]) {
    const struct imbe_dct_cache* cache = imbe_get_dct_cache();
    for (int i = 1; i <= 6; i++) {
        float sum = 0;
        for (int m = 1; m <= 6; m++) {
            int am = (m == 1) ? 1 : 2;
            sum = sum + ((float)am * Gm[m] * cache->ri_cos[m][i]);
#ifdef IMBE_DEBUG
            fprintf(stderr, "sum: %e ", sum);
#endif
        }
        Ri[i] = sum;
#ifdef IMBE_DEBUG
        fprintf(stderr, "R%i: %e\n", i, Ri[i]);
#endif
    }
#ifdef IMBE_DEBUG
    fprintf(stderr, "R1: %e\n", Ri[1]);
#endif
}

static void
imbe_decode_hoc_coefficients(char bb[58][12], int L9, const float Ri[7], float Cik[7][11]) {
    int m = 8;
    for (int i = 1; i <= 6; i++) {
        Cik[i][1] = Ri[i];
        for (int k = 2; k <= ImbeJi[L9][i - 1]; k++) {
            int Bm = hoba[L9][m - 8];
            if (Bm <= 0) {
                Cik[i][k] = 0;
            } else {
                int bm = mbe_bits_descending_to_int(bb[m], Bm - 1, 0);
                Cik[i][k] = ((quantstep[Bm - 1] * standdev[k - 2]) * (((float)bm - exp2f((float)Bm - 1.0f)) + 0.5f));
            }
            m++;
        }
    }
}

static void
imbe_inverse_dct_tl(float Cik[7][11], int L9, float Tl[57]) {
    const struct imbe_dct_cache* cache = imbe_get_dct_cache();
    int l = 1;
    for (int i = 1; i <= 6; i++) {
        int ji = ImbeJi[L9][i - 1];
        for (int j = 1; j <= ji; j++) {
            float sum = 0;
            for (int k = 1; k <= ji; k++) {
                int ak = (k == 1) ? 1 : 2;
                sum = sum + ((float)ak * Cik[i][k] * cache->idct_cos[ji][j][k]);
            }
            Tl[l] = sum;
            l++;
        }
    }
#ifdef IMBE_DEBUG
    fprintf(stderr, "T1: %e\n", Tl[1]);
#endif
}

static float
imbe_spectral_rho(int L) {
    if (L <= 15) {
        return 0.4f;
    }
    if (L <= 24) {
        return (0.03f * (float)L) - 0.05f;
    }
    return 0.7f;
}

static void
imbe_update_spectral_amplitudes(mbe_parms* cur_mp, mbe_parms* prev_mp, const float Tl[57], float rho) {
    int intkl[57];
    float flokl[57], deltal[57];
    int cur_L = mbe_clamp_harmonic_count(cur_mp->L);
    int prev_L = mbe_clamp_harmonic_count(prev_mp->L);

    cur_mp->L = cur_L;

    if (cur_L > prev_L) {
        for (int l = prev_L + 1; l <= cur_L; l++) {
            prev_mp->Ml[l] = prev_mp->Ml[prev_L];
            prev_mp->log2Ml[l] = prev_mp->log2Ml[prev_L];
        }
    }
    prev_mp->log2Ml[0] = prev_mp->log2Ml[1];
    prev_mp->Ml[0] = prev_mp->Ml[1];
    /* eq 79: no upper tap above the slots that hold the previous top
     * amplitude. Both counts are clamped above, so the limit is within the
     * array; the bound is stated where the taps are indexed. */
    int top = mbe_prediction_top(prev_L, cur_L);
    if (top > MBE_MAX_HARMONIC_BANDS) {
        top = MBE_MAX_HARMONIC_BANDS;
    }

    float Sum77 = 0;
    for (int l = 1; l <= cur_L; l++) {
        flokl[l] = mbe_prediction_position(prev_L, cur_L, l);
        intkl[l] = (int)flokl[l];
        if (intkl[l] < 0) {
            intkl[l] = 0;
        } else if (intkl[l] > MBE_MAX_HARMONIC_BANDS) {
            intkl[l] = MBE_MAX_HARMONIC_BANDS;
        }
#ifdef IMBE_DEBUG
        fprintf(stderr, "flokl: %e, intkl: %i ", flokl[l], intkl[l]);
#endif
        deltal[l] = flokl[l] - (float)intkl[l];
#ifdef IMBE_DEBUG
        fprintf(stderr, "deltal: %e ", deltal[l]);
#endif
        /* The next slot, or the lower tap itself where the next slot would
         * lie past the slots that hold the previous top amplitude. */
        const int upper = (intkl[l] < top) ? intkl[l] + 1 : intkl[l];
        Sum77 = Sum77 + ((((float)1 - deltal[l]) * prev_mp->log2Ml[intkl[l]]) + (deltal[l] * prev_mp->log2Ml[upper]));
    }
    Sum77 = ((rho / (float)cur_L) * Sum77);

#ifdef IMBE_DEBUG
    fprintf(stderr, "Sum77: %e\n", Sum77);
#endif

    for (int l = 1; l <= cur_L; l++) {
        const int upper = (intkl[l] < top) ? intkl[l] + 1 : intkl[l];
        float c1 = (rho * ((float)1 - deltal[l]) * prev_mp->log2Ml[intkl[l]]);
        float c2 = (rho * deltal[l] * prev_mp->log2Ml[upper]);
        cur_mp->log2Ml[l] = Tl[l] + c1 + c2 - Sum77;
        cur_mp->Ml[l] = exp2f(cur_mp->log2Ml[l]);
#ifdef IMBE_DEBUG
        fprintf(stderr, "rho: %e c1: %e c2: %e Sum77: %e T%i: %e log2M%i: %e M%i: %e\n", rho, c1, c2, Sum77, l, Tl[l],
                l, cur_mp->log2Ml[l], l, cur_mp->Ml[l]);
#endif
    }
}

/**
 * @brief Print IMBE 4400 parameter bits to stderr (debug aid).
 * @param imbe_d IMBE parameter bits (88).
 */
void
mbe_dumpImbe4400Data(const char* imbe_d) {

    int i;
    const char* imbe;

    imbe = imbe_d;
    for (i = 0; i < 88; i++) {
        fprintf(stderr, "%i", *imbe);
        imbe++;
    }
}

/**
 * @brief Print IMBE 7200x4400 parameter bits to stderr (debug aid).
 * @param imbe_d IMBE parameter bits (88).
 */
void
mbe_dumpImbe7200x4400Data(const char* imbe_d) {

    int i;
    const char* imbe;

    imbe = imbe_d;
    for (i = 0; i < 88; i++) {
        if ((i == 12) || (i == 24) || (i == 36) || (i == 48) || (i == 59) || (i == 70) || (i == 81)) {
            fprintf(stderr, " ");
        }
        fprintf(stderr, "%i", *imbe);
        imbe++;
    }
}

/**
 * @brief Print raw IMBE 7200x4400 frame bitplanes to stderr.
 * @param imbe_fr Frame as 8x23 bitplanes (last row partial).
 */
void
mbe_dumpImbe7200x4400Frame(const char imbe_fr[8][23]) {

    int i, j;

    for (i = 0; i < 4; i++) {
        for (j = 22; j >= 0; j--) {
            fprintf(stderr, "%i", imbe_fr[i][j]);
        }
        fprintf(stderr, " ");
    }
    for (i = 4; i < 7; i++) {
        for (j = 14; j >= 0; j--) {
            fprintf(stderr, "%i", imbe_fr[i][j]);
        }
        fprintf(stderr, " ");
    }
    for (j = 6; j >= 0; j--) {
        fprintf(stderr, "%i", imbe_fr[7][j]);
    }
}

/**
 * @brief Apply ECC to IMBE 7200x4400 C0 and update in-place.
 * @param imbe_fr Frame as 8x23 bitplanes.
 * @return Number of corrected errors in C0.
 */
int
mbe_eccImbe7200x4400C0(char imbe_fr[8][23]) {

    int j, errs;
    char in[23], out[23];
    int ret = mbe_validate_bits((const char*)imbe_fr, (size_t)8u * 23u);
    if (ret < 0) {
        return ret;
    }

    for (j = 0; j < 23; j++) {
        in[j] = imbe_fr[0][j];
    }
    errs = mbe_golay2312(in, out);
    for (j = 0; j < 23; j++) {
        imbe_fr[0][j] = out[j];
    }

    return errs;
}

static int
mbe_eccImbe7200x4400C0Soft(mbe_soft_bit imbe_fr[8][23]) {
    int j, errs;
    mbe_soft_bit in[23];
    char out[23];

    for (j = 0; j < 23; j++) {
        in[j] = imbe_fr[0][j];
    }
    errs = mbe_golay2312Soft(in, out);
    for (j = 0; j < 23; j++) {
        imbe_fr[0][j].bit = (uint8_t)(out[j] & 1);
    }

    return errs;
}

/**
 * @brief Internal: Apply ECC to IMBE 7200x4400 data with separate C4 error tracking.
 * @param imbe_fr Frame as 8x23 bitplanes.
 * @param imbe_d  Output parameter bits (88).
 * @param errs_c4 Output: errors in C4 (Hamming coset 4), or NULL if not needed.
 * @return Number of corrected errors in protected fields.
 */
static int
mbe_eccImbe7200x4400DataInternal(char imbe_fr[8][23], char* imbe_d, int* errs_c4) {

    int i, j, errs;
    char *imbe, gin[23], gout[23], hin[15], hout[15];

    errs = 0;
    imbe = imbe_d;
    for (i = 0; i < 4; i++) {
        if (i > 0) {
            for (j = 0; j < 23; j++) {
                gin[j] = imbe_fr[i][j];
            }
            errs += mbe_golay2312(gin, gout);
            for (j = 22; j > 10; j--) {
                *imbe = gout[j];
                imbe++;
            }
        } else {
            for (j = 22; j > 10; j--) {
                *imbe = imbe_fr[i][j];
                imbe++;
            }
        }
    }
    for (i = 4; i < 7; i++) {
        for (j = 0; j < 15; j++) {
            hin[j] = imbe_fr[i][j];
        }
        int hamming_errs = mbe_hamming1511(hin, hout);
        errs += hamming_errs;
        /* Track C4 (first Hamming coset) errors separately for adaptive smoothing */
        if (i == 4 && errs_c4 != NULL) {
            *errs_c4 = hamming_errs;
        }
        for (j = 14; j >= 4; j--) {
            *imbe = hout[j];
            imbe++;
        }
    }
    for (j = 6; j >= 0; j--) {
        *imbe = imbe_fr[7][j];
        imbe++;
    }

    return errs;
}

static int
mbe_eccImbe7200x4400DataSoftInternal(mbe_soft_bit imbe_fr[8][23], char* imbe_d, int* errs_c4) {
    int i, j, errs;
    char *imbe, gout[23], hout[15];
    mbe_soft_bit gin[23], hin[15];

    errs = 0;
    imbe = imbe_d;
    for (i = 0; i < 4; i++) {
        if (i > 0) {
            for (j = 0; j < 23; j++) {
                gin[j] = imbe_fr[i][j];
            }
            errs += mbe_golay2312Soft(gin, gout);
            for (j = 22; j > 10; j--) {
                *imbe = gout[j];
                imbe++;
            }
        } else {
            for (j = 22; j > 10; j--) {
                *imbe = (char)(imbe_fr[i][j].bit & 1u);
                imbe++;
            }
        }
    }
    for (i = 4; i < 7; i++) {
        for (j = 0; j < 15; j++) {
            hin[j] = imbe_fr[i][j];
        }
        int hamming_errs = mbe_hamming1511Soft(hin, hout);
        errs += hamming_errs;
        if (i == 4 && errs_c4 != NULL) {
            *errs_c4 = hamming_errs;
        }
        for (j = 14; j >= 4; j--) {
            *imbe = hout[j];
            imbe++;
        }
    }
    for (j = 6; j >= 0; j--) {
        *imbe = (char)(imbe_fr[7][j].bit & 1u);
        imbe++;
    }

    return errs;
}

/**
 * @brief Apply ECC to IMBE 7200x4400 data and pack parameter bits.
 * @param imbe_fr Frame as 8x23 bitplanes.
 * @param imbe_d  Output parameter bits (88).
 * @return Number of corrected errors in protected fields.
 */
int
mbe_eccImbe7200x4400Data(char imbe_fr[8][23], char* imbe_d) {
    if (!imbe_d) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    int ret = mbe_validate_bits((const char*)imbe_fr, (size_t)8u * 23u);
    if (ret < 0) {
        return ret;
    }
    return mbe_eccImbe7200x4400DataInternal(imbe_fr, imbe_d, NULL);
}

/*
 * P25 tones sent as voice frames. P25 has no tone frames: DVSI's encoder
 * sends a tone it detects as voice frames built from TIA-102.BABA-1 Annex J
 * (the pitch code b0 = floor(4 pi / w0 - 39) of the tone's fundamental, the
 * tone's harmonics l1 and l2 large, and a voicing word b1 that is the same in
 * every steady frame of the tone: 12,555 steady frames compared, while 112
 * frames at tone boundaries carry another pair), and
 * DVSI's decoder recognises such a frame and plays a tone model in place of
 * its decoded harmonics, as US 7,970,606 describes (a frame whose fundamental
 * is a table entry's, whose tone harmonics are voiced and dominate the other
 * magnitudes, is a tone frame). The rows: the distinct (b0, b1, l1, l2) of the
 * DTMF (128..143), KNOX (144..159) and single tones (5..122) as DVSI's encoder
 * sends them, b1 the K band voicing bits as transmitted, band 1 the most
 * significant. The harmonics are Annex J's (a single tone's l1 = l2 is Annex
 * J's harmonic number: 1 for IDs 5..12, 2 for 13..25, 3 for 26..38, 4 for
 * 39..51, 5 for 52..64, 6 for 65..76, 7 for 77..89, 8 for 90..102, 9 for
 * 103..115 and 10 for 116..122; not the ID / 16 + 1 by which the rate-33 and
 * D-STAR decoders play a single tone, mbe_tone.h). The pitch code is that of
 * the fundamental Annex J gives: a dual tone's printed f0 (DVSI's own 150.80
 * and 86.47 Hz for 145 and 147, mbe_tone.h), and for a single tone the
 * quotient 31.25 ID / l. For two ranges Annex J prints a multiplier instead:
 * 10.417 ID for 26..38 (31.25 / 3 rounded) and 5.2803 ID for 65..76 (31.25 /
 * 6 is 5.2083); built from the printed values, the codes of IDs 32, 65, 66,
 * 68, 69, 71, 73, 74 and 76 would come out otherwise. So
 * built, the codes equal those in DVSI's bit streams for all 154 tones. The
 * voicing word, which is not the bands of l1 and l2 under the decoder's band
 * mapping, was read from DVSI's bit streams of its tone vectors. Single tones on one code
 * and word share a row's pair at several harmonics (b0 17, 1000: l 1, 2 and
 * 3). Left out: three single tones whose harmonic lies past the frame's L
 * (120..122 at b0 2 and 3, harmonic 10 of 9). The four call-progress tones
 * (160..163: dial b0 143, word 111000000000, harmonics 4 and 5; ring 186,
 * 001111000000, 6 and 7; busy 92, 0100000000, 4 and 5; 163 189,
 * 111111000000, 5 and 7, read from the steady frames of DVSI's cp0, cp1, cp2,
 * cp31 and alltone bit streams) are rows of their own kind
 * (IMBE_TONE_PROGRESS): DVSI's decoder plays them through the tone path too,
 * the other harmonics and the noise silent and the pitch held, but each of
 * the two harmonics at its own amplitude (imbe_progress_levels()), not at one
 * (an earlier reading, which looked for one amplitude, found none and left
 * them as decoded; that the others are silent and the pitch held cannot be
 * seen on a steady tone whose other harmonics are small), under a dominance
 * limit of their own (IMBE_TONE_SHARE_PROGRESS_*). The rows are sorted by b0,
 * and imbe_tone_first_row indexes them by it.
 */
/* A row's kind: a tone at one amplitude (DTMF, KNOX, single tones) or a
 * call-progress tone, whose two harmonics keep amplitudes of their own. */
#define IMBE_TONE_EXACT    0
#define IMBE_TONE_PROGRESS 1

struct imbe_tone_row {
    unsigned short b0; /* as wide as b1, so that the row has no padding but its tail's */
    unsigned short b1;
    unsigned char l1;
    unsigned char l2;
    unsigned char kind; /* IMBE_TONE_EXACT or IMBE_TONE_PROGRESS */
};

static const struct imbe_tone_row imbe_tone_rows[] = {
    {1, 0x001, 7, 7, IMBE_TONE_EXACT},      {1, 0x001, 8, 8, IMBE_TONE_EXACT},
    {1, 0x001, 9, 9, IMBE_TONE_EXACT},      {1, 0x002, 4, 4, IMBE_TONE_EXACT},
    {1, 0x002, 5, 5, IMBE_TONE_EXACT},      {1, 0x002, 6, 6, IMBE_TONE_EXACT},
    {1, 0x004, 2, 2, IMBE_TONE_EXACT},      {1, 0x004, 3, 3, IMBE_TONE_EXACT},
    {2, 0x001, 7, 7, IMBE_TONE_EXACT},      {2, 0x001, 8, 8, IMBE_TONE_EXACT},
    {2, 0x001, 9, 9, IMBE_TONE_EXACT},      {2, 0x002, 4, 4, IMBE_TONE_EXACT},
    {2, 0x002, 5, 5, IMBE_TONE_EXACT},      {2, 0x002, 6, 6, IMBE_TONE_EXACT},
    {2, 0x004, 3, 3, IMBE_TONE_EXACT},      {3, 0x001, 7, 7, IMBE_TONE_EXACT},
    {3, 0x001, 8, 8, IMBE_TONE_EXACT},      {3, 0x001, 9, 9, IMBE_TONE_EXACT},
    {3, 0x002, 4, 4, IMBE_TONE_EXACT},      {3, 0x002, 5, 5, IMBE_TONE_EXACT},
    {3, 0x002, 6, 6, IMBE_TONE_EXACT},      {3, 0x004, 1, 1, IMBE_TONE_EXACT},
    {3, 0x004, 2, 2, IMBE_TONE_EXACT},      {3, 0x004, 3, 3, IMBE_TONE_EXACT},
    {4, 0x001, 10, 10, IMBE_TONE_EXACT},    {4, 0x002, 7, 7, IMBE_TONE_EXACT},
    {4, 0x003, 8, 8, IMBE_TONE_EXACT},      {4, 0x003, 9, 9, IMBE_TONE_EXACT},
    {4, 0x004, 4, 4, IMBE_TONE_EXACT},      {4, 0x004, 5, 5, IMBE_TONE_EXACT},
    {4, 0x006, 6, 6, IMBE_TONE_EXACT},      {4, 0x00C, 3, 3, IMBE_TONE_EXACT},
    {5, 0x001, 10, 10, IMBE_TONE_EXACT},    {5, 0x002, 7, 7, IMBE_TONE_EXACT},
    {5, 0x003, 8, 8, IMBE_TONE_EXACT},      {5, 0x003, 9, 9, IMBE_TONE_EXACT},
    {5, 0x004, 4, 4, IMBE_TONE_EXACT},      {5, 0x004, 5, 5, IMBE_TONE_EXACT},
    {5, 0x006, 6, 6, IMBE_TONE_EXACT},      {5, 0x008, 2, 2, IMBE_TONE_EXACT},
    {6, 0x002, 7, 7, IMBE_TONE_EXACT},      {6, 0x002, 8, 8, IMBE_TONE_EXACT},
    {6, 0x004, 4, 4, IMBE_TONE_EXACT},      {6, 0x004, 5, 5, IMBE_TONE_EXACT},
    {6, 0x006, 6, 6, IMBE_TONE_EXACT},      {6, 0x00C, 3, 3, IMBE_TONE_EXACT},
    {7, 0x002, 7, 7, IMBE_TONE_EXACT},      {7, 0x004, 4, 4, IMBE_TONE_EXACT},
    {7, 0x004, 5, 5, IMBE_TONE_EXACT},      {7, 0x006, 6, 6, IMBE_TONE_EXACT},
    {7, 0x008, 1, 1, IMBE_TONE_EXACT},      {7, 0x008, 2, 2, IMBE_TONE_EXACT},
    {7, 0x00C, 3, 3, IMBE_TONE_EXACT},      {8, 0x004, 4, 4, IMBE_TONE_EXACT},
    {8, 0x004, 5, 5, IMBE_TONE_EXACT},      {8, 0x006, 6, 6, IMBE_TONE_EXACT},
    {9, 0x004, 4, 4, IMBE_TONE_EXACT},      {9, 0x004, 5, 5, IMBE_TONE_EXACT},
    {9, 0x008, 2, 2, IMBE_TONE_EXACT},      {9, 0x00C, 3, 3, IMBE_TONE_EXACT},
    {10, 0x004, 4, 4, IMBE_TONE_EXACT},     {10, 0x004, 5, 5, IMBE_TONE_EXACT},
    {10, 0x00C, 3, 3, IMBE_TONE_EXACT},     {12, 0x004, 4, 4, IMBE_TONE_EXACT},
    {12, 0x008, 1, 1, IMBE_TONE_EXACT},     {12, 0x008, 2, 2, IMBE_TONE_EXACT},
    {12, 0x00C, 3, 3, IMBE_TONE_EXACT},     {13, 0x004, 4, 4, IMBE_TONE_EXACT},
    {13, 0x00C, 3, 3, IMBE_TONE_EXACT},     {14, 0x008, 2, 2, IMBE_TONE_EXACT},
    {15, 0x00C, 3, 3, IMBE_TONE_EXACT},     {17, 0x008, 1, 1, IMBE_TONE_EXACT},
    {17, 0x008, 2, 2, IMBE_TONE_EXACT},     {17, 0x008, 3, 3, IMBE_TONE_EXACT},
    {20, 0x010, 3, 3, IMBE_TONE_EXACT},     {21, 0x010, 2, 2, IMBE_TONE_EXACT},
    {25, 0x010, 1, 1, IMBE_TONE_EXACT},     {25, 0x010, 2, 2, IMBE_TONE_EXACT},
    {29, 0x00C, 4, 7, IMBE_TONE_EXACT},     {29, 0x010, 2, 2, IMBE_TONE_EXACT},
    {34, 0x020, 1, 1, IMBE_TONE_EXACT},     {34, 0x020, 2, 2, IMBE_TONE_EXACT},
    {36, 0x038, 4, 7, IMBE_TONE_EXACT},     {39, 0x020, 2, 2, IMBE_TONE_EXACT},
    {44, 0x070, 4, 7, IMBE_TONE_EXACT},     {46, 0x040, 1, 1, IMBE_TONE_EXACT},
    {53, 0x070, 4, 7, IMBE_TONE_EXACT},     {56, 0x060, 4, 7, IMBE_TONE_EXACT},
    {63, 0x080, 1, 1, IMBE_TONE_EXACT},     {67, 0x060, 4, 7, IMBE_TONE_EXACT},
    {80, 0x040, 7, 9, IMBE_TONE_EXACT},     {80, 0x060, 7, 11, IMBE_TONE_EXACT},
    {92, 0x100, 4, 5, IMBE_TONE_PROGRESS},  {92, 0x1E0, 7, 11, IMBE_TONE_EXACT},
    {97, 0x380, 7, 9, IMBE_TONE_EXACT},     {97, 0x3C0, 7, 11, IMBE_TONE_EXACT},
    {98, 0x260, 6, 14, IMBE_TONE_EXACT},    {106, 0x3C0, 7, 11, IMBE_TONE_EXACT},
    {112, 0x7C0, 7, 11, IMBE_TONE_EXACT},   {117, 0x7F0, 8, 14, IMBE_TONE_EXACT},
    {118, 0x6F0, 6, 14, IMBE_TONE_EXACT},   {127, 0x7C8, 8, 17, IMBE_TONE_EXACT},
    {128, 0x7C0, 7, 11, IMBE_TONE_EXACT},   {133, 0x7B0, 8, 14, IMBE_TONE_EXACT},
    {143, 0xE00, 4, 5, IMBE_TONE_PROGRESS}, {144, 0x7E4, 8, 17, IMBE_TONE_EXACT},
    {146, 0x798, 7, 15, IMBE_TONE_EXACT},   {151, 0x7E4, 8, 17, IMBE_TONE_EXACT},
    {164, 0x0F4, 12, 17, IMBE_TONE_EXACT},  {175, 0x7F8, 10, 14, IMBE_TONE_EXACT},
    {186, 0x331, 12, 23, IMBE_TONE_EXACT},  {186, 0x3C0, 6, 7, IMBE_TONE_PROGRESS},
    {186, 0x3F4, 12, 17, IMBE_TONE_EXACT},  {189, 0x332, 11, 21, IMBE_TONE_EXACT},
    {189, 0x3F2, 10, 19, IMBE_TONE_EXACT},  {189, 0xFC0, 5, 7, IMBE_TONE_PROGRESS},
    {195, 0x3F4, 12, 17, IMBE_TONE_EXACT},  {196, 0x312, 11, 21, IMBE_TONE_EXACT},
    {196, 0x3E4, 9, 17, IMBE_TONE_EXACT},   {197, 0x3F2, 10, 19, IMBE_TONE_EXACT},
};

/* The rows of pitch code b0 are imbe_tone_rows[imbe_tone_first_row[b0]] up to
 * imbe_tone_first_row[b0 + 1] (the rows above are sorted by b0): the first row
 * of each code 0..197 and the end; a code past 197 has none. Derived from the
 * rows: adding or removing a row moves every entry after its code. */
#define IMBE_TONE_LAST_CODE 197
/* P25's pitch codes, 0..207: a word's code past them names none. */
#define IMBE_TONE_CODES     208
static const unsigned char imbe_tone_first_row[IMBE_TONE_LAST_CODE + 2] = {
    0,   0,   8,   15,  24,  32,  40,  46,  53,  56,  60,  63,  63,  67,  69,  70,  71,  71,  74,  74,  74,  75,  76,
    76,  76,  76,  78,  78,  78,  78,  80,  80,  80,  80,  80,  82,  82,  83,  83,  83,  84,  84,  84,  84,  84,  85,
    85,  86,  86,  86,  86,  86,  86,  86,  87,  87,  87,  88,  88,  88,  88,  88,  88,  88,  89,  89,  89,  89,  90,
    90,  90,  90,  90,  90,  90,  90,  90,  90,  90,  90,  90,  92,  92,  92,  92,  92,  92,  92,  92,  92,  92,  92,
    92,  94,  94,  94,  94,  94,  96,  97,  97,  97,  97,  97,  97,  97,  97,  98,  98,  98,  98,  98,  98,  99,  99,
    99,  99,  99,  100, 101, 101, 101, 101, 101, 101, 101, 101, 101, 102, 103, 103, 103, 103, 103, 104, 104, 104, 104,
    104, 104, 104, 104, 104, 104, 105, 106, 106, 107, 107, 107, 107, 107, 108, 108, 108, 108, 108, 108, 108, 108, 108,
    108, 108, 108, 108, 109, 109, 109, 109, 109, 109, 109, 109, 109, 109, 109, 110, 110, 110, 110, 110, 110, 110, 110,
    110, 110, 110, 113, 113, 113, 116, 116, 116, 116, 116, 116, 117, 119, 120,
};

static void
imbe_tone_set_field(int* field, int value) {
    if (field != NULL) {
        *field = value;
    }
}

int
mbe_imbe4400_tone_row(int i, int* b0, int* b1, int* l1, int* l2) {
    if (i < 0 || (size_t)i >= sizeof(imbe_tone_rows) / sizeof(imbe_tone_rows[0])) {
        return 0;
    }
    const struct imbe_tone_row* row = &imbe_tone_rows[i];
    imbe_tone_set_field(b0, row->b0);
    imbe_tone_set_field(b1, row->b1);
    imbe_tone_set_field(l1, row->l1);
    imbe_tone_set_field(l2, row->l2);
    return 1;
}

int
mbe_imbe4400_tone_row_progress(int i) {
    if (i < 0 || (size_t)i >= sizeof(imbe_tone_rows) / sizeof(imbe_tone_rows[0])) {
        return -1;
    }
    return imbe_tone_rows[i].kind == IMBE_TONE_PROGRESS;
}

int
mbe_imbe4400_tone_first_row(int b0) {
    return (b0 >= 0 && b0 <= IMBE_TONE_LAST_CODE + 1) ? imbe_tone_first_row[b0] : -1;
}

/* Annex J's harmonic number of a single tone, IDs 5..122 (5..12 1, 13..25 2,
 * 26..38 3, 39..51 4, 52..64 5, 65..76 6, 77..89 7, 90..102 8, 103..115 9,
 * 116..122 10), not the ID / 16 + 1 by which the rate-33 and D-STAR decoders
 * play one (mbe_tone.h). */
static int
imbe_single_tone_harmonic(int tone_id) {
    static const unsigned char last_id[10] = {12, 25, 38, 51, 64, 76, 89, 102, 115, 122};
    int l = 1;
    while (tone_id > last_id[l - 1]) {
        l++;
    }
    return l;
}

/*
 * The P25 tone row of a tone index (Table 9: single tones 5..122, DTMF, KNOX
 * and call progress 128..163), for the IMBE encoder, which sends a tone as
 * voice frames at its row's pitch code and voicing word, as DVSI's P25 encoder
 * does. The row is found in the decoder's own table (imbe_tone_rows, the one
 * source of codes and words) at the code and harmonics of the index: a single
 * tone at Annex J's harmonic l of the fundamental 31.25 ID / l Hz, the code
 * floor(4 pi / w0 - 39) of that fundamental, in integers floor((512 l -
 * 39 ID) / ID); a dual tone at Annex J's harmonics and fundamental on the
 * 2^-19 grid, s steps (mbe_tone_dual_harmonics(); IDs 145 and 147 DVSI's own),
 * the code floor((2^20 - 39 s) / s). These integer forms reproduce the codes
 * of DVSI's P25 bit streams for all 154 indices of its tone vectors; they are
 * not known to be DVSI's arithmetic. Returns 1 with the row's code, word (band
 * 1 the most significant bit), harmonics and kind (1 for a call-progress row,
 * whose tone model takes the quiet-frame gain) where the table has the row; 0
 * otherwise (single tones 120..122, whose harmonic lies past their code's L,
 * and every index that is no tone). Any field pointer may be NULL.
 */
MBE_NOINLINE int
mbe_imbe4400_tone_row_of_id(int tone_id, int* b0, int* b1, int* l1, int* l2, int* progress) {
    int code, h1, h2;
    struct mbe_tone_harmonics dual = {0, 0, 0};
    if (tone_id >= 5 && tone_id <= 122) {
        h1 = imbe_single_tone_harmonic(tone_id);
        h2 = h1;
        code = ((512 * h1) - (39 * tone_id)) / tone_id;
    } else if (mbe_tone_dual_harmonics(tone_id, &dual)) {
        h1 = dual.l1;
        h2 = dual.l2;
        code = (int)((1048576L - (39L * (long)dual.f0)) / (long)dual.f0);
    } else {
        return 0;
    }
    if (code < 0 || code > IMBE_TONE_LAST_CODE) {
        return 0;
    }
    for (unsigned i = imbe_tone_first_row[code]; i < imbe_tone_first_row[code + 1]; i++) {
        const struct imbe_tone_row* row = &imbe_tone_rows[i];
        if (row->l1 == h1 && row->l2 == h2) {
            imbe_tone_set_field(b0, row->b0);
            imbe_tone_set_field(b1, row->b1);
            imbe_tone_set_field(l1, row->l1);
            imbe_tone_set_field(l2, row->l2);
            imbe_tone_set_field(progress, row->kind == IMBE_TONE_PROGRESS);
            return 1;
        }
    }
    return 0;
}

/* Others over tone: a frame passes a row when the rms of its other decoded
 * magnitudes is under a share of the rms of the tone's, a fraction num / den
 * (imbe_tone_word()). For a dual tone: the loud tone frames of DVSI's tone
 * vectors that the first study selected (docs/dvsi-parity.md, "P25 tones sent
 * as voice frames") reach at most 0.296 (99.9% under 0.242), and the frames of
 * the speech vectors whose (b0, b1) is a dual tone's start at 0.482. DVSI's
 * 2016 vector sets favour the tone path up to 0.3634 on sampled frames and do
 * not support a lower limit ("December 2026: DVSI's 2016 P25 vector sets"). */
#define IMBE_TONE_SHARE_DUAL_NUM     3u /* 0.375 = 3 / 8 */
#define IMBE_TONE_SHARE_DUAL_DEN     8u
/* For a single tone, whose pairs also hold speech frames of high voices with a
 * dominant fundamental. On the isolated speech frames of the 25 development and
 * validation vectors that pass a single-tone row, those with a share up to
 * 0.0234 (five) follow DVSI's output as well or better through the tone path,
 * and from 0.0236 on (about 65) the speech path follows it better in nearly
 * every case, with one exception at 0.0289: the limit lies between, not at a
 * clean split. 98.9% of the single-tone frames of DVSI's tone vectors lie under
 * it (median 0.003). */
#define IMBE_TONE_SHARE_SINGLE_NUM   47u /* 0.0235 = 47 / 2000 */
#define IMBE_TONE_SHARE_SINGLE_DEN   2000u
/* For a call-progress tone (IMBE_TONE_PROGRESS), between the shares of the
 * frames DVSI's decoder plays as tones and of those it plays as speech, found
 * by forcing single speech frames of DVSI's development and validation
 * vectors at a call-progress row's code or group and word to the tone path one
 * at a time (docs/dvsi-parity.md, "P25 tones sent as voice frames"): six play
 * as tones at shares of 0.228 to 0.316, two as speech at 0.353 and 0.365; the
 * dual tones' 0.375 would take both. */
#define IMBE_TONE_SHARE_PROGRESS_NUM 33u /* 0.33 = 33 / 100 */
#define IMBE_TONE_SHARE_PROGRESS_DEN 100u
/* The word a tone frame's decode leaves in the otherwise unused Vl[0] (Vl is
 * indexed from 1, and P25 keeps nothing there): the flag, b0 in bits 16-23,
 * l2 in bits 8-15 and l1 in bits 0-7. */
#define IMBE_TONE_FLAG               MBE_IMBE4400_TONE_FLAG

/* The frame's voicing word as transmitted, band 1 the most significant bit:
 * band j holds harmonics 3j - 2 .. 3j, the last band the rest
 * (imbe_decode_voicing()). */
/* The harmonic whose voicing stands for band `band` (1..K) in the word: its
 * first, 3 band - 2. */
static int
imbe_band_harmonic(int band) {
    return (3 * band) - 2;
}

/* The band (1..K) of harmonic l (1..L): band j holds 3j - 2 .. 3j, the last
 * band the rest. */
static int
imbe_harmonic_band(const mbe_parms* mp, int l) {
    const int band = (l + 2) / 3;
    return (band > mp->K) ? mp->K : band;
}

/* Whether harmonic l's band is voiced, read where the voicing word reads it
 * (imbe_voicing_word()), not at harmonic l itself. */
static int
imbe_band_voiced(const mbe_parms* mp, int l) {
    return mp->Vl[imbe_band_harmonic(imbe_harmonic_band(mp, l))] != 0;
}

static unsigned
imbe_voicing_word(const mbe_parms* mp) {
    unsigned word = 0u;
    for (int band = 1; band <= mp->K; band++) {
        word = (word << 1) | (mp->Vl[imbe_band_harmonic(band)] != 0 ? 1u : 0u);
    }
    return word;
}

/* A positive, finite float that is not subnormal, read from its bit pattern
 * (fast-math folds isfinite()), as the synthesis reads a magnitude
 * (positive_normal() in mbe_subframe.c): anything else is no magnitude. */
static int
imbe_positive_normal(const float* x) {
    uint32_t bits;
    memcpy(&bits, x, sizeof(bits));
    return bits - UINT32_C(0x00800000) < UINT32_C(0x7F000000);
}

/*
 * Sums of squared binary32 magnitudes, held exactly as integers in units of
 * 2^-298 (the square of the smallest subnormal, 2^-149) in 18 limbs of 32
 * bits, least significant first, each limb a 64-bit count whose carries are
 * not yet propagated. A finite |M| = m 2^q, m < 2^24 its significand with the
 * leading bit, q in [-149, 104] the exponent of its last place, squares to
 * m^2 2^2q: m^2 < 2^48 at bit 2q + 298, in [0, 506], so it adds a piece under
 * 2^32 to each of the limbs (2q + 298) / 32 .. that + 2 <= 17. A limb sums at
 * most 56 pieces, under 2^38. Pieces went to the limbs lo..hi only.
 */
#define IMBE_EXACT_LIMBS 18

struct imbe_exact {
    uint64_t limb[IMBE_EXACT_LIMBS];
    unsigned lo;
    unsigned hi;
};

static void
imbe_exact_clear(struct imbe_exact* a) {
    memset(a->limb, 0, sizeof(a->limb));
    a->lo = IMBE_EXACT_LIMBS;
    a->hi = 0u;
}

/* a += M^2 for a finite magnitude's bit pattern (its sign ignored). */
static void
imbe_exact_add_square(struct imbe_exact* a, uint32_t bits) {
    const uint32_t biased = (bits >> 23) & 0xFFu;
    const uint64_t m = (uint64_t)((bits & UINT32_C(0x007FFFFF)) | ((biased != 0u) ? UINT32_C(0x00800000) : 0u));
    if (m == 0u) {
        return;
    }
    /* 2q + 298: q = biased - 150 for a normal number, -149 for a subnormal one. */
    const unsigned at = (biased != 0u) ? (2u * biased) - 2u : 0u;
    const uint64_t square = m * m;
    const unsigned i = at / 32u, shift = at % 32u;
    a->limb[i] += (square << shift) & UINT32_C(0xFFFFFFFF);
    a->limb[i + 1u] += (square >> (32u - shift)) & UINT32_C(0xFFFFFFFF);
    a->limb[i + 2u] += (shift == 0u) ? 0u : (square >> (64u - shift));
    a->lo = (i < a->lo) ? i : a->lo;
    a->hi = (i + 2u > a->hi) ? i + 2u : a->hi;
}

/* The exact sum of M_l^2 over l = 1..L, read from the stored bit patterns
 * (fast-math cannot reorder it, x87 cannot keep it wider, denormals-are-zero
 * cannot drop a subnormal). Every magnitude 1..L must be finite: it runs only
 * where imbe_tone_bounded() left a row open, which it does only after reading
 * every magnitude under its cutoff, and a magnitude that is not finite
 * (biased exponent 255) failed the row there. */
static void
imbe_tone_total(const mbe_parms* mp, struct imbe_exact* all) {
    imbe_exact_clear(all);
    for (int l = 1; l <= mp->L; l++) {
        uint32_t bits;
        memcpy(&bits, &mp->Ml[l], sizeof(bits));
        imbe_exact_add_square(all, bits & UINT32_C(0x7FFFFFFF));
    }
}

/*
 * The tone test of a row, c_o others < c_t tone with c_o = n_t den^2 and
 * c_t = num^2 (L - n_t) (imbe_tone_word()), on the exact sums. Limb by limb
 * the difference d_i = c_o others_i - c_t tone_i lies within +-2^61 (c_o and
 * c_t under 2^23); the carries run upward with floor division, and the sum is
 * negative exactly when the last carry is. Under limb lo every d_i is 0 and
 * the carry 0; over limb hi every d_i is 0, and a carry only keeps its sign,
 * so the carry out of limb hi decides. Equality does not pass.
 */
static int
imbe_tone_dominates(const mbe_parms* mp, const struct imbe_exact* all, int l1, int l2, int64_t c_o, int64_t c_t) {
    struct imbe_exact tone;
    uint32_t bits;
    imbe_exact_clear(&tone);
    memcpy(&bits, &mp->Ml[l1], sizeof(bits));
    imbe_exact_add_square(&tone, bits & UINT32_C(0x7FFFFFFF));
    if (l2 != l1) {
        memcpy(&bits, &mp->Ml[l2], sizeof(bits));
        imbe_exact_add_square(&tone, bits & UINT32_C(0x7FFFFFFF));
    }
    int64_t carry = 0;
    for (unsigned i = all->lo; i <= all->hi && i < IMBE_EXACT_LIMBS; i++) {
        /* all_i counts tone_i's pieces too: all_i - tone_i >= 0, under 2^38. */
        const int64_t v = carry + (c_o * (int64_t)(all->limb[i] - tone.limb[i])) - (c_t * (int64_t)tone.limb[i]);
        carry = (v - (v & INT64_C(0xFFFFFFFF))) / INT64_C(0x100000000);
    }
    return carry < 0;
}

/* Integer bounds on sums of squared magnitudes in units of u^2,
 * u = 2^(top - 139) (top the larger tone magnitude's biased exponent, so u is
 * 2^-12 of that magnitude's power of two): each magnitude's x = floor(|M| / u)
 * from its bits gives x^2 <= M^2 / u^2 < (x + 1)^2, and a zero magnitude 0, so
 * a sum lies in [sum of x^2, sum of x^2 + 2 sum of x + count of nonzero]. */
struct imbe_tone_bound {
    uint64_t squares;
    uint64_t sum;
    uint64_t nonzero;
};

/* x for the bit pattern `bits` (sign cleared, finite, biased exponent at most
 * top + 2): |M| / u = m 2^(e - top - 11), m the significand with its leading
 * bit and e = max(biased, 1), a right shift of 9 or more, so x < 2^15. */
static uint32_t
imbe_tone_bound_x(uint32_t bits, uint32_t top) {
    const uint32_t biased = bits >> 23;
    const uint32_t m = (bits & UINT32_C(0x007FFFFF)) | ((biased != 0u) ? UINT32_C(0x00800000) : 0u);
    const uint32_t shift = top + 11u - ((biased != 0u) ? biased : 1u);
    return (shift < 24u) ? (m >> shift) : 0u;
}

static void
imbe_tone_bound_add(struct imbe_tone_bound* b, uint32_t bits, uint32_t top) {
    const uint64_t x = imbe_tone_bound_x(bits, top);
    b->squares += x * x;
    b->sum += x;
    b->nonzero += (bits != 0u) ? 1u : 0u;
}

/*
 * The tone test decided on integer bounds where they suffice: 1 passes, 0
 * fails, -1 undecided (the exact test decides). An off-tone magnitude 8 times
 * the tone's power of two or more (biased exponent top + 3 or more) fails the
 * row: then others >= 2^(2E + 6) and tone < n_t 2^(2E + 2), E = top - 127,
 * and passing would need (num / den)^2 (L - n_t) > 16, while every limit is
 * under 0.38 and L <= 56. A magnitude that is not finite (biased exponent
 * 255) fails the row too, so the exact sums see finite magnitudes only
 * (imbe_tone_total()). Otherwise every x
 * is under 2^15, so a sum's upper bound is under 56 x 2^30 + 56 x 2^16 + 56
 * < 2^36, and with c_o and c_t under 2^23 every product is under 2^59: the
 * row passes when c_o others_hi < c_t tone_lo and fails when
 * c_o others_lo >= c_t tone_hi.
 */
static int
imbe_tone_bounded(const mbe_parms* mp, int l1, int l2, int64_t c_o, int64_t c_t) {
    uint32_t b1, b2;
    memcpy(&b1, &mp->Ml[l1], sizeof(b1));
    memcpy(&b2, &mp->Ml[l2], sizeof(b2));
    /* positive normal (imbe_tone_row_fits()): the larger bits, the larger value */
    const uint32_t top = ((b1 > b2) ? b1 : b2) >> 23;
    const uint32_t too_large = (top + 3u < 255u) ? top + 3u : 255u;
    struct imbe_tone_bound all = {0u, 0u, 0u}, tone = {0u, 0u, 0u};
    for (int l = 1; l <= mp->L; l++) {
        uint32_t bits;
        memcpy(&bits, &mp->Ml[l], sizeof(bits));
        bits &= UINT32_C(0x7FFFFFFF);
        if ((bits >> 23) >= too_large) {
            return 0;
        }
        imbe_tone_bound_add(&all, bits, top);
    }
    imbe_tone_bound_add(&tone, b1, top);
    if (l2 != l1) {
        imbe_tone_bound_add(&tone, b2, top);
    }
    const uint64_t o_lo = all.squares - tone.squares;
    const uint64_t o_hi = o_lo + (2u * (all.sum - tone.sum)) + (all.nonzero - tone.nonzero);
    const uint64_t t_lo = tone.squares;
    const uint64_t t_hi = t_lo + (2u * tone.sum) + tone.nonzero;
    if ((uint64_t)c_o * o_hi < (uint64_t)c_t * t_lo) {
        return 1;
    }
    return ((uint64_t)c_o * o_lo >= (uint64_t)c_t * t_hi) ? 0 : -1;
}

/*
 * The coefficients of the tone test c_o others < c_t tone for a row of
 * harmonics l1 and l2 (a single tone where they are equal) in a model of L
 * harmonics: its limit num / den is a call-progress row's
 * (IMBE_TONE_SHARE_PROGRESS_*) if `progress`, otherwise a single tone's
 * (IMBE_TONE_SHARE_SINGLE_*) or a dual tone's (IMBE_TONE_SHARE_DUAL_*), and
 * c_o = n_t den^2, c_t = num^2 (L - n_t), n_t the tone's harmonics (1 or 2).
 * These three limits are the ones imbe_tone_bounded()'s proof covers; with
 * L <= 56 both coefficients are under 2^23.
 */
static void
imbe_tone_coefficients(int progress, int l1, int l2, int L, int64_t* c_o, int64_t* c_t) {
    const int tones = (l1 == l2) ? 1 : 2;
    uint32_t num = IMBE_TONE_SHARE_DUAL_NUM, den = IMBE_TONE_SHARE_DUAL_DEN;
    if (progress) {
        num = IMBE_TONE_SHARE_PROGRESS_NUM;
        den = IMBE_TONE_SHARE_PROGRESS_DEN;
    } else if (tones == 1) {
        num = IMBE_TONE_SHARE_SINGLE_NUM;
        den = IMBE_TONE_SHARE_SINGLE_DEN;
    }
    *c_o = (int64_t)tones * den * den;
    *c_t = (int64_t)num * num * (L - tones);
}

int
mbe_imbe4400_tone_bounded(const mbe_parms* mp, int l1, int l2, int progress) {
    if (mp == NULL || mp->L < 9 || mp->L > 56 || l1 < 1 || l1 > l2 || l2 > mp->L || !imbe_positive_normal(&mp->Ml[l1])
        || !imbe_positive_normal(&mp->Ml[l2])) {
        return -2;
    }
    int64_t c_o, c_t;
    imbe_tone_coefficients(progress != 0, l1, l2, mp->L, &c_o, &c_t);
    return imbe_tone_bounded(mp, l1, l2, c_o, c_t);
}

/* P25's pitch codes in groups of four: the codes 4k - 40 .. 4k - 37 of one
 * floor(pi / w0 + 0.25) for eq 46's w0 = 4 pi / (b0 + 39.5), which is
 * (b0 + 40) / 4, so of one harmonic count and one band count (eqs 47 and
 * 48): a voicing word means the same bands at every code of a group. */
#define IMBE_TONE_GROUP 4

static int
imbe_tone_group(int b0) {
    return (b0 + 40) / IMBE_TONE_GROUP;
}

/* Whether a row is tested at pitch code b0: a row of b0 itself, or a
 * call-progress row of b0's group (DVSI's decoder plays a call-progress tone
 * at any code of the group of the row's own code, with the row's own word;
 * the DTMF, KNOX and single-tone rows only at their own code). */
static int
imbe_tone_row_tested(const struct imbe_tone_row* row, int b0) {
    return row->b0 == b0 || (row->kind == IMBE_TONE_PROGRESS && imbe_tone_group(row->b0) == imbe_tone_group(b0));
}

/* The rows a frame at pitch code b0 (0..207) is tested against lie in
 * imbe_tone_rows[*first .. *end): those of the codes of b0's group that the
 * table holds (each still to be checked, imbe_tone_row_tested()). Returns
 * whether there is any. */
static int
imbe_tone_scan(int b0, unsigned* first, unsigned* end) {
    int lo = (IMBE_TONE_GROUP * imbe_tone_group(b0)) - 40;
    int hi = lo + IMBE_TONE_GROUP;
    lo = (lo < 0) ? 0 : lo; /* b0 is a code, 0..207, so lo is 0 or more: for the analyzers */
    hi = (hi < 0) ? 0 : hi;
    lo = (lo > IMBE_TONE_LAST_CODE + 1) ? IMBE_TONE_LAST_CODE + 1 : lo;
    hi = (hi > IMBE_TONE_LAST_CODE + 1) ? IMBE_TONE_LAST_CODE + 1 : hi;
    *first = imbe_tone_first_row[lo];
    *end = imbe_tone_first_row[hi];
    return *first < *end;
}

/* Whether a row is one the frame at pitch code b0 with voicing word `word`
 * can pass: tested at that code (imbe_tone_row_tested()), of that word, its
 * harmonics within L and their decoded magnitudes positive, finite and
 * normal. */
static int
imbe_tone_row_fits(const struct imbe_tone_row* row, const mbe_parms* mp, int b0, unsigned word) {
    return imbe_tone_row_tested(row, b0) && row->b1 == word && row->l2 <= mp->L
           && imbe_positive_normal(&mp->Ml[row->l1]) && imbe_positive_normal(&mp->Ml[row->l2]);
}

/*
 * The tone a decoded P25 voice frame carries, as the word to keep in Vl[0], or
 * 0: among the rows tested at the frame's pitch code (its own code's, and the
 * call-progress rows of its group, imbe_tone_row_tested()) whose voicing word
 * is the frame's, whose harmonics are within L and whose tone magnitudes are
 * positive, finite and normal (imbe_positive_normal()), the one whose others'
 * rms is under the row's share of the tone's (IMBE_TONE_SHARE_PROGRESS_*,
 * IMBE_TONE_SHARE_DUAL_*, IMBE_TONE_SHARE_SINGLE_*; decoded magnitudes, before
 * enhancement): others / n_o < (num / den)^2 tone / n_t, n_t the tone's
 * harmonics (1 or 2) and n_o = L - n_t, decided exactly on the stored
 * magnitudes as c_o others < c_t tone, c_o = n_t den^2 and c_t = num^2 n_o
 * (imbe_tone_coefficients(); imbe_tone_bounded(), then imbe_tone_dominates() where the bounds leave it
 * open). The word holds the frame's own code, whichever code of the group the
 * row's is: the tone plays at the frame's pitch (on DVSI's decodes the two
 * components lie at the frame's harmonics), and imbe4400_take_tone() finds the
 * model at that code's pitch. The rows of one pair are all dual or all single
 * tones. Every voice frame passes here, so a code whose group holds no row
 * returns after one lookup and the scan covers only the rows the index gives
 * for the group's codes (each row's code still checked, so an index that is
 * off can drop a row but never add one). The synthesis runs it again on the
 * model a word sits in (imbe4400_take_tone()): one body, not inlined, so that
 * the two runs on the same model give the same word; the test reads the
 * magnitudes' bits and computes no float, so a model gives the same word in
 * every build.
 */
static MBE_NOINLINE int
imbe_tone_word(const mbe_parms* mp, int b0) {
    unsigned first, end;
    if (b0 < 0 || b0 > IMBE_TONE_CODES - 1 || !imbe_tone_scan(b0, &first, &end)) {
        return 0;
    }
    const unsigned word = imbe_voicing_word(mp);
    /* At most one row passes: the rows that fit one model at once are single
     * tones (test_p25_tones pins it), and two single rows a and b cannot both
     * pass, since each one's magnitude squared is part of the other's others:
     * M_b^2 < s (L - 1) M_a^2 and M_a^2 < s (L - 1) M_b^2 with
     * s (L - 1) <= 0.0235^2 x 55 < 1. The first row that passes is the one of
     * the lowest share. At most one row needs the exact sums, too: of two
     * single rows, the one whose magnitude is not the larger fails on the
     * bounds (imbe_tone_bounded()), by the exponent cutoff or, with x its x
     * and x' >= x >= 2^12 the other's, by o_lo >= x'^2 >= x^2 against
     * t_hi = (x + 1)^2 < 1.01 x^2 and c_t / c_o < 0.031 (test_p25_tones pins
     * it). So the sums are built where a row is left open, and not kept. */
    for (unsigned i = first; i < end; i++) {
        const struct imbe_tone_row* row = &imbe_tone_rows[i];
        if (!imbe_tone_row_fits(row, mp, b0, word)) {
            continue;
        }
        int64_t c_o, c_t;
        imbe_tone_coefficients(row->kind == IMBE_TONE_PROGRESS, row->l1, row->l2, mp->L, &c_o, &c_t);
        int passes = imbe_tone_bounded(mp, row->l1, row->l2, c_o, c_t);
        if (passes < 0) {
            struct imbe_exact all;
            imbe_tone_total(mp, &all);
            passes = imbe_tone_dominates(mp, &all, row->l1, row->l2, c_o, c_t);
        }
        if (passes) {
            return IMBE_TONE_FLAG | (b0 << 16) | (row->l2 << 8) | row->l1;
        }
    }
    return 0;
}

/*
 * mbe_decodeImbe4400Parms(), the pitch played for b0 chosen by `pitch`, on
 * bits an entry point has taken (mbe_take_bits()): its own validated copy, in
 * storage this decode does not write. It writes cur_mp between its reads, so
 * it is never handed a caller's buffer. cur_mp and prev_mp are not null.
 * Returns 0 for a decoded frame and 1 for a pitch code that gives no model,
 * never a status error: those are the entry point's.
 */
static int
imbe4400_decode_parms(const char bits[88], enum imbe_pitch pitch, mbe_parms* cur_mp, mbe_parms* prev_mp) {

    int b0;
    int L9;
    float Cik[7][11] = {{0.0f}}, Tl[57] = {0.0f}, Gm[7], Ri[7];
    char bb[58][12];

    /* Vl[0] holds a tone word only where this frame's decode recognises a
     * tone (below): 0 for every other frame it decodes, a special or invalid
     * frame included, whatever cur_mp held before (a status error of the
     * entry point is no frame and writes nothing). prev_mp's word is not
     * touched (the prediction writes only its taps there): the process
     * functions repeat from it, its word included. */
    cur_mp->Vl[0] = 0;

    if (imbe_decode_fundamental(bits, pitch, cur_mp, &b0, &L9) != 0) {
        return 1;
    }

    // read the bits into b0..bL+1
    imbe_read_bit_layout(bits, L9, bb);

    // Vl
    imbe_decode_voicing(cur_mp, b0, bb);

    imbe_decode_gains(bb, L9, Gm);

    // inverse DCT Gi to give Ri (also known as Ci,1) - using cached cosines
    imbe_compute_ri(Gm, Ri);

    // load b8..bL+1 into Ci,k
    imbe_decode_hoc_coefficients(bb, L9, Ri, Cik);

    // inverse DCT each Ci,k to give ci,j (Tl) - using cached cosines
    imbe_inverse_dct_tl(Cik, L9, Tl);

    // determine log2Ml by applying ci,j to previous log2Ml
    imbe_update_spectral_amplitudes(cur_mp, prev_mp, Tl, imbe_spectral_rho(cur_mp->L));

    /* A P25 tone sent as voice frames (ProVoice has no DVSI reference): the
     * synthesis plays its tone model (imbe4400_play_tone()). */
    cur_mp->Vl[0] = (pitch == IMBE_PITCH_DVSI) ? imbe_tone_word(cur_mp, b0) : 0;

    return 0;
}

/**
 * @brief Decode IMBE 4400 parameters from demodulated bitstream.
 *
 * The pitch stored is the one DVSI's P25 decoder plays for b0, eq 46's
 * fundamental cut to a grid of 2^-19 cycle per sample
 * (imbe_grid_fundamental()): this decoder has no frame context, so a P25
 * one. The ProVoice frame paths keep the nominal pitch. A frame that is a P25
 * tone sent as voice frames leaves its tone in the otherwise unused Vl[0]
 * (imbe_tone_word()); every other frame it decodes, special and invalid frames
 * included, leaves 0 there. A status error (MBE_STATUS_INVALID_ARGUMENT,
 * MBE_STATUS_INVALID_BITS) is no frame and writes nothing. The word of prev_mp
 * is not written (the prediction writes its taps, as before). The decoded
 * model is unchanged.
 * @param imbe_d  Demodulated IMBE parameter bits (88).
 * @param cur_mp  Output: current frame parameters.
 * @param prev_mp Input: previous frame parameters (for prediction).
 * @return 0 on voice; non-zero for special frames (implementation-specific).
 */
int
mbe_decodeImbe4400Parms(const char* imbe_d, mbe_parms* cur_mp, mbe_parms* prev_mp) {
    /* The caller's bits, taken once (mbe_take_bits()): imbe_d is not read after this. */
    char bits[88];
    int ret;

    if (!cur_mp || !prev_mp) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    ret = mbe_take_bits(imbe_d, bits, sizeof(bits));
    if (ret < 0) {
        return ret;
    }
    return imbe4400_decode_parms(bits, IMBE_PITCH_DVSI, cur_mp, prev_mp);
}

/**
 * @brief Demodulate interleaved IMBE 7200x4400 data in-place.
 * @param imbe Frame as 8x23 bitplanes (modified).
 */
int
mbe_demodulateImbe7200x4400Data(char imbe[8][23]) {

    int i, j, k;
    unsigned short pr[115];
    unsigned short foo;

    int ret = mbe_validate_bits((const char*)imbe, (size_t)8u * 23u);
    if (ret < 0) {
        return ret;
    }

    // create pseudo-random modulator
    foo = (unsigned short)mbe_bits_descending_to_int(imbe[0], 22, 11);
    pr[0] = (16 * foo);
    for (i = 1; i < 115; i++) {
        pr[i] = (173 * pr[i - 1]) + 13849 - (65536 * (((173 * pr[i - 1]) + 13849) / 65536));
    }
    for (i = 1; i < 115; i++) {
        pr[i] >>= 15; /* normalize to {0,1} cheaply */
    }

    // demodulate imbe with pr
    k = 1;
    for (i = 1; i < 4; i++) {
        for (j = 22; j >= 0; j--) {
            imbe[i][j] = imbe[i][j] ^ pr[k];
            k++;
        }
    }
    for (i = 4; i < 7; i++) {
        for (j = 14; j >= 0; j--) {
            imbe[i][j] = imbe[i][j] ^ pr[k];
            k++;
        }
    }
    return 0;
}

static void
mbe_demodulateImbe7200x4400DataSoft(mbe_soft_bit imbe[8][23]) {
    int i, j, k;
    unsigned short pr[115];
    unsigned short foo;

    foo = 0;
    for (i = 22; i >= 11; i--) {
        foo <<= 1;
        foo |= (unsigned short)(imbe[0][i].bit & 1u);
    }
    pr[0] = (unsigned short)(16 * foo);
    for (i = 1; i < 115; i++) {
        pr[i] = (unsigned short)((173 * pr[i - 1]) + 13849 - (65536 * (((173 * pr[i - 1]) + 13849) / 65536)));
    }
    for (i = 1; i < 115; i++) {
        pr[i] >>= 15;
    }

    k = 1;
    for (i = 1; i < 4; i++) {
        for (j = 22; j >= 0; j--) {
            imbe[i][j].bit = (uint8_t)((imbe[i][j].bit & 1u) ^ (uint8_t)pr[k]);
            k++;
        }
    }
    for (i = 4; i < 7; i++) {
        for (j = 14; j >= 0; j--) {
            imbe[i][j].bit = (uint8_t)((imbe[i][j].bit & 1u) ^ (uint8_t)pr[k]);
            k++;
        }
    }
}

int
mbe_decodeImbe7200x4400Frame(const char imbe_fr[8][23], char imbe_d[88], mbe_process_result* result) {
    char fr[8][23];
    int c0_errors;
    int protected_errors;
    int c4_errors = 0;
    int ret;

    if (result) {
        mbe_initProcessResult(result);
    }
    if (!imbe_d) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    ret = mbe_validate_bits((const char*)imbe_fr, (size_t)8u * 23u);
    if (ret < 0) {
        return ret;
    }

    memcpy(fr, imbe_fr, sizeof(fr));
    c0_errors = mbe_eccImbe7200x4400C0(fr);
    ret = mbe_demodulateImbe7200x4400Data(fr);
    if (ret < 0) {
        return ret;
    }
    protected_errors = mbe_eccImbe7200x4400DataInternal(fr, imbe_d, &c4_errors);

    if (result) {
        result->c0_errors = c0_errors;
        result->protected_errors = protected_errors;
        result->c4_errors = c4_errors;
        result->total_errors = c0_errors + protected_errors;
        result->flags = MBE_PROCESS_FLAG_C0_VALID | MBE_PROCESS_FLAG_C4_VALID;
    }
    return c0_errors + protected_errors;
}

int
mbe_decodeImbe7200x4400SoftFrame(const mbe_soft_bit imbe_fr[8][23], char imbe_d[88], mbe_process_result* result) {
    mbe_soft_bit fr[8][23];
    int c0_errors;
    int protected_errors;
    int c4_errors = 0;
    int ret;

    if (result) {
        mbe_initProcessResult(result);
    }
    if (!imbe_d) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    ret = mbe_validate_soft_bits((const mbe_soft_bit*)imbe_fr, (size_t)8u * 23u);
    if (ret < 0) {
        return ret;
    }

    memcpy(fr, imbe_fr, sizeof(fr));
    c0_errors = mbe_eccImbe7200x4400C0Soft(fr);
    mbe_demodulateImbe7200x4400DataSoft(fr);
    protected_errors = mbe_eccImbe7200x4400DataSoftInternal(fr, imbe_d, &c4_errors);

    if (result) {
        result->c0_errors = c0_errors;
        result->protected_errors = protected_errors;
        result->c4_errors = c4_errors;
        result->total_errors = c0_errors + protected_errors;
        result->flags = MBE_PROCESS_FLAG_SOFT_INPUT | MBE_PROCESS_FLAG_C0_VALID | MBE_PROCESS_FLAG_C4_VALID;
    }
    return c0_errors + protected_errors;
}

static int
imbe4400_prepare_process(mbe_process_result* result, const char imbe_d[88], char bits[88], mbe_parms* cur_mp,
                         const mbe_parms* prev_mp, const mbe_parms* prev_mp_enhanced, int* total_errors, int* c0_errors,
                         int* c0_errors_valid) {
    int c4_errors_valid;
    int ret;

    if (!cur_mp || !prev_mp || !prev_mp_enhanced || !total_errors || !c0_errors || !c0_errors_valid) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    ret = mbe_result_resolve_total_errors(result, total_errors);
    if (ret < 0) {
        return ret;
    }
    /* Before the first write to the result or the states: the path reads `bits` from here on. */
    ret = mbe_take_bits(imbe_d, bits, 88u);
    if (ret < 0) {
        return ret;
    }

    *c0_errors_valid = (result && ((result->flags & MBE_PROCESS_FLAG_C0_VALID) != 0u));
    c4_errors_valid = (result && ((result->flags & MBE_PROCESS_FLAG_C4_VALID) != 0u));
    *c0_errors = *c0_errors_valid ? result->c0_errors : 0;
    cur_mp->errorCount4 = c4_errors_valid ? result->c4_errors : 0;
    mbe_result_prepare_synthesis(result, *total_errors);

    cur_mp->mutingThreshold = MBE_MUTING_THRESHOLD_IMBE;
    cur_mp->errorCountTotal = *total_errors;
    /* Each product and the sum rounded by itself, so every build stores the
     * same rate and mutes on the same frames (mbe_math.h). */
    cur_mp->errorRate = mbe_round_to_float(mbe_separate_product(0.95f, prev_mp->errorRate)
                                           + mbe_separate_product(0.000365f, (float)*total_errors));
    return 0;
}

static int
imbe4400_repeat_required(int bad, int total_errors, int c0_errors, int c0_errors_valid, float repeat_threshold) {
    if (bad == 1) {
        return 1;
    }
    if (c0_errors_valid) {
        /* TIA-102.BABA 7.7 equations 97-98 repeat criteria when C0 errors are available from frame decode. */
        return ((c0_errors >= 2) && ((float)total_errors >= repeat_threshold));
    }

    /* Dataf callers pass parameter bits only (no C0 context); keep historical total-error fallback. */
    return (total_errors > 5);
}

static void
imbe4400_apply_repeat_decision(int repeat_required, mbe_process_result* result, mbe_parms* cur_mp,
                               const mbe_parms* prev_mp) {
    if (!repeat_required) {
        cur_mp->repeatCount = 0;
        return;
    }

    if (prev_mp->repeatCount > (MBE_MAX_FRAME_REPEATS - 1)) {
        /* Library repeat-headroom policy: reset to default model after prolonged repeats. */
        mbe_resetImbeModel(cur_mp);
    } else {
        /* Repeat the previous model; this frame's error accounting and noise state continue. */
        mbe_repeat_load_model(cur_mp, prev_mp);
        cur_mp->repeatCount = mbe_repeat_next_count(prev_mp->repeatCount);
    }
    mbe_result_set_flag(result, MBE_PROCESS_FLAG_REPEAT);
}

/* Whether the parameters come from a ProVoice (IMBE 7100x4400) frame. */
static int
imbe4400_is_provoice(const mbe_process_result* result) {
    return result && ((result->flags & MBE_PROCESS_FLAG_PROVOICE) != 0u);
}

/* P25 mutes with the TIA-102.BABA 7.8 noise; ProVoice, not a TIA-102 codec, keeps library comfort noise. */
static enum mbe_mute_noise
imbe4400_mute_noise(const mbe_process_result* result) {
    return imbe4400_is_provoice(result) ? MBE_MUTE_NOISE_COMFORT : MBE_MUTE_NOISE_SPEC;
}

/* The tone model's level: the tone harmonics' rms (decoded magnitudes) times
 * this, then times DVSI's synthesis table droop (imbe4400_play_tone(); a
 * call-progress tone's two levels take it too, imbe_progress_levels()). DVSI's
 * dual tones measure a median 2.0974 times that rms on the 3,574 steady DTMF
 * and KNOX frames (2.0975 with the 143 call-progress frames, read so before
 * those were known to play at levels of their own) and its single tones 2.114,
 * where this library renders a voiced
 * harmonic at 2.1308 times its magnitude; at
 * 0.988 the steady tone frames of knox_1..16 and dtone_1..16 play a median
 * 0.012 dB above DVSI's (0.9866 would be exact there) and those of the DTMF,
 * alert, alltone and call-progress vectors 0.022 dB (dual) and 0.031 dB
 * (single) below it. */
#define IMBE_TONE_LEVEL 0.988

/* The tone a frame's model carries (the word imbe_tone_word() left in Vl[0])
 * and its level, or 0; read before enhancement, on the decoded model (or the
 * repeated one, the decoded history). A word counts only if the decode's own
 * test, run again on the model it sits in, gives exactly that word: the model
 * at the pitch its code decodes to (w0 by its bits, L and K:
 * imbe_code_pitch()), and imbe_tone_word() on the model's voicing and decoded
 * magnitudes equal to the word. A decode's own word of one amplitude (DTMF,
 * KNOX, single) passes on its frame and on every repeat of it; a decode's own
 * call-progress word plays its tone only where the frame's stored magnitudes
 * lie inside the take test's range (imbe_progress_takes(): the two tone
 * magnitudes in [2^-20, 2^20], the others at most 2^20), and plays as the
 * speech it is outside it (three clean frames from an initialised state reach
 * the call-progress word of code 92's row, 0x015c0504, with magnitudes of
 * about 1.2e6 and 2.2e6, and play
 * as speech, as before call-progress rows existed: test_p25_tones,
 * test_decoded_progress_word_past_the_range); a caller's state can hold any
 * other word, and it plays as no tone. */
struct imbe_tone {
    int b0;
    int l1;
    int l2;
    float level1; /* the magnitudes imbe4400_play_tone() writes at l1 and l2 (imbe4400_take_tone(): */
    float level2; /* one amplitude times the droop, or a call-progress tone's own two) */
    int progress; /* a call-progress tone (IMBE_TONE_PROGRESS), which takes the quiet-frame gain */
};

/* sinc^2(pi l / 256), sinc(x) = sin(x) / x: the droop of DVSI's synthesis
 * table (US 8,200,497's K = 256 table read with linear interpolation) at
 * harmonic l. */
static double
imbe_tone_droop(int l) {
    const double x = M_PI * (double)l / 256.0;
    const double sinc = sin(x) / x;
    return sinc * sinc;
}

/* Whether the model is at the pitch, harmonic count and band count P25 pitch
 * code b0 decodes to (the pitch by its bits). */
static int
imbe_model_at_code(const mbe_parms* mp, int b0) {
    float w0;
    int L = 0, K = 0;
    if (imbe_code_pitch(b0, IMBE_PITCH_DVSI, &w0, &L, &K) != 0 || mp->L != L || mp->K != K) {
        return 0;
    }
    uint32_t want, have;
    memcpy(&want, &w0, sizeof(want));
    memcpy(&have, &mp->w0, sizeof(have));
    return want == have;
}

/* The kind of the rows tested at pitch code b0 (0..207, imbe_tone_row_tested())
 * with harmonics l1 and l2 (IMBE_TONE_EXACT or IMBE_TONE_PROGRESS), or -1 for
 * none. The rows a word can name are all of one kind (test_p25_tones pins
 * it), so the first one found decides. */
static int
imbe_tone_row_kind(int b0, int l1, int l2) {
    unsigned first, end;
    if (b0 < 0 || b0 > IMBE_TONE_CODES - 1 || !imbe_tone_scan(b0, &first, &end)) {
        return -1;
    }
    for (unsigned i = first; i < end; i++) {
        if (imbe_tone_row_tested(&imbe_tone_rows[i], b0) && imbe_tone_rows[i].l1 == l1 && imbe_tone_rows[i].l2 == l2) {
            return imbe_tone_rows[i].kind;
        }
    }
    return -1;
}

/*
 * A call-progress tone's two levels (DVSI's decoder plays each of its two
 * harmonics at an amplitude of its own: docs/dvsi-parity.md, "P25 tones sent
 * as voice frames"): the magnitude the spectral enhancement leaves at each
 * (mbe_spectralAmpEnhanceWithRm0() with P25's high-band gain, run on a copy of
 * the decoded model, the frame's own enhancement), a harmonic the frame decodes
 * as unvoiced taken across the unvoiced factor of the model's pitch into the
 * voiced domain (divided by MBE_UNVOICED_MAGNITUDE_FACTOR / sqrt(w0), the
 * float P25's rendering moves a band across when its 500 Hz columns turn it
 * voiced), then times IMBE_TONE_LEVEL and the harmonic's droop
 * sinc^2(pi l / 256), formed in double and rounded to float once. Measured on
 * DVSI's call-progress vectors: by the scoreboard's tone balance and level,
 * the decoded magnitudes (times the level and the droop) miss the balance
 * where the enhancement weights one of the two harmonics and not the other
 * (cp31: harmonic 7 of 52 weighted, 5 not), the enhanced magnitudes without
 * the level and the droop play loud where it weights neither (cp0, cp2), and
 * the enhancement run on the two harmonics alone misses cp31's level; by a fit
 * of the two components frame by frame, only the unvoiced factor brings cp1,
 * whose harmonic 6 lies in a band its word leaves unvoiced and which the
 * scoreboard's detector does not measure, to DVSI's balance and level. With
 * the quiet-frame gain the synthesis then applies (imbe4400_render()), what
 * this makes of DVSI's call-progress path, as far as its output shows it, is
 * the speech path's magnitudes at the two tone harmonics (the enhancement over
 * the whole spectrum, the unvoiced factor as the column reading takes it, the
 * quiet gain), every other harmonic and the noise silent, the pitch held at the
 * code's; how DVSI's decoder computes it is not known beyond that.
 */
static float
imbe_progress_level(const mbe_parms* mp, const mbe_parms* enhanced, float factor, int l) {
    const double across = imbe_band_voiced(mp, l) ? 1.0 : (double)factor;
    /* Formed and compared in at least binary64 precision (an x87 build compares
     * the product from the register, unrounded); within [2^-21.3, 2^21.9] for
     * every model imbe_progress_takes() passes (its derivation), checked against
     * [2^-30, 2^30] before the one cast all the same: the margins, 2^8.7 and
     * 2^8.2, are what the check rests on, not the precision. */
    const double level = IMBE_TONE_LEVEL * imbe_tone_droop(l) * ((double)enhanced->Ml[l] / across);
    return (level > 0x1p-30 && level < 0x1p30) ? mbe_round_to_float((float)level) : 0.0f;
}

static void
imbe_progress_levels(const mbe_parms* mp, struct imbe_tone* tone) {
    mbe_parms enhanced = *mp;
    (void)mbe_spectralAmpEnhanceWithRm0(&enhanced, MBE_HIGH_BAND_GAIN_IMBE);
    /* The model is at its code's pitch (imbe_model_at_code()): positive and normal. */
    const float factor = mbe_round_to_float(MBE_UNVOICED_MAGNITUDE_FACTOR / sqrtf(mp->w0));
    tone->level1 = imbe_progress_level(mp, &enhanced, factor, tone->l1);
    tone->level2 = imbe_progress_level(mp, &enhanced, factor, tone->l2);
}

/*
 * The stored range of a call-progress tone's two decoded magnitudes, by bit
 * pattern: [IMBE_PROGRESS_LO, IMBE_PROGRESS_HI] = [2^-20, 2^20]; every other
 * magnitude 1..L is +0 or positive, normal and at most 2^20. Derived from every
 * factor between a stored magnitude M and the level the synthesis renders, at
 * the call-progress rows' harmonics (4 to 7) and codes (the groups of 92, 143,
 * 186 and 189: 92..95, 140..143, 184..187, 188..191; f0 at most 121.7 Hz, so
 * the tone harmonics lie under 852 Hz):
 *  - the spectral enhancement (mbe_spectralAmpEnhanceWithRm0(), float or wide
 *    path alike): a weight W in [0.5, 1.2] (1 where 8 l <= L), then the energy
 *    scale gamma = sqrt(sum M^2 / sum (W M)^2) in [1 / 1.2, 2]; the high-band
 *    shelf (MBE_HIGH_BAND_GAIN_IMBE, 1.25892541f from 2500 Hz) does not reach
 *    the tone harmonics: E / M in [0.5 / 1.2, 1.2 x 2] = [0.4167, 2.4]. No sum
 *    or square of the enhancement overflows (56 (2^20)^2 is 2^45.8); a tiny
 *    other magnitude's square can underflow (FLT_MIN squared is 2^-252, raising
 *    FE_UNDERFLOW in the scalar path), which contributes nothing to the sums;
 *  - IMBE_TONE_LEVEL, 0.988, and the droop sinc^2(pi l / 256) in [0.99754,
 *    0.99920] for l 4 to 7;
 *  - across the unvoiced factor, a reciprocal 1 / (0.2046 / sqrt(w0)) of 1 for
 *    a harmonic the word voices and in [1.141, 1.511] for one it does not, at
 *    those codes;
 *  so a taken level lies in [0.4107 M, 3.5796 M], [3.92e-7, 3.75e6] (2^-21.3 to
 *  2^21.9: imbe_progress_level()'s check, [2^-30, 2^30], holds with 2^8.7 and
 *  2^8.2 to spare);
 *  - adaptive smoothing's scale: P25 renders under MBE_AMPLITUDE_LIMIT_NONE,
 *    whose ceiling is the 1e9 guard (MBE_AMPLITUDE_SAFETY_LIMIT) on the sum of
 *    the model's magnitudes, here the two levels, at most 7.6e6: not reached, a
 *    scale of 1;
 *  - the quiet-frame gain, in [1/4, 1].
 * A rendered call-progress level therefore lies in [9.8e-8, 3.75e6], about
 * 2^-23.3 to 2^21.9, positive and normal in every build, inside the
 * predicate's range for those levels, [2^-64, 2^30] (mbe_imbe4400_tone_model()),
 * by 2^40.7 and 2^8.2. The implication runs one way: every level the player
 * leaves lies in that range, but not every level in it can be played (the
 * range is wider than the derivation's on purpose, a margin, not a
 * description of what playback reaches). The frames of DVSI's vectors that play
 * call-progress tone models have tone magnitudes of 0.886 to 5924 and other
 * magnitudes of at most 3113 (506 frames).
 */
#define IMBE_PROGRESS_LO_BITS        UINT32_C(0x35800000) /* 2^-20 */
#define IMBE_PROGRESS_HI_BITS        UINT32_C(0x49800000) /* 2^20 */
/* The range of a played call-progress model's levels the predicate accepts. */
#define IMBE_PROGRESS_PLAYED_LO_BITS UINT32_C(0x1F800000) /* 2^-64 */
#define IMBE_PROGRESS_PLAYED_HI_BITS UINT32_C(0x4E800000) /* 2^30 */

/* Whether a magnitude's bit pattern lies in [lo, hi] (both positive normal
 * floats' patterns): a negative value, a NaN or an infinity does not. */
static int
imbe_bits_within(const float* x, uint32_t lo, uint32_t hi) {
    uint32_t bits;
    memcpy(&bits, x, sizeof(bits));
    return bits >= lo && bits <= hi;
}

/* Whether every log2Ml[1..L] is finite, by its bit pattern (a decode never
 * leaves another value there). */
static int
imbe_log2_finite(const mbe_parms* mp) {
    for (int l = 1; l <= mp->L; l++) {
        uint32_t bits;
        memcpy(&bits, &mp->log2Ml[l], sizeof(bits));
        if ((bits & UINT32_C(0x7FFFFFFF)) >= UINT32_C(0x7F800000)) {
            return 0;
        }
    }
    return 1;
}

/*
 * Whether a model whose word names call-progress harmonics l1 and l2 may play
 * as that tone, decided on its stored values only, by bit pattern, before any
 * arithmetic on them: the two tone magnitudes in [2^-20, 2^20], every other
 * magnitude 1..L +0 or positive, normal and at most 2^20 (the derivation
 * above), and the voicing of every harmonic 1..L 0 or 1 and its band's, as the
 * word reads the band (a decode's own model always is; the level calculation
 * reads a harmonic's voicing where the word reads it, imbe_band_voiced()).
 * log2Ml is checked for every row in imbe4400_take_tone().
 */
static int
imbe_progress_takes(const mbe_parms* mp, int l1, int l2) {
    for (int l = 1; l <= mp->L; l++) {
        const int tone = (l == l1) || (l == l2);
        uint32_t bits;
        memcpy(&bits, &mp->Ml[l], sizeof(bits));
        const int fits =
            tone ? imbe_bits_within(&mp->Ml[l], IMBE_PROGRESS_LO_BITS, IMBE_PROGRESS_HI_BITS)
                 : (bits == 0u || imbe_bits_within(&mp->Ml[l], UINT32_C(0x00800000), IMBE_PROGRESS_HI_BITS));
        const int voicing = mp->Vl[l];
        if (!fits || (voicing != 0 && voicing != 1) || (voicing != 0) != imbe_band_voiced(mp, l)) {
            return 0;
        }
    }
    return 1;
}

static int
imbe4400_take_tone(const mbe_parms* mp, struct imbe_tone* tone) {
    const int word = mp->Vl[0];
    if ((word & ~0x00FFFFFF) != IMBE_TONE_FLAG) {
        return 0;
    }
    const int b0 = (word >> 16) & 0xFF;
    unsigned first, end;
    /* A code whose group holds no row returns after one lookup, before any
     * pitch. */
    if (b0 > IMBE_TONE_CODES - 1 || !imbe_tone_scan(b0, &first, &end) || !imbe_model_at_code(mp, b0)
        || imbe_tone_word(mp, b0) != word) {
        return 0;
    }
    /* imbe_tone_word() gave this word: l1 and l2 are within L, their
     * magnitudes positive, finite and normal, and a row tested at the code
     * names them. */
    tone->b0 = b0;
    tone->l2 = (word >> 8) & 0xFF;
    tone->l1 = word & 0xFF;
    /* Every row: log2Ml finite, which the predicate requires (and the phase
     * source reads), by bit pattern. */
    if (!imbe_log2_finite(mp)) {
        return 0;
    }
    tone->progress = imbe_tone_row_kind(b0, tone->l1, tone->l2) == IMBE_TONE_PROGRESS;
    if (tone->progress) {
        /* Decided on the stored values (imbe_progress_takes()); the levels
         * then lie inside the derivation's range in every build. */
        if (!imbe_progress_takes(mp, tone->l1, tone->l2)) {
            return 0;
        }
        imbe_progress_levels(mp, tone);
    } else {
        const double p1 = (double)mp->Ml[tone->l1] * (double)mp->Ml[tone->l1];
        const double p2 = (double)mp->Ml[tone->l2] * (double)mp->Ml[tone->l2];
        const double amplitude = IMBE_TONE_LEVEL * sqrt((tone->l1 == tone->l2) ? p1 : 0.5 * (p1 + p2));
        tone->level1 = mbe_round_to_float((float)(amplitude * imbe_tone_droop(tone->l1)));
        tone->level2 = mbe_round_to_float((float)(amplitude * imbe_tone_droop(tone->l2)));
    }
    /* The two magnitudes the player writes, decided here once: the tone is
     * taken only if both are positive normal floats (a subnormal level is no
     * magnitude, and mbe_imbe4400_tone_model() would refuse the model), so
     * the model played and the model the predicate reads are one. A refused
     * tone plays as the decoded or repeated speech it is. */
    return imbe_positive_normal(&tone->level1) && imbe_positive_normal(&tone->level2);
}

/* The largest relative departure of a tone model's two levels from the ratio
 * imbe4400_play_tone() writes, droop(l2) / droop(l1): 2^-20. A played model
 * departs by at most about 1.2e-7 (two float roundings); the droops are
 * computed in double in both places, and any difference between the two
 * computations in a build (x87, fast-math) lies near 1e-16, far inside it. */
#define IMBE_TONE_RATIO_TOLERANCE 9.5367431640625e-07 /* 2^-20 */

/* Whether the two levels of a dual tone model stand in the ratio
 * imbe4400_play_tone() writes (IMBE_TONE_RATIO_TOLERANCE); a single tone has
 * one level. Both positive and normal here. */
static int
imbe_tone_levels(const mbe_parms* mp, int l1, int l2) {
    if (l1 == l2) {
        return 1;
    }
    const double m1 = (double)mp->Ml[l1], m2 = (double)mp->Ml[l2];
    const double d1 = imbe_tone_droop(l1), d2 = imbe_tone_droop(l2);
    return fabs((m2 * d1) - (m1 * d2)) <= IMBE_TONE_RATIO_TOLERANCE * m1 * d2;
}

/* Whether harmonics 1..L of a model are exactly a tone's structure: l1 and
 * l2 voiced at positive normal magnitudes, every other harmonic unvoiced at 0
 * by its bits (mbe_imbe4400_tone_model()). */
static int
imbe_tone_structure(const mbe_parms* mp, int l1, int l2) {
    for (int l = 1; l <= mp->L; l++) {
        const int tone = (l == l1) || (l == l2);
        uint32_t bits;
        memcpy(&bits, &mp->Ml[l], sizeof(bits));
        if (mp->Vl[l] != (tone ? 1 : 0) || (tone ? !imbe_positive_normal(&mp->Ml[l]) : (bits != 0u))) {
            return 0;
        }
    }
    return 1;
}

/*
 * Whether a model is a tone model as imbe4400_play_tone() leaves it
 * (mbe_p25_tone_model.h), for P25's rendering, which spares a tone model the
 * phase step and the column reading (mbe_subframe.c) and reads the previous
 * model from caller state. Each condition is one that function's frame meets
 * and that the decoder's own functions decide: the mark (only
 * imbe4400_play_tone() sets it, and the data path clears it elsewhere), the
 * word imbe4400_take_tone() found (its flag, a code with rows, the harmonics
 * of one of its rows), the model at that code's pitch, L and K
 * (imbe_model_at_code(): imbe_code_pitch(), the decode's own body, the pitch
 * by its bits), the voicing and magnitudes imbe4400_play_tone() writes (the
 * tone harmonics voiced at positive normal levels, two of them, for a row of
 * one amplitude, in the ratio of their droops within
 * IMBE_TONE_RATIO_TOLERANCE, every other harmonic 1..L unvoiced at 0 by its
 * bits), and log2Ml[1..L] finite. What the test does not constrain: the
 * common level of the two harmonics (any positive normal value plays as a
 * tone at that level; one past the renderer's magnitude limit is capped there
 * as any magnitude is), and for a call-progress row (IMBE_TONE_PROGRESS) the
 * ratio of its two levels (the player writes the two that the frame's decoded
 * magnitudes give, imbe_progress_levels(); each level must lie in [2^-64,
 * 2^30] by its bits, which every level a taken tone renders lies inside: the
 * implication runs from playback to acceptance only, and a pair in that range
 * the player cannot leave, {2^-64, 2^30} among them, passes all the same), the finite values of
 * log2Ml (the decoded frame's, which the phase source reads as for any
 * model), Vl and Ml above L, gamma, the pulse train and the rest of the
 * synthesis state. Those are state like any other: changing them changes the
 * next frame as it would after a played tone. imbe4400_take_tone() takes a
 * tone only where both levels the player will write are positive normal
 * floats, so every model the player marks passes this test. A model the adaptive smoothing of channel errors
 * has changed after the tone was played is no longer one, as before this
 * check. Not inlined, so that the readers in the synthesizer and any later
 * caller run one body.
 */
MBE_NOINLINE int
mbe_imbe4400_tone_model(const mbe_parms* mp) {
    if (mbe_frame_mark(mp) != MBE_FRAME_MARK_TONE) {
        return 0;
    }
    const int word = mp->Vl[0];
    if ((word & ~0x00FFFFFF) != IMBE_TONE_FLAG) {
        return 0;
    }
    const int b0 = (word >> 16) & 0xFF, l2 = (word >> 8) & 0xFF, l1 = word & 0xFF;
    const int kind = imbe_tone_row_kind(b0, l1, l2);
    if (kind < 0 || !imbe_model_at_code(mp, b0)) {
        return 0;
    }
    /* imbe_model_at_code() has put L in 9..56; a row's harmonics lie within
     * its code's L, and are checked here again where Vl and Ml are indexed. */
    if (l1 < 1 || l1 > l2 || l2 > mp->L) {
        return 0;
    }
    /* A call-progress tone's two levels are its own (imbe_progress_levels()):
     * free in their ratio, each in [2^-64, 2^30] by its bits, a range the
     * rendered levels of every call-progress tone the decoder takes lie inside
     * with 2^40.7 and 2^8.2 to spare (the derivation at IMBE_PROGRESS_LO_BITS:
     * their sum is at most 7.6e6, under the 1e9 guard). Not every pair in the
     * range can be played: the test accepts what playback leaves, not only
     * that. */
    const int levels =
        (kind == IMBE_TONE_PROGRESS)
            ? imbe_bits_within(&mp->Ml[l1], IMBE_PROGRESS_PLAYED_LO_BITS, IMBE_PROGRESS_PLAYED_HI_BITS)
                  && imbe_bits_within(&mp->Ml[l2], IMBE_PROGRESS_PLAYED_LO_BITS, IMBE_PROGRESS_PLAYED_HI_BITS)
            : imbe_tone_levels(mp, l1, l2);
    return imbe_tone_structure(mp, l1, l2) && levels && imbe_log2_finite(mp);
}

/*
 * The model DVSI's decoder plays for a P25 tone sent as voice frames (measured
 * on its decodes of the steady frames of the DTMF and KNOX tones, 3,574, and of
 * the single tones): its pitch is eq 46's fundamental cut to a grid of 2^-19 cycle per
 * sample, floor(2^21 / (2 b0 + 79)) / 2^19, which is the pitch of its code
 * (imbe_grid_fundamental(), for speech as for tones; imbe4400_take_tone() has
 * found the model at that pitch by its bits, so it is kept); the tone's harmonics are
 * voiced at one amplitude, the rms of their decoded magnitudes times
 * IMBE_TONE_LEVEL, times sinc^2(pi l / 256), but for a call-progress tone, whose
 * two keep levels of their own (imbe_progress_levels()) (on DVSI's P25 decodes the upper
 * component over the lower is a median 0.9999 of the droop's ratio; the bound
 * of 0.0004 is the rate-33 and D-STAR measurement, docs/dvsi-parity.md); and every other
 * harmonic is unvoiced at 0, the library's choice, as TIA-102.BABA-1 clause 8
 * builds a tone's voice parameters (the measurement bounds them: two components
 * leave 0.0009 of the frame, so the others are at least 27 dB down; the patent
 * says 20 dB is typical). L, K and log2Ml stay the decoded frame's: the voiced
 * phases are regenerated from them (on DVSI's tone frames the frame-to-frame
 * phase error's standard deviation has a median of 0.0009 cycle over 64
 * components, around mean offsets of up to 0.07 cycle). Only this function marks a frame MBE_FRAME_MARK_TONE
 * (imbe4400_synthesize_frame() clears the mark on any other), and the mark
 * makes the synthesizer take the frame's own model at mid-frame
 * (with its own phases: on the steady frames of DVSI's knox_1..16 and
 * dtone_1..16 they follow DVSI's waveform at a median correlation of 0.9924,
 * those from the mean of the two frames' log2Ml at 0.9903). Unlike an AMBE
 * tone frame, such a frame runs DVSI's noise generator on as any voice frame
 * does: the unvoiced frames two and three after a tone run of dtmf and
 * alltone follow DVSI's waveform at a median correlation of 0.80 and 0.99
 * (154 and 7 frames) so, and at -0.01 and -0.10 with the generator held.
 */
static void
imbe4400_play_tone(mbe_parms* mp, const struct imbe_tone* tone) {
    for (int l = 1; l <= mp->L; l++) {
        const int sounds = (l == tone->l1) || (l == tone->l2);
        mp->Vl[l] = sounds ? 1 : 0;
        mp->Ml[l] = sounds ? ((l == tone->l1) ? tone->level1 : tone->level2) : 0.0f;
    }
    mbe_set_frame_mark(mp, MBE_FRAME_MARK_TONE);
}

/* Whether a model has a voiced band; none for a harmonic count outside 1..56. */
static int
imbe_has_voiced_band(const mbe_parms* mp) {
    if (!mbe_harmonic_count_is_valid(mp->L)) {
        return 0;
    }
    for (int l = 1; l <= mp->L; l++) {
        if (mp->Vl[l] == 1) {
            return 1;
        }
    }
    return 0;
}

/*
 * P25's quiet frames (docs/dvsi-parity.md, "P25: quiet frames"). On DVSI's
 * decodes of its own test vectors (the steady frames compared there, chiefly
 * those of two near-silent recordings), DVSI's P25 decoder plays a frame whose
 * decoded magnitudes are low lower still, by a gain that follows the mean x of
 * the frame's decoded log2 magnitudes. On those quiet frames DVSI's samples are
 * round(g v), not trunc(g v), v this library's sample before the conversion:
 * pooled per 0.05 bin of the decoded mean, the steps of |d| lie at 0.5/g,
 * 1.5/g, 2.5/g with one g per bin. Read through that rounding, the gain is 1/4
 * at the lowest means and rises to about 1 at the knee. The library plays g = 2^clamp(K (x - X0), FLOOR, 0):
 * K and X0 a fit by level (per 0.05 bin of x, the one gain that brings
 * round(g v) nearest DVSI's samples over all the bin's steady frames with no
 * voiced band, normalised by the same gain above the knee), FLOOR -2, a gain of
 * 1/4, taken so because the data are flat there at 0.244 to 0.250, not
 * because a document says so. What DVSI's decoder computes is not known.
 */
#define IMBE_QUIET_SLOPE     1.84    /* K: log2 g per unit of the mean log2 magnitude under the knee */
#define IMBE_QUIET_KNEE      (-1.73) /* X0: the mean log2 magnitude under which the gain falls */
#define IMBE_QUIET_FLOOR     (-2.00) /* FLOOR: log2 of the lowest gain, 1/4 */
/* The largest |log2Ml| the gain reads, 2^20 as a float bit pattern without its sign. */
#define IMBE_QUIET_LOG_BOUND UINT32_C(0x49800000)

/*
 * The quiet-frame gain of a model, read from its decoded log2 magnitudes
 * (log2Ml[1..L], which no rendering step writes): x their mean and g
 * 2^clamp(K (x - X0), FLOOR, 0). Returns 1 and stores g where x < X0 (then
 * g < 1); returns 0 and stores 1 where the model takes no gain: x at or above
 * the knee X0, a harmonic count outside 1..56, or a log2 magnitude in 1..L
 * whose magnitude exceeds 2^20 (IMBE_QUIET_LOG_BOUND: a NaN or an infinity
 * among them; read on its bit pattern, so that fast-math cannot fold the test).
 * The bound is the one the encoders put on the same field (a decode stays
 * within a few tens); it removes the inputs on which builds differ materially:
 * with every term within 2^20, each stored step's error is under 2^-26 in
 * every build, where a caller's history such as {2^58, 32 + 2^-12, -2^58, -23,
 * 0, ...} summed to 41 in binary64 and to -23 under x87. The slots past L are
 * not read.
 *
 * Each step is one binary64 operation whose result is stored (a volatile
 * double), so that no compiler reorders it (fast-math: Clang's LTO builds
 * otherwise multiplied the sum by K before dividing by L) and no extended
 * register carries it (x87: 32-bit Release otherwise kept the running sum in
 * an 80-bit register): the sum accumulated in order, harmonic 1 to L; the
 * mean, one division; the knee decided on the mean itself; the exponent
 * K (mean - X0), clamped before exp2(), so that no input reaches an underflow
 * or a NaN there. What is guaranteed: on SSE and the other IEEE targets this
 * is binary64 arithmetic exactly, so the IEEE builds give the same gain and
 * the same products given the same libm. Under x87 each operation is computed
 * in extended precision and rounded again to binary64 on its store, which can
 * leave a stored double one place off (double rounding: the extended result
 * rounded to a midpoint and the store rounding it away from the binary64
 * result), on decoded input too (DVSI's `dtmf`, frame 3185: gains
 * 0x1.32d283f8e55f5p-2 and ...f6p-2); a rendered magnitude then moves by one
 * float step only where its product lies at a float's rounding edge. The gain
 * itself is the platform's exp2(): the floor's 1/4 is exact in every libm;
 * between the knees the golden hashes pin glibc's (2.39 and 2.44 agree on the
 * hashed sequences).
 */
int
mbe_imbe4400_quiet_gain(const mbe_parms* mp, double* gain) {
    *gain = 1.0;
    if (mp == NULL || !mbe_harmonic_count_is_valid(mp->L)) {
        return 0;
    }
    volatile double sum = 0.0;
    for (int l = 1; l <= mp->L; l++) {
        uint32_t bits;
        memcpy(&bits, &mp->log2Ml[l], sizeof(bits));
        if ((bits & UINT32_C(0x7FFFFFFF)) > IMBE_QUIET_LOG_BOUND) {
            return 0;
        }
        sum = sum + (double)mp->log2Ml[l];
    }
    volatile double mean = sum / (double)mp->L;
    if (!(mean < IMBE_QUIET_KNEE)) {
        return 0;
    }
    volatile double below = mean - IMBE_QUIET_KNEE;
    volatile double exponent = IMBE_QUIET_SLOPE * below;
    const double clamped = (exponent < IMBE_QUIET_FLOOR) ? IMBE_QUIET_FLOOR : exponent;
    volatile double g = exp2(clamped);
    *gain = g;
    return 1;
}

/*
 * The frame's synthesis, as DVSI's P25 decoder without eq 116's scaling, with
 * P25's quiet-frame gain where quiet_allowed (not on a tone model of one
 * amplitude, whose level is its own rule, nor in ProVoice; a call-progress tone
 * model takes it as speech does: on the steady call-progress frames of DVSI's
 * tone vectors whose decoded mean lies under the knee, DVSI's decode plays a
 * median 7.6 dB under the library's without the gain and 0.3 dB over it with
 * it, following the law bin by bin, while the one-amplitude tone models under
 * the knee play at DVSI's level without it; docs/dvsi-parity.md, "P25 tones
 * sent as voice frames"): read from the decoded log2 magnitudes of
 * the model the frame plays (neither the enhancement nor the tone model writes
 * log2Ml) and applied once, inside the synthesis, to the magnitudes adaptive
 * smoothing leaves. It is never stored where a model is decoded or repeated
 * from: prev_mp, the prediction history and the repeat source, is committed
 * as decoded before the enhancement, so a lost frame's repeat, which loads
 * it, plays the repeated frame's magnitudes at that frame's gain, applied once
 * (the repeat limit's reset model has log2Ml 0: no gain).
 * A tone model is what imbe4400_take_tone() takes (quiet_allowed is false
 * exactly then, for a tone of one amplitude; a call-progress tone model takes
 * the gain): a tone it refuses plays as speech and takes the gain as speech. The
 * gain multiplies the
 * model's magnitudes before P25's rendering reads its own models by the 500
 * Hz columns (mbe_subframe.c, p25_column_voicing()), so a band whose voicing
 * the columns turn moves its scaled magnitude across the unvoiced factor;
 * the phases come from log2Ml (p25_phase_log2_inputs()), which the gain does
 * not touch.
 */
static void
imbe4400_render(float* aout_buf, mbe_parms* cur_mp, mbe_parms* prev_mp_enhanced, float pre_enh_rm0,
                enum mbe_mute_noise mute_noise, enum mbe_voiced_synthesis rendering, int quiet_allowed) {
    double quiet_gain = 1.0;
    /* P25 clips at int16 full scale, as DVSI's P25 decoder does (docs/dvsi-parity.md, "16-bit output");
     * ProVoice, with no DVSI material, keeps the library's headroom. */
    const enum mbe_output_limit output =
        (rendering == MBE_VOICED_SYNTHESIS_DVSI_PROVOICE) ? MBE_OUTPUT_LIMITED : MBE_OUTPUT_LIMITED_FULL_SCALE;
    if (quiet_allowed && mbe_imbe4400_quiet_gain(cur_mp, &quiet_gain)) {
        mbe_synthesizeSpeechScaledf(aout_buf, cur_mp, prev_mp_enhanced, pre_enh_rm0, quiet_gain, mute_noise, rendering,
                                    MBE_AMPLITUDE_LIMIT_NONE, output);
    } else {
        mbe_synthesizeSpeechWithPreEnhRm0Startf(aout_buf, cur_mp, prev_mp_enhanced, pre_enh_rm0, mute_noise, rendering,
                                                MBE_AMPLITUDE_LIMIT_NONE, MBE_SYNTHESIS_CONTINUES, output);
    }
}

static void
imbe4400_synthesize_frame(float* aout_buf, mbe_process_result* result, enum mbe_mute_noise mute_noise,
                          mbe_parms* cur_mp, mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced) {
    int frame_muted = mbe_isMaxFrameRepeat(cur_mp) || mbe_requiresMuting(cur_mp);
    /* Read only behind plays_tone: when imbe4400_take_tone() returns 1 it has
     * written every field read here (a tone it refuses may have written some,
     * and none of them is read). Initialised for MSVC, whose C4701 does not
     * follow the flag. */
    struct imbe_tone tone = {0};

    /* Only imbe4400_play_tone() marks a frame MBE_FRAME_MARK_TONE, on the
     * frame it plays: the decoders never do, and the history never holds the
     * mark, so one here came from a caller's state and is not the frame's. It
     * gives way to the mark a decode leaves a model with a voiced band
     * (MBE_FRAME_MARK_ONSET_COLUMNS, imbe_decode_voicing()), or to none; the
     * model rendered is marked again after smoothing, by its own voicing
     * (MBE_VOICED_SYNTHESIS_DVSI_IMBE, mbe_synthesize_subframes()). A decoded
     * mark the caller's state overwrote (MBE_FRAME_MARK_PITCH_ABSENT on a frame
     * with no voiced band) is not recovered.
     * ProVoice keeps no tone word either: Vl[0] reads 0 after its frames, so
     * a P25 repeat after a ProVoice frame (a state moved between the two
     * entry points, outside the stream contract) plays the repeated model as
     * speech. */
    if (mbe_frame_mark(cur_mp) == MBE_FRAME_MARK_TONE) {
        mbe_set_frame_mark(cur_mp, imbe_has_voiced_band(cur_mp) ? MBE_FRAME_MARK_ONSET_COLUMNS : MBE_FRAME_MARK_NONE);
    }
    if (imbe4400_is_provoice(result)) {
        cur_mp->Vl[0] = 0;
    }
    mbe_moveMbeParms(cur_mp, prev_mp);
    /* The prediction history (prev_mp) keeps the decoded frame; a tone frame's
     * synthesis model is the tone model, from its decoded magnitudes. */
    const int plays_tone = !imbe4400_is_provoice(result) && imbe4400_take_tone(cur_mp, &tone);
    float pre_enh_rm0 = mbe_spectralAmpEnhanceWithRm0(cur_mp, MBE_HIGH_BAND_GAIN_IMBE);
    if (plays_tone) {
        imbe4400_play_tone(cur_mp, &tone);
    }
    /* As DVSI's P25 decoder, without eq 116's scaling; ProVoice, which plays
     * through the same path, likewise, in its own rendering: the IMBE
     * rendering without the pulsed state and without the four rules of DVSI's
     * P25 decoder (the grid pitch, the floored mid-frame quadratic and train,
     * the phase step, the own models by columns), which are P25's alone (no
     * DVSI ProVoice material shows any of them). */
    const enum mbe_voiced_synthesis rendering =
        imbe4400_is_provoice(result) ? MBE_VOICED_SYNTHESIS_DVSI_PROVOICE : MBE_VOICED_SYNTHESIS_DVSI_IMBE;
    /* P25's quiet-frame gain on speech and on a call-progress tone model, not
     * on a tone model of one amplitude (DTMF, KNOX, single tones), nor in
     * ProVoice. */
    imbe4400_render(aout_buf, cur_mp, prev_mp_enhanced, pre_enh_rm0, mute_noise, rendering,
                    (!plays_tone || tone.progress) && !imbe4400_is_provoice(result));

    /* The tone mark stands only on a model the decoder's own test accepts,
     * whatever adaptive smoothing and the quiet-frame gain did to it: for every
     * row. No input is known to make it act: a taken call-progress tone's
     * levels lie inside the predicate's range (the derivation at
     * IMBE_PROGRESS_LO_BITS), and a one-amplitude tone's two levels are scaled,
     * if at all, by one float factor (smoothing's, when their sum passes the
     * 1e9 guard, which a rendered sum can exceed by a rounding: 1,000,000,032
     * seen), which keeps their ratio within the 2^-20 the test allows (1.6e-7
     * seen). It is the guarantee, in one place, that the mark and the
     * predicate cannot disagree whatever a later change does; the mutation
     * that removes it survives every test for that reason. A model it clears
     * is no tone model for the frame after either. */
    if (mbe_frame_mark(cur_mp) == MBE_FRAME_MARK_TONE && !mbe_imbe4400_tone_model(cur_mp)) {
        mbe_set_frame_mark(cur_mp, imbe_has_voiced_band(cur_mp) ? MBE_FRAME_MARK_ONSET_COLUMNS : MBE_FRAME_MARK_NONE);
    }

    if (frame_muted) {
        mbe_result_set_flag(result, MBE_PROCESS_FLAG_MUTE);
    }

    mbe_moveMbeParms(cur_mp, prev_mp_enhanced);
}

int
mbe_processImbe4400Dataf_internal(float* aout_buf, mbe_process_result* result, const char imbe_d[88], mbe_parms* cur_mp,
                                  mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced) {
    int bad;
    int repeat_required;
    float repeat_threshold;
    int total_errors;
    int c0_errors;
    int c0_errors_valid;
    int ret;

    if (!aout_buf || !cur_mp || !prev_mp || !prev_mp_enhanced) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    /* The caller's bits, taken once (mbe_take_bits()): imbe_d is not read after this. */
    char bits[88];
    ret = imbe4400_prepare_process(result, imbe_d, bits, cur_mp, prev_mp, prev_mp_enhanced, &total_errors, &c0_errors,
                                   &c0_errors_valid);
    if (ret < 0) {
        return ret;
    }

    /* P25 plays DVSI's pitch for b0; ProVoice, with no DVSI reference, the nominal one. */
    bad = imbe4400_decode_parms(bits, imbe4400_is_provoice(result) ? IMBE_PITCH_NOMINAL : IMBE_PITCH_DVSI, cur_mp,
                                prev_mp);
    /* Rounded as the rate is, so every build repeats the same frames. */
    repeat_threshold = mbe_round_to_float(10.0f + mbe_separate_product(40.0f, cur_mp->errorRate));
    repeat_required = imbe4400_repeat_required(bad, total_errors, c0_errors, c0_errors_valid, repeat_threshold);

    imbe4400_apply_repeat_decision(repeat_required, result, cur_mp, prev_mp);
    imbe4400_synthesize_frame(aout_buf, result, imbe4400_mute_noise(result), cur_mp, prev_mp, prev_mp_enhanced);
    /* After the frame's last copy into the last synthesized frame: a rate-33
     * filter tuple left there is no part of this stream. */
    mbe_ambe2450_highpass_forget(prev_mp_enhanced);
    return result ? result->total_errors : total_errors;
}

/**
 * @brief Process IMBE 4400 parameters into 160 float samples at 8 kHz.
 * @param aout_buf Output buffer of 160 float samples.
 * @param result   Optional in/out status context.
 * @param imbe_d   Demodulated parameter bits (88).
 * @param cur_mp   In/out: current frame parameters (may be enhanced).
 * @param prev_mp  In/out: previous frame parameters.
 * @param prev_mp_enhanced In/out: enhanced previous parameters for continuity.
 */
int
mbe_processImbe4400Dataf(float* aout_buf, mbe_process_result* result, const char imbe_d[88], mbe_parms* cur_mp,
                         mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced) {
    mbe_process_result local_result;

    if (!result) {
        mbe_initProcessResult(&local_result);
        result = &local_result;
    }
    return mbe_processImbe4400Dataf_internal(aout_buf, result, imbe_d, cur_mp, prev_mp, prev_mp_enhanced);
}

/* P25's 16-bit samples round to nearest (halves away from zero, as D-STAR's
 * and rate 33's) at every level: rounding is identified on DVSI's quiet P25
 * frames and favoured above them, not established above an rms of about 50
 * (docs/dvsi-parity.md, "16-bit output"). ProVoice, with no DVSI material, keeps truncating, as do its own
 * frame entry points (imbe7100x4400.c) and the public mbe_floattoshort(). */
static void
imbe4400_to_short(const mbe_process_result* result, const float float_buf[160], short aout_buf[160]) {
    if (imbe4400_is_provoice(result)) {
        mbe_floattoshort(float_buf, aout_buf);
    } else {
        mbe_floattoshort_nearest(float_buf, aout_buf);
    }
}

int
mbe_processImbe4400Data(short* aout_buf, mbe_process_result* result, const char imbe_d[88], mbe_parms* cur_mp,
                        mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced) {
    float float_buf[160];
    int ret;
    if (!aout_buf) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    ret = mbe_processImbe4400Dataf(float_buf, result, imbe_d, cur_mp, prev_mp, prev_mp_enhanced);
    if (ret < 0) {
        return ret;
    }
    imbe4400_to_short(result, float_buf, aout_buf);
    return ret;
}

/**
 * @brief Process a complete IMBE 7200x4400 frame into float PCM.
 * @param aout_buf Output buffer of 160 float samples.
 * @param result   Optional output status populated by decode and synthesis.
 * @param imbe_fr  Input frame as 8x23 bitplanes.
 * @param imbe_d   Scratch/output parameter bits (88).
 * @param cur_mp,prev_mp,prev_mp_enhanced Parameter state as per Dataf variant.
 */
int
mbe_processImbe7200x4400Framef(float* aout_buf, mbe_process_result* result, const char imbe_fr[8][23], char imbe_d[88],
                               mbe_parms* cur_mp, mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced) {
    mbe_process_result local_result;
    int ret;
    if (!result) {
        result = &local_result;
    }
    ret = mbe_decodeImbe7200x4400Frame(imbe_fr, imbe_d, result);
    if (ret < 0) {
        return ret;
    }
    return mbe_processImbe4400Dataf(aout_buf, result, imbe_d, cur_mp, prev_mp, prev_mp_enhanced);
}

int
mbe_processImbe7200x4400SoftFramef(float* aout_buf, mbe_process_result* result, const mbe_soft_bit imbe_fr[8][23],
                                   char imbe_d[88], mbe_parms* cur_mp, mbe_parms* prev_mp,
                                   mbe_parms* prev_mp_enhanced) {
    mbe_process_result local_result;
    int ret;
    if (!result) {
        result = &local_result;
    }
    ret = mbe_decodeImbe7200x4400SoftFrame(imbe_fr, imbe_d, result);
    if (ret < 0) {
        return ret;
    }
    return mbe_processImbe4400Dataf(aout_buf, result, imbe_d, cur_mp, prev_mp, prev_mp_enhanced);
}

int
mbe_processImbe7200x4400SoftFrame(short* aout_buf, mbe_process_result* result, const mbe_soft_bit imbe_fr[8][23],
                                  char imbe_d[88], mbe_parms* cur_mp, mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced) {
    float float_buf[160];
    int ret;
    if (!aout_buf) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    ret = mbe_processImbe7200x4400SoftFramef(float_buf, result, imbe_fr, imbe_d, cur_mp, prev_mp, prev_mp_enhanced);
    if (ret < 0) {
        return ret;
    }
    mbe_floattoshort_nearest(float_buf, aout_buf);
    return ret;
}

/**
 * @brief Process a complete IMBE 7200x4400 frame into 16-bit PCM.
 * @see mbe_processImbe7200x4400Framef for details.
 */
int
mbe_processImbe7200x4400Frame(short* aout_buf, mbe_process_result* result, const char imbe_fr[8][23], char imbe_d[88],
                              mbe_parms* cur_mp, mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced) {

    float float_buf[160];
    int ret;
    if (!aout_buf) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    ret = mbe_processImbe7200x4400Framef(float_buf, result, imbe_fr, imbe_d, cur_mp, prev_mp, prev_mp_enhanced);
    if (ret < 0) {
        return ret;
    }
    mbe_floattoshort_nearest(float_buf, aout_buf);
    return ret;
}
