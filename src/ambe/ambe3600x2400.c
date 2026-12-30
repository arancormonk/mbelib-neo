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
 * @brief AMBE 3600x2400 parameter decode, ECC, and synthesis hooks.
 */

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "ambe3600x2400_const.h"
#include "ambe3600x2400_internal.h"
#include "ambe_common.h"
#include "mbe_adaptive.h"
#include "mbe_compiler.h"
#include "mbe_math.h"
#include "mbe_pcm_convert.h"
#include "mbe_pulsed.h"
#include "mbe_repeat.h"
#include "mbe_result.h"
#include "mbe_subframe.h"
#include "mbe_tone.h"
#include "mbe_unvoiced_fft.h"
#include "mbe_validation.h"
#include "mbelib-neo/mbelib.h"

/**
 * @brief Thread-local cache for AMBE DCT cosine coefficients.
 *
 * Pre-computes the cosine terms used in the Ri inverse DCT and per-block
 * inverse DCT loops to eliminate repeated cosf() calls per frame.
 *
 * Ri DCT: cosf(M_PI * (m-1) * (i-0.5) / 8) for m=1..8, i=1..8
 * Per-block IDCT: cosf(M_PI * (k-1) * (j-0.5) / ji) for ji=1..17, j=1..ji, k=1..ji
 */
static MBE_THREAD_LOCAL struct ambe_dct_cache ambe_cache = {0};

/**
 * @brief Initialize or return the thread-local AMBE DCT cache.
 *
 * Fills the cosine tables on first use. Because the cache is thread-local,
 * no locking is required.
 *
 * @return Pointer to the initialized cache.
 */
const struct ambe_dct_cache*
mbe_ambe2400_get_dct_cache(void) {
    if (ambe_cache.inited) {
        return &ambe_cache;
    }

    /* Fill Ri DCT cosine table: cosf(M_PI * (m-1) * (i-0.5) / 8) */
    for (int m = 1; m <= 8; m++) {
        for (int i = 1; i <= 8; i++) {
            ambe_cache.ri_cos[m][i] = cosf((M_PI * (float)(m - 1) * ((float)i - 0.5f)) / 8.0f);
        }
    }

    /* Fill per-block IDCT cosine table: cosf(M_PI * (k-1) * (j-0.5) / ji) */
    for (int ji = 1; ji <= 17; ji++) {
        for (int j = 1; j <= ji; j++) {
            for (int k = 1; k <= ji; k++) {
                ambe_cache.idct_cos[ji][j][k] = cosf((M_PI * (float)(k - 1) * ((float)j - 0.5f)) / (float)ji);
            }
        }
    }

    ambe_cache.inited = 1;
    return &ambe_cache;
}

/**
 * @brief Print AMBE 2400 parameter bits to stderr (debug aid).
 * @param ambe_d AMBE parameter bits (49).
 */
void
mbe_dumpAmbe2400Data(const char* ambe_d) {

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
 * @brief Print raw AMBE 3600x2400 frame bitplanes to stderr.
 * @param ambe_fr Frame as 4x24 bitplanes.
 */
void
mbe_dumpAmbe3600x2400Frame(const char ambe_fr[4][24]) {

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
 * @brief Apply ECC to AMBE 3600x2400 C0 and update in-place.
 * @param ambe_fr Frame as 4x24 bitplanes.
 * @return Bit errors corrected or detected in C0, parity bits included, as
 *         mbe_decodeAmbe3600x2400Frame() counts them: 0..3, or 4 when the
 *         extended parity reveals an uncorrectable pattern.
 */
int
mbe_eccAmbe3600x2400C0(char ambe_fr[4][24]) {
    int ret = mbe_validate_bits((const char*)ambe_fr, (size_t)4u * 24u);
    if (ret < 0) {
        return ret;
    }
    return mbe_eccAmbe3600C0Counted_common(ambe_fr);
}

/**
 * @brief Apply ECC to AMBE 3600x2400 data and pack parameter bits.
 * @param ambe_fr Frame as 4x24 bitplanes.
 * @param ambe_d  Output parameter bits (49).
 * @return Bit errors corrected in C1, parity bits included, as
 *         mbe_decodeAmbe3600x2400Frame() counts them.
 */
int
mbe_eccAmbe3600x2400Data(char ambe_fr[4][24], char* ambe_d) {
    if (!ambe_d) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    int ret = mbe_validate_bits((const char*)ambe_fr, (size_t)4u * 24u);
    if (ret < 0) {
        return ret;
    }
    return mbe_eccAmbe3600DataCounted_common(ambe_fr, ambe_d);
}

static int
ambe2400_decode_b0(const char* ambe_d) {
    int b0 = 0;
    b0 |= ambe_d[0] << 6;
    b0 |= ambe_d[1] << 5;
    b0 |= ambe_d[2] << 4;
    b0 |= ambe_d[3] << 3;
    b0 |= ambe_d[4] << 2;
    b0 |= ambe_d[5] << 1;
    b0 |= ambe_d[48];
    return b0;
}

/*
 * b0 125..127: a tone index or MBE_AMBE2400_FRAME_LOST (see
 * ambe3600x2400_internal.h); 0 for voice. A b0 126 tone frame plays at any
 * volume, 0 included; b0 120..123 are voice, and b0 124 (the null frame among
 * them) is a silence frame decoded as voice (ambe2400_setup_voice_model()).
 */
static int
ambe2400_special_frame(const char* ambe_d, int b0) {
    if (b0 < 125) {
        return 0;
    }
    if (b0 == 126) {
        int tone_index = mbe_ambe2400_tone_index(ambe_d);
        float freq1, freq2;
        return mbe_tone_lookup_dstar_freqs(tone_index, &freq1, &freq2) ? tone_index : MBE_AMBE2400_FRAME_LOST;
    }
    return MBE_AMBE2400_FRAME_LOST;
}

/*
 * The fundamental each voice pitch code plays (docs/dvsi-parity.md, "D-STAR
 * pitch"), in steps of 2^-19 cycle per sample, 0 for a code with no entry:
 * the pitch the decoder stores, the law (mbe_ambe2400_f0()) staying each
 * code's nominal pitch, which the harmonic count, the decoded voicing and the
 * encoder read. The comments' letters say what evidence stands behind each
 * value: A, a run reading (DVSI's mean fundamental over runs of 20 or more
 * frames of the one code in DVSI's pulse-train vectors, from the slope of its
 * train's delay against the library's: within 0.052 step of the entry, code
 * 57 reading 11589.949); B, one regression of the train's delay at each
 * frame's end on each code's exposure over every voiced stretch of the 13
 * vectors, within 0.2 step of the entry in that fit but codes 12, 48 and 55
 * (+0.33, +0.61, +0.29; 48 occurs in ptrain12 alone); C, a speech estimate
 * (frames between two voice frames of one code, development and validation
 * vectors), each entry the nearest whole number to the library's estimate
 * (within 0.50 step of it; code 54, at 12129 for a while on a reading taken
 * before the AMBE block lengths at 20 harmonics, is back at 12128, where the
 * estimate on the decode with them, 12127.90 +- 0.11, puts it); D, no
 * measurement at all (0 here): the code keeps the law's pitch, which is not on
 * the grid (an interpolation between measured neighbours measured worse on
 * speech). No log-linear law comes within 3.2 steps of all 99 entries (the
 * least largest absolute step error; minimising the largest log error instead
 * leaves 3.45 steps).
 */
static const unsigned short ambe2400_played_steps[124] = {
    0,     0,     0,     0,     0,     0,     0,     0,     0,     0,     /*   0 DDDDDDDDDD */
    0,     0,     22856, 22519, 0,     0,     0,     0,     0,     20566, /*  10 DDBADDDDDC */
    0,     0,     0,     19362, 0,     0,     18502, 18231, 17954, 17688, /*  20 DDDCDDCCCC */
    17421, 17159, 16902, 16648, 16404, 16155, 15910, 15675, 15437, 15210, /*  30 ACCCCCCCCC */
    14979, 14758, 14535, 14315, 14104, 0,     13687, 13478, 13280, 13079, /*  40 CCCCCDCCBC */
    12880, 12690, 12499, 12313, 12128, 11949, 11769, 11590, 11418, 11246, /*  50 BBBACBBABA */
    11079, 10912, 10747, 10588, 10428, 10275, 10118, 9970,  9818,  9671,  /*  60 BBABAABBAA */
    9527,  9383,  9244,  9105,  8970,  8834,  8701,  8572,  8443,  8318,  /*  70 ABABBAAABB */
    8193,  8071,  7949,  7829,  7713,  7597,  7484,  7371,  7262,  7152,  /*  80 AABABAABBA */
    7044,  6940,  6835,  6734,  6632,  6532,  6436,  6338,  6245,  6150,  /*  90 BBAAAAAABA */
    6060,  5968,  5877,  5791,  5703,  5619,  5534,  5452,  5369,  5288,  /* 100 ABAAAAAAAA */
    5210,  5131,  5056,  4979,  4905,  4831,  4758,  4688,  4617,  4549,  /* 110 AAAAABBABB */
    4480,  0,     0,     4281,                                            /* 120 BDDC */
};

/*
 * The pitch voice code b0 (0..123) stores: *f0 the code's nominal fundamental
 * (cycles per sample, the pitch law mbe_ambe2400_f0()), which the harmonic
 * count and the decoded voicing read, and *w0 the one it plays: 2 pi N / 2^19
 * for the table's N, formed in double and rounded to float once, or, for a
 * code with no entry, f0 2 pi as the decode has always formed it. One body,
 * not inlined, serves the decode, mbe_ambe2400_pulsed_code(), which asks a
 * model's pitch for its code, and the encoder, which stores the decoder's
 * model of its bits, so that the three round alike in every build (fast-math,
 * x87 excess precision). Every entry's 2 pi N / 2^19 lies far enough from a
 * float's rounding edge (docs/dvsi-parity.md) that any build's double
 * arithmetic rounds it to the same float.
 */
MBE_NOINLINE void
mbe_ambe2400_code_pitch(int b0, float* f0, float* w0) {
    *f0 = mbe_ambe2400_f0(b0);
    /* b0 outside the voice codes (no caller passes one) plays the law's pitch. */
    const unsigned steps = (b0 >= 0 && b0 < (int)(sizeof(ambe2400_played_steps) / sizeof(ambe2400_played_steps[0])))
                               ? ambe2400_played_steps[b0]
                               : 0u;
    if (steps == 0u) {
        /* The stored f0's 2 pi, the double product rounded to double before
         * its one cast to float, as in every build without excess precision. */
        *w0 = (float)mbe_round_to_double((double)(*f0 * (float)2) * M_PI);
        return;
    }
    *w0 = mbe_round_to_float((float)((2.0 * M_PI * (double)steps) / 524288.0));
}

/*
 * The fundamental and harmonic count of b0. DVSI's AMBE-3000 plays b0 124 with
 * every band unvoiced (b1 ignored), its amplitudes decoded and predicted as a
 * voice frame's; it decodes here with TIA-102.BABA-1 4.1's AMBE+2 silence
 * model (w0 = 2 pi / 32, L = 14), the best fit measured, which the hardware
 * supports over 9 harmonics (docs/dvsi-parity.md).
 */
static void
ambe2400_setup_voice_model(mbe_parms* cur_mp, int b0, int* L, float* f0) {
    /* Only rate 33 marks late onsets; clear any mark a caller's state carries. */
    mbe_set_voicing_onset_delay(cur_mp, 0);
    if (b0 == MBE_AMBE2400_SILENCE_B0) {
        cur_mp->w0 = MBE_AMBE_SILENCE_W0;
        *f0 = MBE_AMBE_SILENCE_W0 / (float)(2.0 * M_PI);
        *L = MBE_AMBE_SILENCE_L;
        cur_mp->L = *L;
        return;
    }
    mbe_ambe2400_code_pitch(b0, f0, &cur_mp->w0);
    *L = mbe_ambe2400_harmonic_count(*f0);
    cur_mp->L = *L;
}

/* The pitch codes DVSI's D-STAR encoder gives a frame with no voiced band:
 * b0 34 (a period of 32 samples) for most, and b0 64..119 for the rest. */
#define AMBE2400_UNVOICED_CODES_FIRST MBE_PULSED_DSTAR_FIRST
#define AMBE2400_UNVOICED_CODES_LAST  (MBE_PULSED_DSTAR_FIRST + MBE_PULSED_CODES - 1)

/*
 * The reserved code (b0 64..119) whose pitch w0 is, as mbe_pulsed.h asks: the
 * pitch mbe_ambe2400_code_pitch() gives that code, the function the decode
 * stores it with, compared by bit pattern. The one code that can match is the
 * one nearest the pitch law's inverse, (OFFSET - log2 f0) / SLOPE - 0.5, f0 =
 * w0 / 2 pi, in double: every reserved code plays a fundamental of the table
 * (classes A and B), which lies off the law by up to 2.9e-4 of the law's
 * fundamental, so that the inverse lies within 0.0192 of the code (b0 100), while
 * neighbouring codes' pitches lie 1.5% apart (SLOPE = 0.0218 of log2 f0): the
 * nearest code is the code (test_dstar_played_pitches in test_params.c
 * enumerates every code). What decides is the comparison of the bits, whatever
 * the build. w0 is positive and normal, so the quotient is finite; it is
 * bounded before it is converted.
 */
int
mbe_ambe2400_pulsed_code(float w0) {
    const double position =
        (((double)MBE_AMBE2400_LOG2_F0_OFFSET - log2((double)w0 / (2.0 * M_PI))) / (double)MBE_AMBE2400_LOG2_F0_SLOPE)
        - 0.5;
    if (!(position > (double)AMBE2400_UNVOICED_CODES_FIRST - 0.5
          && position < (double)AMBE2400_UNVOICED_CODES_LAST + 0.5)) {
        return -1;
    }
    const int b0 = (int)floor(position + 0.5);
    float f0, pitch;
    mbe_ambe2400_code_pitch(b0, &f0, &pitch);
    uint32_t want, have;
    memcpy(&want, &pitch, sizeof(want));
    memcpy(&have, &w0, sizeof(have));
    return (want == have) ? b0 - AMBE2400_UNVOICED_CODES_FIRST : -1;
}

/*
 * Whether w0 is voice code b0's pitch, as mbe_pulsed.h asks: the pitch
 * mbe_ambe2400_code_pitch() gives that code, the function the decode stores it
 * with, compared by bit pattern, whatever the build.
 */
int
mbe_ambe2400_code_pitch_is(int b0, float w0) {
    if (b0 < 0 || b0 > 123) {
        return 0;
    }
    float f0, pitch;
    mbe_ambe2400_code_pitch(b0, &f0, &pitch);
    uint32_t want, have;
    memcpy(&want, &pitch, sizeof(want));
    memcpy(&have, &w0, sizeof(have));
    return want == have;
}

/*
 * What the pitch code of a frame with no voiced band tells DVSI's decoder
 * (docs/dvsi-parity.md, "Voiced onsets and offsets"):
 *  - b0 64..119, which DVSI's encoder sends only with such frames: the voicing
 *    of the frame before ends where this frame starts, and each code names a
 *    pattern of the pulsed state, which the synthesizer reads from the model's
 *    pitch (mbe_ambe2400_pulsed_code(), mbe_pulsed.h). Of these, b0 64..71,
 *    88..103 and 112..119 carry their pitch into a voiced frame after them,
 *    whose first 10 ms then run at the geometric mean of the two pitches (253
 *    onsets of 253 on DVSI's vectors); after the others they run at the
 *    voiced frame's own pitch (925 of 925, with b0 34), whatever that pitch
 *    is.
 *  - any other code, b0 34 among them: the voicing of the frame before lasts
 *    through this frame's first 10 ms in the bands whose 500 Hz column, or the
 *    column 250 Hz higher, that frame covers (mbe_subframe.c;
 *    docs/dvsi-parity.md, "D-STAR and P25: mid-frame voicing by columns"), and
 *    the pulse train runs on through the frame when a band is held (it starts
 *    afresh when none is, as after a caller's model voiced only at its
 *    harmonic 3). On a DVMEGA DVstick 30 a frame whose b1
 *    alone is set to 0 plays exactly as its voiced neighbour would through
 *    sample 80, at b0 20 and at the pitch code of the frame it was made from,
 *    and departs from the frame's first sample at b0 100 (#157).
 * Any mark cur_mp held is replaced. The D-STAR encoder marks the model it
 * returns with this too, so that model is the decoder's (ambe3600x2400_internal.h).
 */
void
mbe_ambe2400_mark_unvoiced_pitch(mbe_parms* cur_mp, int b0) {
    static const unsigned char carries[16] = {0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 1, 1, 0, 1, 0};
    enum mbe_frame_mark mark = MBE_FRAME_MARK_NONE;
    int voiced = 0;
    for (int l = 1; l <= cur_mp->L; l++) {
        voiced |= cur_mp->Vl[l];
    }
    if (!voiced && b0 >= AMBE2400_UNVOICED_CODES_FIRST && b0 <= AMBE2400_UNVOICED_CODES_LAST) {
        mark = carries[b0 >> 3] ? MBE_FRAME_MARK_PITCH_CARRIES : MBE_FRAME_MARK_NONE;
    } else if (!voiced) {
        mark = MBE_FRAME_MARK_PITCH_ABSENT;
    }
    mbe_set_frame_mark(cur_mp, mark);
}

static void
ambe2400_decode_vuv(const char* ambe_d, mbe_parms* cur_mp, int b0, int L, float f0) {
    if (b0 == MBE_AMBE2400_SILENCE_B0) {
        for (int l = 1; l <= L; l++) {
            cur_mp->Vl[l] = 0;
        }
        return;
    }
    int b1 = 0;
    b1 |= ambe_d[38] << 3;
    b1 |= ambe_d[39] << 2;
    b1 |= ambe_d[40] << 1;
    b1 |= ambe_d[41];

    for (int l = 1; l <= L; l++) {
        cur_mp->Vl[l] = mbe_ambe2400_harmonic_voiced(b1, l, f0);
#ifdef AMBE_DEBUG
        fprintf(stderr, "Vl[%i]:%i\n", l, cur_mp->Vl[l]);
#endif
    }
#ifdef AMBE_DEBUG
    fprintf(stderr, "\nb0:%i w0:%f L:%i b1:%i\n", b0, cur_mp->w0, L, b1);
#endif
}

static void
ambe2400_decode_gain(const char* ambe_d, mbe_parms* cur_mp) {
    int b2 = 0;
    b2 |= ambe_d[6] << 5;
    b2 |= ambe_d[7] << 4;
    b2 |= ambe_d[8] << 3;
    b2 |= ambe_d[9] << 2;
    b2 |= ambe_d[42] << 1;
    b2 |= ambe_d[43];

    cur_mp->gamma = (MBE_AMBE2400_GAIN_SCALE * AmbePlusDg[b2]) + MBE_AMBE2400_GAIN_OFFSET;
#ifdef AMBE_DEBUG
    fprintf(stderr, "b2: %i, gamma: %f\n", b2, cur_mp->gamma);
#endif
}

static void
ambe2400_decode_ri(const char* ambe_d, float Ri[9]) {
    int b3 = 0;
    b3 |= ambe_d[10] << 8;
    b3 |= ambe_d[11] << 7;
    b3 |= ambe_d[12] << 6;
    b3 |= ambe_d[13] << 5;
    b3 |= ambe_d[14] << 4;
    b3 |= ambe_d[15] << 3;
    b3 |= ambe_d[16] << 2;
    b3 |= ambe_d[44] << 1;
    b3 |= ambe_d[45];

    int b4 = 0;
    b4 |= ambe_d[17] << 6;
    b4 |= ambe_d[18] << 5;
    b4 |= ambe_d[19] << 4;
    b4 |= ambe_d[20] << 3;
    b4 |= ambe_d[21] << 2;
    b4 |= ambe_d[46] << 1;
    b4 |= ambe_d[47];

    mbe_ambe2400_reconstruct_prba(b3, b4, Ri);
}

void
mbe_ambe2400_reconstruct_prba(int b3, int b4, float Ri[9]) {
    float Gm[9];
    Gm[1] = 0;
    Gm[2] = AmbePlusPRBA24[b3][0];
    Gm[3] = AmbePlusPRBA24[b3][1];
    Gm[4] = AmbePlusPRBA24[b3][2];
    Gm[5] = AmbePlusPRBA58[b4][0];
    Gm[6] = AmbePlusPRBA58[b4][1];
    Gm[7] = AmbePlusPRBA58[b4][2];
    Gm[8] = AmbePlusPRBA58[b4][3];
#ifdef AMBE_DEBUG
    fprintf(stderr, "b3: %i Gm[2]: %f Gm[3]: %f Gm[4]: %f b4: %i Gm[5]: %f Gm[6]: %f Gm[7]: %f Gm[8]: %f\n", b3, Gm[2],
            Gm[3], Gm[4], b4, Gm[5], Gm[6], Gm[7], Gm[8]);
#endif

    mbe_ambe2400_reconstruct_ri(Gm, Ri);
}

void
mbe_ambe2400_reconstruct_ri(const float Gm[9], float Ri[9]) {
    const struct ambe_dct_cache* cache = mbe_ambe2400_get_dct_cache();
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
ambe2400_load_hoc_block(float Cik[5][18], int block, int ji, int code, const float hoc[16][4]) {
    for (int k = 3; k <= ji; k++) {
        if (k > 6) {
            Cik[block][k] = 0;
        } else {
            Cik[block][k] = hoc[code][k - 3];
#ifdef AMBE_DEBUG
            fprintf(stderr, "C%i,%i: %f ", block, k, Cik[block][k]);
#endif
        }
    }
}

static void
ambe2400_decode_cik(const char* ambe_d, int L, const float Ri[9], float Cik[5][18], int Ji[5]) {
    int b5 = 0;
    b5 |= ambe_d[22] << 3;
    b5 |= ambe_d[23] << 2;
    b5 |= ambe_d[25] << 1;
    b5 |= ambe_d[26];

    int b6 = 0;
    b6 |= ambe_d[27] << 3;
    b6 |= ambe_d[28] << 2;
    b6 |= ambe_d[29] << 1;
    b6 |= ambe_d[30];

    int b7 = 0;
    b7 |= ambe_d[31] << 3;
    b7 |= ambe_d[32] << 2;
    b7 |= ambe_d[33] << 1;
    b7 |= ambe_d[34];

    int b8 = 0;
    b8 |= ambe_d[35] << 3;
    b8 |= ambe_d[36] << 2;
    b8 |= ambe_d[37] << 1;

    Ji[1] = AmbePlusLmprbl[L][0];
    Ji[2] = AmbePlusLmprbl[L][1];
    Ji[3] = AmbePlusLmprbl[L][2];
    Ji[4] = AmbePlusLmprbl[L][3];
#ifdef AMBE_DEBUG
    fprintf(stderr, "Ji[1]: %i Ji[2]: %i Ji[3]: %i Ji[4]: %i\n", Ji[1], Ji[2], Ji[3], Ji[4]);
    fprintf(stderr, "b5: %i b6: %i b7: %i b8: %i\n", b5, b6, b7, b8);
#endif

    const int codes[4] = {b5, b6, b7, b8};
    mbe_ambe2400_reconstruct_cik(Ri, codes, Ji, Cik);
}

void
mbe_ambe2400_reconstruct_cik(const float Ri[9], const int codes[4], const int Ji[5], float Cik[5][18]) {
    const float rconst = ((float)1 / ((float)2 * M_SQRT2));
    Cik[1][1] = (float)0.5 * (Ri[1] + Ri[2]);
    Cik[1][2] = rconst * (Ri[1] - Ri[2]);
    Cik[2][1] = (float)0.5 * (Ri[3] + Ri[4]);
    Cik[2][2] = rconst * (Ri[3] - Ri[4]);
    Cik[3][1] = (float)0.5 * (Ri[5] + Ri[6]);
    Cik[3][2] = rconst * (Ri[5] - Ri[6]);
    Cik[4][1] = (float)0.5 * (Ri[7] + Ri[8]);
    Cik[4][2] = rconst * (Ri[7] - Ri[8]);

    ambe2400_load_hoc_block(Cik, 1, Ji[1], codes[0], AmbePlusHOCb5);
    ambe2400_load_hoc_block(Cik, 2, Ji[2], codes[1], AmbePlusHOCb6);
    ambe2400_load_hoc_block(Cik, 3, Ji[3], codes[2], AmbePlusHOCb7);
    ambe2400_load_hoc_block(Cik, 4, Ji[4], codes[3], AmbePlusHOCb8);
#ifdef AMBE_DEBUG
    fprintf(stderr, "\n");
#endif
}

void
mbe_ambe2400_inverse_dct_tl(float Cik[5][18], const int Ji[5], float Tl[57]) {
    const struct ambe_dct_cache* cache = mbe_ambe2400_get_dct_cache();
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

void
mbe_ambe2400_update_spectral_amplitudes(mbe_parms* cur_mp, mbe_parms* prev_mp, const float Tl[57], float unvc) {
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
    /* As rate 33's decoder (TIA-102.BABA-1 eq 45): no upper tap above the
     * slots that hold the previous top amplitude. Both counts are clamped
     * above, so the limit is within the array; the bound is stated where the
     * taps are indexed. */
    int top = mbe_prediction_top(prev_L, cur_mp->L);
    if (top > MBE_MAX_HARMONIC_BANDS) {
        top = MBE_MAX_HARMONIC_BANDS;
    }

    float Sum43 = 0;
    for (int l = 1; l <= cur_mp->L; l++) {
        flokl[l] = ambe2400_prediction_position(prev_L, cur_mp->L, l);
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
        Sum43 = Sum43 + ambe2400_interpolate_prediction(deltal[l], prev_mp->log2Ml[intkl[l]], prev_mp->log2Ml[upper]);
    }
    Sum43 = ((MBE_AMBE2400_PREDICTION_RHO / (float)cur_mp->L) * Sum43);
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
        float c1 = (MBE_AMBE2400_PREDICTION_RHO * ((float)1 - deltal[l]) * prev_mp->log2Ml[intkl[l]]);
        float c2 = (MBE_AMBE2400_PREDICTION_RHO * deltal[l] * prev_mp->log2Ml[upper]);
        cur_mp->log2Ml[l] = ambe2400_reconstruct_log2Ml(Tl[l], c1, c2, Sum43, BigGamma);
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

/*
 * mbe_decodeAmbe2400Parms() on bits an entry point has taken (mbe_take_bits()):
 * its own validated copy, in storage this decode does not write. It writes
 * cur_mp between its reads, so it is never handed a caller's buffer. cur_mp
 * and prev_mp are not null. Returns the frame's class (0, a tone index or
 * MBE_AMBE2400_FRAME_LOST), never a status error: those are the entry
 * point's.
 */
static int
ambe2400_decode_parms(const char bits[49], mbe_parms* cur_mp, mbe_parms* prev_mp) {

    int L = 0;
    int Ji[5];
    float f0;
    float Cik[5][18];
    float Tl[57] = {0};
    float Ri[9];

#ifdef AMBE_DEBUG
    fprintf(stderr, "\n");
#endif

    int b0 = ambe2400_decode_b0(bits);
    int special = ambe2400_special_frame(bits, b0);
    if (special != 0) {
        return special;
    }

    ambe2400_setup_voice_model(cur_mp, b0, &L, &f0);
    float unvc = MBE_AMBE2400_UNVOICED_SCALE / sqrtf(cur_mp->w0);

    ambe2400_decode_vuv(bits, cur_mp, b0, L, f0);
    mbe_ambe2400_mark_unvoiced_pitch(cur_mp, b0);
    ambe2400_decode_gain(bits, cur_mp);
    ambe2400_decode_ri(bits, Ri);
    ambe2400_decode_cik(bits, L, Ri, Cik, Ji);
    mbe_ambe2400_inverse_dct_tl(Cik, Ji, Tl);
    mbe_parms history;
    mbe_parms* predict_from = prev_mp;
    if (mbe_ambe2400_history_held(prev_mp)) {
        history = *prev_mp;
        mbe_ambe2400_resolve_history(&history);
        predict_from = &history;
    }
    mbe_ambe2400_update_spectral_amplitudes(cur_mp, predict_from, Tl, unvc);
    /* A decoded frame is its own prediction history. */
    cur_mp->Vl[0] &= ~MBE_AMBE2400_HISTORY_BITS;

    return 0;
}

/**
 * @brief Decode AMBE 2400 parameters from demodulated bitstream.
 * @param ambe_d  Demodulated AMBE parameter bits (49).
 * @param cur_mp  Output: current frame parameters.
 * @param prev_mp Input: previous frame parameters (for prediction).
 * @return 0 for voice, a tone index (5..122, 128..147) for a tone frame, 2 for
 *         a frame that plays as a lost frame (b0 125..127: repeat the previous
 *         frame); only voice decodes cur_mp.
 */
int
mbe_decodeAmbe2400Parms(const char* ambe_d, mbe_parms* cur_mp, mbe_parms* prev_mp) {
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
    ret = ambe2400_decode_parms(bits, cur_mp, prev_mp);
    if (ret == 0) {
        /* The decoded voice model carries no word of an earlier frame (no
         * held tone, mute or held history: what a heard voice frame commits),
         * so that a caller who commits it (mbe_moveMbeParms()) holds no tone
         * the stream no longer plays. The processing path writes its own word
         * after the shared decode, and with one state as cur_mp and prev_mp
         * reads the held tone from there first, so the decode keeps it. */
        cur_mp->Vl[0] = 0;
    }
    return ret;
}

/**
 * @brief Demodulate interleaved AMBE 3600x2400 data in-place.
 * @param ambe_fr Frame as 4x24 bitplanes (modified).
 */
int
mbe_demodulateAmbe3600x2400Data(char ambe_fr[4][24]) {
    int ret = mbe_validate_bits((const char*)ambe_fr, (size_t)4u * 24u);
    if (ret < 0) {
        return ret;
    }
    mbe_demodulateAmbe3600Data_common(ambe_fr);
    return 0;
}

int
mbe_decodeAmbe3600x2400Frame(const char ambe_fr[4][24], char ambe_d[49], mbe_process_result* result) {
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
    /* Every corrected bit counts, parity bits included, as the error level
     * the mute follows adds them up (MBE_AMBE2400_MUTE_LEVEL). Four errors in
     * C0, which the overall parity bit tells from three, make the word
     * uncorrectable (docs/dvsi-parity.md, "D-STAR channel errors"). */
    c0_errors = mbe_eccAmbe3600C0Counted_common(fr);
    const int c0_uncorrectable = c0_errors >= 4;
    ret = mbe_demodulateAmbe3600x2400Data(fr);
    if (ret < 0) {
        return ret;
    }
    protected_errors = mbe_eccAmbe3600DataCounted_common(fr, ambe_d);

    if (result) {
        result->c0_errors = c0_errors;
        result->protected_errors = protected_errors;
        result->total_errors = c0_errors + protected_errors;
        result->flags = MBE_PROCESS_FLAG_C0_VALID | (c0_uncorrectable ? MBE_PROCESS_FLAG_C0_UNCORRECTABLE : 0u);
    }
    return c0_errors + protected_errors;
}

int
mbe_decodeAmbe3600x2400SoftFrame(const mbe_soft_bit ambe_fr[4][24], char ambe_d[49], mbe_process_result* result) {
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
    /* C0 and C1 are both extended Golay (24,12) words: C1's parity cell is
     * fr[2][10], scrambled with the sequence's 24th bit. A frame whose words
     * contradict too much of what was received plays as a lost frame
     * (MBE_PROCESS_FLAG_SOFT_REJECTED), judged on the soft cells, not on C0's
     * hard decisions (docs/dvsi-parity.md, "December 2026: damaged frames with
     * soft decisions"). */
    struct mbe_ambe_soft_words words;
    mbe_eccAmbe3600SoftFrame_common((const mbe_soft_bit(*)[24])fr, 1, ambe_d, &words);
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

/*
 * The error level a caller's state carries, or 0 when it holds none: a level
 * is never negative and stays far below 2^20 (100 times the largest count).
 * The test reads the bit pattern from memory and compares it against 2^20's,
 * which also rejects NaN, infinity and negative values, also under fast-math
 * (see mbe_encoder.c).
 */
static float
ambe2400_prior_error_level(const mbe_parms* prev_mp) {
    uint32_t bits;
    memcpy(&bits, &prev_mp->PSIl[0], sizeof(bits));
    return (bits <= 0x49800000u) ? prev_mp->PSIl[0] : 0.0f;
}

static int
ambe2400_prepare_process(mbe_process_result* result, const char ambe_d[49], char bits[49], mbe_parms* cur_mp,
                         mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced, int* total_errors) {
    int ret;

    if (!cur_mp || !prev_mp || !prev_mp_enhanced || !total_errors) {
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

    mbe_result_prepare_synthesis(result, *total_errors);

    /* Normalize generic (IMBE) init state to the initial AMBE model. */
    mbe_ensureAmbeDefaults_common(cur_mp, prev_mp, prev_mp_enhanced);

    /* Set AMBE-specific muting threshold (9.6% vs IMBE's 8.75%). */
    cur_mp->mutingThreshold = MBE_MUTING_THRESHOLD_AMBE;

    cur_mp->errorCountTotal = *total_errors;
    cur_mp->errorCount4 = 0; /* AMBE has no Hamming cosets */
    /* Each product and each sum rounded by itself, so every build stores the
     * same error state and takes the same decisions on it (mbe_math.h). */
    cur_mp->errorRate = mbe_round_to_float(mbe_separate_product(0.95f, prev_mp->errorRate)
                                           + mbe_separate_product(0.001064f, (float)cur_mp->errorCountTotal));
    cur_mp->PSIl[0] =
        mbe_round_to_float(mbe_separate_product(MBE_AMBE2400_MUTE_DECAY, ambe2400_prior_error_level(prev_mp))
                           + (float)cur_mp->errorCountTotal);
    return 0;
}

static int
ambe2400_is_tone(int bad) {
    return (bad >= 5 && bad <= 122) || (bad >= 128 && bad <= 147);
}

/* Hard-decision output mutes while the error level is above its threshold
 * (MBE_AMBE2400_MUTE_LEVEL); soft decisions do not mute on it
 * (docs/dvsi-parity.md, "D-STAR muting under channel errors"). */
static int
ambe2400_error_rate_mutes(const mbe_process_result* result, const mbe_parms* cur_mp) {
    return ((result->flags & MBE_PROCESS_FLAG_SOFT_INPUT) == 0u) && (cur_mp->PSIl[0] > MBE_AMBE2400_MUTE_LEVEL);
}

static void
ambe2400_update_decode_state(const char ambe_d[49], int bad, mbe_process_result* result, mbe_parms* cur_mp,
                             const mbe_parms* prev_mp) {
    if (bad == MBE_AMBE2400_FRAME_LOST) {
        /* Repeated, keeping this frame's own error accounting and noise state.
         * A lost tone frame is flagged as both. */
        const unsigned tone = (ambe2400_decode_b0(ambe_d) >= 126) ? MBE_PROCESS_FLAG_TONE : 0u;
        mbe_repeat_load_model(cur_mp, prev_mp);
        cur_mp->repeatCount = mbe_repeat_next_count(prev_mp->repeatCount);
        mbe_result_set_flag(result, MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_REPEAT | tone);
        return;
    }
    if (ambe2400_is_tone(bad)) {
        /* A played tone ends a run of repeats. */
        mbe_result_set_flag(result, MBE_PROCESS_FLAG_TONE);
        cur_mp->repeatCount = 0;
        return;
    }
    cur_mp->repeatCount = 0;
}

/* The noise D-STAR mutes to, at the level of DVSI's muted output. */
static void
ambe2400_mute_noise(float* aout_buf) {
    mbe_synthesizeUniformNoisef(aout_buf, MBE_AMBE_MUTE_NOISE_AMPLITUDE * MBE_SPEECH_OUTPUT_GAIN);
}

/*
 * The log2 amplitudes (log2Ml, [0..56]) a frame works with. The model it
 * plays regenerates its phases from its own (docs/dvsi-parity.md, "Phase
 * regeneration"), which the prediction history need not be: a state saved by
 * releases 2.6.3 to 2.6.15 may hold a history apart from the repeated model
 * (MBE_AMBE2400_HISTORY_HELD), which they committed for a frame with an
 * uncorrectable C0 word. The library no longer writes one: a frame with
 * MBE_PROCESS_FLAG_C0_UNCORRECTABLE or MBE_PROCESS_FLAG_SOFT_REJECTED plays
 * the repeated model and commits nothing of its own, so the next frame
 * predicts from the last good one (ambe2400_frame_untrusted()).
 */
struct ambe2400_amplitudes {
    float repeated[57];  /* the model prev_mp repeats (ambe2400_take_held_amplitudes()) */
    float played[57];    /* the model the frame plays: its own decoded one, or the repeated one */
    float committed[57]; /* the prediction history the frame commits to prev_mp */
};

/* Commit the frame to prev_mp, with the prediction history it commits: cur_mp
 * holds those of the model it plays when a caller keeps one state as cur_mp
 * and prev_mp_enhanced (with three states, cur_mp holds the history's). */
static void
ambe2400_commit(const mbe_parms* cur_mp, mbe_parms* prev_mp, const struct ambe2400_amplitudes* amp) {
    mbe_moveMbeParms(cur_mp, prev_mp);
    memcpy(prev_mp->log2Ml, amp->committed, sizeof(prev_mp->log2Ml));
}

/*
 * The repeat limit's mute (the 4th consecutive repeat). DVSI's decoder fades
 * the last frame out rather than cutting it, then plays its mute noise, and
 * keeps the prediction history: the voice after five lost frames follows
 * DVSI's best this way (docs/dvsi-parity.md). The last synthesized frame
 * becomes a silent copy of itself, so the voice after the mute fades in, and
 * every repeat after it, until a voice or tone frame, plays the mute noise
 * alone.
 *
 * A caller may keep one state as cur_mp and prev_mp_enhanced. A repeat after
 * the limit's first frame has then loaded the repeated model over the silent
 * last frame that frame left (ambe2400_update_decode_state()); it is silenced
 * again, so the frame fades nothing out, as with three states. And the state
 * keeps this frame's error state, the repeat count at the limit, as three
 * states' prev_mp_enhanced does.
 */
static void
ambe2400_mute_repeat_limit(float* aout_buf, const mbe_process_result* result, const struct ambe2400_amplitudes* amp,
                           mbe_parms* cur_mp, mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced) {
    const int after_limit = prev_mp->repeatCount >= MBE_MAX_FRAME_REPEATS;
    float noise[160];

    ambe2400_commit(cur_mp, prev_mp, amp);
    if (cur_mp == prev_mp_enhanced && after_limit) {
        memset(prev_mp_enhanced->Ml, 0, sizeof(prev_mp_enhanced->Ml));
    }
    mbe_parms silent = *prev_mp_enhanced;
    memset(silent.Ml, 0, sizeof(silent.Ml));
    silent.repeatCount = 0;
    mbe_synthesizeRepeatedSpeechStartf(aout_buf, &silent, prev_mp_enhanced, MBE_VOICED_SYNTHESIS_DVSI,
                                       MBE_SYNTHESIS_CONTINUES, MBE_OUTPUT_LIMITED_FULL_SCALE);
    /* The next frame's synthesis draws its unvoiced noise from cur_mp, as
     * after any synthesized frame; the overlap goes with the mark that says
     * whose it is. */
    cur_mp->noiseSeed = silent.noiseSeed;
    memcpy(cur_mp->noiseOverlap, silent.noiseOverlap, sizeof(cur_mp->noiseOverlap));
    memcpy(cur_mp->previousUw, silent.previousUw, sizeof(cur_mp->previousUw));
    mbe_moveMbeParms(&silent, prev_mp_enhanced);
    /* This frame's error state, which prev_mp now holds (cur_mp is
     * prev_mp_enhanced, and silent, with one state). */
    mbe_copy_error_state(prev_mp_enhanced, prev_mp);
    ambe2400_mute_noise(noise);
    /* While the error level mutes, the last frames' speech was never played:
     * the fade still advances the state but stays silent. */
    const int audible = !ambe2400_error_rate_mutes(result, cur_mp);
    for (int i = 0; i < 160; ++i) {
        aout_buf[i] = (audible ? aout_buf[i] : 0.0f) + noise[i];
    }
    /* The fade was limited at full scale, and the noise can carry a sample
     * past it: the sum is limited again (a sample under the limit stays as
     * it is, bit for bit). */
    mbe_clipFloatBuffer(aout_buf, 160, MBE_OUTPUT_LIMITED_FULL_SCALE);
}

/*
 * The first voice frame after the repeat limit's mute. On DVSI's AMBE-3000 (a
 * DVMEGA DVstick 30 and a ThumbDV, #156) it does not fade in from silence: it
 * starts from the prediction history, the last voice frame decoded, about
 * 10 dB down (MBE_AMBE2400_RESUME_GAIN, fitted on frame levels; how the chip
 * does it is not known). The silent last frame the mute left becomes that
 * history at that gain, voiced harmonics and unvoiced overlap alike
 * (docs/dvsi-parity.md, "D-STAR lost frames"). A held history (a state an
 * earlier release saved, ambe2400_take_held_amplitudes()), whose pitch and
 * voicing were not kept, and the initial state keep the fade-in from silence,
 * and so does a b0 124 frame,
 * which an AMBE-3003 plays almost silent there (#218;
 * mbe_ambe2400_null_frame_after_mute()).
 */
#define MBE_AMBE2400_RESUME_GAIN    0.3f

/* Bit patterns (see mbe_encoder.c: this file may be built with fast-math,
 * under which isfinite() and float range tests may fold away). */
#define MBE_AMBE2400_PI_BITS        0x40490FDBu /* pi */
#define MBE_AMBE2400_LOG2_HIGH_BITS 0x42F00000u /* 120: 2^log2Ml stays far from overflow */
#define MBE_AMBE2400_LOG2_LOW_BITS  0x7F7FFFFFu /* any finite value below zero */

static uint32_t
ambe2400_float_bits(const float* x) {
    uint32_t bits;
    memcpy(&bits, x, sizeof(bits));
    return bits;
}

/* Whether the history can be rebuilt as a model: not held, a valid harmonic
 * count, w0 in (0, pi], every log2Ml finite and at most 120, and not all zero
 * (the initial state's are). */
static int
ambe2400_history_rebuildable(const mbe_parms* history) {
    if (mbe_ambe2400_history_held(history) || !mbe_harmonic_count_is_valid(history->L)
        || ambe2400_float_bits(&history->w0) - 1u >= MBE_AMBE2400_PI_BITS) {
        return 0;
    }
    int decoded = 0;
    for (int l = 1; l <= history->L; ++l) {
        const uint32_t bits = ambe2400_float_bits(&history->log2Ml[l]);
        const uint32_t limit = ((bits >> 31) != 0u) ? MBE_AMBE2400_LOG2_LOW_BITS : MBE_AMBE2400_LOG2_HIGH_BITS;
        if ((bits & 0x7FFFFFFFu) > limit) {
            return 0;
        }
        decoded |= (bits & 0x7FFFFFFFu) != 0u;
    }
    return decoded;
}

/* The unvoiced overlap a frame of this model leaves, drawn from the noise
 * block after the one the next frame draws, so the two do not repeat each
 * other. Only scratch copies are synthesized. */
static void
ambe2400_resume_overlap(float overlap[256], const mbe_parms* model) {
    mbe_parms first = *model;
    mbe_parms second = *model;
    mbe_parms prev = *model;
    float scratch[160];

    first.repeatCount = 0;
    second.repeatCount = 0;
    prev.repeatCount = 0;
    mbe_synthesizeRepeatedSpeechStartf(scratch, &first, &prev, MBE_VOICED_SYNTHESIS_DVSI, MBE_SYNTHESIS_CONTINUES,
                                       MBE_OUTPUT_LIMITED_FULL_SCALE);
    second.noiseSeed = first.noiseSeed;
    memcpy(second.noiseOverlap, first.noiseOverlap, sizeof(second.noiseOverlap));
    prev = *model;
    prev.repeatCount = 0;
    mbe_synthesizeRepeatedSpeechStartf(scratch, &second, &prev, MBE_VOICED_SYNTHESIS_DVSI, MBE_SYNTHESIS_CONTINUES,
                                       MBE_OUTPUT_LIMITED_FULL_SCALE);
    memcpy(overlap, second.previousUw, sizeof(second.previousUw));
}

static void
ambe2400_resume_after_mute(mbe_parms* prev_mp_enhanced, const mbe_parms* history) {
    if (!ambe2400_history_rebuildable(history)) {
        return;
    }
    mbe_parms resumed = *prev_mp_enhanced;
    const float unvoiced_scale = MBE_AMBE2400_UNVOICED_SCALE / sqrtf(history->w0);
    resumed.L = history->L;
    resumed.w0 = history->w0;
    /* Its phases come from the history's decoded amplitudes, as any model's
     * from its own (docs/dvsi-parity.md, "Phase regeneration"). */
    memcpy(resumed.log2Ml, history->log2Ml, sizeof(resumed.log2Ml));
    memset(resumed.Ml, 0, sizeof(resumed.Ml));
    for (int l = 1; l <= history->L; ++l) {
        /* As the decoder builds amplitudes from log2Ml. */
        const float scale = (history->Vl[l] == 1) ? 1.0f : unvoiced_scale;
        resumed.Vl[l] = history->Vl[l];
        resumed.Ml[l] = MBE_AMBE2400_RESUME_GAIN * scale * exp2f(history->log2Ml[l]);
    }
    (void)mbe_spectralAmpEnhanceWithRm0(&resumed, MBE_HIGH_BAND_GAIN_AMBE2400);
    memcpy(prev_mp_enhanced->Ml, resumed.Ml, sizeof(resumed.Ml));
    memcpy(prev_mp_enhanced->log2Ml, resumed.log2Ml, sizeof(resumed.log2Ml));
    memcpy(&prev_mp_enhanced->Vl[1], &resumed.Vl[1], sizeof(resumed.Vl) - sizeof(resumed.Vl[0]));
    prev_mp_enhanced->L = resumed.L;
    prev_mp_enhanced->w0 = resumed.w0;
    ambe2400_resume_overlap(prev_mp_enhanced->previousUw, &resumed);
    /* A subframe's overlap, whatever rendering the state came from. */
    mbe_subframe_state_adopt(prev_mp_enhanced);
}

/*
 * Tone transitions, as on DVSI's decoder: entering a tone, the last frame's
 * speech, synthesized as a repeat of it, fades out linearly over the first
 * MBE_AMBE2400_TONE_FADE samples while the tone fades in; leaving it, the tone
 * goes on and fades out over the same span while the voice fades in (a b0 124
 * frame from a silent last frame, mbe_ambe2400_null_frame_after_tone(); any
 * other voice frame from the last synthesized frame as it stands). Vl[0]
 * (Vl is indexed from 1, so element 0 is otherwise unused) of the state a frame
 * commits to prev_mp records the tone it leaves sounding, whose phases that
 * state carries, and whether the error level muted the frame: the next frame
 * may be decoded from the other kind of decisions, which mute differently.
 * A state saved by releases 2.6.3 to 2.6.15 may also hold there the harmonic
 * count of a prediction history apart from the repeated model
 * (MBE_AMBE2400_HISTORY_HELD), which the decoder reads, and a repeat carries,
 * but no longer writes.
 */
#define MBE_AMBE2400_TONE_FADE 80

static void
ambe2400_hold_tone(mbe_parms* mp, int index, int volume, int muted, int history) {
    mp->Vl[0] = history | MBE_AMBE2400_TONE_HELD | (muted ? MBE_AMBE2400_FRAME_MUTED : 0) | (volume << 8) | index;
}

/*
 * Whether the frame decoders did not trust the frame: a C0 word with four
 * errors in the hard decisions (MBE_PROCESS_FLAG_C0_UNCORRECTABLE), or code
 * words that contradict too much of the soft cells
 * (MBE_PROCESS_FLAG_SOFT_REJECTED; docs/dvsi-parity.md, "December 2026:
 * damaged frames with soft decisions"). Such a frame plays as a lost frame
 * (MBE_AMBE2400_FRAME_LOST, a b0 125 frame's class) and its parameters are not
 * decoded: it commits nothing of its own, and the frames after it predict
 * from the last good frame, as rate 33 does after an invalid frame. DVSI's
 * AMBE-3000 plays a frame whose C0 word is uncorrectable by hard decisions as
 * lost too, but predicts the frames after it from the damaged frame's decode
 * (docs/dvsi-parity.md, "D-STAR channel errors"): amplitudes that are most
 * likely wrong. The soft verdict is this library's own: DVSI's decoder is not
 * known to test a soft frame's words.
 */
static int
ambe2400_frame_untrusted(const mbe_process_result* result) {
    return (result->flags & (MBE_PROCESS_FLAG_C0_UNCORRECTABLE | MBE_PROCESS_FLAG_SOFT_REJECTED)) != 0u;
}

/*
 * The log2 amplitudes of the model prev_mp repeats, which a frame repeating it
 * regenerates its phases from (docs/dvsi-parity.md, "Phase regeneration"):
 * prev_mp's own, unless its prediction history is held: no frame writes one
 * any more, but a state saved by releases 2.6.3 to 2.6.15 may hold one, which
 * they committed for a frame with an uncorrectable C0 word. A held history's
 * log2Ml stand in prev_mp in place of those of the model it repeats; those
 * are prev_mp_enhanced's whenever a frame can still play that model. The
 * frame that held the history played the model with them and left them there
 * (as ambe2400_synthesize_voice() leaves a repeat), and so does every
 * repeat after it and the speech under a tone's first frame
 * (ambe2400_speech_under_tone()). Two such frames leave prev_mp_enhanced's as
 * they were: one that continues a held dual tone, which plays nothing of the
 * model (ambe2400_play_tone() from ambe2400_synthesize_frame(); the speech
 * under the tone's first frame, a repeat of the same model, left them), and
 * the 4th repeat, which reaches the repeat limit (ambe2400_mute_repeat_limit():
 * it fades the last synthesized frame out, with the log2Ml that frame left,
 * and leaves a silent copy of it). Neither lets a frame play the model with
 * other log2Ml before a voice frame ends the hold: the dual tone goes on until
 * the repeat limit's mute, and every repeat after that mute plays the mute
 * noise alone.
 *
 * A held history's are read here, before the frame is decoded: a caller may
 * keep one state as cur_mp and prev_mp_enhanced, which the decode and the
 * repeated model then overwrite. That state is left holding the log2Ml of the
 * model the last frame played, where cur_mp would hold the history's; it gets
 * the history's back here, as with three states, since a decode leaves the
 * amplitudes above its harmonic count as cur_mp held them, and commits them.
 * Returns whether the history is held; if not, the caller takes prev_mp's own
 * after the decode, if the frame is decoded (a decode extends them above
 * prev_mp's harmonic count; a lost frame leaves them as they are).
 */
static int
ambe2400_take_held_amplitudes(mbe_parms* cur_mp, const mbe_parms* prev_mp, const mbe_parms* prev_mp_enhanced,
                              float repeated[57]) {
    if (!mbe_ambe2400_history_held(prev_mp)) {
        return 0;
    }
    memcpy(repeated, prev_mp_enhanced->log2Ml, sizeof(prev_mp_enhanced->log2Ml));
    if (cur_mp == prev_mp_enhanced) {
        memcpy(cur_mp->log2Ml, prev_mp->log2Ml, sizeof(cur_mp->log2Ml));
    }
    return 1;
}

/* Whether the error level muted the last frame. */
static int
ambe2400_last_frame_muted(const mbe_parms* prev_mp) {
    return (prev_mp->Vl[0] & MBE_AMBE2400_FRAME_MUTED) != 0;
}

/* Crossfade from `outgoing` to the frame in aout_buf over the first
 * MBE_AMBE2400_TONE_FADE samples. The samples after them are not touched: a
 * blend at a gain of 1 is not the frame's own sample in a build whose
 * floating-point mode lets the compiler rearrange it. Both parts were limited
 * at full scale, and the rounded blend of two samples at a bound can pass it
 * by a float step: the blended samples are limited again (one under the limit
 * stays as it is, bit for bit). */
static void
ambe2400_fade_in_over(float* aout_buf, const float* outgoing) {
    for (int n = 0; n < MBE_AMBE2400_TONE_FADE; ++n) {
        const float gain = (float)n / (float)MBE_AMBE2400_TONE_FADE;
        aout_buf[n] = (gain * aout_buf[n]) + ((1.0f - gain) * outgoing[n]);
    }
    mbe_clipFloatBuffer(aout_buf, MBE_AMBE2400_TONE_FADE, MBE_OUTPUT_LIMITED_FULL_SCALE);
}

/* Whether the last frame played speech: not muted by the error level or at the
 * repeat limit (which leaves a silent last frame). */
static int
ambe2400_last_frame_audible(const mbe_parms* prev_mp) {
    return !ambe2400_last_frame_muted(prev_mp) && prev_mp->repeatCount < MBE_MAX_FRAME_REPEATS;
}

/*
 * A tone entered right after a heard voiced frame: on DVSI's decoder the voiced
 * frame's pulse train runs on into the tone, its rate crossing to the tone's
 * fundamental, after the octave step the train takes between two voiced models
 * (mbe_subframe.c, octave_step()); after a frame with no voiced band the tone
 * starts as a fresh train (docs/dvsi-parity.md, "D-STAR tone transitions").
 * The library does not render the crossing: the tone plays at its own
 * frequency from its first sample, from the phase a linear crossing over the
 * first 80 samples leaves at its end, the fresh start (mbe_startToneDstar())
 * moved on by phi + 40 (f_v - f_t) cycles of the tone's fundamental f_t, each
 * component by its harmonic number of it (mbe_startToneDstarAt()), phi the
 * train's phase at the voiced frame's end and f_v the voiced frame's pitch,
 * both after the octave step. Whether the tone continues the train, and the
 * offset, are functions of the incoming states' stored bits alone, compared
 * with tables and whole numbers (no arithmetic on a float), the same in every
 * build and rounding mode; a copy of the states plays as the original. (A
 * build's own decode can store a pitch an ulp or a few from another build's or
 * another rounding mode's: the decision accepts both, and the offset is the
 * same.)
 */

/* The octave step of the train from a voice pitch of `rate` (2^-35 cycle per
 * sample, below 2^60) to a tone's fundamental of `tone` (2^-19 cycle per
 * sample), decided on whole numbers with octave_step()'s brackets: R = rate /
 * tone (the tone's period over the voice's) strictly inside (1.6, 2.4) halves
 * the train's phase and rate (1), strictly inside (0.4, 0.6) doubles them (-1),
 * and anything else glides (0). */
int
mbe_ambe2400_tone_octave(uint64_t rate, unsigned tone) {
    const uint64_t t = (uint64_t)tone << 16;
    const uint64_t r5 = 5u * rate;
    if (8u * t < r5 && r5 < 12u * t) {
        return 1;
    }
    return (2u * t < r5 && r5 < 3u * t) ? -1 : 0;
}

#ifndef DISABLE_AMBE_TONES
/* Everything from here to the #endif serves the tone's train start, which a
 * build without tones (NOTONES) does not compute: its tones play silence. */

/* 250 Hz in 2^-35 cycle per sample: the train's octave step between a voice
 * and a tone doubles the voice's pitch (into a tone) or halves the tone's
 * (into a voice) only with the voice's pitch under it. */
#define MBE_AMBE2400_OCTAVE_LIMIT_RATE (UINT64_C(1) << 30)

/* x times 2^shift (shift 0..35), rounded to the nearest whole number (a half
 * up), for a float x of [0, 1) given by its bits (below 0x3F800000): exact
 * integer arithmetic on the significand and the exponent. */
static uint64_t
ambe2400_scaled(uint32_t bits, int shift) {
    const int biased = (int)(bits >> 23);
    const uint64_t significand = (bits & 0x007FFFFFu) | ((biased != 0) ? 0x00800000u : 0u);
    const int exponent = ((biased != 0) ? biased : 1) - 150 + shift;
    if (exponent >= 0) {
        return significand << exponent;
    }
    if (exponent < -25) {
        return 0u;
    }
    return (significand + (UINT64_C(1) << (-exponent - 1))) >> -exponent;
}

/*
 * What a D-STAR voice decode stores for each voice code b0 (0..123), as tables
 * that are the same in every build and rounding mode, so that the tone train's
 * decision reads stored bits against constants only:
 *  - ambe2400_stored_w0[b0]: the pitch w0 as exact arithmetic rounds it to the
 *    nearest float: 2 pi N / 2^19 for the played-steps table's N, or, for the 25
 *    codes with no entry (class D), 2 pi f0 with f0 the float nearest the pitch
 *    law's 2^(MBE_AMBE2400_LOG2_F0_OFFSET - MBE_AMBE2400_LOG2_F0_SLOPE (b0 +
 *    0.5)). A build's decode forms them with its own arithmetic in the caller's
 *    rounding mode: a table code's pattern moves an ulp under FE_UPWARD (code
 *    13), a class D code's a few under another libm or a contracted argument
 *    (code 10: -2 ulps in GCC's Debug build, +1 in a native fast-math one). A
 *    stored w0 within MBE_AMBE2400_STORED_PITCH_ULPS of a code's pattern is that
 *    code's; the patterns fall with the code at least 127,665 ulps apart.
 *  - ambe2400_stored_L[b0]: the harmonic count the decode gives the code
 *    (mbe_ambe2400_harmonic_count() of the law's f0, a relative 6.4e-5 or more
 *    from a step, so no ulp moves it).
 *  - ambe2400_law_f0[b0]: the law's f0 pattern (the nominal fundamental the
 *    decode reads the harmonic count and the voicing columns from): for a
 *    class D code its multiple of 2^35 is the train's rate (a table code's is
 *    its N times 2^16).
 * test_ambe2400_tone_train checks every code at +-32 and +-33 ulps of a centre
 * it computes itself, and every build's own decode of every code against them.
 */
#define MBE_AMBE2400_STORED_PITCH_ULPS 32u

static const uint32_t ambe2400_stored_w0[124] = {
    0x3EA81B3Fu, 0x3EA596B6u, 0x3EA31BD5u, 0x3EA0AA76u, 0x3E9E4274u, 0x3E9BE3ADu, 0x3E998DFBu, 0x3E97413Eu, 0x3E94FD52u,
    0x3E92C214u, 0x3E908F66u, 0x3E8E6524u, 0x3E8C3E1Fu, 0x3E8A2CC3u, 0x3E8817B0u, 0x3E860DE6u, 0x3E840BECu, 0x3E8211A5u,
    0x3E801EF4u, 0x3E7C61FFu, 0x3E789FB7u, 0x3E74E678u, 0x3E713B80u, 0x3E6D9B84u, 0x3E6A0F8Cu, 0x3E668E23u, 0x3E630DBFu,
    0x3E5FBA60u, 0x3E5C5428u, 0x3E59107Eu, 0x3E55C9B0u, 0x3E529297u, 0x3E4F6B33u, 0x3E4C4D3Cu, 0x3E494EB0u, 0x3E46406Eu,
    0x3E433EBDu, 0x3E405C77u, 0x3E3D70C4u, 0x3E3AA7A0u, 0x3E37D1EBu, 0x3E351BA0u, 0x3E325F0Du, 0x3E2FABE6u, 0x3E2D1506u,
    0x3E2A7DE8u, 0x3E27F6FBu, 0x3E256663u, 0x3E22F85Au, 0x3E2080E4u, 0x3E1E0FB7u, 0x3E1BBAD0u, 0x3E1962C4u, 0x3E171A6Eu,
    0x3E14D53Cu, 0x3E12A2E4u, 0x3E106D67u, 0x3E0E3B0Fu, 0x3E0C1EB4u, 0x3E0A025Au, 0x3E07F5B4u, 0x3E05E90Fu, 0x3E03E2B2u,
    0x3E01EF2Fu, 0x3DFFF10Eu, 0x3DFC2FBBu, 0x3DF85545u, 0x3DF4B35Cu, 0x3DF0F850u, 0x3DED5CAFu, 0x3DE9D3E8u, 0x3DE64B21u,
    0x3DE2E1C4u, 0x3DDF7867u, 0x3DDC282Cu, 0x3DD8D1A9u, 0x3DD58DFFu, 0x3DD26377u, 0x3DCF38EFu, 0x3DCC2789u, 0x3DC91623u,
    0x3DC61797u, 0x3DC3190Au, 0x3DC0270Fu, 0x3DBD4E35u, 0x3DBA755Cu, 0x3DB7AF5Cu, 0x3DB4E95Cu, 0x3DB23C7Eu, 0x3DAF8957u,
    0x3DACE2C2u, 0x3DAA554Eu, 0x3DA7C192u, 0x3DA546F8u, 0x3DA2C616u, 0x3DA051C4u, 0x3D9DF695u, 0x3D9B8ED4u, 0x3D99467Eu,
    0x3D96F197u, 0x3D94BC1Au, 0x3D927A0Du, 0x3D903E48u, 0x3D8E21EDu, 0x3D8BF901u, 0x3D89E938u, 0x3D87D326u, 0x3D85CFEDu,
    0x3D83C66Cu, 0x3D81C97Cu, 0x3D7FBECAu, 0x3D7BDE0Cu, 0x3D782F92u, 0x3D7467F6u, 0x3D70C60Cu, 0x3D6D2423u, 0x3D698ECBu,
    0x3D661F25u, 0x3D62A2EFu, 0x3D5F4C6Cu, 0x3D5BE957u, 0x3D589DDFu, 0x3D555F5Au, 0x3D5224A2u,
};

static const unsigned char ambe2400_stored_L[124] = {
    9,  9,  9,  9,  9,  9,  9,  9,  9,  10, 10, 10, 10, 10, 10, 11, 11, 11, 11, 11, 11, 12, 12, 12, 12,
    12, 13, 13, 13, 13, 13, 14, 14, 14, 14, 15, 15, 15, 15, 15, 16, 16, 16, 16, 17, 17, 17, 17, 18, 18,
    18, 19, 19, 19, 20, 20, 20, 20, 21, 21, 21, 22, 22, 22, 23, 23, 23, 24, 24, 25, 25, 25, 26, 26, 27,
    27, 27, 28, 28, 29, 29, 30, 30, 30, 31, 31, 32, 32, 33, 33, 34, 34, 35, 36, 36, 37, 37, 38, 38, 39,
    40, 40, 41, 41, 42, 43, 43, 44, 45, 45, 46, 47, 47, 48, 49, 50, 50, 51, 52, 53, 54, 54, 55, 56,
};

static const uint32_t ambe2400_law_f0[124] = {
    0x3D560A2Du, 0x3D52D588u, 0x3D4FAD2Du, 0x3D4C90EEu, 0x3D49809Bu, 0x3D467C08u, 0x3D438306u, 0x3D40956Bu, 0x3D3DB309u,
    0x3D3ADBB6u, 0x3D380F49u, 0x3D354D95u, 0x3D329674u, 0x3D2FE9BCu, 0x3D2D4745u, 0x3D2AAEE8u, 0x3D28207Eu, 0x3D259BE1u,
    0x3D2320ECu, 0x3D20AF7Au, 0x3D1E4765u, 0x3D1BE88Au, 0x3D1992C6u, 0x3D1745F6u, 0x3D1501F8u, 0x3D12C6A9u, 0x3D1093E9u,
    0x3D0E6996u, 0x3D0C4791u, 0x3D0A2DB9u, 0x3D081BF0u, 0x3D061215u, 0x3D04100Cu, 0x3D0215B5u, 0x3D0022F3u, 0x3CFC6F55u,
    0x3CF8A77Au, 0x3CF4EE1Du, 0x3CF14308u, 0x3CEDA604u, 0x3CEA16DAu, 0x3CE69556u, 0x3CE32143u, 0x3CDFBA6Du, 0x3CDC60A2u,
    0x3CD913B1u, 0x3CD5D366u, 0x3CD29F93u, 0x3CCF7807u, 0x3CCC5C93u, 0x3CC94D09u, 0x3CC6493Cu, 0x3CC350FDu, 0x3CC06421u,
    0x3CBD827Du, 0x3CBAABE4u, 0x3CB7E02Eu, 0x3CB51F2Fu, 0x3CB268C0u, 0x3CAFBCB7u, 0x3CAD1AECu, 0x3CAA8339u, 0x3CA7F577u,
    0x3CA5717Fu, 0x3CA2F72Du, 0x3CA0865Au, 0x3C9E1EE3u, 0x3C9BC0A4u, 0x3C996B79u, 0x3C971F40u, 0x3C94DBD6u, 0x3C92A119u,
    0x3C906EE9u, 0x3C8E4524u, 0x3C8C23ABu, 0x3C8A0A5Cu, 0x3C87F91Au, 0x3C85EFC5u, 0x3C83EE3Fu, 0x3C81F46Au, 0x3C800228u,
    0x3C7C2EBAu, 0x3C7867D7u, 0x3C74AF6Eu, 0x3C71054Au, 0x3C6D6932u, 0x3C69DAF2u, 0x3C665A53u, 0x3C62E722u, 0x3C5F812Bu,
    0x3C5C283Cu, 0x3C58DC22u, 0x3C559CADu, 0x3C5269ACu, 0x3C4F42EEu, 0x3C4C2846u, 0x3C491985u, 0x3C46167Du, 0x3C431F01u,
    0x3C4032E4u, 0x3C3D51FDu, 0x3C3A7C1Eu, 0x3C37B11Fu, 0x3C34F0D5u, 0x3C323B17u, 0x3C2F8FBDu, 0x3C2CEE9Fu, 0x3C2A5796u,
    0x3C27CA7Bu, 0x3C254728u, 0x3C22CD78u, 0x3C205D45u, 0x3C1DF66Cu, 0x3C1B98C7u, 0x3C194435u, 0x3C16F893u, 0x3C14B5BDu,
    0x3C127B92u, 0x3C1049F2u, 0x3C0E20BBu, 0x3C0BFFCDu, 0x3C09E708u, 0x3C07D64Eu, 0x3C05CD7Eu,
};

/* The voice code whose stored pitch pattern `bits` lies within
 * MBE_AMBE2400_STORED_PITCH_ULPS of, or -1: whole numbers only (the patterns
 * fall with the code, so a binary search finds the two around `bits`; a NaN,
 * an infinity, a negative or subnormal value lies near none). */
static int
ambe2400_stored_code(uint32_t bits) {
    int lo = 0;
    int hi = (int)(sizeof(ambe2400_stored_w0) / sizeof(ambe2400_stored_w0[0]));
    while (lo < hi) {
        const int mid = (lo + hi) / 2;
        if (ambe2400_stored_w0[mid] > bits) {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    for (int b0 = lo - 1; b0 <= lo; ++b0) {
        if (b0 < 0 || b0 > MBE_AMBE2400_MAX_VOICE_B0) {
            continue;
        }
        const uint32_t ref = ambe2400_stored_w0[b0];
        if (((bits > ref) ? bits - ref : ref - bits) <= MBE_AMBE2400_STORED_PITCH_ULPS) {
            return b0;
        }
    }
    return -1;
}

/*
 * The voice code of a model whose every field the tone train's decision reads
 * is what a heard, unrepeated D-STAR voice decode stores, or -1: Vl[0] 0 (no
 * mute bit, no held history or tone word), repeat count 0, the mark word
 * PHIl[0] the pattern of +0 (MBE_FRAME_MARK_NONE as the decode stores it; any
 * other pattern, a NaN, 1024.0f, another codec's mark, is no such model), a
 * pitch within MBE_AMBE2400_STORED_PITCH_ULPS of a code's, that code's harmonic
 * count, every voicing word of 1..L 0 or 1 and one of them 1. Compared by
 * stored bit patterns and whole numbers, with no arithmetic on a float.
 */
static int
ambe2400_voice_model_code(const mbe_parms* mp) {
    if (mp->Vl[0] != 0 || mp->repeatCount != 0 || ambe2400_float_bits(&mp->PHIl[0]) != 0u) {
        return -1;
    }
    const int b0 = ambe2400_stored_code(ambe2400_float_bits(&mp->w0));
    if (b0 < 0 || mp->L != ambe2400_stored_L[b0]) {
        return -1;
    }
    int voiced = 0;
    for (int l = 1; l <= mp->L; ++l) {
        if (mp->Vl[l] != 0 && mp->Vl[l] != 1) {
            return -1;
        }
        voiced |= mp->Vl[l];
    }
    return voiced ? b0 : -1;
}

/* Whether a float's bits are those of a whole number 0..32, as
 * store_pulse_train() writes a pulse count: +0, or a positive normal value of
 * at most 32.0f (0x42000000) with no fraction bits below its units. */
static int
ambe2400_whole_count(uint32_t bits) {
    if (bits == 0u) {
        return 1;
    }
    if (bits < 0x3F800000u || bits > 0x42000000u) {
        return 0;
    }
    const unsigned exponent = (bits >> 23) - 127u; /* 0..5 */
    return (bits & (0x007FFFFFu >> exponent)) == 0u;
}

/* Whether the last synthesized frame holds a pulse train as the speech
 * renderer stores it (store_pulse_train(), mbe_subframe.c): the subframe
 * rendering's mark, a whole pulse count of 0..32 (a fractional one, which the
 * renderer would truncate, is none a frame stores), and a train phase of
 * [0, 1) by its bits (1.0f is 0x3F800000). */
static int
ambe2400_train_stored(const mbe_parms* prev_mp_enhanced) {
    const uint32_t count = ambe2400_float_bits(&prev_mp_enhanced->noiseOverlap[0]);
    const uint32_t phase = ambe2400_float_bits(&prev_mp_enhanced->noiseOverlap[MBE_PULSE_PHASE_SLOT]);
    return mbe_subframe_state_is_marked(prev_mp_enhanced) && ambe2400_whole_count(count) && phase < 0x3F800000u;
}

/* The b1 bits that voice harmonic l of code b0's decode
 * (mbe_ambe2400_harmonic_voiced()): the 1 kHz column of 16 l f0 and that of
 * 16 l f0 + 0.5 (columns capped at 7, two to a b1 bit), in whole numbers from
 * the law's f0 pattern (every code's 16 l f0 and 16 l f0 + 0.5 lie a relative
 * 2.7e-6 or more from a whole number, far beyond a float's rounding or a
 * build's few ulps of f0, so the decode's float columns are these). */
static unsigned
ambe2400_voicing_bits(int b0, int l) {
    const uint32_t f0 = ambe2400_law_f0[b0]; /* normal, under 1 */
    const uint64_t significand = (uint64_t)((f0 & 0x007FFFFFu) | 0x00800000u);
    const unsigned shift = 150u - (f0 >> 23); /* f0 = significand 2^-shift */
    const uint64_t scaled = 16u * (uint64_t)l * significand;
    unsigned own = (unsigned)(scaled >> shift);
    unsigned above = (unsigned)((scaled + (UINT64_C(1) << (shift - 1u))) >> shift);
    own = (own > 7u) ? 7u : own;
    above = (above > 7u) ? 7u : above;
    return (1u << (3u - own / 2u)) | (1u << (3u - above / 2u));
}

/* Whether a decoded model's voicing (Vl[1..L], each 0 or 1) is one of the 16
 * that b1 gives code b0: the decoded model of a frame, not the synthesized one,
 * which a caller's state may voice otherwise. */
static int
ambe2400_decoded_voicing(const mbe_parms* mp, int b0) {
    unsigned bits[57];
    for (int l = 1; l <= mp->L; ++l) {
        bits[l] = ambe2400_voicing_bits(b0, l);
    }
    for (unsigned b1 = 0u; b1 < 16u; ++b1) {
        int l = 1;
        while (l <= mp->L && mp->Vl[l] == (int)((b1 & bits[l]) != 0u)) {
            ++l;
        }
        if (l > mp->L) {
            return 1;
        }
    }
    return 0;
}

/* Whether the synthesized model voices exactly the harmonics the decoded one
 * does, word for word over 1..L: D-STAR's adaptive smoothing voices no band
 * (docs/dvsi-parity.md, "Rate 33 and D-STAR: adaptive smoothing voices no
 * band"), so a heard decode leaves one voicing in both, and any other pair is
 * a caller's state. */
static int
ambe2400_voicing_kept(const mbe_parms* prev_mp, const mbe_parms* prev_mp_enhanced) {
    for (int l = 1; l <= prev_mp->L; ++l) {
        if (prev_mp_enhanced->Vl[l] != prev_mp->Vl[l]) {
            return 0;
        }
    }
    return 1;
}

/* A voice code's played pitch in 2^-35 cycle per sample: its grid steps
 * (2^-19 cycle) times 2^16, or a class D code's law f0 times 2^35, a whole
 * number (ambe2400_train_rate()). */
static uint64_t
ambe2400_code_rate(int b0) {
    const unsigned steps = ambe2400_played_steps[b0];
    return (steps != 0u) ? ((uint64_t)steps << 16) : ambe2400_scaled(ambe2400_law_f0[b0], 35);
}

/* The 128-bit product of two 64-bit whole numbers, from 32-bit halves. */
static void
ambe2400_mul128(uint64_t a, uint64_t b, uint64_t* hi, uint64_t* lo) {
    const uint64_t a0 = a & 0xFFFFFFFFu, a1 = a >> 32, b0 = b & 0xFFFFFFFFu, b1 = b >> 32;
    const uint64_t p00 = a0 * b0, p01 = a0 * b1, p10 = a1 * b0, p11 = a1 * b1;
    const uint64_t mid = (p00 >> 32) + (p01 & 0xFFFFFFFFu) + (p10 & 0xFFFFFFFFu);
    *lo = (mid << 32) | (p00 & 0xFFFFFFFFu);
    *hi = p11 + (p01 >> 32) + (p10 >> 32) + (mid >> 32);
}

/* Whether a b < c d, in whole numbers. */
static int
ambe2400_less128(uint64_t a, uint64_t b, uint64_t c, uint64_t d) {
    uint64_t h1, l1, h2, l2;
    ambe2400_mul128(a, b, &h1, &l1);
    ambe2400_mul128(c, d, &h2, &l2);
    return h1 < h2 || (h1 == h2 && l1 < l2);
}

/*
 * The octave step of the first interval after a tone, as octave_step() takes
 * it between the tone's fundamental and the mid-frame pitch (the train's rate
 * over the mid-frame pitch strictly inside (0.4, 0.6) doubles, inside (1.6,
 * 2.4) halves), decided in whole numbers: `tone` is the tone's fundamental in
 * 2^-35 cycle per sample, and the mid-frame pitch squared, in the same unit,
 * is q a / b. Returns 1 to halve, -1 to double, 0 to glide.
 */
int
mbe_ambe2400_exit_octave(uint64_t tone, uint64_t q, uint64_t a, uint64_t b) {
    const uint64_t t2 = tone * tone;
    if (ambe2400_less128(4u * a, q, 25u * b, t2) && ambe2400_less128(25u * b, t2, 9u * a, q)) {
        return -1;
    }
    if (ambe2400_less128(64u * a, q, 25u * b, t2) && ambe2400_less128(25u * b, t2, 144u * a, q)) {
        return 1;
    }
    return 0;
}

/*
 * Whether a model is one of the two the decoder stores at no code's pitch, by
 * its stored bits: the reset model (mbe_initAmbeParms_common(): the silence
 * pitch, MBE_AMBE_INIT_L harmonics, no voiced band, the mark word +0) or a
 * b0 124 frame's model (the silence pitch, its MBE_AMBE_SILENCE_L harmonics,
 * no voiced band, MBE_FRAME_MARK_PITCH_ABSENT). Before a voiced frame
 * neither gives the mid-frame pitch (mid_pitch(): the voiced frame's own).
 * Any other model at that pitch, a voiced one or one with another count or
 * mark, is neither.
 */
static int
ambe2400_unpitched_model(const mbe_parms* mp) {
    if (!mbe_ambe_is_silence_w0(mp)) {
        return 0;
    }
    const uint32_t mark = ambe2400_float_bits(&mp->PHIl[0]);
    const int reset = mp->L == MBE_AMBE_INIT_L && mark == 0u;
    const int null = mp->L == MBE_AMBE_SILENCE_L && mbe_frame_mark(mp) == MBE_FRAME_MARK_PITCH_ABSENT;
    if (!reset && !null) {
        return 0;
    }
    for (int l = 1; l <= mp->L; ++l) {
        if (mp->Vl[l] != 0) {
            return 0;
        }
    }
    return 1;
}

/*
 * The mid-frame pitch of the first voice frame after a tone, of code b0, as
 * the renderer takes it (mid_pitch()) from the last synthesized model (the
 * last speech frame before the tone, prev_mp_enhanced) and the frame's own,
 * squared as q a / b in (2^-35 cycle per sample)^2 (mbe_ambe2400_exit_octave()):
 *  - the last model voiced, of the same code and pitch bits: the frame's own
 *    pitch, q = R^2 (R = ambe2400_code_rate(b0));
 *  - voiced, of another code: the mean with the renderer's excess, q = P R
 *    and a / b = 20001^2 / 20000^2 (P the last model's code rate);
 *  - with no voiced band, marked MBE_FRAME_MARK_PITCH_CARRIES: the plain
 *    mean, q = P R;
 *  - with no voiced band otherwise: the frame's own pitch, q = R^2.
 * The last model may also be one of the two the decoder stores at no code's
 * pitch, recognised by their stored bits (ambe2400_unpitched_model()): the
 * frame's own pitch then, q = R^2, case 1.
 * Returns the case, 1 to 4, or 0 for a last model it does not recognise (a
 * pitch that is no code's, a harmonic count not the code's, a voicing word
 * not 0 or 1, the same code with other pitch bits): the exit then plays as
 * any voice frame.
 */
static int
ambe2400_exit_mid(const mbe_parms* enh, const mbe_parms* cur, int b0, uint64_t* q, uint64_t* a, uint64_t* b) {
    const uint64_t r = ambe2400_code_rate(b0);
    *a = 1u;
    *b = 1u;
    if (ambe2400_unpitched_model(enh)) {
        *q = r * r;
        return 1;
    }
    const int bp = ambe2400_stored_code(ambe2400_float_bits(&enh->w0));
    if (bp < 0 || enh->L != ambe2400_stored_L[bp]) {
        return 0;
    }
    int voiced = 0;
    for (int l = 1; l <= enh->L; ++l) {
        if (enh->Vl[l] != 0 && enh->Vl[l] != 1) {
            return 0;
        }
        voiced |= enh->Vl[l];
    }
    if (voiced && bp == b0) {
        if (ambe2400_float_bits(&enh->w0) != ambe2400_float_bits(&cur->w0)) {
            return 0;
        }
        *q = r * r;
        return 2;
    }
    if (voiced) {
        *q = ambe2400_code_rate(bp) * r;
        *a = UINT64_C(20001) * 20001u;
        *b = UINT64_C(20000) * 20000u;
        return 3;
    }
    if (mbe_frame_mark(enh) == MBE_FRAME_MARK_PITCH_CARRIES) {
        *q = ambe2400_code_rate(bp) * r;
        return 4;
    }
    *q = r * r;
    return 1;
}

/*
 * Whether a tone entered now continues the last frame's train, with the
 * train's rate (2^-35 cycle per sample) if it does; else it starts fresh, as
 * after a frame with no voiced band. Fail closed: it continues only when the
 * three state objects are distinct (with aliased states the old rendering
 * stands), both the decoded model (prev_mp) and the model as synthesized
 * (prev_mp_enhanced) are what a heard, unrepeated D-STAR voice decode stores
 * (ambe2400_voice_model_code(); a model with no voiced band has no voicing
 * word 1 in prev_mp), of one pitch by bit pattern, the decoded
 * voicing one that b1 gives the code (ambe2400_decoded_voicing()) and kept in
 * the synthesized model (ambe2400_voicing_kept()), and the synthesized one
 * holds a train as the speech renderer stores it (ambe2400_train_stored()).
 * The checks cover the fields a heard, unrepeated D-STAR voice decode writes;
 * a hand-made state that passes every one of them can only move the tone's
 * start phase. Anything else starts the tone fresh, as before the rule:
 * ineligible starts retain their previous rendering. A word another codec writes
 * (a rate-33 or P25 mark, rate 33's pulsed-row word) stays inert in D-STAR's
 * rendering, which a mark of another codec's decoder never steers (a mark is
 * honoured only by the rendering of the codec whose decoder writes it); here it
 * only withholds the continuation, the state not being one this decoder
 * leaves (P25 code 81 plays D-STAR code 76's pitch and count, and only its mark
 * tells its model apart), and the tone plays exactly as it did before the
 * rule.
 * Observed in DVSI's D-STAR vectors before a tone: frames with no voiced band
 * (745 after pitch-absent b0 34 frames whose phase can be read, 744 fresh, and
 * one more within two frames of a tone, fresh), two frames muted by the error
 * level (dam_e10_hd, present, DVSI's decode silent there, no phase to read);
 * never a lost frame's repeat, a b0 124 frame or a single tone's tail.
 */
static int
ambe2400_train_rate(const mbe_parms* cur_mp, const mbe_parms* prev_mp, const mbe_parms* prev_mp_enhanced,
                    uint64_t* rate) {
    if (cur_mp == prev_mp || cur_mp == prev_mp_enhanced || prev_mp == prev_mp_enhanced) {
        return 0;
    }
    const int b0 = ambe2400_voice_model_code(prev_mp_enhanced);
    if (b0 < 0 || ambe2400_voice_model_code(prev_mp) != b0
        || ambe2400_float_bits(&prev_mp->w0) != ambe2400_float_bits(&prev_mp_enhanced->w0)
        || !ambe2400_train_stored(prev_mp_enhanced)) {
        return 0;
    }
    if (!ambe2400_decoded_voicing(prev_mp, b0) || !ambe2400_voicing_kept(prev_mp, prev_mp_enhanced)) {
        return 0;
    }
    const unsigned steps = ambe2400_played_steps[b0];
    /* A class D code's law f0 lies in [2^-8, 1): times 2^35 a whole number,
     * and an even one. */
    *rate = (steps != 0u) ? ((uint64_t)steps << 16) : ambe2400_scaled(ambe2400_law_f0[b0], 35);
    return 1;
}

/*
 * Whether a tone of `index` entered now continues the last frame's train
 * (ambe2400_train_rate()), and if it does the offset it starts at in 2^-32
 * cycle of its fundamental: phi + 40 (f_v - f_t), modulo a cycle, after the
 * octave step (mbe_ambe2400_tone_octave()); phi the stored train phase. With
 * r = f_v 2^35 and t = f_t 2^19, 40 (f_v - f_t) cycles are 5 (r - t 2^16) of
 * 2^-32 cycle, a whole number, and phi 2^32 is rounded to one first: the sum
 * is exact.
 */
static int
ambe2400_tone_train(int index, const mbe_parms* cur_mp, const mbe_parms* prev_mp, const mbe_parms* prev_mp_enhanced,
                    uint32_t* offset) {
    unsigned tone, first, second;
    uint64_t rate;
    if (!ambe2400_train_rate(cur_mp, prev_mp, prev_mp_enhanced, &rate)
        || !mbe_tone_dstar_harmonics(index, &tone, &first, &second)) {
        return 0;
    }
    const uint32_t phi = ambe2400_float_bits(&prev_mp_enhanced->noiseOverlap[MBE_PULSE_PHASE_SLOT]);
    int octave = mbe_ambe2400_tone_octave(rate, tone);
    if (octave < 0 && rate >= MBE_AMBE2400_OCTAVE_LIMIT_RATE) {
        /* Doubled only from a voice pitch under 250 Hz (2^30 of 2^-35 cycle
         * per sample), as the AMBE-3003 measurements on #218 show: from a
         * higher voice the train glides to the tone. */
        octave = 0;
    }
    /* Halved: phi / 2 and rate / 2 (rate is even); doubled: 2 phi modulo a
     * cycle and 2 rate. */
    const uint64_t phase = ambe2400_scaled(phi, 32 - octave);
    if (octave > 0) {
        rate >>= 1;
    } else if (octave < 0) {
        rate <<= 1;
    }
    const uint64_t glide = 5u * (rate - ((uint64_t)tone << 16));
    *offset = (uint32_t)(phase + glide);
    return 1;
}
#endif /* DISABLE_AMBE_TONES */

/* Whether a decoded voice model is the one b0 124 decodes to
 * (ambe2400_setup_voice_model()): the silence pitch, by its bit pattern, with
 * its 14 harmonics. No other pitch code decodes to that pitch (the predicate's
 * table in tests/test_ambe2400_frame_types.c decodes all 128; test_low_cut_range
 * in tests/test_subframe_synthesis.c), so the model says what the frame's bits
 * said. */
static int
ambe2400_null_model(const mbe_parms* mp) {
    return mp->L == MBE_AMBE_SILENCE_L && mbe_ambe_is_silence_w0(mp);
}

/* A decoded b0 124 frame with three distinct state objects: what the three
 * rules of such a frame have in common (ambe3600x2400_internal.h). */
static int
ambe2400_null_frame_apart(int frame_class, const mbe_parms* cur_mp, const mbe_parms* prev_mp,
                          const mbe_parms* prev_mp_enhanced) {
    return frame_class == 0 && ambe2400_null_model(cur_mp) && cur_mp != prev_mp && cur_mp != prev_mp_enhanced
           && prev_mp != prev_mp_enhanced;
}

int
mbe_ambe2400_null_frame_holds(int frame_class, int leaving_tone, const mbe_parms* cur_mp, const mbe_parms* prev_mp,
                              const mbe_parms* prev_mp_enhanced) {
    if (frame_class != 0 || !ambe2400_null_model(cur_mp)) {
        return 0;
    }
    if (leaving_tone || !ambe2400_last_frame_audible(prev_mp) || (cur_mp->Vl[0] & MBE_AMBE2400_FRAME_MUTED) != 0) {
        return 0;
    }
    return cur_mp != prev_mp && cur_mp != prev_mp_enhanced && prev_mp != prev_mp_enhanced;
}

int
mbe_ambe2400_null_frame_after_tone(int frame_class, int leaving_tone, const mbe_parms* cur_mp, const mbe_parms* prev_mp,
                                   const mbe_parms* prev_mp_enhanced) {
    return leaving_tone && ambe2400_null_frame_apart(frame_class, cur_mp, prev_mp, prev_mp_enhanced);
}

int
mbe_ambe2400_null_frame_after_mute(int frame_class, const mbe_parms* cur_mp, const mbe_parms* prev_mp,
                                   const mbe_parms* prev_mp_enhanced) {
    return prev_mp->repeatCount >= MBE_MAX_FRAME_REPEATS
           && ambe2400_null_frame_apart(frame_class, cur_mp, prev_mp, prev_mp_enhanced);
}

/* Under the first tone frame, the last frame repeated, as a lost frame plays
 * it (the prediction history is unchanged), to be faded out. */
static void
ambe2400_speech_under_tone(float* speech, const struct ambe2400_amplitudes* amp, const mbe_parms* cur_mp,
                           const mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced) {
    mbe_parms repeated = *cur_mp;
    /* Read now: a caller may keep one state as cur_mp and prev_mp_enhanced. */
    const float seed = cur_mp->noiseSeed;
    float overlap[sizeof(prev_mp_enhanced->previousUw) / sizeof(prev_mp_enhanced->previousUw[0])] = {0.0f};
    /* The overlap the frame before left, if it is a subframe's: the other
     * rendering's (a caller's mbe_synthesizeSpeechf()) is not, and stays out. */
    if (mbe_subframe_state_is_marked(prev_mp_enhanced)) {
        memcpy(overlap, prev_mp_enhanced->previousUw, sizeof(overlap));
    }
    mbe_repeat_load_model(&repeated, prev_mp);
    memcpy(repeated.log2Ml, amp->repeated, sizeof(repeated.log2Ml));
    repeated.repeatCount = 0;
    float pre_enh_rm0 = mbe_spectralAmpEnhanceWithRm0(&repeated, MBE_HIGH_BAND_GAIN_AMBE2400);
    mbe_synthesizeSpeechWithPreEnhRm0Startf(speech, &repeated, prev_mp_enhanced, pre_enh_rm0, MBE_MUTE_NOISE_COMFORT,
                                            MBE_VOICED_SYNTHESIS_DVSI, MBE_AMPLITUDE_LIMIT_SPEC,
                                            MBE_SYNTHESIS_CONTINUES, MBE_OUTPUT_LIMITED_FULL_SCALE);
    mbe_moveMbeParms(&repeated, prev_mp_enhanced);
    mbe_copy_error_state(prev_mp_enhanced, cur_mp);
    /* DVSI's noise generator stands still through a tone frame: the voice
     * after the tone draws from where the frame before it left off, over the
     * unvoiced overlap that frame left (the repeat's belongs to noise the
     * voice has yet to draw). */
    prev_mp_enhanced->noiseSeed = seed;
    memcpy(prev_mp_enhanced->previousUw, overlap, sizeof(overlap));
}

static void
ambe2400_play_tone(float* aout_buf, mbe_process_result* result, int index, int volume, int history,
                   const struct ambe2400_amplitudes* amp, mbe_parms* cur_mp, mbe_parms* prev_mp,
                   mbe_parms* prev_mp_enhanced) {
    int held_index, held_volume;
    const int entering = !mbe_ambe2400_held_tone(prev_mp, &held_index, &held_volume);
    float speech[160] = {0};
    uint32_t train = 0u;
#ifndef DISABLE_AMBE_TONES
    /* Read before the speech under the tone writes the last frame. */
    const int continues = entering && ambe2400_tone_train(index, cur_mp, prev_mp, prev_mp_enhanced, &train);
#else
    /* No tone plays: no oscillator phase to compute (mbe_startToneDstar*() do nothing). */
    const int continues = 0;
#endif

    if (entering && ambe2400_last_frame_audible(prev_mp)) {
        ambe2400_speech_under_tone(speech, amp, cur_mp, prev_mp, prev_mp_enhanced);
    }
    /* A tone after a frame that was not one starts as a fresh pulse train
     * (mbe_startToneDstar()), as DVSI's decoder starts one after a frame with no
     * voiced band, or after a heard voiced frame where that frame's train
     * leaves it (ambe2400_tone_train()). A tone after a tone goes on from the
     * phases it left. */
    if (continues) {
        mbe_startToneDstarAt(cur_mp, index, train);
    } else if (entering) {
        mbe_startToneDstar(cur_mp, index);
    }
    /* A tone that goes on at another volume moves to it over the first
     * MBE_AMBE2400_TONE_FADE samples, before the output clips, as on DVSI's
     * AMBE-3000; a new tone index starts at once (docs/dvsi-parity.md, "D-STAR
     * tone transitions"). */
    if (!entering && held_index == index && held_volume != volume && ambe2400_last_frame_audible(prev_mp)) {
        mbe_renderToneDstarFromf(aout_buf, cur_mp, index, held_volume, volume, MBE_AMBE2400_TONE_FADE,
                                 MBE_OUTPUT_LIMITED_FULL_SCALE);
    } else {
        mbe_renderToneDstarf(aout_buf, cur_mp, index, volume, MBE_OUTPUT_LIMITED_FULL_SCALE);
    }
    if (entering) {
        ambe2400_fade_in_over(aout_buf, speech);
    }
    /* The error level mutes a tone as it mutes voice, after synthesis, so the
     * tone state advances: on DVSI's dam_e10_hd vector a channel error that
     * reads as a tone stays silent there. */
    const int muted = ambe2400_error_rate_mutes(result, cur_mp);
    if (muted) {
        mbe_result_set_flag(result, MBE_PROCESS_FLAG_MUTE);
        ambe2400_mute_noise(aout_buf);
    }
    ambe2400_hold_tone(cur_mp, index, volume, muted, history);
    /* With one state as cur_mp and prev_mp_enhanced, the speech under a tone's
     * first frame left that state as the repeat it synthesized, enhanced and
     * adaptively smoothed with this frame's error state, and that model is
     * committed (with the prediction history's log2Ml). Three states commit
     * cur_mp's: the last frame's model as that frame enhanced and smoothed it
     * with its own error state. With channel errors enough for the smoothing
     * to scale the amplitudes, the two commit different amplitudes, as on
     * main; neither is established against DVSI's decoder. (D-STAR's smoothing
     * voices no band, so the voicing they commit is one.) */
    ambe2400_commit(cur_mp, prev_mp, amp);
}

static void
ambe2400_synthesize_tone(float* aout_buf, mbe_process_result* result, const char ambe_d[49], int index,
                         const struct ambe2400_amplitudes* amp, mbe_parms* cur_mp, mbe_parms* prev_mp,
                         mbe_parms* prev_mp_enhanced) {
    const int history = prev_mp->Vl[0] & MBE_AMBE2400_HISTORY_BITS;
    ambe2400_play_tone(aout_buf, result, index, mbe_tone_dstar_volume(ambe_d), history, amp, cur_mp, prev_mp,
                       prev_mp_enhanced);
}

/* Leaving a tone: the voice fades in under the tone's fading tail (silent if
 * the error level muted the tone), which goes on from the tone's phases. */
struct ambe2400_tone_tail {
    int index;
    int volume;
    int audible;
    int swn;
    uint32_t tone_phase;
};

static void
ambe2400_fade_in_from_tone(float* aout_buf, const struct ambe2400_tone_tail* held) {
    float tail[160] = {0};
    if (held->audible) {
        mbe_parms tone;
        memset(&tone, 0, sizeof(tone));
        tone.swn = held->swn;
        tone.tonePhase = held->tone_phase;
        mbe_renderToneDstarf(tail, &tone, held->index, held->volume, MBE_OUTPUT_LIMITED_FULL_SCALE);
    }
    ambe2400_fade_in_over(aout_buf, tail);
}

/*
 * A lost frame right after a tone: DVSI's AMBE-3000 plays the tone's tail
 * fading out over the first MBE_AMBE2400_TONE_FADE samples and then silence,
 * and the lost frames after it are silent, so the frame it repeats is the
 * tone, silent once it ends (#156). The repeated model is silenced, as is the
 * last synthesized frame it would overlap (its amplitudes and its unvoiced
 * overlap); the prediction history is kept.
 */
static void
ambe2400_silence_after_tone(mbe_parms* cur_mp, mbe_parms* prev_mp_enhanced) {
    memset(cur_mp->Ml, 0, sizeof(cur_mp->Ml));
    memset(prev_mp_enhanced->Ml, 0, sizeof(prev_mp_enhanced->Ml));
    memset(prev_mp_enhanced->previousUw, 0, sizeof(prev_mp_enhanced->previousUw));
}

/*
 * Lost frames after a dual-frequency tone (DTMF 128..143, call progress
 * 144..147): on a DVMEGA DVstick 30 the first three play on at the tone's
 * level and the 4th is 6 to 8 dB lower (#156), so the tone goes on, from its
 * phases, until the repeat limit, whose mute it fades out under over the first
 * 80 samples. The fade's shape and the phases are not measured, only frame
 * levels. After a single-frequency tone (5..122; index 32 measured) a lost
 * frame plays the tone's tail and then silence
 * (ambe2400_silence_after_tone()).
 */
static int
ambe2400_tone_outlasts_lost_frame(int index) {
    return index >= 128;
}

/*
 * The rules of a b0 124 frame (ambe3600x2400_internal.h), decided before the
 * frame writes a state; 0 for every other frame. At most one of `holds` and
 * the other two is set: a hold needs a frame before that was heard and left
 * no tone.
 */
struct ambe2400_null_rules {
    int holds;        /* mbe_ambe2400_null_frame_holds(): the last frame stands at mid-frame too */
    int from_silence; /* mbe_ambe2400_null_frame_after_tone(): from the last frame silenced */
    int no_resume;    /* mbe_ambe2400_null_frame_after_mute(): no start from the history */
};

/*
 * A b0 124 frame right after a tone (mbe_ambe2400_null_frame_after_tone()) is
 * synthesized against the last synthesized frame (the speech under the tone's
 * first frame, or what stood before it) with its amplitudes and its unvoiced
 * overlap cleared, in place. Its pitch, voicing, phases, pulse train and marks
 * stay as they stand, so the frame's own model comes in as after a silent
 * frame of that model. The rule needs three distinct state objects, so the
 * cleared state is prev_mp_enhanced alone, and nothing reads it before the
 * frame's synthesized model replaces it, whole, right after the synthesis
 * (ambe2400_synthesize_voice()): the tone's fading tail was read before
 * (struct ambe2400_tone_tail), and the error level's mute and the frame after
 * read cur_mp and the state that replaced it. Done in place rather than on a
 * copy, which would put a whole parameter set on the stack of every voice
 * frame.
 */
static void
ambe2400_silence_last_frame(mbe_parms* prev_mp_enhanced) {
    memset(prev_mp_enhanced->Ml, 0, sizeof(prev_mp_enhanced->Ml));
    memset(prev_mp_enhanced->previousUw, 0, sizeof(prev_mp_enhanced->previousUw));
}

/*
 * A voice frame, decoded or repeated. The state committed to prev_mp keeps the
 * prediction history's log2Ml; the frame is synthesized, and left as the last
 * synthesized frame, with those of the model it plays, and cur_mp gets the
 * history's back, as the next frame's decode leaves those above its harmonic
 * count as cur_mp holds them and commits them.
 *
 * A caller may keep one state as cur_mp and prev_mp_enhanced. It then stays
 * the last synthesized frame, with the played model's log2Ml (the next frame
 * gets the history's back, ambe2400_take_held_amplitudes()), and there is no
 * last frame apart from this one to resume from after the repeat limit's
 * mute: the frame plays its own model, and commits it, as any voice frame
 * does with one state.
 *
 * With `rules->holds` (mbe_ambe2400_null_frame_holds(): a b0 124 frame after
 * a frame that was heard) the last synthesized model stands at this frame's
 * mid-frame too: the model carries MBE_FRAME_MARK_PREVIOUS_HELD through the
 * synthesis and gets the decoder's mark of such a frame back after it, so the
 * history committed before and the last synthesized frame left after carry
 * MBE_FRAME_MARK_PITCH_ABSENT as they always have (a repeat of the model, the
 * repeat limit's fade and the frame after read what they read before the
 * rule). With `rules->from_silence` (a b0 124 frame right after a tone) the
 * frame is synthesized against the last synthesized frame silenced
 * (ambe2400_silence_last_frame()); with `rules->no_resume` (a b0 124
 * frame right after the repeat limit's mute) it does not start from the
 * prediction history but from the silent last frame the mute left.
 */
static void
ambe2400_synthesize_voice(float* aout_buf, mbe_process_result* result, const struct ambe2400_amplitudes* amp,
                          mbe_parms* cur_mp, mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced,
                          const struct ambe2400_null_rules* rules) {
    if (cur_mp->repeatCount < MBE_MAX_FRAME_REPEATS) {
        const int one_state = cur_mp == prev_mp_enhanced;
        if (prev_mp->repeatCount >= MBE_MAX_FRAME_REPEATS && !one_state && !rules->no_resume) {
            ambe2400_resume_after_mute(prev_mp_enhanced, prev_mp);
        }
        ambe2400_commit(cur_mp, prev_mp, amp);
        memcpy(cur_mp->log2Ml, amp->played, sizeof(cur_mp->log2Ml));
        float pre_enh_rm0 = mbe_spectralAmpEnhanceWithRm0(cur_mp, MBE_HIGH_BAND_GAIN_AMBE2400);
        if (rules->holds) {
            mbe_set_frame_mark(cur_mp, MBE_FRAME_MARK_PREVIOUS_HELD);
        }
        if (rules->from_silence) {
            ambe2400_silence_last_frame(prev_mp_enhanced);
        }
        mbe_synthesizeSpeechWithPreEnhRm0Startf(aout_buf, cur_mp, prev_mp_enhanced, pre_enh_rm0, MBE_MUTE_NOISE_COMFORT,
                                                MBE_VOICED_SYNTHESIS_DVSI, MBE_AMPLITUDE_LIMIT_SPEC,
                                                MBE_SYNTHESIS_CONTINUES, MBE_OUTPUT_LIMITED_FULL_SCALE);
        if (rules->holds) {
            /* The mark a b0 124 frame decodes with (mbe_ambe2400_mark_unvoiced_pitch()). */
            mbe_set_frame_mark(cur_mp, MBE_FRAME_MARK_PITCH_ABSENT);
        }
        if (!one_state) {
            mbe_moveMbeParms(cur_mp, prev_mp_enhanced);
            memcpy(cur_mp->log2Ml, amp->committed, sizeof(cur_mp->log2Ml));
        }
        if (ambe2400_error_rate_mutes(result, cur_mp)) {
            mbe_result_set_flag(result, MBE_PROCESS_FLAG_MUTE);
            ambe2400_mute_noise(aout_buf);
        }
        return;
    }

    mbe_result_set_flag(result, MBE_PROCESS_FLAG_MUTE);
    ambe2400_mute_repeat_limit(aout_buf, result, amp, cur_mp, prev_mp, prev_mp_enhanced);
}

#ifndef DISABLE_AMBE_TONES
/* The refusals of ambe2400_exit_train() that the states decide alone, before
 * the tone and the models are read: aliasing, a repeat, the long-history bit. */
static int
ambe2400_exit_states_refuse(const mbe_parms* cur_mp, const mbe_parms* prev_mp, const mbe_parms* prev_mp_enhanced) {
    return cur_mp == prev_mp || cur_mp == prev_mp_enhanced || prev_mp == prev_mp_enhanced
           || (prev_mp->Vl[0] & MBE_AMBE2400_HISTORY_LONG) != 0 || cur_mp->repeatCount != 0
           || prev_mp->repeatCount != 0;
}

/*
 * The first voice frame after a tone continues the tone's train, as DVSI's
 * decoder plays it (docs/dvsi-parity.md, "D-STAR tone transitions"): its
 * pulse train starts at the phase X of the tone's fundamental and from the
 * tone's rate, after the octave step of its first interval
 * (mbe_ambe2400_exit_octave(), against the mid-frame pitch ambe2400_exit_mid()
 * gives; halved only for a voice pitch under 250 Hz, as on entry), and
 * glides to the mid-frame pitch over that interval. X is read from the
 * oscillators the fading tail plays (prev_mp's swn and tonePhase,
 * mbe_toneDstarFundamentalPhase()): the exit continues the phase of that
 * oscillator, whatever wrote it. Returns 1 with the start in *start, or 0
 * for every frame that plays as any voice frame (no start handed over):
 *  - a held tone not heard (muted at the repeat limit or by the error level);
 *  - states aliased, or this frame or the last one a repeat (repeatCount: a
 *    lost frame's is at least 1, and the repeat limit's mute leaves the last
 *    frame's at the limit);
 *  - prev_mp's word with bit 24 set (MBE_AMBE2400_HISTORY_LONG): a held
 *    history of 32 or more harmonics, which a rate-33 frame leaves with its
 *    tone (ambe3600x2450.c); the held tone then fades out under the voice as
 *    before this rule, once;
 *  - an index with no tone, an oscillator that gives no X (every harmonic
 *    number even: a deliberate simplification, see
 *    mbe_toneDstarFundamentalPhase(); a dual tone's components disagreeing;
 *    a single tone's second oscillator moved);
 *  - a model no voice code stores (ambe2400_voice_model_code(): a frame with
 *    no voiced band; a b0 124 frame, whose model carries the pitch-absent
 *    mark, so that none of the b0 124 rules meets this path; and the frame
 *    muted by the error level, whose word carries FRAME_MUTED, set before
 *    this), or a last model ambe2400_exit_mid() does not recognise.
 * Every decision is made on stored words and whole numbers.
 */
static int
ambe2400_exit_train(int index, int audible, const mbe_parms* cur_mp, const mbe_parms* prev_mp,
                    const mbe_parms* prev_mp_enhanced, struct mbe_train_start* start) {
    unsigned f0, h1, h2;
    uint32_t x;
    if (!audible || ambe2400_exit_states_refuse(cur_mp, prev_mp, prev_mp_enhanced)
        || !mbe_tone_dstar_harmonics(index, &f0, &h1, &h2) || !mbe_toneDstarFundamentalPhase(prev_mp, index, &x)) {
        return 0;
    }
    const int b0 = ambe2400_voice_model_code(cur_mp);
    uint64_t q, a, b;
    if (b0 < 0 || ambe2400_exit_mid(prev_mp_enhanced, cur_mp, b0, &q, &a, &b) == 0) {
        return 0;
    }
    const uint64_t tone = (uint64_t)f0 << 16; /* 2^-35 cycle per sample */
    int octave = mbe_ambe2400_exit_octave(tone, q, a, b);
    if (octave > 0 && ambe2400_code_rate(b0) >= MBE_AMBE2400_OCTAVE_LIMIT_RATE) {
        octave = 0;
    }
    /* X / 2^32 cycles of the fundamental, halved or doubled with the rate:
     * each value exact in binary64. */
    if (octave > 0) {
        start->phase = (double)x / 8589934592.0;
        start->from = (double)tone / 68719476736.0;
    } else if (octave < 0) {
        start->phase = (double)(x << 1) / 4294967296.0;
        start->from = (double)tone / 17179869184.0;
    } else {
        start->phase = (double)x / 4294967296.0;
        start->from = (double)tone / 34359738368.0;
    }
    return 1;
}

/* ambe2400_synthesize_voice() for a frame ambe2400_exit_train() accepted (a
 * decoded voice frame, three distinct states, neither it nor the last frame a
 * repeat, so none of the b0 124 rules), its train started at *start. The error
 * level never mutes such a frame: the frame driver records that mute in
 * cur_mp's word (MBE_AMBE2400_FRAME_MUTED) before the exit is tried, and the
 * exit takes only a model whose word is 0 (ambe2400_voice_model_code()). */
static void
ambe2400_synthesize_voice_after_tone(float* aout_buf, const struct ambe2400_amplitudes* amp, mbe_parms* cur_mp,
                                     mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced,
                                     const struct mbe_train_start* start) {
    ambe2400_commit(cur_mp, prev_mp, amp);
    memcpy(cur_mp->log2Ml, amp->played, sizeof(cur_mp->log2Ml));
    const float pre_enh_rm0 = mbe_spectralAmpEnhanceWithRm0(cur_mp, MBE_HIGH_BAND_GAIN_AMBE2400);
    mbe_synthesizeSpeechAfterTonef(aout_buf, cur_mp, prev_mp_enhanced, pre_enh_rm0, start);
    mbe_moveMbeParms(cur_mp, prev_mp_enhanced);
    memcpy(cur_mp->log2Ml, amp->committed, sizeof(cur_mp->log2Ml));
}
#endif

/* A voice frame: the first after a tone (held, else NULL) as
 * ambe2400_exit_train() accepts it, every other as ambe2400_synthesize_voice()
 * plays it. */
static void
ambe2400_synthesize_voice_frame(float* aout_buf, mbe_process_result* result, const struct ambe2400_amplitudes* amp,
                                mbe_parms* cur_mp, mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced,
                                const struct ambe2400_tone_tail* held, const struct ambe2400_null_rules* rules) {
#ifndef DISABLE_AMBE_TONES
    struct mbe_train_start start;
    if (held != NULL && ambe2400_exit_train(held->index, held->audible, cur_mp, prev_mp, prev_mp_enhanced, &start)) {
        ambe2400_synthesize_voice_after_tone(aout_buf, amp, cur_mp, prev_mp, prev_mp_enhanced, &start);
        return;
    }
#else
    (void)held;
#endif
    ambe2400_synthesize_voice(aout_buf, result, amp, cur_mp, prev_mp, prev_mp_enhanced, rules);
}

static void
ambe2400_synthesize_frame(float* aout_buf, mbe_process_result* result, const char ambe_d[49], int bad,
                          const struct ambe2400_amplitudes* amp, mbe_parms* cur_mp, mbe_parms* prev_mp,
                          mbe_parms* prev_mp_enhanced) {
    if (ambe2400_is_tone(bad)) {
        ambe2400_synthesize_tone(aout_buf, result, ambe_d, bad, amp, cur_mp, prev_mp, prev_mp_enhanced);
        return;
    }
    struct ambe2400_tone_tail held = {0, 0, 0, prev_mp->swn, prev_mp->tonePhase};
    const int leaving = mbe_ambe2400_held_tone(prev_mp, &held.index, &held.volume);
    const int repeat = (result->flags & MBE_PROCESS_FLAG_REPEAT) != 0u;
    held.audible = !ambe2400_last_frame_muted(prev_mp);
    /* A repeat keeps the prediction history its model carries. */
    const int history = repeat ? (cur_mp->Vl[0] & MBE_AMBE2400_HISTORY_BITS) : 0;
    cur_mp->Vl[0] = history | (ambe2400_error_rate_mutes(result, cur_mp) ? MBE_AMBE2400_FRAME_MUTED : 0);
    const int outlasts = leaving && repeat && ambe2400_tone_outlasts_lost_frame(held.index);
    if (outlasts && cur_mp->repeatCount < MBE_MAX_FRAME_REPEATS) {
        cur_mp->swn = prev_mp->swn;
        cur_mp->tonePhase = prev_mp->tonePhase;
        ambe2400_play_tone(aout_buf, result, held.index, held.volume, history, amp, cur_mp, prev_mp, prev_mp_enhanced);
        return;
    }
    if (leaving && repeat) {
        ambe2400_silence_after_tone(cur_mp, prev_mp_enhanced);
    }
    const struct ambe2400_null_rules rules = {
        mbe_ambe2400_null_frame_holds(bad, leaving, cur_mp, prev_mp, prev_mp_enhanced),
        mbe_ambe2400_null_frame_after_tone(bad, leaving, cur_mp, prev_mp, prev_mp_enhanced),
        mbe_ambe2400_null_frame_after_mute(bad, cur_mp, prev_mp, prev_mp_enhanced),
    };
    ambe2400_synthesize_voice_frame(aout_buf, result, amp, cur_mp, prev_mp, prev_mp_enhanced, leaving ? &held : NULL,
                                    &rules);
    /* The tone that went on fades out under the repeat limit's mute. */
    const int fades_out =
        (result->flags & MBE_PROCESS_FLAG_MUTE) == 0u || (outlasts && !ambe2400_error_rate_mutes(result, cur_mp));
    if (leaving && fades_out) {
        ambe2400_fade_in_from_tone(aout_buf, &held);
    }
}

int
mbe_processAmbe2400Dataf(float* aout_buf, mbe_process_result* result, const char ambe_d[49], mbe_parms* cur_mp,
                         mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced) {
    mbe_process_result local_result;
    int bad;
    int total_errors;
    int ret;

    if (!result) {
        mbe_initProcessResult(&local_result);
        result = &local_result;
    }
    if (!aout_buf) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    /* The caller's bits, taken once (mbe_take_bits()): ambe_d is not read after this. */
    char bits[49];
    ret = ambe2400_prepare_process(result, ambe_d, bits, cur_mp, prev_mp, prev_mp_enhanced, &total_errors);
    if (ret < 0) {
        return ret;
    }

    struct ambe2400_amplitudes amp;
    const int held = ambe2400_take_held_amplitudes(cur_mp, prev_mp, prev_mp_enhanced, amp.repeated);
    /* The verdict comes first: an untrusted frame is not decoded, so nothing
     * of it reaches the states (a decode writes cur_mp, and prev_mp's
     * amplitudes above its harmonic count and in slot 0). */
    bad = ambe2400_frame_untrusted(result) ? MBE_AMBE2400_FRAME_LOST : ambe2400_decode_parms(bits, cur_mp, prev_mp);
    if (!held) {
        memcpy(amp.repeated, prev_mp->log2Ml, sizeof(amp.repeated));
    }

    ambe2400_update_decode_state(bits, bad, result, cur_mp, prev_mp);
    /* A voice frame decoded plays its own model; any other frame, the repeated
     * one (a tone's first frame, under the tone). */
    memcpy(amp.played, (bad == 0) ? cur_mp->log2Ml : amp.repeated, sizeof(amp.played));
    memcpy(amp.committed, cur_mp->log2Ml, sizeof(amp.committed));
    /* One state as cur_mp and prev_mp_enhanced is the last synthesized frame
     * wherever the frame synthesizes against it (ambe2400_commit()). */
    if (cur_mp == prev_mp_enhanced) {
        memcpy(cur_mp->log2Ml, amp.played, sizeof(cur_mp->log2Ml));
    }
    ambe2400_synthesize_frame(aout_buf, result, bits, bad, &amp, cur_mp, prev_mp, prev_mp_enhanced);
    /* After the frame's last copy into the last synthesized frame: a rate-33
     * filter tuple left there is no part of this stream. */
    mbe_ambe2450_highpass_forget(prev_mp_enhanced);
    return result->total_errors;
}

int
mbe_processAmbe2400Data(short* aout_buf, mbe_process_result* result, const char ambe_d[49], mbe_parms* cur_mp,
                        mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced) {
    float float_buf[160];
    int ret;
    if (!aout_buf) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    ret = mbe_processAmbe2400Dataf(float_buf, result, ambe_d, cur_mp, prev_mp, prev_mp_enhanced);
    if (ret < 0) {
        return ret;
    }
    mbe_floattoshort_nearest(float_buf, aout_buf);
    return ret;
}

/**
 * @brief Process a complete AMBE 3600x2400 frame into float PCM.
 * @param aout_buf Output buffer of 160 float samples.
 * @param result   Optional output status populated by decode and synthesis.
 * @param ambe_fr  Input frame as 4x24 bitplanes.
 * @param ambe_d   Scratch/output parameter bits (49).
 * @param cur_mp,prev_mp,prev_mp_enhanced Parameter state as per Dataf variant.
 */
int
mbe_processAmbe3600x2400Framef(float* aout_buf, mbe_process_result* result, const char ambe_fr[4][24], char ambe_d[49],
                               mbe_parms* cur_mp, mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced) {
    mbe_process_result local_result;
    int ret;
    if (!result) {
        result = &local_result;
    }
    ret = mbe_decodeAmbe3600x2400Frame(ambe_fr, ambe_d, result);
    if (ret < 0) {
        return ret;
    }
    return mbe_processAmbe2400Dataf(aout_buf, result, ambe_d, cur_mp, prev_mp, prev_mp_enhanced);
}

int
mbe_processAmbe3600x2400SoftFramef(float* aout_buf, mbe_process_result* result, const mbe_soft_bit ambe_fr[4][24],
                                   char ambe_d[49], mbe_parms* cur_mp, mbe_parms* prev_mp,
                                   mbe_parms* prev_mp_enhanced) {
    mbe_process_result local_result;
    int ret;
    if (!result) {
        result = &local_result;
    }
    ret = mbe_decodeAmbe3600x2400SoftFrame(ambe_fr, ambe_d, result);
    if (ret < 0) {
        return ret;
    }
    return mbe_processAmbe2400Dataf(aout_buf, result, ambe_d, cur_mp, prev_mp, prev_mp_enhanced);
}

int
mbe_processAmbe3600x2400SoftFrame(short* aout_buf, mbe_process_result* result, const mbe_soft_bit ambe_fr[4][24],
                                  char ambe_d[49], mbe_parms* cur_mp, mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced) {
    float float_buf[160];
    int ret;
    if (!aout_buf) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    ret = mbe_processAmbe3600x2400SoftFramef(float_buf, result, ambe_fr, ambe_d, cur_mp, prev_mp, prev_mp_enhanced);
    if (ret < 0) {
        return ret;
    }
    mbe_floattoshort_nearest(float_buf, aout_buf);
    return ret;
}

/**
 * @brief Process a complete AMBE 3600x2400 frame into 16-bit PCM.
 * @see mbe_processAmbe3600x2400Framef for details.
 */
int
mbe_processAmbe3600x2400Frame(short* aout_buf, mbe_process_result* result, const char ambe_fr[4][24], char ambe_d[49],
                              mbe_parms* cur_mp, mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced) {
    float float_buf[160];
    int ret;

    if (!aout_buf) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    ret = mbe_processAmbe3600x2400Framef(float_buf, result, ambe_fr, ambe_d, cur_mp, prev_mp, prev_mp_enhanced);
    if (ret < 0) {
        return ret;
    }
    mbe_floattoshort_nearest(float_buf, aout_buf);
    return ret;
}
