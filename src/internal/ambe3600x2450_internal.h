// SPDX-License-Identifier: GPL-2.0-or-later
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 */

/**
 * @file
 * @brief AMBE+2 3600x2450 (rate 33) conventions shared by the decoder and the
 *        encoder (private API).
 */
#ifndef MBELIB_NEO_INTERNAL_AMBE3600X2450_INTERNAL_H
#define MBELIB_NEO_INTERNAL_AMBE3600X2450_INTERNAL_H

#include <math.h>

#include "mbe_math.h"
#include "mbelib-neo/mbelib.h"

/*
 * Pitch law of DVSI's AMBE-3000 for rate 33, in its decoder and its encoder:
 * log2 f0 = -4.322605 - 0.0220427 b0 (f0 in cycles per sample) for the voice
 * codes 0..119. TIA-102.BABA-1 Annex A tabulates f0 up to 0.2% higher for some
 * codes (b0 70-76, with oversized steps at 30-31 and 76-77); DVSI's decoded
 * harmonics sit on this law (in-frame fit residual rms 1.2e-4 in log2 f0) and
 * its re-quantizations of a decoded pitch fall on this law's decision points.
 */
#define MBE_AMBE2450_LOG2_F0_OFFSET (-4.322605f)
#define MBE_AMBE2450_LOG2_F0_SLOPE  0.0220427f
#define MBE_AMBE2450_PITCH_CODES    120

/* Fundamental (cycles per sample) of voice code b0, its exponent and result
 * each rounded to float, as mbe_ambe2400_f0() (x87 with fast-math inlines
 * exp2f() and would hand the result on in 80 bits). */
static inline float
mbe_ambe2450_f0(int b0) {
    const float exponent = mbe_round_to_float(MBE_AMBE2450_LOG2_F0_OFFSET - (MBE_AMBE2450_LOG2_F0_SLOPE * (float)b0));
    return mbe_round_to_float(exp2f(exponent));
}

/*
 * Harmonic count of voice code b0: every harmonic at or below 0.9254 of
 * Nyquist, the rule Annex A's L column follows from its own f0. On this law it
 * differs from that column only at b0 17 (12, not 11), where DVSI's output
 * matches 12. The nearest integer is at least 0.004 away for every code.
 */
static inline int
mbe_ambe2450_harmonic_count(int b0) {
    int L = (int)(0.9254f * 0.5f / mbe_ambe2450_f0(b0));
    return (L < 9) ? 9 : ((L > 56) ? 56 : L);
}

/*
 * Voicing of harmonic l at fundamental f0 (cycles per sample) from the V/UV
 * vector row (Annex B, eq 5's 500 Hz columns). DVSI's decoders voice a
 * harmonic whose own column, or the column 250 Hz above it, is voiced: each
 * voiced column reaches half a column into the unvoiced one below, as D-STAR's
 * 1 kHz bands reach 250 Hz into theirs (mbe_ambe2400_harmonic_voiced()). The decoder and the
 * encoder (eqs 4 and 8) read the voicing through this.
 */
int mbe_ambe2450_harmonic_voiced(const int row[8], int l, float f0);

/*
 * The V/UV rows whose first half DVSI's decoders voice otherwise than the
 * frames around it say (docs/dvsi-parity.md, "Rate 33: rows 13, 15 and
 * 17"): a b1 15 frame voices no band in its first half, whatever the frame
 * before (MBE_FRAME_MARK_LATE_ONSET, mbe_voicing_onset_delay()); b1 13 only
 * the 500 Hz columns 0 and 1 (MBE_FRAME_MARK_MID_COLUMNS_0_1); b1 17, whose
 * own voicing is all unvoiced, only column 0 (MBE_FRAME_MARK_MID_COLUMN_0).
 */
#define MBE_AMBE2450_VUV_LATE_ONSET      15
#define MBE_AMBE2450_VUV_MID_COLUMNS_0_1 13
#define MBE_AMBE2450_VUV_MID_COLUMN_0    17

/* Voice code nearest to f0 (cycles per sample) in log2, as DVSI's encoder
 * quantizes; clamped to 0..119. */
int mbe_ambe2450_pitch_code(float f0);

/* The pitch voice code b0 (0..119) stores (ambe3600x2450.c): *f0 the code's
 * nominal fundamental, the law above as the library's own code forms it and
 * hands it to the decoder, and *w0 the fundamental it plays. Exposed for the
 * tests; not inlined. */
void mbe_ambe2450_code_pitch(int b0, float* f0, float* w0);

/*
 * The 49 parameter bits as b0..b8: unpack reads them as the decoder does and
 * pack writes them as the encoder does, both from one table of bit positions
 * (most significant bit first).
 */
void mbe_ambe2450_unpack(const char ambe_d[49], int b[9]);

/* The tone index of a tone frame's parameter bits: the upper eight bits of u1,
 * the first of the index's four copies (TIA-102.BABA-1 Table 10). */
static inline int
mbe_ambe2450_read_tone_id(const char ambe_d[49]) {
    int id = 0;
    for (int i = 12; i < 20; i++) {
        id = (id << 1) | (int)ambe_d[i];
    }
    return id;
}

/* The amplitude AD of a tone frame's parameter bits: the lower six bits of u0,
 * then bit 4 of u3 (TIA-102.BABA-1 Table 10). */
static inline int
mbe_ambe2450_read_tone_ad(const char ambe_d[49]) {
    int ad = 0;
    for (int i = 6; i < 12; i++) {
        ad = (ad << 1) | (int)ambe_d[i];
    }
    return (ad << 1) | (int)ambe_d[44];
}

/* The gain the rate-33 decoder stores and plays for the recursion's sum
 * Dg[b2] + 0.5 gamma(-1): the sum rounded to float, a positive value above
 * 13.0f (+infinity included) becoming 13.0f, a NaN and every value at or under
 * 13.0 kept (ambe3600x2450.c, docs/dvsi-parity.md "Rate 33: the gain cap").
 * One body, not inlined, for the decoder and the encoder's gain decision. */
float mbe_ambe2450_capped_gain(float sum);
void mbe_ambe2450_pack(const int b[9], char ambe_d[49]);

/*
 * DVSI's fixed high-pass run over time on the rate-33 output (mbe_low_band.h:
 * the analog filter through the prewarped bilinear transform, two sections in
 * transposed direct form II; docs/dvsi-parity.md, "Rate 33: the high-pass over
 * time"). The three delays, in double: the first-order section's s1, the
 * second-order one's z1 and z2.
 */
struct mbe_ambe2450_highpass {
    double s1;
    double z1;
    double z2;
};

/*
 * The filter's one input bound, X = 2^100 (on the float scale, int16 / 7): each
 * sample entering the filter is taken as its value within [-X, X], an
 * infinity as X of its sign and a NaN as 0, by its bit pattern
 * (mbe_ambe2450_highpass_run()), a select that no rounding mode can make
 * overflow. It lies far above any sample the rate-33 synthesis makes from
 * decoder-written state: a decoded log2 magnitude is the frame's gain (at most
 * 13.374496) less half log2 L plus its deviation from the frame's mean, and
 * that deviation is at most the spread of the decoded shape Tl (at most
 * 14.355 over every L, harmonic and quantizer row of the tables, the PRBA
 * and HOC rows maximized one table at a time) over 1 - 0.65, the prediction
 * carrying 0.65 of the last frame's spread: log2 Ml <= 52.8. A sample sums at
 * most a few hundred harmonic and bin terms of such magnitudes (measured: the
 * largest sample over 800,000 frames of random and loud bits 2375 times the
 * frame's largest magnitude, 2^11.2), so it lies under 2^80, 2^20 under X.
 *
 * From X, every other bound: each delay is at most the sum of the magnitudes
 * of its response to a unit input times X (s1 0.9713822, z1 1.2883649, z2
 * 1.2470257; sums over 200,000 samples in double), and the reader's bounds on
 * the stored hi words are those times 1 + 2^-20, rounded up to float
 * (MBE_HIGHPASS_*_BOUND_BITS), so every tuple the writer leaves from a history
 * of bounded input reads back, in any rounding mode. From a tuple the reader
 * accepts, a frame's output is at most 0.9706 S1 + 9.5523 (Z1 + Z2) (the
 * free responses' peaks over 160 samples; 19.10 times a common z1 = z2 at
 * sample 20) plus 2.7326 X (the response's sum of magnitudes), under 28 X,
 * and its delays likewise under 29 X: about 2^105, far under FLT_MAX (2^128),
 * so no output, tone sum or stored delay can overflow. A delay past its bound
 * (a caller's tuple near the bounds can ring past them) is stored as it is
 * and read back as no delays.
 */
#define MBE_HIGHPASS_INPUT_BOUND_BITS 0x71800000u /* 2^100 */
#define MBE_HIGHPASS_S1_BOUND_BITS    0x7178AC90u /* 0.97138309 X */
#define MBE_HIGHPASS_Z1_BOUND_BITS    0x71A4E92Fu /* 1.28836620 X */
#define MBE_HIGHPASS_Z2_BOUND_BITS    0x719F9E94u /* 1.24702692 X */

/**
 * @brief The filter state a stream carries, from prev_mp_enhanced.
 *
 * Read only in a state with the subframe rendering's mark (else zero). Each of
 * the six floats (MBE_HIGHPASS_SLOT; hi then lo for s1, z1, z2) is first
 * normalized on its own, by its bit pattern: -0 and the subnormals read as +0.
 * Then the tuple is taken whole or not at all: any value not finite, a hi past
 * its bound (MBE_HIGHPASS_*_BOUND_BITS), or a lo larger than a unit in
 * the last place of its hi (what the writer leaves in any rounding mode; 0
 * when hi is 0), and every delay reads as zero, the filter restarting. Each
 * delay is hi + lo in double.
 */
void mbe_ambe2450_highpass_read(const mbe_parms* mp, struct mbe_ambe2450_highpass* state);

/**
 * @brief Store the filter state in @p mp: each delay as hi = the delay rounded
 * to float and lo = the remainder rounded to float. A state with no subframe
 * mark is first marked, its noiseOverlap and previousUw cleared.
 */
void mbe_ambe2450_highpass_write(mbe_parms* mp, const struct mbe_ambe2450_highpass* state);

/**
 * @brief Run the filter over @p count samples in place, each input taken
 * within the input bound (MBE_HIGHPASS_INPUT_BOUND_BITS; a NaN as 0), the
 * recurrence in double, each output rounded to float once.
 */
void mbe_ambe2450_highpass_run(float* samples, int count, struct mbe_ambe2450_highpass* state);

#endif /* MBELIB_NEO_INTERNAL_AMBE3600X2450_INTERNAL_H */
