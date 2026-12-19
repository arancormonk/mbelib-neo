// SPDX-License-Identifier: GPL-2.0-or-later
/*
 * Copyright (C) 2025 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 */

/**
 * @file
 * @brief Internal helpers for AMBE 3600x{2400,2450} ECC and demodulation.
 *
 * Declares common routines used by both AMBE 3600x2400 and 3600x2450
 * implementations to correct C0 with Golay24-compatible behavior
 * (Golay(23,12) + parity bit handling), demodulate C1, and extract the
 * 49-bit parameter vector.
 */

#ifndef MBELIB_NEO_INTERNAL_AMBE_COMMON_H
#define MBELIB_NEO_INTERNAL_AMBE_COMMON_H

#include <stdint.h>
#include <string.h>

#include "mbelib-neo/mbelib.h"

/**
 * @brief Correct C0 and count its errors as TIA-102.BABA-1 5.5 does.
 *
 * Corrects the Golay(23,12) codeword in `fr[0][1..23]`, parity bits
 * included, and counts every bit that differs from the corrected codeword;
 * the extended parity bit `fr[0][0]` is checked against that codeword and
 * counted when it disagrees, so three corrected errors plus a parity
 * disagreement give 4, a detected uncorrectable pattern.
 *
 * @param fr AMBE frame as 4x24 bitplanes (modified).
 * @return Bit errors corrected or detected in C0 (0..4).
 */
int mbe_eccAmbe3600C0Counted_common(char fr[4][24]);

/**
 * @brief Demodulate AMBE 3600x{2400,2450} C1 in-place.
 *
 * Uses a pseudo-random sequence derived from the C0 payload to remove
 * the interleaving/modulation applied to C1.
 *
 * @param fr AMBE frame as 4x24 bitplanes (modified).
 */
void mbe_demodulateAmbe3600Data_common(char fr[4][24]);

/**
 * @brief Extract 49 parameter bits from C0..C3 with ECC.
 *
 * Copies C0, demodulates C1 and applies Golay(23,12), and copies C2/C3
 * into the 49-bit output parameter vector.
 *
 * @param fr     AMBE frame as 4x24 bitplanes (modified by demodulation).
 * @param out49  Output parameter bits (49 entries).
 * @return Number of corrected bit errors in protected fields.
 */
int mbe_eccAmbe3600Data_common(char fr[4][24], char* out49);

/**
 * @brief As mbe_eccAmbe3600Data_common(), counting C1's errors as
 *        TIA-102.BABA-1 5.5 does: every bit of the received (demodulated)
 *        codeword that differs from the corrected one, parity bits included.
 * @return Bit errors corrected in C1 (0..3).
 */
int mbe_eccAmbe3600DataCounted_common(char fr[4][24], char* out49);

/**
 * @brief The two protected words of a soft AMBE frame as its decode saw them.
 *
 * Index 0 is C0, index 1 is C1. Each word is held as 24 cells, bit i = cell i:
 * cell 0 the overall parity cell, cells 1 to 23 the (23,12) code word (data in
 * 12 to 23, MSB at 23). C1's cells are descrambled with the sequence of C0's
 * decoded data; its cell 0 is D-STAR's parity cell (fr[2][10]) and no part of
 * a rate-33 word. `received ^ decoded` within `cells` are the cells the decode
 * changed.
 */
struct mbe_ambe_soft_words {
    uint32_t cells[2];          /**< The cells that belong to each word. */
    uint32_t received[2];       /**< The received bits (0 outside `cells`). */
    uint32_t decoded[2];        /**< The decoded code words (0 outside `cells`). */
    uint8_t reliability[2][24]; /**< Each cell's reliability (0 outside `cells`). */
    int errors[2];              /**< Each word's count (mbe_eccAmbe3600SoftFrame_common()). */
    int lost;                   /**< Nonzero when the frame is not trusted and plays as a lost frame. */
};

/**
 * @brief Decode a soft AMBE 3600x{2400,2450} frame's 49 parameter bits.
 *
 * C0's 24 cells go through mbe_golay2412_soft(), its parity cell taking part.
 * C1 is descrambled with the sequence of C0's decoded data; with
 * `c1_parity` (D-STAR) its 24 cells, fr[2][10] under the sequence's 24th bit
 * as cell 0, go through mbe_golay2412_soft(), otherwise (rate 33) cells 1 to
 * 23 through the 23-cell search of mbe_golay2312Soft(). C2 and C3 are copied
 * as received; out49[24] is the received fr[2][10] in both codecs.
 *
 * Each word's count is the summed reliability of its received cells that
 * differ from the decoded word, in units of a fully reliable cell (255),
 * rounded: (sum + 127) / 255. Fully reliable input counts as hard input does,
 * but for D-STAR's C1 parity cell, which the hard count leaves out: there the
 * soft C1 count is the hard one plus one where that cell disagrees with the
 * decoded word (rate 33's counts equal the hard ones). A flip the channel
 * marked unreliable counts little.
 *
 * The verdict: a frame whose decoded words contradict too much of what was
 * received is not trusted (`words->lost`; the soft frame decoders flag it
 * MBE_PROCESS_FLAG_SOFT_REJECTED). Where C0 or C1 has fewer than 12 cells
 * that carry a confidence, every cell of both words is judged alike and the
 * frame is lost when 2 k0 + k1 > 8 (k the changed cells). Otherwise, with R
 * the 12th largest reliability of the two words' cells, every cell enters its
 * word's distance at r: min(c, R) for a cell of reliability c above 0, R / 8
 * for a cell at 0. A0 and A1 sum (R - r)^2 over a word's cells the decode
 * kept and (R + r)^2 over those it changed, and the frame is lost when a cell
 * that carries a confidence changed and 2 A0 + A1 > 33 R^2. A damaged frame is lost too when C0's
 * decoded word fits its received cells no better than the word whose data
 * differ in the top bit alone, which C1's cells fit exactly as well (each C1
 * word under one sequence has its complement under the other at the same
 * cost): of the eight cells in which the two words differ (0, 2, 4, 5, 6,
 * 10, 11, 23) at least one changed, the changed ones' reliabilities sum to
 * what the kept ones' do (uncapped), and the kept ones hold no more cells of
 * reliability 0 than the changed ones. A frame with no changed cell is never
 * lost and is not judged. The verdict changes neither the bits nor the counts.
 *
 * @param fr        AMBE frame as 4x24 soft bitplanes; bits validated (0 or 1).
 *                  Must not overlap `out49`.
 * @param c1_parity Nonzero where C1 carries its parity cell in fr[2][10].
 * @param out49     Output parameter bits (49 entries).
 * @param words     Output: the received and decoded words, reliabilities, counts and verdict.
 */
void mbe_eccAmbe3600SoftFrame_common(const mbe_soft_bit fr[4][24], int c1_parity, char out49[49],
                                     struct mbe_ambe_soft_words* words);

/** AMBE+2 silence-frame fundamental 2*pi/32, TIA-102.BABA-1 4.1 eq 1 (radians/sample), by its binary32 bits: 2 pi / 32
 *  rounded to nearest. Every writer stores these bits and every reader compares them, so no rounding mode can move
 *  the pitch a model is recognised by (a double's conversion to float would round in the mode of the moment). */
#define MBE_AMBE_SILENCE_W0_BITS UINT32_C(0x3E490FDB)

/** The silence fundamental as a float, from its bits (MBE_AMBE_SILENCE_W0_BITS). */
static inline float
mbe_ambe_silence_w0(void) {
    const uint32_t bits = MBE_AMBE_SILENCE_W0_BITS;
    float w0;
    memcpy(&w0, &bits, sizeof(w0));
    return w0;
}

/** Whether a model's fundamental is the silence fundamental, by its bits. */
static inline int
mbe_ambe_is_silence_w0(const mbe_parms* mp) {
    uint32_t bits;
    memcpy(&bits, &mp->w0, sizeof(bits));
    return bits == MBE_AMBE_SILENCE_W0_BITS;
}

#define MBE_AMBE_SILENCE_W0           (mbe_ambe_silence_w0())
/** AMBE+2 silence-frame harmonic count, TIA-102.BABA-1 4.1 eq 2. D-STAR's b0 124
 *  decodes with it; rate 33 plays its silence frames on 15 bands, as DVSI's
 *  decoder does (MBE_AMBE2450_SILENCE_L, below). */
#define MBE_AMBE_SILENCE_L            14
/** Rate 33's silence-frame harmonic count: 15 bands, as DVSI's decoder plays
 *  them (ambe2450_set_silence_model() in ambe3600x2450.c). The silence model of
 *  each codec, this pitch with its harmonic count, does not move the adaptive
 *  low cut's tracker (mbe_low_band.h). */
#define MBE_AMBE2450_SILENCE_L        15

/*
 * Initial AMBE model. TIA-102.BABA-1 fixes only the initial prediction state:
 * gamma(-1) = 0, L(-1) = 15 and a constant log magnitude (a constant cancels
 * exactly in eq 43, so 0 is equivalent to the spec's 1). The initial
 * fundamental is unspecified; the silence fundamental keeps every initial
 * harmonic below Nyquist (15 * 2*pi/32 < pi).
 */
#define MBE_AMBE_INIT_W0              MBE_AMBE_SILENCE_W0
#define MBE_AMBE_INIT_L               15

/*
 * Amplitude (int16 scale) of the uniform noise the D-STAR and rate-33 paths
 * mute to, the level of DVSI's muted output in both modes. The int16 output of
 * both paths rounds to nearest (mbe_floattoshort_nearest()), so the noise is 0
 * on two thirds of the samples and +-1 on the rest, as DVSI's muted D-STAR
 * output is (dam_e10_hd: 67% 0, 16.5% each +-1); DVSI's muted rate-33 frames
 * of dam_e10_hd have a median rms of 0.59. The float noise stays under one 16-bit
 * step: a caller of the float entry points who truncates hears silence. P25's
 * IMBE path keeps TIA-102.BABA 7.8's MBE_SPEC_MUTE_NOISE_AMPLITUDE.
 */
#define MBE_AMBE_MUTE_NOISE_AMPLITUDE 0.75f

/**
 * @brief Set the initial AMBE model: w0, L, K = 0, gamma = 0, unit unvoiced amplitudes.
 *
 * Used by mbe_initAmbeParms_common() for the initial state of the AMBE
 * decode paths.
 *
 * @param mp Parameter set to rewrite (phase, error and synthesis state untouched).
 */
void mbe_setAmbeDefaultModel_common(mbe_parms* mp);

/**
 * @brief Initialize AMBE parameter state to the initial AMBE model.
 *
 * Sets the model from mbe_setAmbeDefaultModel_common() with zero phases,
 * default smoothing and error state, the AMBE muting threshold and a cold
 * unvoiced-noise start, and copies it to all three parameter sets.
 *
 * @param cur_mp  Output current parameter state.
 * @param prev_mp Output previous parameter state.
 * @param prev_mp_enhanced Output enhanced previous parameter state.
 */
void mbe_initAmbeParms_common(mbe_parms* cur_mp, mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced);

/**
 * @brief Ensure AMBE parameter state is initialized with AMBE defaults.
 *
 * If the previous state does not appear to be AMBE-initialized, this
 * routine resets all three state structs via mbe_initAmbeParms_common().
 *
 * @param cur_mp  In/out current parameter state.
 * @param prev_mp In/out previous parameter state.
 * @param prev_mp_enhanced In/out enhanced previous parameter state.
 */
void mbe_ensureAmbeDefaults_common(mbe_parms* cur_mp, mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced);

#endif /* MBELIB_NEO_INTERNAL_AMBE_COMMON_H */
