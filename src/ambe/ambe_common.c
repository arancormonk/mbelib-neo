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
 * @brief Internal helpers shared by AMBE 3600x2400 and 3600x2450 paths.
 *
 * Provides common ECC correction for C0, demodulation of C1 using a
 * pseudo-random sequence derived from C0, and packing of 49 AMBE
 * parameter bits from the four bitplanes.
 */

#include "ambe_common.h"
#include <math.h>
#include <stdint.h>
#include <string.h>
#include "mbe_adaptive.h"
#include "mbe_compiler.h"
#include "mbe_ecc.h"
#include "mbelib-neo/mbelib.h"

/* The Golay(23,12) codeword of the data bits a decode left in out[11..22]
 * (MSB at 22). */
static void
ambe_golay23_codeword(const char out[23], char codeword[23]) {
    char data[12];
    for (int i = 0; i < 12; i++) {
        data[i] = out[22 - i];
    }
    mbe_golay2312_encode(data, codeword);
}

/* That codeword, and how many of the received bits in[] differ from it. */
static int
ambe_golay23_errors(const char in[23], const char out[23], char codeword[23]) {
    ambe_golay23_codeword(out, codeword);
    int errs = 0;
    for (int i = 0; i < 23; i++) {
        errs += (codeword[i] & 1) != (in[i] & 1);
    }
    return errs;
}

int
mbe_eccAmbe3600C0Counted_common(char fr[4][24]) {
    char in[23], out[23], codeword[23];
    for (int j = 0; j < 23; j++) {
        in[j] = fr[0][j + 1];
    }
    (void)mbe_golay2312(in, out);
    int errs = ambe_golay23_errors(in, out, codeword);
    int parity = 0;
    for (int j = 0; j < 23; j++) {
        fr[0][j + 1] = codeword[j];
        parity ^= codeword[j] & 1;
    }
    if ((fr[0][0] & 1) != parity) {
        fr[0][0] = (char)parity;
        errs++;
    }
    return errs;
}

/*
 * The scrambling sequence of C1, seeded from C0's 12 data bits (fr[0][12..23],
 * MSB at 23): pr[0] = 16 * data, pr[k] = (173 * pr[k - 1] + 13849) mod 65536,
 * each step's top bit used. As a mask over C1's 24-cell word (bit c = cell c;
 * cell c of 1 to 23 is fr[1][c - 1]): pr[k] scrambles cell 24 - k, so pr[1]
 * to pr[23] cells 23 to 1, and pr[24] cell 0, D-STAR's parity cell in
 * fr[2][10] (ambe_enc_pr() and ambe_enc_c1() on the encoder side).
 */
static uint32_t
ambe_c1_sequence(uint32_t c0_data) {
    uint32_t pr = 16u * c0_data;
    uint32_t mask = 0;
    for (int k = 1; k <= 24; k++) {
        pr = ((173u * pr) + 13849u) & 0xffffu;
        mask |= (pr >> 15) << (24 - k);
    }
    return mask;
}

void
mbe_demodulateAmbe3600Data_common(char fr[4][24]) {
    uint32_t data = 0;
    for (int i = 23; i >= 12; i--) {
        data = (data << 1) | (uint32_t)(fr[0][i] & 1);
    }
    const uint32_t mask = ambe_c1_sequence(data);
    for (int j = 0; j < 23; j++) {
        fr[1][j] = (char)(fr[1][j] ^ (char)((mask >> (j + 1)) & 1u));
    }
}

int
mbe_eccAmbe3600Data_common(char fr[4][24], char* out49) {
    int j, errs;
    char *ambe, gin[24], gout[24];
    ambe = out49;
    /* just copy C0 */
    for (j = 23; j > 11; j--) {
        *ambe = fr[0][j];
        ambe++;
    }
    /* ecc and copy C1 */
    for (j = 0; j < 23; j++) {
        gin[j] = fr[1][j];
    }
    errs = mbe_golay2312(gin, gout);
    for (j = 22; j > 10; j--) {
        *ambe = gout[j];
        ambe++;
    }
    /* just copy C2 */
    for (j = 10; j >= 0; j--) {
        *ambe = fr[2][j];
        ambe++;
    }
    /* just copy C3 */
    for (j = 13; j >= 0; j--) {
        *ambe = fr[3][j];
        ambe++;
    }
    return errs;
}

int
mbe_eccAmbe3600DataCounted_common(char fr[4][24], char* out49) {
    char in[23], codeword[23];
    /* out49 may start at fr: packing C2 overwrites the received C1 parity. */
    memcpy(in, fr[1], sizeof(in));
    (void)mbe_eccAmbe3600Data_common(fr, out49);
    /* C1's decoded data is already in out49[12..23], MSB first. Re-encode
     * it to count parity errors too, without decoding the same word twice. */
    mbe_golay2312_encode(out49 + 12, codeword);
    int errs = 0;
    for (int j = 0; j < 23; j++) {
        errs += (codeword[j] & 1) != (in[j] & 1);
    }
    return errs;
}

/* The (23,12) code word the existing 23-cell soft search chooses for cells
 * 1 to 23 of a word, as 24 bits (bit i = cell i, cell 0 clear). */
static uint32_t
ambe_golay23_soft_word(const mbe_soft_bit cells[23]) {
    char out[23], codeword[23];
    (void)mbe_golay2312Soft(cells, out);
    ambe_golay23_codeword(out, codeword);
    uint32_t word = 0;
    for (int i = 0; i < 23; i++) {
        word |= (uint32_t)(codeword[i] & 1) << (i + 1);
    }
    return word;
}

/* Rounded reliability of the cells of word `k` that its decode changed, in
 * units of a fully reliable cell (255). */
static int
ambe_soft_word_errors(const struct mbe_ambe_soft_words* w, int k) {
    const uint32_t changed = (w->received[k] ^ w->decoded[k]) & w->cells[k];
    unsigned sum = 0;
    for (int i = 0; i < 24; i++) {
        if ((changed >> i) & 1u) {
            sum += w->reliability[k][i];
        }
    }
    return (int)((sum + 127u) / 255u);
}

/* C0: its 24 cells, through the extended Golay search. */
static void
ambe_soft_c0(const mbe_soft_bit fr[4][24], struct mbe_ambe_soft_words* w) {
    w->cells[0] = 0xffffffu;
    w->received[0] = 0;
    for (int i = 0; i < 24; i++) {
        w->received[0] |= (uint32_t)(fr[0][i].bit & 1u) << i;
        w->reliability[0][i] = fr[0][i].reliability;
    }
    w->decoded[0] = mbe_golay2412_soft(fr[0]);
}

/* C1, descrambled with the sequence of C0's decoded data. With a parity cell
 * (D-STAR's fr[2][10] under pr[24]) all 24 cells go through the extended
 * Golay search; without one, cells 1 to 23 through the 23-cell search and
 * cell 0 is no part of the word. */
static void
ambe_soft_c1(const mbe_soft_bit fr[4][24], int c1_parity, struct mbe_ambe_soft_words* w) {
    const uint32_t seq = ambe_c1_sequence((w->decoded[0] >> 12) & 0xfffu);
    mbe_soft_bit cells[24];
    cells[0].bit = (uint8_t)((fr[2][10].bit & 1u) ^ (seq & 1u));
    cells[0].reliability = c1_parity ? fr[2][10].reliability : 0u;
    for (int c = 1; c < 24; c++) {
        cells[c].bit = (uint8_t)((fr[1][c - 1].bit & 1u) ^ ((seq >> c) & 1u));
        cells[c].reliability = fr[1][c - 1].reliability;
    }
    w->cells[1] = c1_parity ? 0xffffffu : 0xfffffeu;
    w->received[1] = 0;
    for (int c = 0; c < 24; c++) {
        w->received[1] |= (uint32_t)cells[c].bit << c;
        w->reliability[1][c] = cells[c].reliability;
    }
    w->received[1] &= w->cells[1];
    w->decoded[1] = c1_parity ? mbe_golay2412_soft(cells) : ambe_golay23_soft_word(cells + 1);
}

/* The number of set bits of a cell mask. */
static int
ambe_soft_cell_count(uint32_t mask) {
    int n = 0;
    while (mask != 0u) {
        mask &= mask - 1u;
        n++;
    }
    return n;
}

/* The cells of word `k` that carry a confidence (reliability above 0). */
static uint32_t
ambe_soft_confident_cells(const struct mbe_ambe_soft_words* w, int k) {
    uint32_t mask = 0;
    for (int i = 0; i < 24; i++) {
        mask |= (uint32_t)(w->reliability[k][i] != 0u) << i;
    }
    return mask & w->cells[k];
}

/* The 12th largest reliability of the two words' cells together: the largest
 * value t that at least 12 cells reach, found bit by bit from the top. */
static uint32_t
ambe_soft_twelfth_reliability(const struct mbe_ambe_soft_words* w) {
    uint32_t r = 0;
    for (int b = 7; b >= 0; b--) {
        const uint32_t t = r | (1u << b);
        int n = 0;
        for (int k = 0; k < 2; k++) {
            for (int i = 0; i < 24; i++) {
                n += w->reliability[k][i] >= t;
            }
        }
        if (n >= 12) {
            r = t;
        }
    }
    return r;
}

/* Word `k`'s distance from what was received, in the scale `rr`: over its
 * judged cells, (rr - r)^2 where the decode kept the received bit and
 * (rr + r)^2 where it changed it, r the cell's reliability capped at rr. At
 * most 24 * 510^2. */
static uint32_t
ambe_soft_distance(const struct mbe_ambe_soft_words* w, int k, uint32_t judged, uint32_t changed, uint32_t rr) {
    uint32_t a = 0;
    for (int i = 0; i < 24; i++) {
        if ((judged >> i) & 1u) {
            const uint32_t c = w->reliability[k][i];
            const uint32_t r = c < rr ? c : rr;
            const uint32_t z = ((changed >> i) & 1u) ? rr + r : rr - r;
            a += z * z;
        }
    }
    return a;
}

/* A cell without confidence (reliability 0) in the verdict's distance: it
 * still holds the caller's hard decision and is judged as a cell of
 * reliability R / 8. With the distance taken times 64 it adds 7^2 R^2 where
 * the decode kept that decision and 9^2 R^2 where it changed it. */
enum { AMBE_SOFT_DISTANCE_SCALE = 64, AMBE_SOFT_BLANK_KEPT = 49, AMBE_SOFT_BLANK_CHANGED = 81 };

/*
 * Whether a frame whose decode changed at least one cell contradicts too much
 * of what was received to be trusted (docs/dvsi-parity.md, "December 2026:
 * damaged frames with soft decisions" and "December 2026: cells without
 * confidence in the soft verdict"). Where C0 or C1 has fewer than 12 cells
 * that carry a confidence (a word of 12 data bits cannot be known from fewer),
 * every cell is judged, all alike, as hard decisions are: lost when
 * 2 k0 + k1 > 8, k the changed cells. Otherwise, with R the 12th largest
 * reliability of the frame, every cell of a word enters its distance: one that
 * carries a confidence as ambe_soft_distance() has it, one without as a cell at
 * R / 8, (7/8 R)^2 kept and (9/8 R)^2 changed. The frame is lost when a cell
 * that carries a confidence changed and 2 A0 + A1 > 33 R^2 (8.25 full
 * contradictions, C0's counted twice). Integers only, every term times 64: the
 * largest sum, 72 cells' weight of 64 * 510^2, stays below 2^31. Out of line:
 * only a frame the decode changed comes here, and inlined into its one caller
 * it costs every intact frame two more saved registers (GCC 16, x86-64;
 * docs/testing.md, "Damaged soft frames").
 */
static MBE_NOINLINE int
ambe_soft_frame_lost(const struct mbe_ambe_soft_words* w, uint32_t changed0, uint32_t changed1) {
    const uint32_t judged0 = ambe_soft_confident_cells(w, 0);
    const uint32_t judged1 = ambe_soft_confident_cells(w, 1);
    if (ambe_soft_cell_count(judged0) < 12 || ambe_soft_cell_count(judged1) < 12) {
        return (2 * ambe_soft_cell_count(changed0)) + ambe_soft_cell_count(changed1) > 8;
    }
    if (((changed0 & judged0) | (changed1 & judged1)) == 0u) {
        return 0;
    }
    const uint32_t rr = ambe_soft_twelfth_reliability(w);
    const uint32_t a0 = ambe_soft_distance(w, 0, judged0, changed0, rr);
    const uint32_t a1 = ambe_soft_distance(w, 1, judged1, changed1, rr);
    const uint32_t blank0 = w->cells[0] & ~judged0;
    const uint32_t blank1 = w->cells[1] & ~judged1;
    const uint32_t kept =
        (2u * (uint32_t)ambe_soft_cell_count(blank0 & ~changed0)) + (uint32_t)ambe_soft_cell_count(blank1 & ~changed1);
    const uint32_t moved =
        (2u * (uint32_t)ambe_soft_cell_count(blank0 & changed0)) + (uint32_t)ambe_soft_cell_count(blank1 & changed1);
    const uint32_t blanks = ((uint32_t)AMBE_SOFT_BLANK_KEPT * kept) + ((uint32_t)AMBE_SOFT_BLANK_CHANGED * moved);
    const uint32_t scale = (uint32_t)AMBE_SOFT_DISTANCE_SCALE;
    return (scale * ((2u * a0) + a1)) + (blanks * rr * rr) > 33u * scale * rr * rr;
}

/* The code word of C0's top data bit (data 0x800): cells 0, 2, 4, 5, 6, 10, 11
 * and 23 (k_cells in ambe_soft_c0_tied()). Two C0 words whose data differ in
 * that bit alone differ in these eight cells. */
#define AMBE_C0_TOP_BIT_WORD 0x800c75u

/*
 * Whether C0's decoded word fits the received cells no better than its
 * neighbour through the top data bit (docs/dvsi-parity.md, "December 2026: a
 * C0 word level with its neighbour"). Two C0 data values that differ in the
 * top bit seed C1's sequence with values 0x8000 apart, and each step of the
 * recurrence keeps them 0x8000 apart: the two sequences are complements in
 * every bit, and the complement of a Golay word is a Golay word. Whatever was
 * received, each C1 word under one sequence has its complement under the
 * other, which changes the same received cells at the same cost: C1's least
 * cost is the same under both (which of several equal words its search takes
 * may differ, by its own order of ties), so C1 cannot choose between two
 * frames that differ in 13 parameter bits, and the eight cells in which the
 * two C0 words differ choose alone. The decode changed some of the eight and kept the rest; the
 * neighbour changes the kept ones and keeps the changed ones. The search took
 * a word of least summed reliability, so the kept cells never sum to less
 * than the changed ones. Where they sum to the same and hold no more cells
 * without confidence than the changed ones, the neighbour fits as well: the
 * search's order of ties chose between the two, and the frame is not trusted.
 * The reliabilities are the cells' own, not capped at the distance's R.
 */
static int
ambe_soft_c0_tied(const struct mbe_ambe_soft_words* w, uint32_t changed0) {
    static const uint8_t k_cells[8] = {0, 2, 4, 5, 6, 10, 11, 23};
    if ((changed0 & AMBE_C0_TOP_BIT_WORD) == 0u) {
        return 0;
    }
    unsigned moved = 0, kept = 0;
    int blank_moved = 0, blank_kept = 0;
    for (int n = 0; n < 8; n++) {
        const int i = k_cells[n];
        const unsigned r = w->reliability[0][i];
        if ((changed0 >> i) & 1u) {
            moved += r;
            blank_moved += r == 0u;
        } else {
            kept += r;
            blank_kept += r == 0u;
        }
    }
    return moved == kept && blank_kept <= blank_moved;
}

void
mbe_eccAmbe3600SoftFrame_common(const mbe_soft_bit fr[4][24], int c1_parity, char out49[49],
                                struct mbe_ambe_soft_words* words) {
    ambe_soft_c0(fr, words);
    ambe_soft_c1(fr, c1_parity, words);
    words->errors[0] = ambe_soft_word_errors(words, 0);
    words->errors[1] = ambe_soft_word_errors(words, 1);
    /* An intact frame is never lost; only a damaged one is judged, by its
     * distance from what was received and by C0's tie with its neighbour. */
    const uint32_t changed0 = (words->received[0] ^ words->decoded[0]) & words->cells[0];
    const uint32_t changed1 = (words->received[1] ^ words->decoded[1]) & words->cells[1];
    words->lost = (changed0 | changed1) != 0u
                  && (ambe_soft_frame_lost(words, changed0, changed1) || ambe_soft_c0_tied(words, changed0));
    /* The two words' data (cells 23 to 12, MSB first), then C2 and C3 as
     * received; out49[24] is fr[2][10] as received in both codecs. */
    for (int i = 0; i < 12; i++) {
        out49[i] = (char)((words->decoded[0] >> (23 - i)) & 1u);
        out49[12 + i] = (char)((words->decoded[1] >> (23 - i)) & 1u);
    }
    for (int i = 0; i < 11; i++) {
        out49[24 + i] = (char)(fr[2][10 - i].bit & 1u);
    }
    for (int i = 0; i < 14; i++) {
        out49[35 + i] = (char)(fr[3][13 - i].bit & 1u);
    }
}

void
mbe_setAmbeDefaultModel_common(mbe_parms* mp) {
    if (mp == NULL) {
        return;
    }
    mp->w0 = MBE_AMBE_INIT_W0;
    mp->L = MBE_AMBE_INIT_L;
    mp->K = 0;
    mp->gamma = 0.0f;
    for (int l = 0; l <= 56; ++l) {
        mp->Ml[l] = 1.0f;
        mp->Vl[l] = 0;
        mp->log2Ml[l] = 0.0f;
    }
}

void
mbe_initAmbeParms_common(mbe_parms* cur_mp, mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced) {
    if (cur_mp == NULL || prev_mp == NULL || prev_mp_enhanced == NULL) {
        return;
    }
    mbe_parms initial;
    memset(&initial, 0, sizeof(initial));
    mbe_setAmbeDefaultModel_common(&initial);
    initial.noiseSeed = -1.0f;
    initial.localEnergy = MBE_DEFAULT_LOCAL_ENERGY;
    initial.amplitudeThreshold = MBE_DEFAULT_AMPLITUDE_THRESHOLD;
    initial.mutingThreshold = MBE_MUTING_THRESHOLD_AMBE;
    memcpy(cur_mp, &initial, sizeof(initial));
    memcpy(prev_mp, &initial, sizeof(initial));
    memcpy(prev_mp_enhanced, &initial, sizeof(initial));
}

void
mbe_ensureAmbeDefaults_common(mbe_parms* cur_mp, mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced) {
    if (!prev_mp) {
        return;
    }

    if (fabsf(prev_mp->mutingThreshold - MBE_MUTING_THRESHOLD_AMBE) > 1e-6f) {
        mbe_initAmbeParms_common(cur_mp, prev_mp, prev_mp_enhanced);
    }
}
