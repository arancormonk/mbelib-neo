// SPDX-License-Identifier: GPL-2.0-or-later
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 */

/*
 * The uniform quantizers of the IMBE gain vector (TIA-102.BABA 6.3.1, eq 62,
 * and Annex F; docs/dvsi-parity.md, "P25: the gain step at 23 harmonics"):
 * ba[48][5][2] in imbe7200x4400_const.h, the bits and the step of b3..b7
 * (G2..G6) at each harmonic count, which the P25 and ProVoice decoder and the
 * IMBE encoder both read. Three parts, each reported by itself:
 *
 * - The table: all 240 entries against this test's own copy of Annex F, by
 *   bit pattern: the bit counts, which the table holds as floats, against
 *   the whole numbers, and the steps against the same six-decimal literals,
 *   converted to float alike. A second witness, so that a slip
 *   copied into both does not pass: as printed, every step of the annex is one
 *   factor of its element (3.1, 2.01, 1.68, 1.45, 1.32 for G2..G6) times one
 *   step of its bit count (0.001 at 10 bits to 0.085 at 2), checked in whole
 *   millionths. That is an observation on the annex, not its source.
 * - The decoder alone, at 22, 23 and 24 harmonics (all twelve pitch codes, 56
 *   to 67): frames packed here from quantizer values, by clause 7.1's priority
 *   scan with this test's copies of the bit counts (Annex F, and Annex G's
 *   rows of the three counts), decoded by the public parameter decoder, the
 *   gain vector read back from the decoded log2 amplitudes by this test's own
 *   block means (Annex J) and eq 61 in double, and compared with step * (value
 *   - centre) from the test's copy. Every value of each of b3..b7 in turn, the
 *   other four at fixed values and all five checked on every frame; after the
 *   initial model (another count, 39) and after a level model of the frame's
 *   own count. Once through the data path with MBE_PROCESS_FLAG_PROVOICE.
 * - The encoder alone: the quantization the encoder runs
 *   (mbe_imbe4400_quantize_amplitudes()) on log2 amplitudes formed here from a
 *   chosen gain vector by the inverse of eq 61, the quantizer values read from
 *   its bits by the same scan. Each cell of each of b3..b7 at its centre and
 *   0.4 of a step either side of it sends its own value; a gain beyond the
 *   range sends the end value.
 *
 * The scan, the three Annex G rows and the three Annex J rows used here are
 * compared with the library's tables at those counts, so a failure there
 * names the test's packer and not the quantizers.
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include "imbe4400_internal.h"
#include "imbe7200x4400_const.h"
#include "mbelib-neo/mbelib.h"

/* Annex F, "Bit Allocation and Step Size for Transformed Gain Vector", as
 * printed: for L = 9..56 the number of bits of b3..b7. */
static const unsigned char annex_f_bits[48][5] = {
    /*  9 */ {10, 9, 9, 9, 9},
    /* 10 */ {9, 9, 8, 8, 8},
    /* 11 */ {8, 8, 8, 7, 7},
    /* 12 */ {8, 7, 7, 7, 7},
    /* 13 */ {7, 7, 7, 6, 6},
    /* 14 */ {7, 6, 6, 6, 6},
    /* 15 */ {7, 6, 6, 6, 5},
    /* 16 */ {6, 6, 6, 5, 5},
    /* 17 */ {6, 6, 5, 5, 5},
    /* 18 */ {6, 5, 5, 5, 5},
    /* 19 */ {6, 5, 5, 4, 4},
    /* 20 */ {6, 5, 5, 4, 4},
    /* 21 */ {5, 5, 5, 4, 4},
    /* 22 */ {5, 5, 4, 4, 4},
    /* 23 */ {5, 4, 4, 4, 4},
    /* 24 */ {5, 4, 4, 4, 4},
    /* 25 */ {5, 4, 4, 4, 3},
    /* 26 */ {5, 4, 4, 3, 3},
    /* 27 */ {5, 4, 4, 3, 3},
    /* 28 */ {4, 4, 4, 3, 3},
    /* 29 */ {4, 4, 4, 3, 3},
    /* 30 */ {4, 4, 4, 3, 3},
    /* 31 */ {4, 4, 3, 3, 3},
    /* 32 */ {4, 4, 3, 3, 3},
    /* 33 */ {4, 3, 3, 3, 3},
    /* 34 */ {4, 3, 3, 3, 3},
    /* 35 */ {4, 3, 3, 3, 3},
    /* 36 */ {4, 3, 3, 3, 3},
    /* 37 */ {4, 3, 3, 3, 2},
    /* 38 */ {4, 3, 3, 3, 2},
    /* 39 */ {4, 3, 3, 3, 2},
    /* 40 */ {4, 3, 3, 3, 2},
    /* 41 */ {4, 3, 3, 2, 2},
    /* 42 */ {4, 3, 3, 2, 2},
    /* 43 */ {4, 3, 3, 2, 2},
    /* 44 */ {4, 3, 3, 2, 2},
    /* 45 */ {4, 3, 3, 2, 2},
    /* 46 */ {3, 3, 3, 2, 2},
    /* 47 */ {3, 3, 3, 2, 2},
    /* 48 */ {3, 3, 3, 2, 2},
    /* 49 */ {3, 3, 3, 2, 2},
    /* 50 */ {3, 3, 3, 2, 2},
    /* 51 */ {3, 3, 3, 2, 2},
    /* 52 */ {3, 3, 2, 2, 2},
    /* 53 */ {3, 3, 2, 2, 2},
    /* 54 */ {3, 3, 2, 2, 2},
    /* 55 */ {3, 3, 2, 2, 2},
    /* 56 */ {3, 3, 2, 2, 2},
};

/* And their step sizes, the literals of the annex (converted to float as the
 * library's are). */
static const float annex_f_step[48][5] = {
    /*  9 */ {0.003100, 0.004020, 0.003360, 0.002900, 0.002640},
    /* 10 */ {0.006200, 0.004020, 0.006720, 0.005800, 0.005280},
    /* 11 */ {0.012400, 0.008040, 0.006720, 0.011600, 0.010560},
    /* 12 */ {0.012400, 0.016080, 0.013440, 0.011600, 0.010560},
    /* 13 */ {0.024800, 0.016080, 0.013440, 0.021750, 0.019800},
    /* 14 */ {0.024800, 0.030150, 0.025200, 0.021750, 0.019800},
    /* 15 */ {0.024800, 0.030150, 0.025200, 0.021750, 0.036960},
    /* 16 */ {0.046500, 0.030150, 0.025200, 0.040600, 0.036960},
    /* 17 */ {0.046500, 0.030150, 0.047040, 0.040600, 0.036960},
    /* 18 */ {0.046500, 0.056280, 0.047040, 0.040600, 0.036960},
    /* 19 */ {0.046500, 0.056280, 0.047040, 0.058000, 0.052800},
    /* 20 */ {0.046500, 0.056280, 0.047040, 0.058000, 0.052800},
    /* 21 */ {0.086800, 0.056280, 0.047040, 0.058000, 0.052800},
    /* 22 */ {0.086800, 0.056280, 0.067200, 0.058000, 0.052800},
    /* 23 */ {0.086800, 0.080400, 0.067200, 0.058000, 0.052800},
    /* 24 */ {0.086800, 0.080400, 0.067200, 0.058000, 0.052800},
    /* 25 */ {0.086800, 0.080400, 0.067200, 0.058000, 0.085800},
    /* 26 */ {0.086800, 0.080400, 0.067200, 0.094250, 0.085800},
    /* 27 */ {0.086800, 0.080400, 0.067200, 0.094250, 0.085800},
    /* 28 */ {0.124000, 0.080400, 0.067200, 0.094250, 0.085800},
    /* 29 */ {0.124000, 0.080400, 0.067200, 0.094250, 0.085800},
    /* 30 */ {0.124000, 0.080400, 0.067200, 0.094250, 0.085800},
    /* 31 */ {0.124000, 0.080400, 0.109200, 0.094250, 0.085800},
    /* 32 */ {0.124000, 0.080400, 0.109200, 0.094250, 0.085800},
    /* 33 */ {0.124000, 0.130650, 0.109200, 0.094250, 0.085800},
    /* 34 */ {0.124000, 0.130650, 0.109200, 0.094250, 0.085800},
    /* 35 */ {0.124000, 0.130650, 0.109200, 0.094250, 0.085800},
    /* 36 */ {0.124000, 0.130650, 0.109200, 0.094250, 0.085800},
    /* 37 */ {0.124000, 0.130650, 0.109200, 0.094250, 0.112200},
    /* 38 */ {0.124000, 0.130650, 0.109200, 0.094250, 0.112200},
    /* 39 */ {0.124000, 0.130650, 0.109200, 0.094250, 0.112200},
    /* 40 */ {0.124000, 0.130650, 0.109200, 0.094250, 0.112200},
    /* 41 */ {0.124000, 0.130650, 0.109200, 0.123250, 0.112200},
    /* 42 */ {0.124000, 0.130650, 0.109200, 0.123250, 0.112200},
    /* 43 */ {0.124000, 0.130650, 0.109200, 0.123250, 0.112200},
    /* 44 */ {0.124000, 0.130650, 0.109200, 0.123250, 0.112200},
    /* 45 */ {0.124000, 0.130650, 0.109200, 0.123250, 0.112200},
    /* 46 */ {0.201500, 0.130650, 0.109200, 0.123250, 0.112200},
    /* 47 */ {0.201500, 0.130650, 0.109200, 0.123250, 0.112200},
    /* 48 */ {0.201500, 0.130650, 0.109200, 0.123250, 0.112200},
    /* 49 */ {0.201500, 0.130650, 0.109200, 0.123250, 0.112200},
    /* 50 */ {0.201500, 0.130650, 0.109200, 0.123250, 0.112200},
    /* 51 */ {0.201500, 0.130650, 0.109200, 0.123250, 0.112200},
    /* 52 */ {0.201500, 0.130650, 0.142800, 0.123250, 0.112200},
    /* 53 */ {0.201500, 0.130650, 0.142800, 0.123250, 0.112200},
    /* 54 */ {0.201500, 0.130650, 0.142800, 0.123250, 0.112200},
    /* 55 */ {0.201500, 0.130650, 0.142800, 0.123250, 0.112200},
    /* 56 */ {0.201500, 0.130650, 0.142800, 0.123250, 0.112200},
};

/* The annex's regularity, in whole numbers: a step in millionths is its
 * element's factor in hundredths times its bit count's unit step in
 * millionths, over 100. */
static const int factor_hundredths[5] = {310, 201, 168, 145, 132};
static const int unit_millionths[11] = {0, 0, 85000, 65000, 40000, 28000, 15000, 8000, 4000, 2000, 1000};

/* Annex G, "Bit Allocation for Higher Order DCT Coefficients", rows L = 22,
 * 23 and 24: the bits of b8..b(L+1). */
static const unsigned char annex_g_bits[3][18] = {
    {4, 4, 4, 4, 4, 3, 2, 3, 2, 2, 3, 2, 1, 2, 2, 1, 0, 0},
    {4, 3, 4, 4, 3, 4, 3, 2, 3, 2, 2, 2, 2, 1, 2, 2, 1, 0},
    {4, 3, 3, 4, 3, 3, 3, 3, 2, 3, 2, 1, 2, 2, 1, 2, 2, 1},
};

/* Annex J, "Log Magnitude Prediction Residual Block Lengths", the same rows. */
static const unsigned char annex_j_lengths[3][6] = {
    {3, 3, 4, 4, 4, 4},
    {3, 4, 4, 4, 4, 4},
    {4, 4, 4, 4, 4, 4},
};

#define FIRST_COUNT    22
#define LAST_COUNT     24
#define FIRST_CODE     56 /* b0 56..59 give 22 harmonics, 60..63 23, 64..67 24 (eqs 46, 47) */
#define LAST_CODE      67
#define FIELD_SYNC     (-1)
/* The decoder's sums run in float over up to 24 harmonics of magnitude a few
 * units; the largest difference measured is under 1e-6. The smallest error a
 * wrong step of this kind makes (0.010 on a value half a step from the
 * centre) is 0.005. */
#define GAIN_TOLERANCE 2e-5

struct part {
    const char* name;
    int checks;
    int failures;
    double worst;
};

static struct part part_table = {"table", 0, 0, 0.0};
static struct part part_decoder = {"decoder", 0, 0, 0.0};
static struct part part_encoder = {"encoder", 0, 0, 0.0};
static struct part part_layout = {"layout", 0, 0, 0.0};

static void
fail(struct part* p, const char* what, int L, int field, int value, double got, double want) {
    /* The first few of a part say what is wrong; the count says how much. */
    if (p->failures < 12) {
        printf("FAIL %s: %s: L %d b%d value %d: %.9g, expected %.9g\n", p->name, what, L, field, value, got, want);
    }
    p->failures++;
}

static uint32_t
float_bits(float x) {
    uint32_t u;
    memcpy(&u, &x, sizeof(u));
    return u;
}

/* eqs 46 and 47: the harmonic count of pitch code b0. */
static int
harmonics_of(int b0) {
    const double w0 = (4.0 * M_PI) / ((double)b0 + 39.5);
    return (int)(0.9254 * floor((M_PI / w0) + 0.25));
}

/* ---- the table ---- */

static void
test_table(void) {
    for (int L = 9; L <= 56; L++) {
        for (int m = 3; m <= 7; m++) {
            const int bits = annex_f_bits[L - 9][m - 3];
            const float step = annex_f_step[L - 9][m - 3];
            part_table.checks++;
            /* The table holds the bit count as a float, which the decoder
             * raises 2 to: it is compared as the float it is, not truncated. */
            if (float_bits(ba[L - 9][m - 3][0]) != float_bits((float)bits)) {
                fail(&part_table, "bits", L, m, 0, ba[L - 9][m - 3][0], bits);
            }
            if (float_bits(ba[L - 9][m - 3][1]) != float_bits(step)) {
                fail(&part_table, "step", L, m, 0, ba[L - 9][m - 3][1], step);
            }
            /* The regularity, on the library's entry and on this test's copy. */
            const long regular = ((long)factor_hundredths[m - 3] * (long)unit_millionths[bits]) / 100L;
            if (bits < 2 || bits > 10 || lround((double)step * 1e6) != regular) {
                fail(&part_table, "the test's copy off the annex's factor times unit step", L, m, 0, step,
                     (double)regular / 1e6);
            }
            if (lround((double)ba[L - 9][m - 3][1] * 1e6) != regular) {
                fail(&part_table, "step off the annex's factor times unit step", L, m, 0, ba[L - 9][m - 3][1],
                     (double)regular / 1e6);
            }
        }
    }
}

/* ---- clause 7.1: where each quantizer bit sits among the 88 parameter bits ---- */

struct layout {
    int L;
    int K;
    int bits[58];   /* the number of bits of b0..b(L+1) */
    float step[5];  /* Annex F's steps of b3..b7 at this count */
    int lengths[6]; /* Annex J's block lengths at this count */
    int field[88];  /* the quantizer value a parameter bit belongs to, FIELD_SYNC for the last */
    int bit[88];    /* and which of its bits, 0 the least significant */
};

static void
place(struct layout* lay, int* position, int field, int bit) {
    lay->field[*position] = field;
    lay->bit[*position] = bit;
    (*position)++;
}

/* The priority scan of b3..b(L+1) (Figure 22): rows from bit 10 down to bit
 * 0, each from b3 to b(L+1), a bit taken where the value has it. */
static int
scan(const struct layout* lay, int scan_field[80], int scan_bit[80]) {
    int n = 0;
    for (int row = 10; row >= 0; row--) {
        for (int m = 3; m <= lay->L + 1; m++) {
            if (lay->bits[m] > row && n < 80) {
                scan_field[n] = m;
                scan_bit[n] = row;
                n++;
            }
        }
    }
    return n;
}

/* u0: b0's bits 7..2, b2's bits 5..3, the scan's first three; u1..u3: the
 * scan; u4 on: b1 from its most significant bit, b2's bits 2 and 1, the rest
 * of the scan down to u7's bit 4; then b2's bit 0, b0's bits 1 and 0, and the
 * synchronization bit. The parameter bits are u0..u7, each from its most
 * significant bit. Returns 1 if the scan filled the frame exactly. */
static int
build_layout(int L, struct layout* lay) {
    int scan_field[80] = {0};
    int scan_bit[80] = {0};
    memset(lay, 0, sizeof(*lay));
    if (L < FIRST_COUNT || L > LAST_COUNT) {
        return 0;
    }
    lay->L = L;
    lay->K = (L + 2) / 3; /* eq 48, L under 37 */
    lay->bits[0] = 8;
    lay->bits[1] = lay->K;
    lay->bits[2] = 6;
    for (int m = 3; m <= 7; m++) {
        lay->bits[m] = annex_f_bits[L - 9][m - 3];
        lay->step[m - 3] = annex_f_step[L - 9][m - 3];
    }
    for (int i = 0; i < 6; i++) {
        lay->lengths[i] = annex_j_lengths[L - FIRST_COUNT][i];
    }
    for (int m = 8; m <= L + 1; m++) {
        lay->bits[m] = annex_g_bits[L - FIRST_COUNT][m - 8];
    }
    const int scanned = scan(lay, scan_field, scan_bit);
    if (scanned != 73 - lay->K) {
        return 0;
    }
    int position = 0;
    int next = 0;
    for (int b = 7; b >= 2; b--) {
        place(lay, &position, 0, b);
    }
    for (int b = 5; b >= 3; b--) {
        place(lay, &position, 2, b);
    }
    while (position < 48) {
        place(lay, &position, scan_field[next], scan_bit[next]);
        next++;
    }
    for (int b = lay->K - 1; b >= 0; b--) {
        place(lay, &position, 1, b);
    }
    place(lay, &position, 2, 2);
    place(lay, &position, 2, 1);
    while (position < 84 && next < scanned) {
        place(lay, &position, scan_field[next], scan_bit[next]);
        next++;
    }
    if (position != 84 || next != scanned) {
        return 0;
    }
    place(lay, &position, 2, 0);
    place(lay, &position, 0, 1);
    place(lay, &position, 0, 0);
    lay->field[87] = FIELD_SYNC;
    return 1;
}

static void
pack(const struct layout* lay, const int b[58], char imbe_d[88]) {
    for (int i = 0; i < 87; i++) {
        imbe_d[i] = (char)((b[lay->field[i]] >> lay->bit[i]) & 1);
    }
    imbe_d[87] = 0;
}

static void
unpack(const struct layout* lay, const char imbe_d[88], int b[58]) {
    memset(b, 0, 58 * sizeof(b[0]));
    for (int i = 0; i < 87; i++) {
        if (imbe_d[i] != 0) {
            b[lay->field[i]] |= 1 << lay->bit[i];
        }
    }
}

/* The scan and the two annex rows of each count against the library's bit
 * order table, its Annex G table and its block lengths. */
static void
test_layout(void) {
    for (int L = FIRST_COUNT; L <= LAST_COUNT; L++) {
        struct layout lay;
        part_layout.checks++;
        if (!build_layout(L, &lay)) {
            fail(&part_layout, "the scan does not fill the frame", L, 0, 0, 0.0, 0.0);
            continue;
        }
        for (int i = 6; i <= 84; i++) {
            if (bo[L - 9][i - 6][0] != lay.field[i] || bo[L - 9][i - 6][1] != lay.bit[i]) {
                fail(&part_layout, "parameter bit against the library's bit order", L, lay.field[i], i,
                     bo[L - 9][i - 6][0], lay.field[i]);
            }
        }
        for (int m = 8; m <= L + 1; m++) {
            if (hoba[L - 9][m - 8] != lay.bits[m]) {
                fail(&part_layout, "Annex G row against the library's", L, m, 0, hoba[L - 9][m - 8], lay.bits[m]);
            }
        }
        int sum = 0;
        for (int i = 0; i < 6; i++) {
            sum += annex_j_lengths[L - FIRST_COUNT][i];
            if (ImbeJi[L - 9][i] != annex_j_lengths[L - FIRST_COUNT][i]) {
                fail(&part_layout, "Annex J row against the library's", L, i + 1, 0, ImbeJi[L - 9][i],
                     annex_j_lengths[L - FIRST_COUNT][i]);
            }
        }
        if (sum != L) {
            fail(&part_layout, "Annex J row does not sum to L", L, 0, 0, sum, L);
        }
    }
}

/* ---- the gain vector of a set of log2 amplitudes, and back ---- */

/* The block means R_1..R_6 (the first DCT coefficient of each block, eq 60)
 * and their 6-point DCT (eq 61), by the block lengths the layout holds. */
static void
gain_vector(const float log2Ml[57], const struct layout* lay, double G[7]) {
    double R[7] = {0.0};
    int l = 1;
    for (int i = 1; i <= 6; i++) {
        const int J = lay->lengths[i - 1];
        double sum = 0.0;
        for (int j = 0; j < J; j++) {
            sum += (double)log2Ml[l];
            l++;
        }
        R[i] = sum / (double)J;
    }
    for (int m = 1; m <= 6; m++) {
        double sum = 0.0;
        for (int i = 1; i <= 6; i++) {
            sum += R[i] * cos((M_PI * (double)(m - 1) * ((double)i - 0.5)) / 6.0);
        }
        G[m] = sum / 6.0;
    }
}

/* Log2 amplitudes level within each block, whose gain vector is G: the
 * inverse of eq 61 (the decoder's eq 69). */
static void
amplitudes_of(const double G[7], const struct layout* lay, float logm[57]) {
    int l = 1;
    memset(logm, 0, 57 * sizeof(logm[0]));
    for (int i = 1; i <= 6; i++) {
        double r = G[1];
        for (int m = 2; m <= 6; m++) {
            r += 2.0 * G[m] * cos((M_PI * (double)(m - 1) * ((double)i - 0.5)) / 6.0);
        }
        for (int j = 0; j < lay->lengths[i - 1]; j++) {
            logm[l] = (float)r;
            l++;
        }
    }
}

/* The reconstruction of value b of a field of `bits` bits and step `step`
 * (eq 68): step * (b - 2^(bits-1) + 0.5). */
static double
reconstruction(int b, int bits, float step) {
    const int half = 1 << (bits - 1);
    return (double)step * ((double)(b - half) + 0.5);
}

/* The other fields' values while one is run through its range: different
 * from field to field, inside every field's range (2 bits at least). */
static int
fixed_value(int m, int bits) {
    const int cells = 1 << bits;
    return ((3 * m) + 1) % cells;
}

/* ---- the decoder alone ---- */

/* A model of L harmonics, every log2 amplitude `level`: a history whose
 * prediction is the same for every harmonic, so that it cancels (eq 75-77). */
static void
level_history(mbe_parms* prev, int L, float level) {
    mbe_parms cur, enh;
    mbe_initMbeParms(&cur, prev, &enh);
    prev->L = L;
    prev->K = (L + 2) / 3;
    for (int l = 0; l <= 56; l++) {
        prev->log2Ml[l] = level;
        prev->Ml[l] = exp2f(level);
    }
}

/* The quantizer values of a frame at pitch code b0: b1 every band voiced, b2
 * in the middle of its table, b3..b7 as given, the higher order values fixed. */
static void
frame_values(const struct layout* lay, int b0, const int gains[5], int b[58]) {
    memset(b, 0, 58 * sizeof(b[0]));
    b[0] = b0;
    b[1] = (1 << lay->K) - 1;
    b[2] = 30;
    for (int m = 3; m <= 7; m++) {
        b[m] = gains[m - 3];
    }
    for (int m = 8; m <= lay->L + 1; m++) {
        b[m] = fixed_value(m, lay->bits[m]);
    }
}

/* The gain vector of a decoded model against the values sent. */
static void
check_decoded(const mbe_parms* mp, const struct layout* lay, const int gains[5], int field, int value) {
    double G[7] = {0.0};
    part_decoder.checks++;
    if (mp->L != lay->L) {
        fail(&part_decoder, "harmonic count", lay->L, field, value, mp->L, lay->L);
        return;
    }
    gain_vector(mp->log2Ml, lay, G);
    for (int m = 3; m <= 7; m++) {
        const double want = reconstruction(gains[m - 3], lay->bits[m], lay->step[m - 3]);
        const double error = fabs(G[m - 1] - want);
        if (error > part_decoder.worst) {
            part_decoder.worst = error;
        }
        if (!(error <= GAIN_TOLERANCE)) {
            fail(&part_decoder, (m == field) ? "decoded gain of the field run" : "decoded gain of a field held", lay->L,
                 m, gains[m - 3], G[m - 1], want);
        }
    }
}

static void
decode_and_check(const struct layout* lay, int b0, const int gains[5], int field, int own_count_history) {
    int b[58];
    char imbe_d[88];
    mbe_parms cur, prev, enh;
    frame_values(lay, b0, gains, b);
    pack(lay, b, imbe_d);
    mbe_initMbeParms(&cur, &prev, &enh);
    if (own_count_history) {
        level_history(&prev, lay->L, 3.0f);
    }
    const int rc = mbe_decodeImbe4400Parms(imbe_d, &cur, &prev);
    if (rc != 0) {
        part_decoder.checks++;
        fail(&part_decoder, "the parameter decoder's return", lay->L, field, gains[field - 3], rc, 0);
        return;
    }
    check_decoded(&cur, lay, gains, field, gains[field - 3]);
}

/* The same frame through the data path as a ProVoice frame: prev_mp keeps the
 * decoded model as the prediction history. */
static void
provoice_and_check(const struct layout* lay, int b0, const int gains[5], int field) {
    int b[58];
    char imbe_d[88];
    float pcm[160];
    mbe_parms cur, prev, enh;
    mbe_process_result result;
    frame_values(lay, b0, gains, b);
    pack(lay, b, imbe_d);
    mbe_initMbeParms(&cur, &prev, &enh);
    memset(&result, 0, sizeof(result));
    result.flags = MBE_PROCESS_FLAG_PROVOICE;
    const int rc = mbe_processImbe4400Dataf(pcm, &result, imbe_d, &cur, &prev, &enh);
    if (rc < 0) {
        part_decoder.checks++;
        fail(&part_decoder, "the ProVoice data path's return", lay->L, field, gains[field - 3], rc, 0);
        return;
    }
    check_decoded(&prev, lay, gains, field, gains[field - 3]);
}

static void
test_decoder(void) {
    for (int b0 = FIRST_CODE; b0 <= LAST_CODE; b0++) {
        struct layout lay;
        const int L = harmonics_of(b0);
        if (L < FIRST_COUNT || L > LAST_COUNT || !build_layout(L, &lay)) {
            part_decoder.checks++;
            fail(&part_decoder, "pitch code outside the three counts", L, 0, b0, L, FIRST_COUNT);
            continue;
        }
        for (int field = 3; field <= 7; field++) {
            const int cells = 1 << lay.bits[field];
            for (int value = 0; value < cells; value++) {
                int gains[5];
                for (int m = 3; m <= 7; m++) {
                    gains[m - 3] = (m == field) ? value : fixed_value(m, lay.bits[m]);
                }
                decode_and_check(&lay, b0, gains, field, 0);
                decode_and_check(&lay, b0, gains, field, 1);
                if (b0 == 61 || b0 == 57 || b0 == 65) {
                    provoice_and_check(&lay, b0, gains, field);
                }
            }
        }
    }
}

/* ---- the encoder alone ---- */

/* Quantize log2 amplitudes whose gain vector is G (G1 a mid level), against
 * the initial model, and compare the values of b3..b7 in the bits with
 * `expected`. `where` names the case in a failure. */
static void
encode_and_check(const struct layout* lay, int b0, const double G[7], const int expected[5], int field,
                 const char* where) {
    int b[58];
    char imbe_d[88];
    float logm[57];
    unsigned char bands[12] = {0};
    mbe_parms cur, prev, enh;
    mbe_initMbeParms(&cur, &prev, &enh);
    for (int k = 0; k < lay->K; k++) {
        bands[k] = 1;
    }
    amplitudes_of(G, lay, logm);
    memset(imbe_d, 0, sizeof(imbe_d));
    mbe_imbe4400_quantize_amplitudes(b0, bands, logm, &prev, 0, imbe_d);
    unpack(lay, imbe_d, b);
    part_encoder.checks++;
    if (b[0] != b0) {
        fail(&part_encoder, "pitch code in the bits", lay->L, 0, expected[field - 3], b[0], b0);
        return;
    }
    for (int m = 3; m <= 7; m++) {
        if (b[m] != expected[m - 3]) {
            if (part_encoder.failures < 12) {
                printf("encoder, b%d run %s:\n", field, where);
            }
            fail(&part_encoder, "value sent", lay->L, m, expected[m - 3], b[m], expected[m - 3]);
        }
    }
}

static void
test_encoder(void) {
    static const int codes[3] = {57, 61, 65};
    /* In hundredths of a step from a cell's centre: the centre and 0.4 of a
     * step either side, all inside the cell. */
    static const int offsets[3] = {0, -40, 40};
    static const char* const places[3] = {"at a cell's centre", "0.4 of a step under a centre",
                                          "0.4 of a step over a centre"};
    for (int c = 0; c < 3; c++) {
        struct layout lay;
        const int b0 = codes[c];
        const int L = harmonics_of(b0);
        if (L != FIRST_COUNT + c || !build_layout(L, &lay)) {
            part_encoder.checks++;
            fail(&part_encoder, "pitch code off its count", L, 0, b0, L, FIRST_COUNT + c);
            continue;
        }
        for (int field = 3; field <= 7; field++) {
            const int cells = 1 << lay.bits[field];
            const float step = lay.step[field - 3];
            double G[7] = {0.0};
            int expected[5];
            G[1] = 3.0;
            for (int m = 3; m <= 7; m++) {
                expected[m - 3] = fixed_value(m, lay.bits[m]);
                G[m - 1] = reconstruction(expected[m - 3], lay.bits[m], lay.step[m - 3]);
            }
            for (int value = 0; value < cells; value++) {
                expected[field - 3] = value;
                for (int o = 0; o < 3; o++) {
                    G[field - 1] =
                        reconstruction(value, lay.bits[field], step) + (((double)offsets[o] / 100.0) * (double)step);
                    encode_and_check(&lay, b0, G, expected, field, places[o]);
                }
            }
            /* Two steps beyond the centre of the end cell, one and a half
             * beyond the range: the end value (eq 62). */
            expected[field - 3] = cells - 1;
            G[field - 1] = reconstruction(cells - 1, lay.bits[field], step) + (2.0 * (double)step);
            encode_and_check(&lay, b0, G, expected, field, "beyond the top of the range");
            expected[field - 3] = 0;
            G[field - 1] = reconstruction(0, lay.bits[field], step) - (2.0 * (double)step);
            encode_and_check(&lay, b0, G, expected, field, "beyond the bottom of the range");
        }
    }
}

static int
report(const struct part* p) {
    if (p->failures != 0) {
        printf("%s: %d failure(s) in %d checks\n", p->name, p->failures, p->checks);
        return 1;
    }
    printf("%s: %d checks OK\n", p->name, p->checks);
    return 0;
}

int
main(void) {
    test_table();
    test_layout();
    test_decoder();
    test_encoder();
    int failed = report(&part_table);
    failed += report(&part_layout);
    failed += report(&part_decoder);
    failed += report(&part_encoder);
    printf("decoder: largest difference of a decoded gain from its reconstruction %.3e (tolerance %.1e)\n",
           part_decoder.worst, GAIN_TOLERANCE);
    if (failed != 0) {
        return 1;
    }
    puts("ALL OK");
    return 0;
}
