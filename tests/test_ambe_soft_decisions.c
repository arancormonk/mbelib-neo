// SPDX-License-Identifier: GPL-2.0-or-later
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 */

/**
 * @file
 * @brief Soft decisions of the AMBE frame decoders (#253).
 *
 * C0 of D-STAR and of AMBE 3600x2450 is an extended Golay (24,12) word: cell 0 is the overall parity bit and
 * cells 1 to 23 the (23,12) code word. mbe_golay2412_soft() searches all 24 cells. The reference here shares
 * nothing with the library: it builds the code from the generator polynomial, takes the hard decision as the
 * nearest code word over cells 1 to 23 by exhaustive search, and scores every code word.
 *
 * C1 is a (23,12) code word under a pseudo-random sequence seeded from C0's data. In D-STAR it is an extended
 * (24,12) word too: its overall parity bit travels in fr[2][10] under the sequence's next bit. In rate 33
 * fr[2][10] is a parameter bit. The frame reference below builds the sequence from its recurrence, places
 * the cells by the frame layout and decodes each word with the reference search.
 */

#include <assert.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "mbe_ecc.h"
#include "mbelib-neo/mbelib.h"

#define CELLS     24
#define WORDS     4096u
#define DATA_MASK 0xfff000u

/* 24-cell code words by data value: bit 0 the overall parity, bits 1 to 11 the
 * (23,12) parity, bits 12 to 23 the data. */
static uint32_t ref_words[WORDS];

/* The number of ones of each byte. */
static uint8_t byte_ones[256];

static uint32_t rng_state = 0x5bd1e995u;

static uint32_t
next_random(void) {
    rng_state ^= rng_state << 13;
    rng_state ^= rng_state >> 17;
    rng_state ^= rng_state << 5;
    return rng_state;
}

static unsigned
ones(uint32_t x) {
    unsigned n = 0;
    while (x != 0u) {
        x &= x - 1u;
        ++n;
    }
    return n;
}

/* The (23,12) Golay code word of `data`: data in bits 11 to 22, parity the
 * remainder of data * x^11 by the generator polynomial 0xC75. */
static uint32_t
golay23_word(uint32_t data) {
    uint32_t rem = data << 11;
    for (int b = 22; b >= 11; --b) {
        if ((rem >> b) & 1u) {
            rem ^= 0xC75u << (b - 11);
        }
    }
    return (data << 11) | rem;
}

static unsigned
ones24(uint32_t x) {
    return (unsigned)byte_ones[x & 0xffu] + byte_ones[(x >> 8) & 0xffu] + byte_ones[(x >> 16) & 0xffu];
}

static void
init_reference(void) {
    for (uint32_t v = 0; v < 256u; ++v) {
        byte_ones[v] = (uint8_t)ones(v);
    }
    for (uint32_t d = 0; d < WORDS; ++d) {
        const uint32_t w = golay23_word(d);
        ref_words[d] = (w << 1) | (ones(w) & 1u);
    }
    /* The extended code: every word even, minimum distance 8. */
    unsigned weight8 = 0;
    for (uint32_t d = 1; d < WORDS; ++d) {
        const unsigned w = ones(ref_words[d]);
        assert((w & 1u) == 0u && w >= 8u);
        weight8 += w == 8u;
    }
    assert(weight8 == 759u);
}

static uint32_t
data_of(uint32_t word) {
    return (word & DATA_MASK) >> 12;
}

static uint32_t
received_word(const mbe_soft_bit cells[CELLS]) {
    uint32_t r = 0;
    for (int i = 0; i < CELLS; ++i) {
        r |= (uint32_t)cells[i].bit << i;
    }
    return r;
}

/* The hard decision: the one code word within three cells of the received
 * cells 1 to 23 (the (23,12) code is perfect), found by trying every word. */
static uint32_t
reference_hard_data(uint32_t received) {
    unsigned best = 99u, count = 0;
    uint32_t data = 0;
    for (uint32_t d = 0; d < WORDS; ++d) {
        const unsigned dist = ones24((ref_words[d] ^ received) >> 1);
        if (dist < best) {
            best = dist;
            data = d;
            count = 1;
        } else if (dist == best) {
            ++count;
        }
    }
    assert(best <= 3u && count == 1u);
    return data;
}

/* The least (cost, rank, data value) over every code word; rank is 32 for
 * data other than the hard decision's, plus the changed data cells. */
static uint32_t
reference_soft(const mbe_soft_bit cells[CELLS]) {
    const uint32_t received = received_word(cells);
    const uint32_t hard = reference_hard_data(received);
    /* The summed reliability of every pattern of changed cells, eight cells
     * at a time. */
    unsigned part[3][256];
    for (int b = 0; b < 3; ++b) {
        for (unsigned v = 0; v < 256u; ++v) {
            unsigned sum = 0;
            for (int i = 0; i < 8; ++i) {
                if ((v >> i) & 1u) {
                    sum += cells[(8 * b) + i].reliability;
                }
            }
            part[b][v] = sum;
        }
    }
    unsigned best_cost = ~0u, best_rank = ~0u;
    uint32_t best = 0;
    for (uint32_t d = 0; d < WORDS; ++d) {
        const uint32_t diff = ref_words[d] ^ received;
        const unsigned cost = part[0][diff & 0xffu] + part[1][(diff >> 8) & 0xffu] + part[2][(diff >> 16) & 0xffu];
        if (cost > best_cost) {
            continue;
        }
        const unsigned rank = (d != hard ? 32u : 0u) + ones(diff & DATA_MASK);
        if (cost < best_cost || (cost == best_cost && rank < best_rank)) {
            best_cost = cost;
            best_rank = rank;
            best = ref_words[d];
        }
    }
    return best;
}

static void
set_cells(mbe_soft_bit cells[CELLS], uint32_t word, uint8_t reliability) {
    for (int i = 0; i < CELLS; ++i) {
        cells[i].bit = (uint8_t)((word >> i) & 1u);
        cells[i].reliability = reliability;
    }
}

static void
check_against_reference(const mbe_soft_bit cells[CELLS]) {
    const uint32_t expected = reference_soft(cells);
    const uint32_t actual = mbe_golay2412_soft(cells);
    if (actual != expected) {
        printf("received %06x: search %06x, reference %06x\n", (unsigned)received_word(cells), (unsigned)actual,
               (unsigned)expected);
    }
    assert(actual == expected);
}

/* Confidence of a cell under pattern `kind`: full range, multiples of 64,
 * 0 or 255, all 0, all 1, all 255. */
static uint8_t
pattern_reliability(int kind, uint32_t r) {
    switch (kind) {
        case 0: return (uint8_t)(r & 0xffu);
        case 1: return (uint8_t)((r & 3u) * 64u);
        case 2: return (r & 1u) ? 255u : 0u;
        case 3: return 0u;
        case 4: return 1u;
        default: return 255u;
    }
}

static void
test_patterns_against_reference(void) {
    const int trials[] = {2000, 1000, 1000, 300, 300, 300};
    for (int kind = 0; kind < 6; ++kind) {
        for (int trial = 0; trial < trials[kind]; ++trial) {
            mbe_soft_bit cells[CELLS];
            for (int i = 0; i < CELLS; ++i) {
                const uint32_t r = next_random();
                cells[i].bit = (uint8_t)(r & 1u);
                cells[i].reliability = pattern_reliability(kind, r >> 8);
            }
            check_against_reference(cells);
        }
    }
}

static void
test_zero_and_sparse(void) {
    mbe_soft_bit cells[CELLS];
    set_cells(cells, 0u, 0u);
    assert(mbe_golay2412_soft(cells) == 0u);
    check_against_reference(cells);
    /* Zero bits under random confidences, then random bits with one, two or
     * three confident cells. */
    for (int trial = 0; trial < 200; ++trial) {
        for (int i = 0; i < CELLS; ++i) {
            cells[i].reliability = (uint8_t)(next_random() & 0xffu);
        }
        check_against_reference(cells);
    }
    for (int confident = 1; confident <= 3; ++confident) {
        for (int trial = 0; trial < 300; ++trial) {
            for (int i = 0; i < CELLS; ++i) {
                cells[i].bit = (uint8_t)(next_random() & 1u);
                cells[i].reliability = 0u;
            }
            for (int k = 0; k < confident; ++k) {
                const uint32_t r = next_random();
                cells[r % CELLS].reliability = (uint8_t)(1u + ((r >> 8) % 255u));
            }
            check_against_reference(cells);
        }
    }
}

static void
test_intact_and_flipped(void) {
    for (uint32_t d = 0; d < WORDS; ++d) {
        mbe_soft_bit cells[CELLS];
        /* Intact under any confidences, zero ones included: returned as received. */
        for (int i = 0; i < CELLS; ++i) {
            const uint32_t r = next_random();
            cells[i].bit = (uint8_t)((ref_words[d] >> i) & 1u);
            cells[i].reliability = (r & 0x700u) == 0u ? 0u : (uint8_t)(r & 0xffu);
        }
        assert(mbe_golay2412_soft(cells) == ref_words[d]);
        /* One, two and three distinct cells flipped at full confidence. */
        for (int flips = 1; flips <= 3; ++flips) {
            uint32_t mask = 0;
            while (ones(mask) < (unsigned)flips) {
                mask |= 1u << (next_random() % CELLS);
            }
            set_cells(cells, ref_words[d] ^ mask, 255u);
            assert(mbe_golay2412_soft(cells) == ref_words[d]);
        }
    }
    /* Every single-cell flip of a few hundred words. */
    for (uint32_t d = 0; d < WORDS; d += 13u) {
        for (int i = 0; i < CELLS; ++i) {
            mbe_soft_bit cells[CELLS];
            set_cells(cells, ref_words[d] ^ (1u << i), 255u);
            assert(mbe_golay2412_soft(cells) == ref_words[d]);
        }
    }
}

/* A word whose cells 1 to 23 are a code word but whose parity cell disagrees.
 * Seven weak cells and the parity cell lead to a neighbouring code word. */
static void
test_parity_cell_decides(void) {
    unsigned cases = 0;
    for (uint32_t m = 1; m < WORDS && cases < 40u; ++m) {
        const uint32_t step = ref_words[m];
        if (ones(step) != 8u || (step & 1u) == 0u) {
            continue;
        }
        const uint32_t own = ref_words[(m * 37u + 5u) % WORDS];
        const uint32_t neighbour = own ^ step;
        assert(data_of(neighbour) != data_of(own));
        mbe_soft_bit cells[CELLS];
        set_cells(cells, own ^ 1u, 255u);
        for (int i = 1; i < CELLS; ++i) {
            if ((step >> i) & 1u) {
                cells[i].reliability = 10u;
            }
        }
        /* Strong parity cell: own costs 255, the neighbour 70. */
        assert(mbe_golay2412_soft(cells) == neighbour);
        check_against_reference(cells);
        /* Weak parity cell: own costs 5, the neighbour 70. */
        cells[0].reliability = 5u;
        assert(data_of(mbe_golay2412_soft(cells)) == data_of(own));
        assert(mbe_golay2412_soft(cells) == own);
        check_against_reference(cells);
        ++cases;
    }
    assert(cases == 40u);
}

/* Code words whose low twelve bits are 4095 and 4094 share the parity cost
 * table's last pair of entries: one wins, the other is scored and loses. */
static void
test_parity_table_last_pair(void) {
    uint32_t top = WORDS, next = WORDS;
    for (uint32_t d = 0; d < WORDS; ++d) {
        if ((ref_words[d] & 0xfffu) == 0xfffu) {
            top = d;
        } else if ((ref_words[d] & 0xfffu) == 0xffeu) {
            next = d;
        }
    }
    assert(top < WORDS && next < WORDS);
    const uint32_t pair[2] = {ref_words[top], ref_words[next]};
    const uint32_t between = pair[0] ^ pair[1];
    assert(between & 1u);
    const unsigned span = ones(between >> 1);
    assert(span == 7u);
    for (int winner = 0; winner < 2; ++winner) {
        const uint32_t win = pair[winner], lose = pair[1 - winner];
        for (unsigned taken = span / 2u + 1u; taken < span; ++taken) {
            for (unsigned strong = 40u; strong <= 250u; strong += 30u) {
                /* Four to six of the seven cells of 1 to 23 moved toward the
                 * loser make it the hard decision, which the search scores
                 * first; the moved cells are weak, the rest strong. */
                mbe_soft_bit cells[CELLS];
                set_cells(cells, win, 255u);
                cells[0].reliability = (uint8_t)strong;
                unsigned moved = 0;
                for (int i = 1; i < CELLS; ++i) {
                    if (!((between >> i) & 1u)) {
                        continue;
                    }
                    if (moved < taken) {
                        cells[i].bit = (uint8_t)((lose >> i) & 1u);
                        cells[i].reliability = (uint8_t)(strong / (taken + 1u));
                        ++moved;
                    } else {
                        cells[i].reliability = (uint8_t)strong;
                    }
                }
                assert(ref_words[reference_hard_data(received_word(cells))] == lose);
                assert(mbe_golay2412_soft(cells) == win);
                check_against_reference(cells);
                /* The same cells with the confidences reversed: the loser wins. */
                for (int i = 0; i < CELLS; ++i) {
                    if ((between >> i) & 1u) {
                        cells[i].reliability = cells[i].bit == ((win >> i) & 1u) ? 1u : 255u;
                    }
                }
                assert(mbe_golay2412_soft(cells) == lose);
                check_against_reference(cells);
            }
        }
    }
}

/* ---- Whole frames (both AMBE codecs) ---- */

enum codec { RATE33 = 0, DSTAR = 1 };

/* The top bits of the sequence pr[1..24] seeded from C0's data:
 * pr[0] = 16 * data, pr[i] = (173 * pr[i - 1] + 13849) mod 65536. */
static void
ref_sequence(uint32_t c0_data, uint8_t bits[25]) {
    uint32_t p = 16u * c0_data;
    bits[0] = 0u;
    for (int i = 1; i <= 24; ++i) {
        p = ((173u * p) + 13849u) & 0xffffu;
        bits[i] = (uint8_t)(p >> 15);
    }
}

/* Place C1's 24 cells as the decoder must read them back (cell 0 D-STAR's
 * parity cell, cells 1 to 23 the (23,12) word) into a frame, scrambled by
 * the sequence of C0 data `seed`: cell c of 1 to 23 at fr[1][c - 1] under
 * pr[24 - c], and in D-STAR cell 0 at fr[2][10] under pr[24]. Rate 33's
 * fr[2][10] is left as it is. */
static void
put_c1(mbe_soft_bit fr[4][24], const mbe_soft_bit c1[CELLS], uint32_t seed, enum codec codec) {
    uint8_t pr[25];
    ref_sequence(seed, pr);
    for (int c = 1; c < CELLS; ++c) {
        fr[1][c - 1].bit = (uint8_t)(c1[c].bit ^ pr[24 - c]);
        fr[1][c - 1].reliability = c1[c].reliability;
    }
    if (codec == DSTAR) {
        fr[2][10].bit = (uint8_t)(c1[0].bit ^ pr[24]);
        fr[2][10].reliability = c1[0].reliability;
    }
}

/* C1's cells read back from a frame under C0 data `seed`. Rate 33 has no
 * parity cell: cell 0 holds 0 at no confidence, which no search counts. */
static void
get_c1(mbe_soft_bit fr[4][24], uint32_t seed, enum codec codec, mbe_soft_bit c1[CELLS]) {
    uint8_t pr[25];
    ref_sequence(seed, pr);
    for (int c = 1; c < CELLS; ++c) {
        c1[c].bit = (uint8_t)(fr[1][c - 1].bit ^ pr[24 - c]);
        c1[c].reliability = fr[1][c - 1].reliability;
    }
    c1[0].bit = codec == DSTAR ? (uint8_t)(fr[2][10].bit ^ pr[24]) : 0u;
    c1[0].reliability = codec == DSTAR ? fr[2][10].reliability : 0u;
}

/* The summed reliability of the cells where `word` differs from them, in
 * units of 255, rounded. */
static int
ref_errors(const mbe_soft_bit cells[CELLS], uint32_t word) {
    unsigned sum = 0;
    for (int i = 0; i < CELLS; ++i) {
        if (((word >> i) & 1u) != cells[i].bit) {
            sum += cells[i].reliability;
        }
    }
    return (int)((sum + 127u) / 255u);
}

struct ref_frame {
    uint32_t word[2]; /* decoded C0 and C1 */
    int errors[2];
    char bits[49];
};

/* The frame decoded as the soft decoders must: C0 over its 24 cells, C1
 * descrambled with C0's decoded data and searched over its cells (D-STAR's
 * parity cell included), C2 and C3 as received. */
static void
reference_frame(mbe_soft_bit fr[4][24], enum codec codec, struct ref_frame* r) {
    mbe_soft_bit c1[CELLS];
    r->word[0] = reference_soft(fr[0]);
    get_c1(fr, data_of(r->word[0]), codec, c1);
    r->word[1] = reference_soft(c1);
    r->errors[0] = ref_errors(fr[0], r->word[0]);
    r->errors[1] = ref_errors(c1, r->word[1]);
    for (int i = 0; i < 12; ++i) {
        r->bits[i] = (char)((r->word[0] >> (23 - i)) & 1u);
        r->bits[12 + i] = (char)((r->word[1] >> (23 - i)) & 1u);
    }
    for (int i = 0; i < 11; ++i) {
        r->bits[24 + i] = (char)fr[2][10 - i].bit;
    }
    for (int i = 0; i < 14; ++i) {
        r->bits[35 + i] = (char)fr[3][13 - i].bit;
    }
}

static void
decode_soft(enum codec codec, mbe_soft_bit fr[4][24], char bits[49], mbe_process_result* result) {
    memset(bits, 2, 49);
    const int ret = codec == DSTAR ? mbe_decodeAmbe3600x2400SoftFrame((const mbe_soft_bit(*)[24])fr, bits, result)
                                   : mbe_decodeAmbe3600x2450SoftFrame((const mbe_soft_bit(*)[24])fr, bits, result);
    assert(ret >= 0 && ret == result->total_errors);
    assert(result->total_errors == result->c0_errors + result->protected_errors);
}

static int
decode_hard(enum codec codec, mbe_soft_bit fr[4][24], char bits[49], mbe_process_result* result) {
    char hard[4][24];
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 24; ++j) {
            hard[i][j] = (char)fr[i][j].bit;
        }
    }
    const int ret = codec == DSTAR ? mbe_decodeAmbe3600x2400Frame((const char (*)[24])hard, bits, result)
                                   : mbe_decodeAmbe3600x2450Frame((const char (*)[24])hard, bits, result);
    assert(ret >= 0 && ret == result->total_errors);
    return ret;
}

static uint32_t
bits_value(const char* bits, int count) {
    uint32_t v = 0;
    for (int i = 0; i < count; ++i) {
        v = (v << 1) | (uint32_t)(bits[i] & 1);
    }
    return v;
}

static void
set_frame(mbe_soft_bit fr[4][24], const char hard[4][24], uint8_t reliability) {
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 24; ++j) {
            fr[i][j].bit = (uint8_t)hard[i][j];
            fr[i][j].reliability = reliability;
        }
    }
}

static void
random_frame(mbe_soft_bit fr[4][24]) {
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 24; ++j) {
            const uint32_t r = next_random();
            fr[i][j].bit = (uint8_t)(r & 1u);
            fr[i][j].reliability = (uint8_t)(r >> 8);
        }
    }
}

static void
check_frame_against_reference(enum codec codec, mbe_soft_bit fr[4][24]) {
    struct ref_frame want;
    reference_frame(fr, codec, &want);
    char bits[49];
    mbe_process_result result;
    decode_soft(codec, fr, bits, &result);
    assert(memcmp(bits, want.bits, sizeof(bits)) == 0);
    assert(result.c0_errors == want.errors[0]);
    assert(result.protected_errors == want.errors[1]);
    assert(result.c4_errors == 0);
    char hard_bits[49];
    mbe_process_result hard;
    (void)decode_hard(codec, fr, hard_bits, &hard);
    const uint32_t flags = MBE_PROCESS_FLAG_SOFT_INPUT | MBE_PROCESS_FLAG_C0_VALID
                           | (codec == DSTAR && hard.c0_errors >= 4 ? MBE_PROCESS_FLAG_C0_UNCORRECTABLE : 0u);
    assert(result.flags == flags);
}

/* The public hard demodulators scramble C1 with the sequence of C0's data
 * (cells 1 to 23 of C1 at fr[1][0..22]) and leave every other cell alone. */
static void
test_hard_demodulation(void) {
    for (uint32_t d = 0; d < WORDS; ++d) {
        char fr[4][24], before[4][24];
        for (int i = 0; i < 4; ++i) {
            for (int j = 0; j < 24; ++j) {
                fr[i][j] = (char)(next_random() & 1u);
            }
        }
        for (int i = 12; i < 24; ++i) {
            fr[0][i] = (char)((d >> (i - 12)) & 1u);
        }
        memcpy(before, fr, sizeof(fr));
        uint8_t pr[25];
        ref_sequence(d, pr);
        for (int codec = 0; codec < 2; ++codec) {
            char out[4][24];
            memcpy(out, before, sizeof(out));
            const int ret =
                codec == DSTAR ? mbe_demodulateAmbe3600x2400Data(out) : mbe_demodulateAmbe3600x2450Data(out);
            assert(ret == 0);
            for (int i = 0; i < 4; ++i) {
                for (int j = 0; j < 24; ++j) {
                    const int scrambled = i == 1 && j < 23;
                    assert(out[i][j] == (char)(before[i][j] ^ (scrambled ? pr[23 - j] : 0u)));
                }
            }
        }
    }
}

/* C1 is the zero word with cells 1, 3, 5 and 6 flipped; cells 1, 3, 5, 6, 7,
 * 11 and 12 (the cells of data 1's word in 1 to 23) carry reliability 17,
 * the rest 255. Over cells 1 to 23 data 1 is nearer (51 against 68); with
 * D-STAR's parity cell, which data 1's word has set, data 0 is (68 against
 * 306). Rate 33 has no parity cell and takes data 1. */
static void
c1_case_cells(mbe_soft_bit c1[CELLS]) {
    set_cells(c1, 0u, 255u);
    static const int weak[] = {1, 3, 5, 6, 7, 11, 12};
    for (size_t k = 0; k < sizeof(weak) / sizeof(weak[0]); ++k) {
        c1[weak[k]].reliability = 17u;
    }
    static const int flipped[] = {1, 3, 5, 6};
    for (size_t k = 0; k < sizeof(flipped) / sizeof(flipped[0]); ++k) {
        c1[flipped[k]].bit = 1u;
    }
}

static void
test_dstar_c1_parity_cell(void) {
    assert(ref_words[1] == 0x18ebu); /* cells 0, 1, 3, 5, 6, 7, 11 and 12 */
    mbe_soft_bit c1[CELLS];
    c1_case_cells(c1);
    assert(data_of(reference_soft(c1)) == 0u);
    for (uint32_t c0 = 0; c0 < WORDS; c0 += 273u) {
        mbe_soft_bit fr[4][24];
        random_frame(fr);
        set_cells(fr[0], ref_words[c0], 255u);
        for (int codec = 0; codec < 2; ++codec) {
            put_c1(fr, c1, c0, (enum codec)codec);
            char bits[49];
            mbe_process_result result;
            decode_soft((enum codec)codec, fr, bits, &result);
            assert(bits_value(bits, 12) == c0);
            assert(bits_value(bits + 12, 12) == (codec == DSTAR ? 0u : 1u));
            check_frame_against_reference((enum codec)codec, fr);
        }
    }
}

/* D-STAR's parity cell is descrambled with pr[24], not pr[23]: with C0 data 1
 * they differ. C1's cells 1 to 23 are a word `own`, weak where it differs
 * from a neighbour whose parity bit differs, and the strong parity cell
 * decides between the two. */
static void
test_dstar_parity_sequence_bit(void) {
    uint8_t pr[25];
    ref_sequence(1u, pr);
    assert(pr[23] != pr[24]);
    unsigned cases = 0;
    for (uint32_t m = 1; m < WORDS && cases < 24u; ++m) {
        const uint32_t step = ref_words[m];
        if (ones(step) != 8u || (step & 1u) == 0u) {
            continue;
        }
        const uint32_t own = ref_words[(m * 29u + 3u) % WORDS];
        const uint32_t neighbour = own ^ step;
        for (int follow = 0; follow < 2; ++follow) {
            const uint32_t target = follow ? neighbour : own;
            mbe_soft_bit c1[CELLS], fr[4][24];
            set_cells(c1, (own & ~1u) | (target & 1u), 255u);
            for (int i = 1; i < CELLS; ++i) {
                if ((step >> i) & 1u) {
                    c1[i].reliability = 10u;
                }
            }
            random_frame(fr);
            set_cells(fr[0], ref_words[1], 255u);
            put_c1(fr, c1, 1u, DSTAR);
            char bits[49];
            mbe_process_result result;
            decode_soft(DSTAR, fr, bits, &result);
            assert(bits_value(bits + 12, 12) == data_of(target));
            check_frame_against_reference(DSTAR, fr);
        }
        ++cases;
    }
    assert(cases == 24u);
}

/* A C0 whose 24-cell choice differs from its 23-cell choice and from its hard
 * decision: the true word `t` with four of the seven cells of a weight-8 step
 * (one with the parity cell) flipped in 1 to 23, all seven weak (17), the rest
 * strong. Over cells 1 to 23 t ^ step is nearer (3 * 17 against 4 * 17) and
 * is the hard decision; the strong parity cell makes t the 24-cell choice. */
static void
c0_case(mbe_soft_bit c0[CELLS], uint32_t t, uint32_t step) {
    set_cells(c0, ref_words[t], 255u);
    int flipped = 0;
    for (int i = CELLS - 1; i >= 1; --i) {
        if ((step >> i) & 1u) {
            c0[i].reliability = 17u;
            if (flipped < 4) {
                c0[i].bit = (uint8_t)(c0[i].bit ^ 1u);
                ++flipped;
            }
        }
    }
}

/* C0's parity cell takes part in C0's choice, in both codecs; and C1 is
 * descrambled with the data decoded for C0, not the received or the hard
 * decision's. */
static void
test_c0_parity_cell_and_descrambling(void) {
    unsigned cases = 0;
    for (uint32_t m = 1; m < WORDS && cases < 24u; ++m) {
        const uint32_t step = ref_words[m];
        if (ones(step) != 8u || (step & 1u) == 0u || (step >> 12) == 0u) {
            continue;
        }
        const uint32_t t = (m * 41u + 7u) % WORDS;
        mbe_soft_bit fr[4][24], c1[CELLS];
        random_frame(fr);
        c0_case(fr[0], t, step);
        const uint32_t received = data_of(received_word(fr[0]));
        const uint32_t hard = reference_hard_data(received_word(fr[0]));
        assert(received != t && hard != t && ref_words[hard] == (ref_words[t] ^ step));
        assert(data_of(reference_soft(fr[0])) == t);
        const uint32_t sent = ref_words[(m * 7u + 1u) % WORDS];
        set_cells(c1, sent, 255u);
        for (int codec = 0; codec < 2; ++codec) {
            put_c1(fr, c1, t, (enum codec)codec);
            /* Read under the received or the hard decision's data, C1 is
             * another word. */
            mbe_soft_bit other[CELLS];
            get_c1(fr, received, (enum codec)codec, other);
            assert(data_of(reference_soft(other)) != data_of(sent));
            get_c1(fr, hard, (enum codec)codec, other);
            assert(data_of(reference_soft(other)) != data_of(sent));
            char bits[49];
            mbe_process_result result;
            decode_soft((enum codec)codec, fr, bits, &result);
            assert(bits_value(bits, 12) == t);
            assert(bits_value(bits + 12, 12) == data_of(sent));
            check_frame_against_reference((enum codec)codec, fr);
        }
        ++cases;
    }
    assert(cases == 24u);

    /* The case of test_dstar_c1_parity_cell() on C0: data 0, not data 1. */
    mbe_soft_bit fr[4][24], c1[CELLS];
    random_frame(fr);
    c1_case_cells(fr[0]);
    set_cells(c1, ref_words[0x5a5u], 255u);
    for (int codec = 0; codec < 2; ++codec) {
        put_c1(fr, c1, 0u, (enum codec)codec);
        char bits[49];
        mbe_process_result result;
        decode_soft((enum codec)codec, fr, bits, &result);
        assert(bits_value(bits, 12) == 0u);
        assert(bits_value(bits + 12, 12) == 0x5a5u);
        check_frame_against_reference((enum codec)codec, fr);
    }
}

/* Random frames with random reliabilities, and encoded frames with weak and
 * strong flips: bits and counts as the reference has them (D-STAR's parity
 * cell counted in protected_errors, rate 33's fr[2][10] not), and parameter
 * bit 24 the received fr[2][10] whatever was decoded. */
static void
test_frames_against_reference(void) {
    for (int codec = 0; codec < 2; ++codec) {
        for (int trial = 0; trial < 400; ++trial) {
            mbe_soft_bit fr[4][24];
            random_frame(fr);
            if (trial & 1) {
                char sent[49], hard[4][24];
                for (int i = 0; i < 49; ++i) {
                    sent[i] = (char)(next_random() & 1u);
                }
                const int ret = codec == DSTAR ? mbe_encodeAmbe3600x2400Frame(sent, hard)
                                               : mbe_encodeAmbe3600x2450Frame(sent, hard);
                assert(ret == 0);
                for (int i = 0; i < 4; ++i) {
                    for (int j = 0; j < 24; ++j) {
                        /* About one cell in six flipped. */
                        const uint32_t r = next_random();
                        fr[i][j].bit = (uint8_t)(hard[i][j] ^ ((r % 6u) == 0u));
                    }
                }
            }
            check_frame_against_reference((enum codec)codec, fr);
            char bits[49];
            mbe_process_result result;
            decode_soft((enum codec)codec, fr, bits, &result);
            assert(bits[24] == (char)fr[2][10].bit);
        }
    }
}

/* With one reliability in every cell (any value, 0 included) the soft
 * decoders decode every frame as the hard decoders do: the hard decision
 * wins every tie and no nearer word exists. The counts follow: the cells the
 * hard decoder corrected, D-STAR's C1 parity cell added where it disagrees
 * with the decoded word. */
static void
check_equal_reliability(enum codec codec, const char hard_frame[4][24]) {
    static const uint8_t levels[] = {0u, 1u, 128u, 255u};
    char want[49];
    mbe_process_result hard;
    mbe_soft_bit fr[4][24];
    set_frame(fr, hard_frame, 255u);
    (void)decode_hard(codec, fr, want, &hard);
    int parity_off = 0;
    if (codec == DSTAR) {
        uint8_t pr[25];
        ref_sequence(bits_value(want, 12), pr);
        const uint32_t word = ref_words[bits_value(want + 12, 12)];
        parity_off = (int)((word & 1u) ^ pr[24] ^ (uint32_t)hard_frame[2][10]);
    }
    for (size_t k = 0; k < sizeof(levels) / sizeof(levels[0]); ++k) {
        set_frame(fr, hard_frame, levels[k]);
        char bits[49];
        mbe_process_result result;
        decode_soft(codec, fr, bits, &result);
        if (memcmp(bits, want, sizeof(bits)) != 0) {
            printf("codec %d, reliability %u: soft and hard decodes differ\n", (int)codec, (unsigned)levels[k]);
        }
        assert(memcmp(bits, want, sizeof(bits)) == 0);
        const int r = levels[k];
        assert(result.c0_errors == ((hard.c0_errors * r) + 127) / 255);
        assert(result.protected_errors == (((hard.protected_errors + parity_off) * r) + 127) / 255);
    }
}

static void
flip_cells(char* row, int width, int count) {
    uint32_t flipped = 0u;
    for (int done = 0; done < count;) {
        const int cell = (int)(next_random() % (uint32_t)width);
        if ((flipped & (1u << cell)) == 0u) {
            flipped |= 1u << cell;
            row[cell] ^= 1;
            ++done;
        }
    }
}

static void
test_equal_reliability(void) {
    for (int codec = 0; codec < 2; ++codec) {
        for (int trial = 0; trial < 4000; ++trial) {
            char fr[4][24];
            for (int i = 0; i < 4; ++i) {
                for (int j = 0; j < 24; ++j) {
                    fr[i][j] = (char)(next_random() & 1u);
                }
            }
            check_equal_reliability((enum codec)codec, (const char (*)[24])fr);
        }
        for (int trial = 0; trial < 3000; ++trial) {
            char sent[49], fr[4][24];
            for (int i = 0; i < 49; ++i) {
                sent[i] = (char)(next_random() & 1u);
            }
            const int ret =
                codec == DSTAR ? mbe_encodeAmbe3600x2400Frame(sent, fr) : mbe_encodeAmbe3600x2450Frame(sent, fr);
            assert(ret == 0);
            /* One to five flips in C0 and in C1 (D-STAR: its parity cell, at
             * fr[2][10], one of the cells that can flip). */
            flip_cells(fr[0], 24, 1 + (trial % 5));
            char c1[24];
            memcpy(c1, fr[1], 23);
            c1[23] = fr[2][10];
            flip_cells(c1, codec == DSTAR ? 24 : 23, 1 + ((trial / 5) % 5));
            memcpy(fr[1], c1, 23);
            fr[2][10] = c1[23];
            check_equal_reliability((enum codec)codec, (const char (*)[24])fr);
        }
    }
}

/* Clean frames from both encoders decode, under any reliabilities, to the
 * parameter bits sent with no error counted; D-STAR's bit 24 comes back as
 * the scrambled parity of C1 that its encoder writes into fr[2][10]. The
 * one-call paths decode as the staged decoders do. */
static void
test_clean_frames_and_one_call_paths(void) {
    for (int codec = 0; codec < 2; ++codec) {
        mbe_parms cur, prev, enh;
        mbe_initMbeParms(&cur, &prev, &enh);
        for (int trial = 0; trial < 600; ++trial) {
            char sent[49], hard[4][24];
            for (int i = 0; i < 49; ++i) {
                sent[i] = (char)(next_random() & 1u);
            }
            int ret =
                codec == DSTAR ? mbe_encodeAmbe3600x2400Frame(sent, hard) : mbe_encodeAmbe3600x2450Frame(sent, hard);
            assert(ret == 0);
            char want[49];
            memcpy(want, sent, sizeof(want));
            if (codec == DSTAR) {
                uint8_t pr[25];
                ref_sequence(bits_value(sent, 12), pr);
                want[24] = (char)((ref_words[bits_value(sent + 12, 12)] & 1u) ^ pr[24]);
                assert(hard[2][10] == want[24]);
            }
            mbe_soft_bit fr[4][24];
            set_frame(fr, (const char (*)[24])hard, 0u);
            for (int i = 0; i < 4; ++i) {
                for (int j = 0; j < 24; ++j) {
                    const uint32_t r = next_random();
                    fr[i][j].reliability = (trial % 3) == 0 ? (uint8_t)((r & 1u) * 255u) : (uint8_t)r;
                }
            }
            char bits[49];
            mbe_process_result staged, one_call;
            decode_soft((enum codec)codec, fr, bits, &staged);
            assert(memcmp(bits, want, sizeof(bits)) == 0);
            assert(staged.total_errors == 0);

            /* Damage a few weak cells for the one-call comparison. */
            for (int k = 0; k < 3; ++k) {
                const uint32_t r = next_random();
                mbe_soft_bit* cell = &fr[(r >> 8) % 3u][(r >> 16) % 23u];
                cell->bit = (uint8_t)(cell->bit ^ 1u);
                cell->reliability = (uint8_t)(r & 0x7fu);
            }
            decode_soft((enum codec)codec, fr, bits, &staged);
            char again[49];
            float pcm[160];
            memset(again, 2, sizeof(again));
            mbe_initProcessResult(&one_call);
            ret = codec == DSTAR ? mbe_processAmbe3600x2400SoftFramef(pcm, &one_call, (const mbe_soft_bit(*)[24])fr,
                                                                      again, &cur, &prev, &enh)
                                 : mbe_processAmbe3600x2450SoftFramef(pcm, &one_call, (const mbe_soft_bit(*)[24])fr,
                                                                      again, &cur, &prev, &enh);
            assert(ret == staged.total_errors);
            assert(memcmp(again, bits, sizeof(bits)) == 0);
            assert(one_call.c0_errors == staged.c0_errors);
            assert(one_call.protected_errors == staged.protected_errors);
            assert(one_call.total_errors == staged.total_errors);
            assert((one_call.flags & staged.flags) == staged.flags);
        }
    }
}

int
main(void) {
    init_reference();
    test_patterns_against_reference();
    test_zero_and_sparse();
    test_intact_and_flipped();
    test_parity_cell_decides();
    test_parity_table_last_pair();
    test_hard_demodulation();
    test_dstar_c1_parity_cell();
    test_dstar_parity_sequence_bit();
    test_c0_parity_cell_and_descrambling();
    test_frames_against_reference();
    test_equal_reliability();
    test_clean_frames_and_one_call_paths();
    puts("test_ambe_soft_decisions: OK");
    return 0;
}
