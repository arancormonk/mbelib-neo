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
 */

#include <assert.h>
#include <stdint.h>
#include <stdio.h>

#include "mbe_ecc.h"
#include "mbelib-neo/mbelib.h"

#define CELLS     24
#define WORDS     4096u
#define DATA_MASK 0xfff000u

/* 24-cell code words by data value: bit 0 the overall parity, bits 1 to 11 the
 * (23,12) parity, bits 12 to 23 the data. */
static uint32_t ref_words[WORDS];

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

static void
init_reference(void) {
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
        const unsigned dist = ones((ref_words[d] ^ received) >> 1);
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
    unsigned best_cost = ~0u, best_rank = ~0u;
    uint32_t best = 0;
    for (uint32_t d = 0; d < WORDS; ++d) {
        const uint32_t diff = ref_words[d] ^ received;
        unsigned cost = 0;
        for (int i = 0; i < CELLS; ++i) {
            if ((diff >> i) & 1u) {
                cost += cells[i].reliability;
            }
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

int
main(void) {
    init_reference();
    test_patterns_against_reference();
    test_zero_and_sparse();
    test_intact_and_flipped();
    test_parity_cell_decides();
    test_parity_table_last_pair();
    puts("test_ambe_soft_decisions: OK");
    return 0;
}
