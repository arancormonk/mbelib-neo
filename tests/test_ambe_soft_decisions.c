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

#include "ambe3600x2400_internal.h"
#include "mbe_cpu.h"
#include "mbe_ecc.h"
#include "mbe_ecc_soft_search.h"
#include "mbe_pcm_convert.h"
#include "mbe_tone.h"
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

/* ---- The verdict on a damaged soft frame (#253) ---- */

/* The cells of a frame's two words as the verdict sees them (index 0 C0, 1
 * C1): each cell's reliability, whether the decode changed it, and whether it
 * belongs to the word (rate 33's C1 has no cell 0). */
struct verdict_cells {
    uint8_t c[2][CELLS];
    uint8_t changed[2][CELLS];
    uint8_t member[2][CELLS];
};

struct verdict {
    int all_alike; /* fewer than 12 cells with confidence in a word: every cell judged alike */
    int lost;
    uint32_t rr;  /* R; 1 where every cell is judged alike */
    uint32_t sum; /* 2 A0 + A1 (below 2^25) */
    int k[2];     /* changed cells of each word */
};

/* The `rank`-th largest reliability of the cells of word `word`, or of both
 * words (word 2), by sorting them. */
static uint32_t
reference_rank(const struct verdict_cells* v, int rank, int word) {
    uint8_t s[2 * CELLS];
    int n = 0;
    for (int w = 0; w < 2; ++w) {
        for (int i = 0; i < CELLS; ++i) {
            if ((word == 2 || word == w) && v->member[w][i]) {
                s[n++] = v->c[w][i];
            }
        }
    }
    for (int i = 1; i < n; ++i) {
        for (int j = i; j > 0 && s[j] > s[j - 1]; --j) {
            const uint8_t t = s[j];
            s[j] = s[j - 1];
            s[j - 1] = t;
        }
    }
    return rank <= n ? s[rank - 1] : 0u;
}

/*
 * The rule as #253 states it. With fewer than 12 cells with confidence (above
 * 0) in C0 or in C1 every cell of both words is judged alike, and the frame is
 * lost when 2 k0 + k1 > 8. Otherwise only cells with confidence are judged:
 * R the 12th largest reliability of both words' cells, r = min(c, R), A0 and
 * A1 the sums of (R - r)^2 over a word's kept cells and (R + r)^2 over its
 * changed ones, lost when a judged cell changed and 2 A0 + A1 > 33 R^2. A frame
 * with no changed cell is never lost. `rank` and `per_word` (R of each word
 * alone, the limit taken in each word's own scale) give the rule with another
 * R, only to show that a case tells them apart.
 */
static void
reference_rule(const struct verdict_cells* v, int rank, int per_word, struct verdict* out) {
    int confident[2] = {0, 0};
    memset(out, 0, sizeof(*out));
    for (int w = 0; w < 2; ++w) {
        for (int i = 0; i < CELLS; ++i) {
            if (v->member[w][i]) {
                confident[w] += v->c[w][i] > 0u;
                out->k[w] += v->changed[w][i];
            }
        }
    }
    if (out->k[0] + out->k[1] == 0) {
        return;
    }
    if (confident[0] < 12 || confident[1] < 12) {
        out->all_alike = 1;
        out->rr = 1u;
        out->sum = 4u * (uint32_t)((2 * out->k[0]) + out->k[1]);
        out->lost = (2 * out->k[0]) + out->k[1] > 8;
        return;
    }
    uint64_t rr[2], a[2] = {0u, 0u};
    rr[0] = reference_rank(v, rank, per_word ? 0 : 2);
    rr[1] = reference_rank(v, rank, per_word ? 1 : 2);
    int judged_changed = 0;
    for (int w = 0; w < 2; ++w) {
        for (int i = 0; i < CELLS; ++i) {
            if (!v->member[w][i] || v->c[w][i] == 0u) {
                continue;
            }
            const uint64_t r = v->c[w][i] < rr[w] ? v->c[w][i] : rr[w];
            const uint64_t z = v->changed[w][i] ? rr[w] + r : rr[w] - r;
            a[w] += z * z;
            judged_changed |= v->changed[w][i];
        }
    }
    out->rr = (uint32_t)rr[0];
    out->sum = (uint32_t)((2u * a[0]) + a[1]);
    if (per_word) {
        out->lost = judged_changed
                    && (2u * a[0] * rr[1] * rr[1]) + (a[1] * rr[0] * rr[0]) > 33u * rr[0] * rr[0] * rr[1] * rr[1];
    } else {
        out->lost = judged_changed && out->sum > 33u * rr[0] * rr[0];
    }
}

/* A frame's cells as the reference decode leaves them. */
static void
reference_cells(mbe_soft_bit fr[4][24], enum codec codec, const struct ref_frame* r, struct verdict_cells* v) {
    mbe_soft_bit c1[CELLS];
    get_c1(fr, data_of(r->word[0]), codec, c1);
    for (int i = 0; i < CELLS; ++i) {
        v->c[0][i] = fr[0][i].reliability;
        v->changed[0][i] = (uint8_t)(((r->word[0] >> i) & 1u) != fr[0][i].bit);
        v->member[0][i] = 1u;
        const int member = codec == DSTAR || i > 0;
        v->c[1][i] = member ? c1[i].reliability : 0u;
        v->changed[1][i] = (uint8_t)(member && ((r->word[1] >> i) & 1u) != c1[i].bit);
        v->member[1][i] = (uint8_t)member;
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

/* The soft decoder's bits, counts and flags against the reference; the
 * reference's verdict is returned. Neither decoder sets C0_UNCORRECTABLE; a
 * frame the verdict finds lost carries SOFT_REJECTED. */
static struct verdict
check_frame_against_reference(enum codec codec, mbe_soft_bit fr[4][24]) {
    struct ref_frame want;
    struct verdict_cells cells;
    struct verdict verdict;
    reference_frame(fr, codec, &want);
    reference_cells(fr, codec, &want, &cells);
    reference_rule(&cells, 12, 0, &verdict);
    char bits[49];
    mbe_process_result result;
    decode_soft(codec, fr, bits, &result);
    assert(memcmp(bits, want.bits, sizeof(bits)) == 0);
    assert(result.c0_errors == want.errors[0]);
    assert(result.protected_errors == want.errors[1]);
    assert(result.c4_errors == 0);
    const uint32_t flags =
        MBE_PROCESS_FLAG_SOFT_INPUT | MBE_PROCESS_FLAG_C0_VALID | (verdict.lost ? MBE_PROCESS_FLAG_SOFT_REJECTED : 0u);
    if (result.flags != flags) {
        printf("codec %d: flags %#x, reference %#x (k %d + %d, R %u, sum %llu)\n", (int)codec, result.flags, flags,
               verdict.k[0], verdict.k[1], verdict.rr, (unsigned long long)verdict.sum);
    }
    assert(result.flags == flags);
    return verdict;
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

/* A case on the two words of a frame: each cell's reliability and the cells
 * flipped against the code words sent (bit i = cell i; C1's cell 0 is D-STAR's
 * parity cell, ignored for rate 33). */
struct frame_case {
    uint8_t rel[2][CELLS];
    uint32_t flip[2];
};

#define PARITY_CELLS 0x000fffu
#define DATA_CELLS   0xfff000u

static uint32_t
cell_mask(const int* cells, int count) {
    uint32_t m = 0u;
    for (int i = 0; i < count; ++i) {
        m |= 1u << cells[i];
    }
    return m;
}

/* Every cell at `rel`, nothing flipped. */
static void
case_init(struct frame_case* fc, uint8_t rel) {
    memset(fc->rel, rel, sizeof(fc->rel));
    fc->flip[0] = 0u;
    fc->flip[1] = 0u;
}

/* The cells of `mask` in word `w` at `rel`. */
static void
case_set(struct frame_case* fc, int w, uint32_t mask, uint8_t rel) {
    for (int i = 0; i < CELLS; ++i) {
        if ((mask >> i) & 1u) {
            fc->rel[w][i] = rel;
        }
    }
}

/* The case's frame, C0 data d0 and C1 data d1 sent, C2 and C3 random. */
static void
case_frame(enum codec codec, const struct frame_case* fc, uint32_t d0, uint32_t d1, mbe_soft_bit fr[4][24]) {
    mbe_soft_bit c1[CELLS];
    random_frame(fr);
    for (int i = 0; i < CELLS; ++i) {
        fr[0][i].bit = (uint8_t)(((ref_words[d0] ^ fc->flip[0]) >> i) & 1u);
        fr[0][i].reliability = fc->rel[0][i];
        c1[i].bit = (uint8_t)(((ref_words[d1] ^ fc->flip[1]) >> i) & 1u);
        c1[i].reliability = fc->rel[1][i];
    }
    put_c1(fr, c1, d0, codec);
}

/* The case decoded with random words sent: the decoders' bits, counts and flag
 * as the reference has them, and the reference's verdict. */
static struct verdict
case_verdict(enum codec codec, const struct frame_case* fc) {
    mbe_soft_bit fr[4][24];
    case_frame(codec, fc, next_random() % WORDS, next_random() % WORDS, fr);
    return check_frame_against_reference(codec, fr);
}

/* The case with every reliability divided by `div` (integer division). */
static void
case_scaled(const struct frame_case* fc, unsigned div, struct frame_case* out) {
    *out = *fc;
    for (int w = 0; w < 2; ++w) {
        for (int i = 0; i < CELLS; ++i) {
            out->rel[w][i] = (uint8_t)(fc->rel[w][i] / div);
        }
    }
}

static const int k_c0_three[] = {13, 17, 21};
static const int k_c1_two[] = {14, 19};
static const int k_c1_three[] = {9, 14, 19};
/* Four C0 cells, the overall parity cell among them: the hard decision is the
 * word sent, three cells from cells 1 to 23, so the four are changed. */
static const int k_c0_four[] = {0, 5, 9, 14};

/* The numerator at R = 200: three C0 and two C1 cells flipped at R give
 * 32 R^2; each kept cell at R / 2 adds R^2 / 4 (twice that in C0), one at
 * R - 1 adds 1. 33 R^2 is not lost, anything above it is. */
static void
numerator_case(struct frame_case* fc, int c1_halves, int c0_halves, int step) {
    static const int c1_cells[] = {3, 5, 8, 10, 22, 6, 11, 16};
    static const int c0_cells[] = {2, 4, 6, 8};
    case_init(fc, 200u);
    fc->flip[0] = cell_mask(k_c0_three, 3);
    fc->flip[1] = cell_mask(k_c1_two, 2);
    case_set(fc, 1, cell_mask(c1_cells, c1_halves), 100u);
    case_set(fc, 0, cell_mask(c0_cells, c0_halves), 100u);
    if (step) {
        fc->rel[1][2] = 199u;
    }
}

static void
test_verdict_limits(void) {
    for (int codec = 0; codec < 2; ++codec) {
        struct frame_case fc;

        static const struct {
            int c1_halves, c0_halves, step, quarters; /* the numerator in R^2 / 4 above 32 R^2 */
        } k_numerators[] = {
            {0, 0, 0, 0}, {4, 0, 0, 4}, {8, 0, 0, 8}, {4, 0, 1, 4}, {0, 2, 0, 4}, {0, 4, 0, 8}, {6, 1, 0, 8},
        };

        for (size_t n = 0; n < sizeof(k_numerators) / sizeof(k_numerators[0]); ++n) {
            numerator_case(&fc, k_numerators[n].c1_halves, k_numerators[n].c0_halves, k_numerators[n].step);
            const struct verdict v = case_verdict((enum codec)codec, &fc);
            const uint32_t want =
                (32u * 40000u) + (10000u * (uint32_t)k_numerators[n].quarters) + (uint32_t)k_numerators[n].step;
            assert(!v.all_alike && v.rr == 200u && v.k[0] == 3 && v.k[1] == 2 && v.sum == want);
            assert(v.lost == (want > 33u * 40000u));
        }
        /* 32 R^2 in a frame at full reliability. */
        case_init(&fc, 255u);
        fc.flip[0] = cell_mask(k_c0_three, 3);
        fc.flip[1] = cell_mask(k_c1_two, 2);
        struct verdict v = case_verdict((enum codec)codec, &fc);
        assert(v.sum == 32u * 65025u && !v.lost);

        /* Every cell judged alike (no confidence anywhere): 2 k0 + k1 = 8
         * plays, 9 is lost. */
        case_init(&fc, 0u);
        fc.flip[0] = cell_mask(k_c0_three, 3);
        fc.flip[1] = cell_mask(k_c1_two, 2);
        v = case_verdict((enum codec)codec, &fc);
        assert(v.all_alike && v.k[0] == 3 && v.k[1] == 2 && !v.lost);
        fc.flip[1] = cell_mask(k_c1_three, 3);
        v = case_verdict((enum codec)codec, &fc);
        assert(v.all_alike && v.k[0] == 3 && v.k[1] == 3 && v.lost);
        fc.flip[0] = cell_mask(k_c0_four, 4);
        fc.flip[1] = 0u;
        v = case_verdict((enum codec)codec, &fc);
        assert(v.all_alike && v.k[0] == 4 && v.k[1] == 0 && !v.lost);
        fc.flip[1] = 1u << 7;
        v = case_verdict((enum codec)codec, &fc);
        assert(v.all_alike && v.k[0] == 4 && v.k[1] == 1 && v.lost);
    }
}

/* Three flips in each word on cells without confidence: lost when every
 * cell is judged alike (2 * 3 + 3 > 8), not when only cells with confidence
 * are (none of them changed). */
static void
flips_without_confidence(struct frame_case* fc) {
    static const int c0[] = {12, 15, 18};
    static const int c1[] = {12, 16, 20};
    fc->flip[0] = cell_mask(c0, 3);
    fc->flip[1] = cell_mask(c1, 3);
    case_set(fc, 0, fc->flip[0], 0u);
    case_set(fc, 1, fc->flip[1], 0u);
}

/* The cells of word `w` in 1 to 23 other than those flipped, the first `n`
 * of them from cell 23 down, at `rel`; every other cell of the word at 0. */
static void
confident_cells(struct frame_case* fc, int w, int n, uint8_t rel) {
    memset(fc->rel[w], 0, sizeof(fc->rel[w]));
    for (int i = CELLS - 1; i >= 1 && n > 0; --i) {
        if (((fc->flip[w] >> i) & 1u) == 0u) {
            fc->rel[w][i] = rel;
            --n;
        }
    }
}

static void
test_verdict_confident_cells(void) {
    for (int codec = 0; codec < 2; ++codec) {
        /* 11, 12 and 13 cells with confidence in one word, the other at full
         * confidence: the rule changes at 12. */
        for (int w = 0; w < 2; ++w) {
            for (int n = 11; n <= 13; ++n) {
                struct frame_case fc;
                case_init(&fc, 255u);
                flips_without_confidence(&fc);
                confident_cells(&fc, w, n, 255u);
                const struct verdict v = case_verdict((enum codec)codec, &fc);
                assert(v.k[0] == 3 && v.k[1] == 3);
                assert(v.all_alike == (n < 12) && v.lost == (n < 12));
            }
        }
        /* No confidence at all, and 1 to 11 cells with confidence in the whole
         * frame: every cell judged alike. */
        for (int n = 0; n <= 11; ++n) {
            struct frame_case fc;
            case_init(&fc, 0u);
            flips_without_confidence(&fc);
            confident_cells(&fc, n & 1, n, 255u);
            const struct verdict v = case_verdict((enum codec)codec, &fc);
            assert(v.all_alike && v.k[0] == 3 && v.k[1] == 3 && v.lost);
            fc.flip[1] &= fc.flip[1] - 1u; /* 3 + 2 */
            const struct verdict w = case_verdict((enum codec)codec, &fc);
            assert(w.all_alike && w.k[1] == 2 && !w.lost);
        }
        /* The parity cells of both words (cells 0 to 11; rate 33's C1 has no
         * cell 0) without confidence, holding the bits sent, every one
         * flipped, or random bits; the data cells at full confidence: 12
         * judged cells in each word and none changed, so never lost. */
        for (int bits = 0; bits < 3; ++bits) {
            struct frame_case fc;
            case_init(&fc, 255u);
            case_set(&fc, 0, PARITY_CELLS, 0u);
            case_set(&fc, 1, PARITY_CELLS, 0u);
            const uint32_t r = next_random();
            fc.flip[0] = bits == 0 ? 0u : (bits == 1 ? PARITY_CELLS : (r & PARITY_CELLS));
            fc.flip[1] = bits == 0 ? 0u : (bits == 1 ? PARITY_CELLS : ((r >> 12) & PARITY_CELLS));
            const struct verdict v = case_verdict((enum codec)codec, &fc);
            assert(!v.all_alike && !v.lost);
        }
    }
}

/* Reliabilities whose 11th, 12th and 13th largest of the frame are distinct
 * (repeated = 0), or two or three of them equal; the rest lower or 0. */
static void
rank_case(struct frame_case* fc, int repeated) {
    uint8_t top[13];
    uint32_t level = 255u;
    for (int i = 0; i < 13; ++i) {
        top[i] = (uint8_t)level;
        level -= 1u + (next_random() % 12u);
    }
    if (repeated == 1) {
        top[11] = top[10];
    } else if (repeated == 2) {
        top[12] = top[11];
    } else if (repeated == 3) {
        top[11] = top[10];
        top[12] = top[10];
    }
    for (int w = 0; w < 2; ++w) {
        for (int i = 0; i < CELLS; ++i) {
            const uint32_t r = next_random();
            fc->rel[w][i] = (r & 7u) == 0u ? 0u : (uint8_t)(1u + ((r >> 3) % (top[12] - 1u)));
        }
    }
    /* The 13 top levels on distinct cells 1 to 23 of either word, at random. */
    uint64_t used = 0u;
    for (int i = 0; i < 13;) {
        const uint32_t r = next_random();
        const uint32_t w = r & 1u, cell = ((r >> 1) % 23u) + 1u;
        const uint64_t bit = (uint64_t)1u << ((w * 24u) + cell);
        if ((used & bit) == 0u) {
            used |= bit;
            fc->rel[w][cell] = top[i++];
        }
    }
}

static uint32_t
random_flips(int count, int width) {
    uint32_t m = 0u;
    while (count > 0) {
        const uint32_t bit = 1u << (next_random() % (uint32_t)width);
        if ((m & bit) == 0u) {
            m |= bit;
            --count;
        }
    }
    return m;
}

/* R is the 12th largest reliability of both words together: frames whose
 * 11th, 12th and 13th largest are distinct or repeated, with flips near the
 * limit, against the reference; some of them would be judged otherwise with
 * the 11th or the 13th, or with R taken per word. */
static void
test_verdict_twelfth(void) {
    for (int codec = 0; codec < 2; ++codec) {
        int rank11 = 0, rank13 = 0, per_word = 0;
        for (int trial = 0; trial < 1200; ++trial) {
            struct frame_case fc;
            rank_case(&fc, trial % 4);
            fc.flip[0] = random_flips(1 + (int)(next_random() % 3u), 24);
            fc.flip[1] = random_flips(1 + (int)(next_random() % 3u), 23) << 1;
            mbe_soft_bit fr[4][24];
            case_frame((enum codec)codec, &fc, next_random() % WORDS, next_random() % WORDS, fr);
            const struct verdict v = check_frame_against_reference((enum codec)codec, fr);
            struct ref_frame r;
            struct verdict_cells cells;
            reference_frame(fr, (enum codec)codec, &r);
            reference_cells(fr, (enum codec)codec, &r, &cells);
            struct verdict alt[3];
            reference_rule(&cells, 11, 0, &alt[0]);
            reference_rule(&cells, 13, 0, &alt[1]);
            reference_rule(&cells, 12, 1, &alt[2]);
            rank11 += alt[0].lost != v.lost;
            rank13 += alt[1].lost != v.lost;
            per_word += alt[2].lost != v.lost;
        }
        printf("codec %d: R by rank 11 would change %d verdicts, by rank 13 %d, per word %d\n", codec, rank11, rank13,
               per_word);
        assert(rank11 > 0 && rank13 > 0 && per_word > 0);
        /* R between the 11th and the 13th: 11 cells at 255, one at 200, the
         * rest at 100, two flips at 255 in C0 and two at 100 in C1, plays at
         * R = 200 (lost at 255); 12 cells at 255, the rest at 100, three
         * flips at 100 in each word, plays at R = 255 (lost at 100). */
        for (int k = 0; k < 2; ++k) {
            struct frame_case fc;
            static const int c0_hi[] = {21, 22};
            static const int c0_lo[] = {2, 5, 9};
            static const int c1_lo[] = {4, 10, 17};
            case_init(&fc, 100u);
            case_set(&fc, 0, DATA_CELLS, 255u);
            if (k == 0) {
                fc.rel[0][12] = 200u;
                fc.flip[0] = cell_mask(c0_hi, 2);
                fc.flip[1] = cell_mask(c1_lo, 2);
            } else {
                fc.flip[0] = cell_mask(c0_lo, 3);
                fc.flip[1] = cell_mask(c1_lo, 3);
            }
            mbe_soft_bit fr[4][24];
            case_frame((enum codec)codec, &fc, next_random() % WORDS, next_random() % WORDS, fr);
            const struct verdict v = check_frame_against_reference((enum codec)codec, fr);
            struct ref_frame r;
            struct verdict_cells cells;
            struct verdict alt;
            reference_frame(fr, (enum codec)codec, &r);
            reference_cells(fr, (enum codec)codec, &r, &cells);
            reference_rule(&cells, k == 0 ? 11 : 13, 0, &alt);
            assert(v.rr == (k == 0 ? 200u : 255u) && !v.lost && alt.lost);
        }
        /* A weak C0 beside a strong C1: R is C1's, and C0's kept cells weigh
         * (R - r)^2 each; per word C0 would be judged in its own scale. */
        struct frame_case fc;
        case_init(&fc, 255u);
        case_set(&fc, 0, 0xffffffu, 40u);
        fc.flip[1] = 1u << 7;
        const struct verdict v = case_verdict((enum codec)codec, &fc);
        assert(v.rr == 255u && v.lost);
    }
}

/* The same frames with every reliability halved, quartered and divided by 8
 * (integer division): where every term scales exactly the verdict stays;
 * where rounding moves a term the reference says what happens. */
static void
test_verdict_scaled(void) {
    for (int codec = 0; codec < 2; ++codec) {
        static const struct {
            int c1_halves, c0_halves, step;
        } k_cases[] = {{0, 0, 0}, {4, 0, 0}, {8, 0, 0}, {0, 2, 0}, {0, 4, 0}};

        int moved = 0;
        for (size_t n = 0; n < sizeof(k_cases) / sizeof(k_cases[0]); ++n) {
            struct frame_case fc, scaled;
            numerator_case(&fc, k_cases[n].c1_halves, k_cases[n].c0_halves, k_cases[n].step);
            const struct verdict full = case_verdict((enum codec)codec, &fc);
            for (unsigned div = 2u; div <= 8u; div *= 2u) {
                case_scaled(&fc, div, &scaled);
                const struct verdict v = case_verdict((enum codec)codec, &scaled);
                /* 200 and 100 scale exactly by 2 and 4, not 100 by 8 (12). */
                const int exact = div < 8u || (k_cases[n].c1_halves + k_cases[n].c0_halves) == 0;
                assert(v.rr == 200u / div);
                if (exact) {
                    assert(v.lost == full.lost && v.sum * div * div == full.sum);
                } else {
                    moved += v.lost != full.lost;
                }
            }
        }
        /* Both cases at 33 R^2 (R = 200) become 32 R^2 + 4 * 13^2 > 33 R^2 at
         * R = 25, as 100 / 8 rounds to 12: lost. */
        assert(moved == 2);
        for (int trial = 0; trial < 300; ++trial) {
            struct frame_case fc, scaled;
            rank_case(&fc, trial % 4);
            fc.flip[0] = random_flips(1 + (int)(next_random() % 3u), 24);
            fc.flip[1] = random_flips(1 + (int)(next_random() % 3u), 23) << 1;
            (void)case_verdict((enum codec)codec, &fc);
            for (unsigned div = 2u; div <= 8u; div *= 2u) {
                case_scaled(&fc, div, &scaled);
                (void)case_verdict((enum codec)codec, &scaled);
            }
        }
    }
}

/* One reliability in every cell (255, 128, 1), or one kept cell a step
 * lower: 3 + 2 changed cells play, 3 + 3 are lost, 4 + 0 are not lost by the
 * rule (8 is not above 8). Rate 33's own C0 count then repeats the 4 + 0 frame
 * at full confidence; D-STAR plays it. */
static void
test_verdict_equal_reliabilities(void) {
    static const uint8_t k_levels[] = {255u, 128u, 1u};
    for (int codec = 0; codec < 2; ++codec) {
        for (size_t l = 0; l < sizeof(k_levels) / sizeof(k_levels[0]); ++l) {
            for (int lower = 0; lower < 2; ++lower) {
                struct frame_case fc;
                case_init(&fc, k_levels[l]);
                if (lower) {
                    fc.rel[0][7] = (uint8_t)(k_levels[l] - 1u);
                }
                fc.flip[0] = cell_mask(k_c0_three, 3);
                fc.flip[1] = cell_mask(k_c1_two, 2);
                struct verdict v = case_verdict((enum codec)codec, &fc);
                assert(v.k[0] == 3 && v.k[1] == 2 && !v.lost);
                fc.flip[1] = cell_mask(k_c1_three, 3);
                v = case_verdict((enum codec)codec, &fc);
                assert(v.k[0] == 3 && v.k[1] == 3 && v.lost);
                /* For 4 + 0 the lower cell is C1's: a C0 cell a step lower
                 * would make a word through it nearer than the one sent. */
                fc.flip[0] = cell_mask(k_c0_four, 4);
                fc.flip[1] = 0u;
                if (lower) {
                    fc.rel[0][7] = k_levels[l];
                    fc.rel[1][5] = (uint8_t)(k_levels[l] - 1u);
                }
                mbe_soft_bit fr[4][24];
                /* C0 data 0x123: b0 8 to 15 in both codecs, a voice frame. */
                case_frame((enum codec)codec, &fc, 0x123u, 0x456u, fr);
                v = check_frame_against_reference((enum codec)codec, fr);
                assert(v.k[0] == 4 && v.k[1] == 0 && !v.lost);
                mbe_parms cur, prev, enh;
                mbe_initMbeParms(&cur, &prev, &enh);
                mbe_process_result result;
                float pcm[160];
                char bits[49];
                mbe_initProcessResult(&result);
                const int ret = codec == DSTAR
                                    ? mbe_processAmbe3600x2400SoftFramef(pcm, &result, (const mbe_soft_bit(*)[24])fr,
                                                                         bits, &cur, &prev, &enh)
                                    : mbe_processAmbe3600x2450SoftFramef(pcm, &result, (const mbe_soft_bit(*)[24])fr,
                                                                         bits, &cur, &prev, &enh);
                assert(ret >= 0);
                const int repeats = codec == RATE33 && k_levels[l] == 255u;
                assert(result.c0_errors == ((4 * k_levels[l]) + 127) / 255);
                assert(((result.flags & MBE_PROCESS_FLAG_REPEAT) != 0u) == repeats);
            }
        }
    }
}

/* An intact frame is never lost, however weak its cells. */
static void
test_verdict_intact(void) {
    for (int codec = 0; codec < 2; ++codec) {
        for (int trial = 0; trial < 200; ++trial) {
            struct frame_case fc;
            case_init(&fc, (uint8_t)(trial % 3));
            for (int w = 0; w < 2 && trial >= 100; ++w) {
                for (int i = 0; i < CELLS; ++i) {
                    fc.rel[w][i] = (uint8_t)(next_random() % (trial < 150 ? 4u : 256u));
                }
            }
            const struct verdict v = case_verdict((enum codec)codec, &fc);
            assert(v.k[0] == 0 && v.k[1] == 0 && !v.lost);
        }
    }
}

/* Random frames, and encoded frames with random flips under random, sparse or
 * equal reliabilities: the flag is the reference's verdict. */
static void
test_verdict_random(void) {
    for (int codec = 0; codec < 2; ++codec) {
        int lost[2] = {0, 0};
        for (int trial = 0; trial < 3000; ++trial) {
            mbe_soft_bit fr[4][24];
            if ((trial % 4) == 0) {
                random_frame(fr);
            } else {
                struct frame_case fc;
                const uint8_t level = (uint8_t)next_random();
                for (int w = 0; w < 2; ++w) {
                    for (int i = 0; i < CELLS; ++i) {
                        const uint32_t r = next_random();
                        fc.rel[w][i] = (trial % 4) == 1   ? (uint8_t)r
                                       : (trial % 4) == 2 ? ((r & 3u) == 0u ? 0u : (uint8_t)((r >> 2) & 0x3fu))
                                                          : level;
                    }
                    fc.flip[w] = random_flips((int)(next_random() % 6u), 24);
                }
                case_frame((enum codec)codec, &fc, next_random() % WORDS, next_random() % WORDS, fr);
            }
            const struct verdict v = check_frame_against_reference((enum codec)codec, fr);
            ++lost[v.lost];
        }
        printf("codec %d: %d random frames lost, %d played\n", codec, lost[1], lost[0]);
        assert(lost[0] > 300 && lost[1] > 300);
    }
}

/* The constructed cases of #253, each for both codecs (changed cells are full
 * flips of an encoded frame's cells). */
static void
test_verdict_cases(void) {
    static const int c0_two[] = {13, 17};
    static const int c1_four[] = {2, 7, 15, 20};
    for (int codec = 0; codec < 2; ++codec) {
        const int dstar = codec == DSTAR;
        struct frame_case fc;
        struct verdict v;

        /* 3 C0 + 2 C1 changed, all reliabilities equal: plays. */
        case_init(&fc, 255u);
        fc.flip[0] = cell_mask(k_c0_three, 3);
        fc.flip[1] = cell_mask(k_c1_two, 2);
        v = case_verdict((enum codec)codec, &fc);
        assert(!v.lost);
        /* The same, one kept C0 cell one step lower: plays. */
        fc.rel[0][7] = 254u;
        v = case_verdict((enum codec)codec, &fc);
        assert(!v.lost);
        /* 3 + 3 changed, all equal: lost. */
        case_init(&fc, 255u);
        fc.flip[0] = cell_mask(k_c0_three, 3);
        fc.flip[1] = cell_mask(k_c1_three, 3);
        v = case_verdict((enum codec)codec, &fc);
        assert(v.lost);

        /* Every parity cell of both words without confidence, the data cells
         * at 255, one C1 parity cell wrong: plays. */
        case_init(&fc, 255u);
        case_set(&fc, 0, PARITY_CELLS, 0u);
        case_set(&fc, 1, PARITY_CELLS, 0u);
        fc.flip[1] = 1u << 3;
        v = case_verdict((enum codec)codec, &fc);
        assert(!v.all_alike && v.k[1] == 1 && !v.lost);
        /* Every parity cell at 10, the data cells at 255, one C1 parity cell
         * wrong: D-STAR lost, rate 33 plays. A known limit of the rule: the
         * kept parity cells at a tiny confidence beside full data cells weigh
         * (R - 10)^2 each, and D-STAR's C1 has one more of them. */
        case_set(&fc, 0, PARITY_CELLS, 10u);
        case_set(&fc, 1, PARITY_CELLS, 10u);
        v = case_verdict((enum codec)codec, &fc);
        assert(v.rr == 255u && v.lost == dstar);
        /* The same with nothing wrong: plays (no cell changed). */
        fc.flip[1] = 0u;
        v = case_verdict((enum codec)codec, &fc);
        assert(!v.lost);
        /* The parity cells at 1 and C0's parity cell flipped at no confidence:
         * D-STAR's distance is above the limit, but no judged cell changed. */
        case_set(&fc, 0, PARITY_CELLS, 1u);
        case_set(&fc, 1, PARITY_CELLS, 1u);
        fc.rel[0][0] = 0u;
        fc.flip[0] = 1u;
        v = case_verdict((enum codec)codec, &fc);
        assert(v.k[0] == 1 && !v.lost);
        assert(!dstar || v.sum > 33u * 65025u);

        /* 11 and 12 C0 cells at 255 and nothing else, four C1 cells wrong:
         * every cell judged alike (C1 has no confidence); the hard decision
         * on C1 is another word three cells away in 1 to 23, D-STAR's parity
         * cell a fourth: 2 * 0 + 4 (3) plays. */
        for (int n = 11; n <= 12; ++n) {
            case_init(&fc, 0u);
            fc.flip[1] = cell_mask(c1_four, 4);
            confident_cells(&fc, 0, n, 255u);
            v = case_verdict((enum codec)codec, &fc);
            printf("codec %d, %d C0 cells at 255, four C1 cells wrong: k0 %d, k1 %d, %s\n", codec, n, v.k[0], v.k[1],
                   v.lost ? "lost" : "plays");
            assert(v.all_alike && v.k[0] == 0 && v.k[1] == (dstar ? 4 : 3) && !v.lost);
        }

        /* 2 + 2 changed, one cell with confidence in the whole frame: plays. */
        case_init(&fc, 0u);
        fc.flip[0] = cell_mask(c0_two, 2);
        fc.flip[1] = cell_mask(k_c1_two, 2);
        fc.rel[0][23] = 255u;
        v = case_verdict((enum codec)codec, &fc);
        assert(v.all_alike && !v.lost);
        /* No confidence anywhere, 2 + 2 changed: plays. */
        fc.rel[0][23] = 0u;
        v = case_verdict((enum codec)codec, &fc);
        assert(v.all_alike && !v.lost);
        /* C0 intact at no confidence, C1 at 255 but four wrong cells at 0:
         * plays. */
        case_init(&fc, 255u);
        case_set(&fc, 0, 0xffffffu, 0u);
        fc.flip[1] = cell_mask(c1_four, 4);
        case_set(&fc, 1, fc.flip[1], 0u);
        v = case_verdict((enum codec)codec, &fc);
        assert(v.all_alike && v.k[1] == 4 && !v.lost);
        /* Two changed cells at 40 in a frame otherwise at 255: plays. */
        case_init(&fc, 255u);
        fc.flip[0] = 1u << 13;
        fc.flip[1] = 1u << 14;
        fc.rel[0][13] = 40u;
        fc.rel[1][14] = 40u;
        v = case_verdict((enum codec)codec, &fc);
        assert(!v.all_alike && v.k[0] == 1 && v.k[1] == 1 && !v.lost);
    }
}

/* ---- What a lost frame does (#253) ---- */

#define STATUS_FLAGS                                                                                                   \
    (MBE_PROCESS_FLAG_TONE | MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_REPEAT | MBE_PROCESS_FLAG_MUTE                \
     | MBE_PROCESS_FLAG_SILENCE)
#define MAX_FRAMES 16

/* Whether this build plays tones: a build without them (NOTONES) gets
 * MBELIB_TEST_NOTONES. */
static int
tones_played(void) {
#ifdef MBELIB_TEST_NOTONES
    return 0;
#else
    return 1;
#endif
}

static int
same_floats(const float* a, const float* b, int n) {
    for (int i = 0; i < n; ++i) {
        uint32_t x, y;
        memcpy(&x, &a[i], sizeof(x));
        memcpy(&y, &b[i], sizeof(y));
        if (x != y) {
            return 0;
        }
    }
    return 1;
}

/* Two states alike: every field, floats by their bits. */
static int
same_state(const mbe_parms* a, const mbe_parms* b) {
    int same = same_floats(&a->w0, &b->w0, 1) && a->L == b->L && a->K == b->K && a->swn == b->swn
               && a->tonePhase == b->tonePhase && a->amplitudeThreshold == b->amplitudeThreshold
               && a->errorCountTotal == b->errorCountTotal && a->errorCount4 == b->errorCount4
               && a->repeatCount == b->repeatCount;
    for (int l = 0; l < 57; ++l) {
        same &= a->Vl[l] == b->Vl[l];
    }
    same &= same_floats(a->Ml, b->Ml, 57) && same_floats(a->log2Ml, b->log2Ml, 57) && same_floats(a->PHIl, b->PHIl, 57);
    same &= same_floats(a->PSIl, b->PSIl, 57) && same_floats(&a->gamma, &b->gamma, 1)
            && same_floats(&a->localEnergy, &b->localEnergy, 1) && same_floats(&a->errorRate, &b->errorRate, 1)
            && same_floats(&a->mutingThreshold, &b->mutingThreshold, 1);
    same &= same_floats(a->previousUw, b->previousUw, 256) && same_floats(&a->noiseSeed, &b->noiseSeed, 1)
            && same_floats(a->noiseOverlap, b->noiseOverlap, 96);
    return same;
}

static double
energy(const float* pcm, int from, int to) {
    double e = 0.0;
    for (int n = from; n < to; ++n) {
        e += (double)pcm[n] * (double)pcm[n];
    }
    return e;
}

/* Kinds of parameter bits. */
enum kind { K_VOICE, K_TONE, K_DUAL, K_SILENCE, K_ERASURE, K_LOST, K_B127 };

/* D-STAR: b0 in bits 0 to 5 and 48. */
static void
dstar_put_b0(char d[49], int b0) {
    for (int i = 0; i < 6; ++i) {
        d[i] = (char)((b0 >> (6 - i)) & 1);
    }
    d[48] = (char)(b0 & 1);
}

/* Rate 33: b0 in bits 0 to 3 and 37 to 39. */
static void
r33_put_b0(char d[49], int b0) {
    static const int pos[7] = {0, 1, 2, 3, 37, 38, 39};
    for (int i = 0; i < 7; ++i) {
        d[pos[i]] = (char)((b0 >> (6 - i)) & 1);
    }
}

static void
put_field(char d[49], int pos, int value, int n) {
    for (int i = 0; i < n; ++i) {
        d[pos + i] = (char)((value >> (n - 1 - i)) & 1);
    }
}

/* A rate-33 tone frame (TIA-102.BABA-1 7.2 Table 10) of `id` at amplitude 127. */
static void
r33_tone(char d[49], int id) {
    memset(d, 0, 49);
    put_field(d, 0, 63, 6);
    put_field(d, 6, 127 >> 1, 6);
    put_field(d, 12, id, 8);
    put_field(d, 20, id >> 4, 4);
    put_field(d, 24, id, 4);
    put_field(d, 28, id >> 1, 7);
    put_field(d, 35, id, 1);
    put_field(d, 36, id, 8);
    put_field(d, 44, 127, 1);
}

/* Parameter bits of `kind` for `codec`; voice frames vary with `seed`. */
static void
kind_bits(enum codec codec, enum kind kind, uint32_t seed, char d[49]) {
    for (int i = 0; i < 49; ++i) {
        d[i] = (char)(next_random() & 1u);
    }
    if (codec == DSTAR) {
        switch (kind) {
            case K_TONE:
            case K_DUAL:
                memset(d, 0, 49);
                dstar_put_b0(d, 126);
                mbe_ambe2400_set_tone_index(d, kind == K_TONE ? 32 : 130);
                mbe_tone_dstar_set_volume(d, 180);
                break;
            case K_SILENCE: dstar_put_b0(d, 124); break;
            case K_LOST:
            case K_ERASURE: dstar_put_b0(d, 125); break;
            case K_B127: dstar_put_b0(d, 127); break;
            default: dstar_put_b0(d, 20 + (int)(seed % 90u)); break;
        }
        return;
    }
    switch (kind) {
        case K_TONE: r33_tone(d, 32); break;
        case K_DUAL: r33_tone(d, 130); break;
        case K_SILENCE: {
            static const unsigned char k_silence[7] = {0xF8, 0x01, 0xA9, 0x9F, 0x8C, 0xE0, 0x80};
            for (int i = 0; i < 49; ++i) {
                d[i] = (char)((k_silence[i / 8] >> (7 - (i % 8))) & 1);
            }
            break;
        }
        case K_ERASURE:
        case K_LOST:
        case K_B127:
            memset(d, 0, 49);
            r33_put_b0(d, 121);
            break;
        default:
            r33_put_b0(d, 20 + (int)(seed % 90u));
            d[4] = 0; /* u0's top six bits never 63: not a tone frame */
            break;
    }
}

/* How a stream's frames are given to the library. */
enum mode { SOFT_ONE_F, SOFT_ONE_S, SOFT_STAGED_F, SOFT_STAGED_S, HARD_ONE_F, MODES };

/* A frame as received: soft frames lost by the verdict carry three full
 * flips in each word (2 * 3 + 3 > 8, but C0's count 3); the hard twin of a
 * lost frame four C0 errors (cell 0 and three more, uncorrectable: D-STAR's
 * C0_UNCORRECTABLE, rate 33's C0 count of 4) and two in C1. Both decode to the
 * bits sent with 6 errors. */
static void
received_frame(enum codec codec, const char bits[49], int lost, int hard, char fr[4][24]) {
    const int ret = codec == DSTAR ? mbe_encodeAmbe3600x2400Frame(bits, fr) : mbe_encodeAmbe3600x2450Frame(bits, fr);
    assert(ret == 0);
    (void)ret;
    if (!lost) {
        return;
    }
    if (hard) {
        for (int i = 0; i < 4; ++i) {
            fr[0][i] ^= 1;
        }
        fr[1][2] ^= 1;
        fr[1][9] ^= 1;
    } else {
        fr[0][13] ^= 1;
        fr[0][17] ^= 1;
        fr[0][21] ^= 1;
        fr[1][2] ^= 1;
        fr[1][9] ^= 1;
        fr[1][16] ^= 1;
    }
}

struct run {
    float pcm[MAX_FRAMES][160];
    short pcm16[MAX_FRAMES][160];
    mbe_parms state[MAX_FRAMES][3];
    unsigned flags[MAX_FRAMES];
    int ret[MAX_FRAMES];
};

/* One frame through the library in `mode`; a hard frame (`hard`) through the
 * hard one-call path, its `short` entry point in the `short` modes. */
static int
play_frame(enum codec codec, enum mode mode, int hard, const char fr[4][24], mbe_parms s[3], float pcm[160],
           short pcm16[160], mbe_process_result* r) {
    mbe_soft_bit soft[4][24];
    char d[49];
    set_frame(soft, fr, 255u);
    const mbe_soft_bit(*sf)[24] = (const mbe_soft_bit(*)[24])soft;
    const int dstar = codec == DSTAR;
    if (hard && (mode == SOFT_ONE_S || mode == SOFT_STAGED_S)) {
        return dstar ? mbe_processAmbe3600x2400Frame(pcm16, r, fr, d, &s[0], &s[1], &s[2])
                     : mbe_processAmbe3600x2450Frame(pcm16, r, fr, d, &s[0], &s[1], &s[2]);
    }
    if (hard) {
        mode = HARD_ONE_F;
    }
    switch (mode) {
        case SOFT_ONE_F:
            return dstar ? mbe_processAmbe3600x2400SoftFramef(pcm, r, sf, d, &s[0], &s[1], &s[2])
                         : mbe_processAmbe3600x2450SoftFramef(pcm, r, sf, d, &s[0], &s[1], &s[2]);
        case SOFT_ONE_S:
            return dstar ? mbe_processAmbe3600x2400SoftFrame(pcm16, r, sf, d, &s[0], &s[1], &s[2])
                         : mbe_processAmbe3600x2450SoftFrame(pcm16, r, sf, d, &s[0], &s[1], &s[2]);
        case SOFT_STAGED_F:
        case SOFT_STAGED_S: {
            const int ret =
                dstar ? mbe_decodeAmbe3600x2400SoftFrame(sf, d, r) : mbe_decodeAmbe3600x2450SoftFrame(sf, d, r);
            assert(ret >= 0);
            (void)ret;
            if (mode == SOFT_STAGED_F) {
                return dstar ? mbe_processAmbe2400Dataf(pcm, r, d, &s[0], &s[1], &s[2])
                             : mbe_processAmbe2450Dataf(pcm, r, d, &s[0], &s[1], &s[2]);
            }
            return dstar ? mbe_processAmbe2400Data(pcm16, r, d, &s[0], &s[1], &s[2])
                         : mbe_processAmbe2450Data(pcm16, r, d, &s[0], &s[1], &s[2]);
        }
        default:
            return dstar ? mbe_processAmbe3600x2400Framef(pcm, r, fr, d, &s[0], &s[1], &s[2])
                         : mbe_processAmbe3600x2450Framef(pcm, r, fr, d, &s[0], &s[1], &s[2]);
    }
}

/* A stream of `n` frames, the bits of frame f in bits[f], lost[f] marking a
 * damaged frame; hard[f] (or every frame in HARD_ONE_F) received as a hard
 * frame, the others in `mode`. */
static void
run_stream(enum codec codec, enum mode mode, const char bits[][49], const int* lost, const int* hard, int n,
           struct run* out) {
    mbe_parms s[3];
    mbe_setThreadRngSeed(1u);
    mbe_initMbeParms(&s[0], &s[1], &s[2]);
    for (int f = 0; f < n; ++f) {
        char fr[4][24];
        const int as_hard = mode == HARD_ONE_F || (hard && hard[f]);
        received_frame(codec, bits[f], lost[f], as_hard, fr);
        mbe_process_result r;
        mbe_initProcessResult(&r);
        memset(out->pcm[f], 0, sizeof(out->pcm[f]));
        memset(out->pcm16[f], 0, sizeof(out->pcm16[f]));
        out->ret[f] = play_frame(codec, mode, as_hard, (const char (*)[24])fr, s, out->pcm[f], out->pcm16[f], &r);
        assert(out->ret[f] >= 0);
        out->flags[f] = r.flags;
        memcpy(out->state[f], s, sizeof(s));
        if (!as_hard && lost[f]) {
            assert((r.flags & (MBE_PROCESS_FLAG_SOFT_REJECTED | MBE_PROCESS_FLAG_SOFT_INPUT))
                   == (MBE_PROCESS_FLAG_SOFT_REJECTED | MBE_PROCESS_FLAG_SOFT_INPUT));
            assert((r.flags & MBE_PROCESS_FLAG_C0_UNCORRECTABLE) == 0u);
        }
    }
}

/* Every mode's run of the stream equals the all-hard run, sample for sample
 * (the `short` modes the float samples rounded to nearest), state for state
 * and status for status; the hard run is returned in `twin`. */
static void
check_stream(enum codec codec, const char bits[][49], const int* lost, const int* hard, int n, struct run* twin) {
    static struct run run;
    run_stream(codec, HARD_ONE_F, bits, lost, NULL, n, twin);
    for (int mode = 0; mode < HARD_ONE_F; ++mode) {
        run_stream(codec, (enum mode)mode, bits, lost, hard, n, &run);
        for (int f = 0; f < n; ++f) {
            const int shorts = mode == SOFT_ONE_S || mode == SOFT_STAGED_S;
            if (shorts) {
                short want[160];
                mbe_floattoshort_nearest(twin->pcm[f], want);
                assert(memcmp(want, run.pcm16[f], sizeof(want)) == 0);
            } else {
                assert(same_floats(twin->pcm[f], run.pcm[f], 160));
            }
            for (int i = 0; i < 3; ++i) {
                assert(same_state(&twin->state[f][i], &run.state[f][i]));
            }
            assert((twin->flags[f] & STATUS_FLAGS) == (run.flags[f] & STATUS_FLAGS));
            assert(twin->ret[f] == run.ret[f]);
        }
    }
}

/* The status a lost frame of `kind` plays with: D-STAR ERASURE | REPEAT, with
 * TONE where b0 is 126 or more; rate 33 REPEAT alone, whatever its bits read
 * as. */
static unsigned
lost_status(enum codec codec, enum kind kind) {
    if (codec == RATE33) {
        return MBE_PROCESS_FLAG_REPEAT;
    }
    const int b0_126 = kind == K_TONE || kind == K_DUAL || kind == K_B127;
    return MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_REPEAT | (b0_126 ? MBE_PROCESS_FLAG_TONE : 0u);
}

static void
test_lost_frame_status(void) {
    static const enum kind k_kinds[] = {K_VOICE, K_TONE, K_DUAL, K_SILENCE, K_ERASURE, K_B127};
    static struct run twin;
    for (int codec = 0; codec < 2; ++codec) {
        for (size_t k = 0; k < sizeof(k_kinds) / sizeof(k_kinds[0]); ++k) {
            char bits[5][49];
            const int lost[5] = {0, 0, 1, 0, 0};
            for (int f = 0; f < 5; ++f) {
                kind_bits((enum codec)codec, f == 2 ? k_kinds[k] : K_VOICE, (uint32_t)f, bits[f]);
            }
            check_stream((enum codec)codec, (const char (*)[49])bits, lost, NULL, 5, &twin);
            assert((twin.flags[2] & STATUS_FLAGS) == lost_status((enum codec)codec, k_kinds[k]));
            assert((twin.flags[3] & STATUS_FLAGS) == 0u);
        }
        /* Four lost frames in a row: the 4th mutes; the voice frame after
         * them plays. */
        char bits[7][49];
        const int lost[7] = {0, 0, 1, 1, 1, 1, 0};
        for (int f = 0; f < 7; ++f) {
            kind_bits((enum codec)codec, K_VOICE, (uint32_t)f, bits[f]);
        }
        check_stream((enum codec)codec, (const char (*)[49])bits, lost, NULL, 7, &twin);
        for (int f = 2; f < 6; ++f) {
            assert((twin.flags[f] & MBE_PROCESS_FLAG_REPEAT) != 0u);
            assert(((twin.flags[f] & MBE_PROCESS_FLAG_MUTE) != 0u) == (f == 5));
        }
        assert((twin.flags[6] & STATUS_FLAGS) == 0u);
    }
}

/* A held single tone and a held dual tone, then a lost frame: D-STAR plays a
 * single tone's tail and then silence and goes on with a dual tone; rate 33
 * repeats the tone. */
static void
test_lost_frame_after_tone(void) {
    static struct run twin;
    for (int codec = 0; codec < 2; ++codec) {
        for (int dual = 0; dual < 2; ++dual) {
            char bits[6][49];
            const int lost[6] = {0, 0, 0, 1, 0, 0};
            for (int f = 0; f < 6; ++f) {
                const enum kind kind = (f == 1 || f == 2) ? (dual ? K_DUAL : K_TONE) : K_VOICE;
                kind_bits((enum codec)codec, kind, (uint32_t)f, bits[f]);
            }
            check_stream((enum codec)codec, (const char (*)[49])bits, lost, NULL, 6, &twin);
            assert((twin.flags[3] & MBE_PROCESS_FLAG_REPEAT) != 0u);
            if (!tones_played()) {
                continue;
            }
            const double tone = energy(twin.pcm[2], 0, 160);
            assert(tone > 0.0);
            if (codec == DSTAR && !dual) {
                assert(energy(twin.pcm[3], 80, 160) <= 0.0);
            } else {
                assert(energy(twin.pcm[3], 0, 160) > 0.25 * tone);
            }
        }
    }
}

/* A lost frame's result as the data functions see it: the verdict's flag
 * alone, or with any of SOFT_INPUT, C0_VALID and C0_UNCORRECTABLE, or with
 * only a total count; each plays as a lost frame, alike. Without a lost
 * frame's flag the same counts play. */
static void
test_lost_frame_contexts(void) {
    for (int codec = 0; codec < 2; ++codec) {
        const int dstar = codec == DSTAR;
        char bits[4][49];
        for (int f = 0; f < 4; ++f) {
            kind_bits((enum codec)codec, K_VOICE, (uint32_t)f, bits[f]);
        }
        float first[4][160];
        mbe_parms first_state[3];
        for (int variant = 0; variant <= 10; ++variant) {
            for (int shorts = 0; shorts < 2; ++shorts) {
                mbe_parms s[3];
                mbe_setThreadRngSeed(1u);
                mbe_initMbeParms(&s[0], &s[1], &s[2]);
                float pcm[4][160];
                for (int f = 0; f < 4; ++f) {
                    mbe_process_result r;
                    mbe_initProcessResult(&r);
                    r.flags = MBE_PROCESS_FLAG_C0_VALID;
                    if (f == 2) {
                        r.c0_errors = 1;
                        r.protected_errors = 1;
                        r.total_errors = 2;
                        if (variant < 8) {
                            r.flags = MBE_PROCESS_FLAG_SOFT_REJECTED
                                      | ((variant & 1) ? MBE_PROCESS_FLAG_SOFT_INPUT : 0u)
                                      | ((variant & 2) ? MBE_PROCESS_FLAG_C0_VALID : 0u)
                                      | ((variant & 4) ? MBE_PROCESS_FLAG_C0_UNCORRECTABLE : 0u);
                        } else if (variant == 8) {
                            r.c0_errors = 0;
                            r.protected_errors = 0;
                            r.flags = MBE_PROCESS_FLAG_SOFT_REJECTED;
                        } else if (variant == 9) {
                            r.flags = MBE_PROCESS_FLAG_C0_VALID | MBE_PROCESS_FLAG_SOFT_INPUT;
                        } else {
                            r.c0_errors = 0;
                            r.protected_errors = 0;
                            r.flags = 0u;
                        }
                    }
                    int ret;
                    if (shorts) {
                        short out[160];
                        ret = dstar ? mbe_processAmbe2400Data(out, &r, bits[f], &s[0], &s[1], &s[2])
                                    : mbe_processAmbe2450Data(out, &r, bits[f], &s[0], &s[1], &s[2]);
                        short want[160];
                        mbe_floattoshort_nearest(first[f], want);
                        assert(variant >= 9 || memcmp(out, want, sizeof(want)) == 0);
                    } else {
                        ret = dstar ? mbe_processAmbe2400Dataf(pcm[f], &r, bits[f], &s[0], &s[1], &s[2])
                                    : mbe_processAmbe2450Dataf(pcm[f], &r, bits[f], &s[0], &s[1], &s[2]);
                    }
                    assert(ret == (f == 2 ? 2 : 0));
                    if (f == 2) {
                        const unsigned want = variant >= 9 ? 0u : lost_status((enum codec)codec, K_VOICE);
                        assert((r.flags & STATUS_FLAGS) == want);
                        assert(((r.flags & MBE_PROCESS_FLAG_SOFT_REJECTED) != 0u) == (variant < 9));
                    }
                }
                if (shorts) {
                    continue;
                }
                if (variant == 0) {
                    memcpy(first, pcm, sizeof(first));
                    memcpy(first_state, s, sizeof(s));
                } else if (variant < 9) {
                    for (int f = 0; f < 4; ++f) {
                        assert(same_floats(first[f], pcm[f], 160));
                    }
                    for (int i = 0; i < 3; ++i) {
                        assert(same_state(&first_state[i], &s[i]));
                    }
                } else {
                    assert(!same_floats(first[2], pcm[2], 160));
                }
            }
        }
        /* D-STAR: the same as the hard decoder's C0_UNCORRECTABLE alone. */
        if (dstar) {
            mbe_parms s[3];
            mbe_setThreadRngSeed(1u);
            mbe_initMbeParms(&s[0], &s[1], &s[2]);
            for (int f = 0; f < 4; ++f) {
                mbe_process_result r;
                float pcm[160];
                mbe_initProcessResult(&r);
                r.flags = MBE_PROCESS_FLAG_C0_VALID | (f == 2 ? MBE_PROCESS_FLAG_C0_UNCORRECTABLE : 0u);
                r.c0_errors = f == 2 ? 1 : 0;
                r.protected_errors = f == 2 ? 1 : 0;
                r.total_errors = f == 2 ? 2 : 0;
                const int ret = mbe_processAmbe2400Dataf(pcm, &r, bits[f], &s[0], &s[1], &s[2]);
                assert(ret >= 0);
                (void)ret;
                assert(same_floats(first[f], pcm, 160));
            }
            for (int i = 0; i < 3; ++i) {
                assert(same_state(&first_state[i], &s[i]));
            }
        }
    }
}

/* The staged soft decoder with no result decodes the frame and cannot report
 * the verdict. */
static void
test_null_result(void) {
    for (int codec = 0; codec < 2; ++codec) {
        char sent[49], fr[4][24], with[49], without[49];
        kind_bits((enum codec)codec, K_VOICE, 7u, sent);
        received_frame((enum codec)codec, sent, 1, 0, fr);
        mbe_soft_bit soft[4][24];
        set_frame(soft, (const char (*)[24])fr, 255u);
        mbe_process_result r;
        decode_soft((enum codec)codec, soft, with, &r);
        assert((r.flags & MBE_PROCESS_FLAG_SOFT_REJECTED) != 0u);
        memset(without, 2, sizeof(without));
        const int ret = codec == DSTAR
                            ? mbe_decodeAmbe3600x2400SoftFrame((const mbe_soft_bit(*)[24])soft, without, NULL)
                            : mbe_decodeAmbe3600x2450SoftFrame((const mbe_soft_bit(*)[24])soft, without, NULL);
        assert(ret == r.total_errors);
        assert(memcmp(with, without, sizeof(with)) == 0);
    }
}

/* The IMBE 4400 data functions, P25's and ProVoice's, accept the flag and
 * ignore it; mbe_formatProcessResult() does not print it. */
static void
test_imbe_and_format_ignore_the_flag(void) {
    for (int provoice = 0; provoice < 2; ++provoice) {
        for (int shorts = 0; shorts < 2; ++shorts) {
            float pcm[2][6][160];
            short pcm16[2][6][160];
            mbe_parms s[2][3];
            unsigned flags[2][6];
            for (int with = 0; with < 2; ++with) {
                uint32_t saved = rng_state;
                mbe_setThreadRngSeed(1u);
                mbe_initMbeParms(&s[with][0], &s[with][1], &s[with][2]);
                for (int f = 0; f < 6; ++f) {
                    char d[88];
                    for (int i = 0; i < 88; ++i) {
                        d[i] = (char)(next_random() & 1u);
                    }
                    mbe_process_result r;
                    mbe_initProcessResult(&r);
                    r.flags = MBE_PROCESS_FLAG_C0_VALID | (provoice ? MBE_PROCESS_FLAG_PROVOICE : 0u)
                              | ((with && (f & 1)) ? MBE_PROCESS_FLAG_SOFT_REJECTED : 0u);
                    r.c0_errors = f & 1;
                    r.total_errors = f & 1;
                    const int ret =
                        shorts ? mbe_processImbe4400Data(pcm16[with][f], &r, d, &s[with][0], &s[with][1], &s[with][2])
                               : mbe_processImbe4400Dataf(pcm[with][f], &r, d, &s[with][0], &s[with][1], &s[with][2]);
                    assert(ret == (f & 1));
                    flags[with][f] = r.flags & STATUS_FLAGS;
                }
                if (!with) {
                    rng_state = saved;
                }
            }
            for (int f = 0; f < 6; ++f) {
                assert(flags[0][f] == flags[1][f]);
                if (shorts) {
                    assert(memcmp(pcm16[0][f], pcm16[1][f], sizeof(pcm16[0][f])) == 0);
                } else {
                    assert(same_floats(pcm[0][f], pcm[1][f], 160));
                }
            }
            for (int i = 0; i < 3; ++i) {
                assert(same_state(&s[0][i], &s[1][i]));
            }
        }
    }
    mbe_process_result r;
    mbe_initProcessResult(&r);
    r.total_errors = 3;
    r.flags = MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_TONE | MBE_PROCESS_FLAG_REPEAT | MBE_PROCESS_FLAG_MUTE;
    char without[64], with[64];
    mbe_formatProcessResult(without, sizeof(without), &r);
    r.flags |= MBE_PROCESS_FLAG_SOFT_REJECTED;
    mbe_formatProcessResult(with, sizeof(with), &r);
    assert(strcmp(without, with) == 0 && strcmp(with, "===ETRM") == 0);
}

/* ---- Streams (#253) ---- */

/* Hard and soft frames in turn, lost ones among them, play as the all-hard
 * stream; a change from soft to hard input inside a mute and back keeps the
 * mute, and the stream recovers. */
static void
test_mixed_streams(void) {
    static struct run twin;
    for (int codec = 0; codec < 2; ++codec) {
        char bits[12][49];
        for (int f = 0; f < 12; ++f) {
            kind_bits((enum codec)codec, K_VOICE, (uint32_t)f, bits[f]);
        }
        const int lost[12] = {0, 0, 0, 1, 1, 0, 0, 0, 1, 0, 0, 0};
        const int turn[12] = {0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1};
        check_stream((enum codec)codec, (const char (*)[49])bits, lost, turn, 12, &twin);
        assert((twin.flags[3] & MBE_PROCESS_FLAG_REPEAT) && (twin.flags[4] & MBE_PROCESS_FLAG_REPEAT));
        assert((twin.flags[5] & STATUS_FLAGS) == 0u && twin.state[5][0].repeatCount == 0);

        /* Six lost frames: soft, soft, soft, hard (the 4th, muted), hard,
         * soft; then a hard and a soft voice frame, which play. */
        const int muted[10] = {0, 0, 1, 1, 1, 1, 1, 1, 0, 0};
        const int as_hard[10] = {0, 0, 0, 0, 0, 1, 1, 0, 1, 0};
        check_stream((enum codec)codec, (const char (*)[49])bits, muted, as_hard, 10, &twin);
        for (int f = 2; f < 8; ++f) {
            assert(((twin.flags[f] & MBE_PROCESS_FLAG_MUTE) != 0u) == (f >= 5));
        }
        assert((twin.flags[8] & STATUS_FLAGS) == 0u && (twin.flags[9] & STATUS_FLAGS) == 0u);
    }
}

/* A soft D-STAR stream with three full-confidence corrections in C0 and two in
 * C1 a frame (2 * 3 + 2, not above 8) never repeats and never mutes. */
static void
test_dstar_corrections_never_mute(void) {
    mbe_parms s[3];
    mbe_setThreadRngSeed(1u);
    mbe_initMbeParms(&s[0], &s[1], &s[2]);
    for (int f = 0; f < 400; ++f) {
        char bits[49], fr[4][24], d[49];
        kind_bits(DSTAR, K_VOICE, (uint32_t)f, bits);
        const int ret = mbe_encodeAmbe3600x2400Frame(bits, fr);
        assert(ret == 0);
        (void)ret;
        fr[0][(f % 7) + 1] ^= 1;
        fr[0][(f % 5) + 10] ^= 1;
        fr[0][(f % 3) + 18] ^= 1;
        fr[1][f % 11] ^= 1;
        fr[1][(f % 9) + 12] ^= 1;
        mbe_soft_bit soft[4][24];
        set_frame(soft, (const char (*)[24])fr, 255u);
        mbe_process_result r;
        float pcm[160];
        mbe_initProcessResult(&r);
        const int got =
            mbe_processAmbe3600x2400SoftFramef(pcm, &r, (const mbe_soft_bit(*)[24])soft, d, &s[0], &s[1], &s[2]);
        assert(got == 5 && r.c0_errors == 3 && r.protected_errors == 2);
        assert((r.flags & (MBE_PROCESS_FLAG_SOFT_REJECTED | MBE_PROCESS_FLAG_REPEAT | MBE_PROCESS_FLAG_MUTE)) == 0u);
    }
}

/* ---- Known limits of the verdict (#253) ---- */

/* The (23,12) code word nearest each syndrome's coset leader: the error
 * pattern of weight 0 to 3 (bit i = cell i + 1) with that syndrome, the
 * remainder of a 23-bit pattern by 0xC75. The code is perfect: every one of
 * the 2,048 syndromes has exactly one. */
static uint32_t coset_leader[2048];

static uint32_t
syndrome23(uint32_t x) {
    for (int b = 22; b >= 11; --b) {
        if ((x >> b) & 1u) {
            x ^= 0xC75u << (b - 11);
        }
    }
    return x;
}

static void
add_coset_leader(uint32_t e, uint8_t seen[2048], unsigned* count) {
    const uint32_t s = syndrome23(e);
    assert(!seen[s]);
    seen[s] = 1u;
    coset_leader[s] = e;
    ++*count;
}

static void
init_coset_leaders(void) {
    uint8_t seen[2048];
    unsigned count = 0;
    memset(seen, 0, sizeof(seen));
    add_coset_leader(0u, seen, &count);
    for (int a = 0; a < 23; ++a) {
        add_coset_leader(1u << a, seen, &count);
        for (int b = a + 1; b < 23; ++b) {
            add_coset_leader((1u << a) | (1u << b), seen, &count);
            for (int c = b + 1; c < 23; ++c) {
                add_coset_leader((1u << a) | (1u << b) | (1u << c), seen, &count);
            }
        }
    }
    assert(count == 2048u);
}

/* The hard decision on a 24-cell word: the code word within three cells of
 * cells 1 to 23, by its syndrome. */
static uint32_t
hard_word(uint32_t received) {
    const uint32_t x = (received >> 1) & 0x7fffffu;
    return ref_words[((x ^ coset_leader[syndrome23(x)]) >> 11) & 0xfffu];
}

/* The reference decode of a frame whose cells all carry one reliability: each
 * word's least cost is its least distance, which the hard decision reaches
 * (any other word is at least as far: the code's distance is 8, 7 over cells
 * 1 to 23), and the reference search takes the hard decision on a tie. So
 * each word decodes to its hard decision, C1 under the sequence of C0's. */
static void
equal_reliability_frame(mbe_soft_bit fr[4][24], enum codec codec, struct ref_frame* r) {
    mbe_soft_bit c1[CELLS];
    r->word[0] = hard_word(received_word(fr[0]));
    get_c1(fr, data_of(r->word[0]), codec, c1);
    r->word[1] = hard_word(received_word(c1));
}

/* An encoded frame (C0 data d0, C1 data d1) at reliability `rel` everywhere,
 * with C0's cells `flip` flipped. */
static void
flipped_c0_frame(enum codec codec, uint32_t d0, uint32_t d1, uint32_t flip, uint8_t rel, mbe_soft_bit fr[4][24]) {
    struct frame_case fc;
    case_init(&fc, rel);
    fc.flip[0] = flip;
    case_frame(codec, &fc, d0, d1, fr);
}

/*
 * Four flipped C0 cells at full reliability and one kept C0 cell a step lower
 * (254): the four flips put the received word at distance four from the word
 * sent and from every word sent ^ c, c a weight-8 code word through the four
 * cells; exactly one such c also holds the weaker cell (five cells lie in one
 * weight-8 word of the extended Golay code), and its word costs one step less
 * than the word sent. The tie among the words at distance four is broken by
 * the one weaker cell: C0 decodes to that wrong word, C1 descrambles with its
 * sequence, changes, and the frame is lost.
 */
static void
test_verdict_weaker_cell_breaks_tie(void) {
    static const uint32_t k_data[] = {0x123u, 0x000u, 0x5a5u, 0xfedu};
    for (int codec = 0; codec < 2; ++codec) {
        for (size_t d = 0; d < sizeof(k_data) / sizeof(k_data[0]); ++d) {
            mbe_soft_bit fr[4][24];
            flipped_c0_frame((enum codec)codec, k_data[d], 0x456u, cell_mask(k_c0_four, 4), 255u, fr);
            fr[0][7].reliability = 254u;
            struct ref_frame r;
            reference_frame(fr, (enum codec)codec, &r);
            const uint32_t step = r.word[0] ^ ref_words[k_data[d]];
            assert(ones(step) == 8u && (step & cell_mask(k_c0_four, 4)) == cell_mask(k_c0_four, 4));
            assert(((step >> 7) & 1u) != 0u);
            assert(data_of(r.word[1]) != 0x456u);
            const struct verdict v = check_frame_against_reference((enum codec)codec, fr);
            assert(v.k[0] == 4 && v.k[1] > 0 && v.lost);
        }
    }
}

/* The data values of the weight-8 code words with the parity cell (253), and
 * C1's scrambling sequence of every C0 data value as a mask over C1's 24
 * cells (bit c = cell c: cell c of 1 to 23 under pr[24 - c], cell 0 under
 * pr[24]), from the test's own code and recurrence. */
static uint32_t octad_data[253];
static uint32_t sequence_masks[WORDS];

static void
init_neighbour_tables(void) {
    int n = 0;
    for (uint32_t d = 1; d < WORDS; ++d) {
        if (ones(ref_words[d]) == 8u && (ref_words[d] & 1u) != 0u) {
            assert(n < 253);
            octad_data[n++] = d;
        }
    }
    assert(n == 253);
    for (uint32_t d = 0; d < WORDS; ++d) {
        uint8_t pr[25];
        ref_sequence(d, pr);
        uint32_t m = (uint32_t)pr[24];
        for (int c = 1; c < CELLS; ++c) {
            m |= (uint32_t)pr[24 - c] << c;
        }
        sequence_masks[d] = m;
    }
}

/* Whether `x` (24 cells) is a word of C1's code: the extended code for
 * D-STAR, the (23,12) code on cells 1 to 23 for rate 33. */
static int
is_c1_word(enum codec codec, uint32_t x) {
    const uint32_t x23 = (x >> 1) & 0x7fffffu;
    if (syndrome23(x23) != 0u) {
        return 0;
    }
    return codec == RATE33 || ref_words[(x23 >> 11) & 0xfffu] == x;
}

/* The C0 data differences x through which four flipped C0 cells leave C1
 * clean for C0 data d0: x is the data of a weight-8 word with the parity cell
 * (four of its seven other cells flipped make d0 ^ x the hard decision), and
 * the sequence of d0 ^ x differs from d0's by a word of C1's code, so C1 reads
 * as that word's data XOR the data sent. Returns how many (the first 4 kept in
 * `x`). */
static int
clean_neighbours(enum codec codec, uint32_t d0, uint32_t x[4]) {
    int n = 0;
    for (int i = 0; i < 253; ++i) {
        if (is_c1_word(codec, sequence_masks[d0] ^ sequence_masks[d0 ^ octad_data[i]])) {
            if (n < 4) {
                x[n] = octad_data[i];
            }
            ++n;
        }
    }
    return n;
}

/* C1's data as decoded when C0 data d0 ^ x is taken for the d0 sent and C1
 * carries data d1: d1 XOR the data of the sequence difference's code word. */
static uint32_t
neighbour_c1_data(uint32_t d0, uint32_t x, uint32_t d1) {
    return d1 ^ (((sequence_masks[d0] ^ sequence_masks[d0 ^ x]) >> 12) & 0xfffu);
}

static double
peak_of(const float* pcm, int from, int to) {
    double peak = 0.0;
    for (int n = from; n < to; ++n) {
        const double a = pcm[n] < 0.0f ? -(double)pcm[n] : (double)pcm[n];
        peak = a > peak ? a : peak;
    }
    return peak;
}

/* The largest difference between two frames' samples over [from, to). */
static double
max_difference(const float* a, const float* b, int from, int to) {
    double most = 0.0;
    for (int n = from; n < to; ++n) {
        const double d = (double)a[n] - (double)b[n];
        const double m = d < 0.0 ? -d : d;
        most = m > most ? m : most;
    }
    return most;
}

/* The largest log2 amplitude difference between two models of one harmonic count. */
static double
max_log2_difference(const mbe_parms* a, const mbe_parms* b) {
    double most = 0.0;
    for (int l = 1; l <= a->L; ++l) {
        const double d = (double)a->log2Ml[l] - (double)b->log2Ml[l];
        const double m = d < 0.0 ? -d : d;
        most = m > most ? m : most;
    }
    return most;
}

#define FALSE_TONE_FRAMES 10

/*
 * Part of the known limit below (test_verdict_complement_limit()): the wrong
 * C0 word trusted is not always a wrong pitch and voicing word. D-STAR
 * parameter bits with C0 data 0x7c0 and C1 data 0, the rest 0 (b0 62, a quiet
 * voice frame), encoded with mbe_encodeAmbe3600x2400Frame(), C0 cells 2, 4, 5
 * and 6 flipped (four of the seven cells, outside the parity cell, of the
 * weight-8 word through the top data bit), every cell at 255. The soft decoder
 * takes C0 data 0xfc0 (the top data bit flipped) with C1's data inverted
 * (0xfff), four changed C0 cells and C1 clean, and does not flag it; b0's six
 * top bits are set and the frame plays as a tone at the output's full scale,
 * where the clean frame peaks at 30. The received cells are as consistent with
 * a tone frame (C0 data 0xfc0, C1 data 0xfff) damaged in the word's four other
 * cells (0, 10, 11 and 23), so no exact rule can keep both readings. With hard
 * decisions the frame plays as lost (C0's four errors are detected), as it did
 * with soft decisions before the verdict of #253.
 *
 * In the stream around it, compared with the same stream with the clean frame
 * in its place (figures from the Debug build): the next voice frame carries the tone's fading tail over its
 * first 80 samples (4,505 away from the clean stream's frame, which peaks at
 * 79), and differs by at most 139 over its last 80. The streams do not meet
 * again: the tone commits no voice model, so the next frames predict their
 * amplitudes from the last voice frame before it where the clean stream
 * predicts from the clean frame. The log2 amplitude difference of the history
 * (3.80 at the next frame) shrinks by a fifth a frame (0.99 six frames on),
 * the pitch and harmonic counts stay the same, and the samples keep differing
 * by tens to under two hundred, at the clean stream's levels. A build without
 * tones (NOTONES) flags the frame as a tone and plays no tone: the frame peaks
 * at 30, as the clean one, and the next frame carries no tail.
 */
static void
test_verdict_false_tone(void) {
    char sent[49], voice[FALSE_TONE_FRAMES][49];
    memset(sent, 0, sizeof(sent));
    for (int i = 0; i < 12; ++i) {
        sent[i] = (char)((0x7c0u >> (11 - i)) & 1u);
    }
    for (int f = 0; f < FALSE_TONE_FRAMES; ++f) {
        kind_bits(DSTAR, K_VOICE, (uint32_t)f, voice[f]);
    }
    const uint32_t flipped = (1u << 2) | (1u << 4) | (1u << 5) | (1u << 6);
    assert((ref_words[0x800u] & flipped) == flipped && (ref_words[0x800u] & ~flipped) == 0x800c01u);

    /* The damaged frame alone: the soft decoder trusts the neighbour, the hard
     * decoder finds C0 uncorrectable. */
    char fr[4][24], d[49];
    const int encoded = mbe_encodeAmbe3600x2400Frame(sent, fr);
    assert(encoded == 0);
    (void)encoded;
    for (int c = 0; c < CELLS; ++c) {
        fr[0][c] = (char)(fr[0][c] ^ (char)((flipped >> c) & 1u));
    }
    mbe_soft_bit soft[4][24];
    set_frame(soft, (const char (*)[24])fr, 255u);
    mbe_process_result r;
    decode_soft(DSTAR, soft, d, &r);
    assert(r.flags == (MBE_PROCESS_FLAG_SOFT_INPUT | MBE_PROCESS_FLAG_C0_VALID));
    assert(bits_value(d, 12) == 0xfc0u && bits_value(d + 12, 12) == 0xfffu && r.c0_errors == 4
           && r.protected_errors == 0);
    assert(bits_value(d, 6) == 0x3fu && d[48] == 0); /* b0 126 */
    {
        mbe_parms c, p, e;
        float pcm[160];
        mbe_initMbeParms(&c, &p, &e);
        const int ret = mbe_processAmbe3600x2400Framef(pcm, &r, (const char (*)[24])fr, d, &c, &p, &e);
        assert(ret == 4);
        (void)ret;
        assert((r.flags & (MBE_PROCESS_FLAG_C0_UNCORRECTABLE | MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_REPEAT))
               == (MBE_PROCESS_FLAG_C0_UNCORRECTABLE | MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_REPEAT));
    }

    /* The stream V0 V1 X V2 ... with X damaged or clean, all through the soft
     * one-call path at 255. */
    static float pcm[2][FALSE_TONE_FRAMES][160];
    static mbe_parms states[2][FALSE_TONE_FRAMES][3];
    unsigned flags[2][FALSE_TONE_FRAMES];
    for (int damaged = 0; damaged < 2; ++damaged) {
        mbe_parms s[3];
        mbe_setThreadRngSeed(1u);
        mbe_initMbeParms(&s[0], &s[1], &s[2]);
        for (int f = 0; f < FALSE_TONE_FRAMES; ++f) {
            const int ret = mbe_encodeAmbe3600x2400Frame(f == 2 ? sent : voice[f], fr);
            assert(ret == 0);
            (void)ret;
            for (int c = 0; c < CELLS && f == 2 && damaged; ++c) {
                fr[0][c] = (char)(fr[0][c] ^ (char)((flipped >> c) & 1u));
            }
            set_frame(soft, (const char (*)[24])fr, 255u);
            mbe_initProcessResult(&r);
            const int got = mbe_processAmbe3600x2400SoftFramef(pcm[damaged][f], &r, (const mbe_soft_bit(*)[24])soft, d,
                                                               &s[0], &s[1], &s[2]);
            assert(got >= 0);
            (void)got;
            flags[damaged][f] = r.flags;
            memcpy(states[damaged][f], s, sizeof(s));
        }
    }
    const unsigned voiced = MBE_PROCESS_FLAG_SOFT_INPUT | MBE_PROCESS_FLAG_C0_VALID;
    for (int f = 0; f < FALSE_TONE_FRAMES; ++f) {
        assert(flags[0][f] == voiced);
        assert(flags[1][f] == (f == 2 ? (voiced | MBE_PROCESS_FLAG_TONE) : voiced));
        assert(f > 1 || (same_floats(pcm[0][f], pcm[1][f], 160) && same_state(&states[0][f][1], &states[1][f][1])));
    }
    const double clean_peak = peak_of(pcm[0][2], 0, 160), tone_peak = peak_of(pcm[1][2], 0, 160);
    const double tail = max_difference(pcm[1][3], pcm[0][3], 0, 80),
                 rest = max_difference(pcm[1][3], pcm[0][3], 80, 160);
    printf("false tone: the clean frame peaks at %.2f, the tone at %.2f; the next frame differs by %.2f over its "
           "first 80 samples, %.2f over its last 80\n",
           clean_peak, tone_peak, tail, rest);
    /* Bounds with room for the optimized builds' arithmetic, which moves the
     * quiet frames' samples by some tens. */
    assert(clean_peak < 100.0 && peak_of(pcm[0][3], 0, 160) < 200.0);
    if (tones_played()) {
        assert(tone_peak > 4600.0 && tail > 4000.0 && rest < 300.0);
    } else {
        assert(tone_peak < 100.0 && tail < 300.0 && rest < 300.0);
    }
    /* After it the two streams keep differing: the same pitch and harmonic
     * count, a history predicted from another frame, its difference shrinking. */
    double last = 1e9;
    for (int f = 3; f < FALSE_TONE_FRAMES; ++f) {
        const double gap = max_log2_difference(&states[0][f][1], &states[1][f][1]);
        assert(states[0][f][1].L == states[1][f][1].L && same_floats(&states[0][f][1].w0, &states[1][f][1].w0, 1));
        assert(gap > 0.5 && gap < last && gap < 4.0);
        assert(!same_floats(pcm[0][f], pcm[1][f], 160) && (f == 3 || peak_of(pcm[1][f], 0, 160) < 400.0));
        last = gap;
    }
}

/*
 * A known limit of the verdict (docs/dvsi-parity.md, "December 2026: damaged
 * frames with soft decisions"). Four changed C0 cells (2 * 4 + 0, not above 8)
 * are trusted when C1 reads as a clean code word, and C1 can read clean under
 * a wrong C0 word. Two C0 data values that differ in the top data bit (0x800)
 * seed C1's scrambling sequence with values 0x8000 apart, and each step of the
 * recurrence keeps them 0x8000 apart (173 is odd), so the two sequences are
 * each other's complement in every bit; and the complement of a Golay code
 * word is a code word (the all-ones word is in the code, over 23 cells and
 * over 24). A C0 word miscorrected to its neighbour through the top data bit
 * therefore leaves C1 clean, its twelve data bits inverted, and C1 cannot veto
 * it. Other neighbours do the same where their sequence differs from the sent
 * word's by a code word of C1's code. Each such neighbour is the hard decision
 * for 35 patterns of four flipped C0 cells (four of the seven cells of a
 * weight-8 word with the parity cell, outside it).
 *
 * Over every C0 data value (clean_neighbours(), the test's own code and
 * recurrence): D-STAR trusts a wrong C0 word for 35 of the 10,626 four-cell
 * patterns at 3,868 data values, 70 at 220 and 105 at 8 (0x175 among them);
 * rate 33's flag (its 23-cell C1 has no parity cell to veto with) for 35 at
 * 3,614 values, 70 at 448 and 105 at 34 (0x04e among them), though at full
 * reliability its own C0 count of 4 repeats every one. A caller sees such a
 * frame played with a wrong C0 word, at most about one in a hundred of the
 * four-cell patterns of C0 (105 of 10,626 at the worst data values); the
 * wrong word is usually a wrong pitch and voicing word, and for some D-STAR
 * data values a tone or lost-frame class (test_verdict_false_tone()).
 *
 * The pinned data values, the worst of each codec among them: every pattern
 * of four flipped C0 cells, C1 and the rest intact, one reliability everywhere
 * (255, 128), the decoders' bits and flag against the reference. The frame is
 * not flagged exactly when C1's decode changed no cell. Of those, 1,771 (cell
 * 0 and three of cells 1 to 23: the hard decision is the word sent) decode the
 * bits sent, and the rest decode one of the clean neighbours, 35 patterns
 * each, C1's data as the neighbour's sequence makes it. Rate 33 at 255 repeats
 * every one through its own C0 count of 4.
 */
/* The next choice of four of the 24 cells, in increasing order; 0 after the last. */
static int
next_combination4(int idx[4]) {
    int i = 3;
    while (i >= 0 && idx[i] == 24 - 4 + i) {
        --i;
    }
    if (i < 0) {
        return 0;
    }
    ++idx[i];
    for (int j = i + 1; j < 4; ++j) {
        idx[j] = idx[j - 1] + 1;
    }
    return 1;
}

struct complement_counts {
    uint32_t data;
    int wrong[2]; /* unflagged patterns decoded to a wrong C0 word: rate 33, D-STAR */
};

static void
check_complement_patterns(enum codec codec, uint32_t d0, uint8_t rel, int wrong_want) {
    const uint32_t d1 = 0x2c6u;
    uint32_t x[4];
    const int n = clean_neighbours(codec, d0, x);
    assert(n >= 1 && n <= 4);
    int idx[4] = {0, 1, 2, 3}, per[4] = {0, 0, 0, 0}, right = 0, wrong = 0, lost = 0, patterns = 0;
    mbe_parms cur, prev, enh;
    do {
        mbe_soft_bit fr[4][24];
        flipped_c0_frame(codec, d0, d1, (1u << idx[0]) | (1u << idx[1]) | (1u << idx[2]) | (1u << idx[3]), rel, fr);
        struct ref_frame r;
        equal_reliability_frame(fr, codec, &r);
        if ((patterns % 211) == 0) {
            struct ref_frame full;
            reference_frame(fr, codec, &full);
            assert(full.word[0] == r.word[0] && full.word[1] == r.word[1]);
        }
        struct verdict_cells cells;
        struct verdict v;
        reference_cells(fr, codec, &r, &cells);
        reference_rule(&cells, 12, 0, &v);
        char bits[49];
        mbe_process_result result;
        decode_soft(codec, fr, bits, &result);
        const uint32_t c0 = bits_value(bits, 12), c1 = bits_value(bits + 12, 12);
        assert(c0 == data_of(r.word[0]) && c1 == data_of(r.word[1]));
        const int flagged = (result.flags & MBE_PROCESS_FLAG_SOFT_REJECTED) != 0u;
        assert(flagged == v.lost && v.k[0] == 4 && flagged == (v.k[1] > 0));
        if (codec == RATE33 && rel == 255u) {
            float pcm[160];
            mbe_initMbeParms(&cur, &prev, &enh);
            const int ret = mbe_processAmbe2450Dataf(pcm, &result, bits, &cur, &prev, &enh);
            assert(ret == 4 + v.k[1] && result.c0_errors == 4);
            assert((result.flags & MBE_PROCESS_FLAG_REPEAT) != 0u);
        }
        lost += flagged;
        if (!flagged && c0 == d0) {
            assert(c1 == d1 && idx[0] == 0);
            ++right;
        } else if (!flagged) {
            int k = 0;
            while (k < n && c0 != (d0 ^ x[k])) {
                ++k;
            }
            assert(k < n && c1 == neighbour_c1_data(d0, x[k], d1));
            ++per[k];
            ++wrong;
        }
        ++patterns;
    } while (next_combination4(idx));
    printf("codec %d, C0 data %03x, reliability %u: %d lost, %d right, %d to a wrong C0 word (%d neighbours)\n",
           (int)codec, (unsigned)d0, (unsigned)rel, lost, right, wrong, n);
    assert(patterns == 10626 && right == 1771 && wrong == wrong_want && wrong == 35 * n);
    for (int k = 0; k < n; ++k) {
        assert(per[k] == 35);
    }
    assert(lost == patterns - right - wrong);
}

/* How many clean neighbours each C0 data value has, per codec, over all 4,096:
 * the distribution stated above. Also D-STAR's clean neighbours whose b0 has
 * its six top bits set (a tone or lost-frame class): 72, at 70 data values (64
 * of them through the top data bit). */
static void
check_neighbour_distribution(void) {
    int histogram[2][5] = {{0, 0, 0, 0, 0}, {0, 0, 0, 0, 0}}, tone_values = 0, tone_pairs = 0, tone_top = 0;
    for (int codec = 0; codec < 2; ++codec) {
        for (uint32_t d0 = 0; d0 < WORDS; ++d0) {
            uint32_t x[4];
            const int n = clean_neighbours((enum codec)codec, d0, x);
            assert(n >= 1 && n <= 4);
            int top = 0, tone = 0;
            for (int k = 0; k < n; ++k) {
                top |= x[k] == 0x800u;
                tone += ((d0 ^ x[k]) >> 6) == 0x3fu;
                tone_top += codec == DSTAR && x[k] == 0x800u && ((d0 ^ x[k]) >> 6) == 0x3fu;
            }
            assert(top);
            ++histogram[codec][n];
            tone_values += codec == DSTAR && tone > 0;
            tone_pairs += codec == DSTAR ? tone : 0;
        }
    }
    printf("clean C0 neighbours per data value: rate 33 %d / %d / %d, D-STAR %d / %d / %d (one, two, three); "
           "D-STAR: %d tone-class neighbours at %d data values\n",
           histogram[RATE33][1], histogram[RATE33][2], histogram[RATE33][3], histogram[DSTAR][1], histogram[DSTAR][2],
           histogram[DSTAR][3], tone_pairs, tone_values);
    assert(histogram[DSTAR][1] == 3868 && histogram[DSTAR][2] == 220 && histogram[DSTAR][3] == 8);
    assert(histogram[RATE33][1] == 3614 && histogram[RATE33][2] == 448 && histogram[RATE33][3] == 34);
    assert(histogram[DSTAR][4] == 0 && histogram[RATE33][4] == 0);
    assert(tone_pairs == 72 && tone_values == 70 && tone_top == 64);
}

/* The worst value of each codec: three clean neighbours, the one through the
 * top data bit and two more, each a weight-8 word with the parity cell whose
 * sequence differs from the sent word's by a code word of C1's code. */
static void
check_worst_neighbours(enum codec codec, uint32_t d0) {
    uint32_t x[4];
    const int n = clean_neighbours(codec, d0, x);
    assert(n == 3);
    int top = 0;
    for (int k = 0; k < n; ++k) {
        const uint32_t diff = sequence_masks[d0] ^ sequence_masks[d0 ^ x[k]];
        assert(ones(ref_words[x[k]]) == 8u && (ref_words[x[k]] & 1u) != 0u);
        assert(is_c1_word(codec, diff));
        assert(codec == RATE33 || ref_words[(diff >> 12) & 0xfffu] == diff);
        assert(codec == DSTAR || (golay23_word((diff >> 12) & 0xfffu) << 1) == (diff & ~1u));
        top += x[k] == 0x800u;
        printf("codec %d, C0 data %03x: clean neighbour %03x (C1 data XOR %03x)\n", (int)codec, (unsigned)d0,
               (unsigned)(d0 ^ x[k]), (diff >> 12) & 0xfffu);
    }
    assert(top == 1);
}

/* MBE_TEST_OPTIMIZED_BUILD: CMake's release-like configurations, MSVC's among
 * them, which defines no __OPTIMIZE__. */
#if (defined(MBE_TEST_OPTIMIZED_BUILD) || defined(__OPTIMIZE__)) && !defined(__SANITIZE_ADDRESS__)                     \
    && !defined(__SANITIZE_THREAD__)
#define DECODER_SCAN 1
#endif

#ifdef DECODER_SCAN
/* The library's decoders over every C0 data value, one pattern per weight-8
 * word with the parity cell (its first four cells in 1 to 23; the other 34
 * patterns of each word decode alike, as the pinned values show), at full
 * reliability: the C0 words they trust wrongly are the clean neighbours.
 * 2 x 4,096 x 253 decodes: optimized builds without sanitizers only. */
static void
check_decoders_over_every_value(void) {
    for (int codec = 0; codec < 2; ++codec) {
        for (uint32_t d0 = 0; d0 < WORDS; ++d0) {
            uint32_t x[4];
            const int n = clean_neighbours((enum codec)codec, d0, x);
            int wrong = 0;
            for (int i = 0; i < 253; ++i) {
                uint32_t flip = 0u;
                for (int c = 1, taken = 0; c < CELLS && taken < 4; ++c) {
                    if ((ref_words[octad_data[i]] >> c) & 1u) {
                        flip |= 1u << c;
                        ++taken;
                    }
                }
                mbe_soft_bit fr[4][24];
                flipped_c0_frame((enum codec)codec, d0, 0x2c6u, flip, 255u, fr);
                char bits[49];
                mbe_process_result result;
                decode_soft((enum codec)codec, fr, bits, &result);
                assert(bits_value(bits, 12) == (d0 ^ octad_data[i]));
                if ((result.flags & MBE_PROCESS_FLAG_SOFT_REJECTED) == 0u) {
                    int k = 0;
                    while (k < n && x[k] != octad_data[i]) {
                        ++k;
                    }
                    assert(k < n && bits_value(bits + 12, 12) == neighbour_c1_data(d0, octad_data[i], 0x2c6u));
                    ++wrong;
                }
            }
            assert(wrong == n);
        }
    }
    puts("the decoders' flag over every C0 data value: as the clean neighbours say");
}
#endif

static void
test_verdict_complement_limit(void) {
    uint8_t a[25], b[25];
    for (uint32_t d = 0; d < 0x800u; ++d) {
        ref_sequence(d, a);
        ref_sequence(d ^ 0x800u, b);
        for (int i = 1; i <= 24; ++i) {
            assert(a[i] == (b[i] ^ 1u));
        }
    }
    assert(ref_words[0xfffu] == 0xffffffu);
    assert(ones(ref_words[0x800u]) == 8u && (ref_words[0x800u] & 1u) == 1u
           && (ref_words[0x800u] & DATA_MASK) == 0x800000u);
    init_coset_leaders();
    init_neighbour_tables();
    check_neighbour_distribution();
    check_worst_neighbours(DSTAR, 0x175u);
    check_worst_neighbours(RATE33, 0x04eu);
#ifdef DECODER_SCAN
    check_decoders_over_every_value();
    puts("decoder scan over every C0 data value: run");
#else
    puts("decoder scan over every C0 data value: not run (unoptimized or sanitizer build)");
#endif
    static const struct complement_counts k_counts[] = {
        {0x000u, {35, 35}}, {0x123u, {35, 35}}, {0x015u, {70, 70}}, {0x175u, {105, 105}}, {0x04eu, {105, 70}},
    };
    for (size_t d = 0; d < sizeof(k_counts) / sizeof(k_counts[0]); ++d) {
        for (int codec = 0; codec < 2; ++codec) {
            check_complement_patterns((enum codec)codec, k_counts[d].data, 255u, k_counts[d].wrong[codec]);
            check_complement_patterns((enum codec)codec, k_counts[d].data, 128u, k_counts[d].wrong[codec]);
        }
    }
}

/* The soft search over the library's four books: each book's declared minimum distance, and the early return
 * that answers a damaged word with its seed (the code word with the hard decision's data bits) when no other code
 * word can cost less, compared with an exhaustive search of the same book. */

static const struct mbe_soft_code*
book(int b) {
    const struct mbe_soft_code* code = mbe_ecc_soft_book((enum mbe_soft_book)b);
    assert(code != NULL);
    return code;
}

static uint32_t
book_data_bits(const struct mbe_soft_code* code) {
    uint32_t bits = 0;
    for (unsigned j = 0; j < code->index_bits; ++j) {
        bits |= 1u << code->data[j];
    }
    return bits;
}

/* Each book is linear and systematic, and its least nonzero weight, its minimum distance, is the declared one. */
static void
test_book_distances(void) {
    for (int b = 0; b < MBE_SOFT_BOOK_COUNT; ++b) {
        const struct mbe_soft_code* code = book(b);
        const uint32_t width_mask = (uint32_t)((1ul << code->width) - 1ul);
        assert(code->count == 1u << code->index_bits);
        assert((book_data_bits(code) & ~code->data_mask) == 0u);
        assert(code->words[0] == 0u);
        unsigned least = 99u;
        for (uint32_t i = 0; i < code->count; ++i) {
            const uint32_t w = code->words[i];
            assert((w & ~width_mask) == 0u);
            for (unsigned j = 0; j < code->index_bits; ++j) {
                /* The index bit as a 32-bit value of its own: a shift used directly as an index is a 32-bit
                 * shift widened to the index's 64 bits, which MSVC refuses (C4334). */
                const uint32_t bit = 1u << j;
                assert(((w >> code->data[j]) & 1u) == ((i >> j) & 1u));
                assert(code->words[i ^ bit] == (w ^ code->words[bit]));
            }
            if (i != 0u && ones(w) < least) {
                least = ones(w);
            }
        }
        assert(least == code->min_distance);
        assert(code->min_distance <= MBE_SOFT_MAX_DISTANCE);
    }
    assert(mbe_ecc_soft_book(MBE_SOFT_BOOK_COUNT) == NULL);
}

/* The Hamming books' data_mask covers their parity cells, so the seed ranks first only when the hard decision is
 * a code word: both Hamming hard decoders return one for every input. */
static void
test_hamming_hard_decisions_are_code_words(void) {
    int (*const hard[2])(const char*, char*) = {mbe_hamming1511, mbe_7100x4400hamming1511};
    const int books[2] = {MBE_SOFT_BOOK_HAMMING1511, MBE_SOFT_BOOK_HAMMING1511_7100X4400};
    for (int b = 0; b < 2; ++b) {
        const struct mbe_soft_code* code = book(books[b]);
        for (uint32_t v = 0; v < 0x8000u; ++v) {
            char in[15], out[15];
            for (int i = 0; i < 15; ++i) {
                in[i] = (char)((v >> i) & 1u);
            }
            const int corrected = hard[b](in, out);
            assert(corrected == 0 || corrected == 1);
            uint32_t word = 0, index = 0;
            for (int i = 0; i < 15; ++i) {
                word |= (uint32_t)(out[i] & 1) << i;
            }
            for (unsigned j = 0; j < code->index_bits; ++j) {
                index |= ((word >> code->data[j]) & 1u) << j;
            }
            assert(code->words[index] == word);
        }
    }
}

/* The least (cost, rank, enumeration index) over the whole book, rank as the search's tie order: 32 for a code word
 * whose data_mask bits differ from the hard decision's, plus its changed data_mask cells. */
static uint32_t
book_reference(const struct mbe_soft_input* s, const struct mbe_soft_code* code) {
    unsigned part[3][256];
    for (int b = 0; b < 3; ++b) {
        for (unsigned v = 0; v < 256u; ++v) {
            unsigned sum = 0;
            for (int i = 0; i < 8; ++i) {
                if (((v >> i) & 1u) && (8 * b) + i < code->width) {
                    sum += s->weights[(8 * b) + i];
                }
            }
            part[b][v] = sum;
        }
    }
    unsigned best_cost = ~0u, best_rank = ~0u;
    uint32_t best = 0;
    for (uint32_t i = 0; i < code->count; ++i) {
        const uint32_t w = code->words[i];
        const uint32_t diff = w ^ s->received;
        const unsigned cost = part[0][diff & 0xffu] + part[1][(diff >> 8) & 0xffu] + part[2][(diff >> 16) & 0xffu];
        const unsigned rank = (((w ^ s->hard) & code->data_mask) != 0u ? 32u : 0u) + ones(diff & code->data_mask);
        if (cost < best_cost || (cost == best_cost && rank < best_rank)) {
            best_cost = cost;
            best_rank = rank;
            best = w;
        }
    }
    return best;
}

static uint32_t
check_book_search(const struct mbe_soft_input* s, const struct mbe_soft_code* code) {
    const uint32_t expected = book_reference(s, code);
    const uint32_t actual = mbe_ecc_soft_search(s, code);
    if (actual != expected) {
        printf("width %d received %06x hard %06x: search %06x, reference %06x\n", code->width, (unsigned)s->received,
               (unsigned)s->hard, (unsigned)actual, (unsigned)expected);
    }
    assert(actual == expected);
    return actual;
}

/* A code word of the book with `weight` ones, found from a random start. */
static uint32_t
book_word_of_weight(const struct mbe_soft_code* code, unsigned weight) {
    uint32_t i = next_random() % code->count;
    while (ones(code->words[i]) != weight) {
        i = (i + 1u) % code->count;
    }
    return code->words[i];
}

/* The cells of `word`, its data cells first when `data_first`, else in ascending order. */
static unsigned
word_cells(const struct mbe_soft_code* code, uint32_t word, int data_first, unsigned cells[24]) {
    const uint32_t data = book_data_bits(code);
    unsigned n = 0;
    for (int pass = 0; pass < 2; ++pass) {
        for (unsigned bit = 0; bit < (unsigned)code->width; ++bit) {
            const int is_data = ((data >> bit) & 1u) != 0u;
            const int wanted = data_first ? (pass == 0) == is_data : pass == 0;
            if (((word >> bit) & 1u) && wanted) {
                cells[n++] = bit;
            }
        }
    }
    return n;
}

/* Spreads `total` over the first `n` cells of `cells`, every share at most 255 (the whole when `one`, in the first
 * cell, the others zero). */
static void
spread_weight(struct mbe_soft_input* s, const unsigned* cells, unsigned n, unsigned total, int one) {
    for (unsigned i = 0; i < n; ++i) {
        const unsigned share = one ? (i == 0u ? total : 0u) : (total / n) + (i < total % n ? 1u : 0u);
        assert(share <= 255u);
        s->weights[cells[i]] = (uint8_t)share;
    }
}

/* A damaged seed and a competitor at the book's minimum distance from it: the received word is the seed with the
 * first `changed` cells of the competitor's difference changed. The other difference cells weigh `near`, every other
 * cell `far`, and the changed cells `total` together. */
struct edge_case {
    uint32_t seed, difference;
    unsigned changed, near, far, total;
    int data_first, one;
};

static struct mbe_soft_input
edge_input(const struct mbe_soft_code* code, const struct edge_case* e) {
    struct mbe_soft_input s;
    memset(&s, 0, sizeof(s));
    unsigned cells[24] = {0};
    const unsigned n = word_cells(code, e->difference, e->data_first, cells);
    assert(n == ones(e->difference) && e->changed <= n);
    uint32_t moved = 0;
    for (unsigned i = 0; i < e->changed; ++i) {
        moved |= 1u << cells[i];
    }
    s.received = e->seed ^ moved;
    s.hard = e->seed;
    for (int bit = 0; bit < code->width; ++bit) {
        s.weights[bit] = (uint8_t)(((e->difference >> bit) & 1u) ? e->near : e->far);
    }
    spread_weight(&s, cells, e->changed, e->total, e->one);
    return s;
}

/* The bound: the competitor's cost when `near` is below `far`. */
static unsigned
edge_bound(const struct edge_case* e) {
    return (ones(e->difference) - e->changed) * e->near;
}

static void
check_edges_of(const struct mbe_soft_code* code, struct edge_case* e) {
    const unsigned d = code->min_distance;
    /* Costing exactly the bound: a tie with the competitor, which the seed wins. */
    e->total = edge_bound(e);
    struct mbe_soft_input s = edge_input(code, e);
    const uint32_t tie = check_book_search(&s, code);
    if (e->changed < d) {
        assert(tie == e->seed);
    }
    /* One more: the competitor costs less, so the search runs and returns it or a cheaper word. */
    if (e->changed > 0u && e->changed < d && e->near < e->far) {
        e->total = edge_bound(e) + 1u;
        s = edge_input(code, e);
        const uint32_t found = check_book_search(&s, code);
        assert(found != e->seed);
    }
}

static void
check_edge_weights(const struct mbe_soft_code* code, struct edge_case* e) {
    const unsigned d = code->min_distance;
    /* Near cells light, the rest heavier; zero weights outside the changed cells; all weights equal. */
    const unsigned light = next_random() % 21u;
    const unsigned settings[4][2] = {
        {light, light + 1u + (next_random() % 100u)},
        {0u, 1u + (next_random() % 255u)},
        {0u, 0u},
        {light, light},
    };
    for (int k = 0; k < 4; ++k) {
        e->near = settings[k][0];
        e->far = settings[k][1];
        check_edges_of(code, e);
    }
    /* Equal weights everywhere, the changed cells too: the seed wins when it changes no more cells than the
     * competitor would. */
    for (unsigned w = 0; w <= 255u; w += 255u) {
        e->near = w;
        e->far = w;
        e->total = e->changed * w;
        e->one = 0;
        struct mbe_soft_input s = edge_input(code, e);
        const uint32_t found = check_book_search(&s, code);
        if (2u * e->changed <= d) {
            assert(found == e->seed);
        }
    }
    /* Zero weights inside the changed cells: the seed costs nothing. */
    e->near = 1u + (next_random() % 255u);
    e->far = e->near;
    e->total = 0u;
    struct mbe_soft_input s = edge_input(code, e);
    const uint32_t free_seed = check_book_search(&s, code);
    assert(free_seed == e->seed);
}

/* A hard decision that is not a code word (the Hamming books' data_mask covers parity cells): the seed shares its
 * data bits but not its rank, and a competitor with fewer changed cells wins the tie. */
static void
check_hard_not_a_code_word(void) {
    const int books[2] = {MBE_SOFT_BOOK_HAMMING1511, MBE_SOFT_BOOK_HAMMING1511_7100X4400};
    for (int b = 0; b < 2; ++b) {
        const struct mbe_soft_code* code = book(books[b]);
        const uint32_t parity = code->data_mask & ~book_data_bits(code);
        for (int trial = 0; trial < 8; ++trial) {
            struct edge_case e;
            memset(&e, 0, sizeof(e));
            e.seed = code->words[next_random() % code->count];
            e.difference = book_word_of_weight(code, code->min_distance);
            e.changed = 2u;
            e.far = 255u;
            struct mbe_soft_input s = edge_input(code, &e);
            unsigned bit = next_random() % 15u;
            while (!((parity >> bit) & 1u)) {
                bit = (bit + 1u) % 15u;
            }
            s.hard = e.seed ^ (1u << bit);
            const uint32_t found = check_book_search(&s, code);
            assert(found == (e.seed ^ e.difference));
        }
    }
}

static void
check_edges_all_books(void) {
    for (int b = 0; b < MBE_SOFT_BOOK_COUNT; ++b) {
        const struct mbe_soft_code* code = book(b);
        for (int trial = 0; trial < 6; ++trial) {
            struct edge_case e;
            memset(&e, 0, sizeof(e));
            e.seed = code->words[next_random() % code->count];
            e.difference = book_word_of_weight(code, code->min_distance);
            e.data_first = trial & 1;
            for (unsigned changed = 0; changed <= code->min_distance; ++changed) {
                e.changed = changed;
                e.one = (int)(next_random() & 1u);
                check_edge_weights(code, &e);
            }
        }
    }
    check_hard_not_a_code_word();
}

/* A book that declares one more than its true distance shows where the early return is taken: there it returns the
 * seed although a code word at the true distance costs less, which the full search would return. Taken at exactly
 * the bound, with a changed cell of zero weight among the others and data cells changed, and not one above it. */
static void
check_early_return_taken(void) {
    const int books[3] = {MBE_SOFT_BOOK_GOLAY2312, MBE_SOFT_BOOK_HAMMING1511, MBE_SOFT_BOOK_HAMMING1511_7100X4400};
    for (int b = 0; b < 3; ++b) {
        struct mbe_soft_code overstated = *book(books[b]);
        const unsigned d = overstated.min_distance;
        overstated.min_distance = d + 1u;
        assert(overstated.min_distance <= MBE_SOFT_MAX_DISTANCE);
        for (int trial = 0; trial < 8; ++trial) {
            for (unsigned changed = 1; changed < d; ++changed) {
                struct edge_case e;
                memset(&e, 0, sizeof(e));
                e.seed = overstated.words[next_random() % overstated.count];
                e.difference = book_word_of_weight(&overstated, d);
                e.changed = changed;
                e.data_first = trial & 1;
                e.one = 1;
                e.near = 1u + (next_random() % 20u);
                e.far = e.near + 1u + (next_random() % 60u);
                /* The overstated bound: the d - changed near cells and one far cell. */
                const unsigned bound = ((d - changed) * e.near) + e.far;
                for (unsigned extra = 0; extra <= 1u; ++extra) {
                    e.total = bound + extra;
                    struct mbe_soft_input s = edge_input(&overstated, &e);
                    if (changed > 1u) {
                        /* None of the total on the first changed cell. */
                        unsigned cells[24] = {0};
                        (void)word_cells(&overstated, e.difference, e.data_first, cells);
                        s.weights[cells[0]] = 0u;
                        spread_weight(&s, cells + 1, changed - 1u, e.total, 0);
                    }
                    const uint32_t expected = book_reference(&s, &overstated);
                    assert(expected != e.seed);
                    const uint32_t actual = mbe_ecc_soft_search(&s, &overstated);
                    assert(actual == (extra == 0u ? e.seed : expected));
                }
            }
        }
    }
}

/* The sum of the `keep` least weights of the cells in `kept`, sorted here by insertion. */
static unsigned
least_kept_sum(const struct mbe_soft_input* s, uint32_t kept, int width, unsigned keep) {
    unsigned sorted[24] = {0}, n = 0;
    for (int bit = 0; bit < width; ++bit) {
        if ((kept >> bit) & 1u) {
            unsigned i = n++;
            while (i > 0u && sorted[i - 1u] > s->weights[bit]) {
                sorted[i] = sorted[i - 1u];
                --i;
            }
            sorted[i] = s->weights[bit];
        }
    }
    assert(n >= keep);
    unsigned sum = 0;
    for (unsigned i = 0; i < keep; ++i) {
        sum += sorted[i];
    }
    return sum;
}

/* The extended Golay (24,12) book's words with one replaced by a decoy: deliberately not a code. The decoy keeps the
 * data bits of its index, so the book still maps each index to a word with that index's data, as the search's seed
 * and tables assume, but its parity cells are the seed's with one changed, two cells from the seed where every real
 * code word is at least eight. A full scan finds the decoy cheaper than the seed; the early return, trusting the
 * stated distance, returns the seed. The search returning the seed therefore shows the early return was taken, which
 * an exact early return cannot show on a real code. */
static uint32_t decoy_words[WORDS];

static void
check_early_return_taken_golay24(void) {
    const struct mbe_soft_code* real = book(MBE_SOFT_BOOK_GOLAY2412);
    assert(real->count == WORDS && real->width == CELLS);
    for (int trial = 0; trial < 24; ++trial) {
        const uint32_t a = next_random() % WORDS;
        const unsigned j = next_random() % 12u;
        const uint32_t b = a ^ (1u << j);
        const unsigned data_cell = real->data[j];
        const unsigned parity_cell = next_random() % 12u;
        memcpy(decoy_words, real->words, sizeof(decoy_words));
        const uint32_t seed = real->words[a];
        decoy_words[b] = (real->words[b] & DATA_MASK) | ((seed & ~DATA_MASK) ^ (1u << parity_cell));
        assert(((decoy_words[b] ^ real->words[b]) & DATA_MASK) == 0u);
        assert(ones(decoy_words[b] ^ seed) == 2u);
        struct mbe_soft_input s;
        memset(&s, 0, sizeof(s));
        s.hard = seed;
        s.received = seed ^ (1u << data_cell);
        /* The seed's changed cell costs `cost`; the decoy's other cell is the lightest kept cell, light enough that
         * the bound needs the selection of the least weights or not. The rest are heavy, in random order or falling
         * by cell. */
        const unsigned cost = 60u + (next_random() % 120u);
        for (int bit = 0; bit < CELLS; ++bit) {
            s.weights[bit] = (uint8_t)((trial & 1) ? 200u + (next_random() % 56u) : 255u - (unsigned)bit);
        }
        s.weights[data_cell] = (uint8_t)cost;
        s.weights[parity_cell] = (uint8_t)((trial & 2) ? cost / 8u : cost / 2u);
        const uint32_t kept = ~(1u << data_cell) & 0xffffffu;
        struct mbe_soft_code decoy = *real;
        decoy.words = decoy_words;
        /* Stated distance 8 down to 1: the early return is taken exactly where the bound on the stated distance
         * holds; elsewhere the full search returns the decoy. */
        int taken = 0, scanned = 0;
        for (unsigned d = 8; d >= 1u; --d) {
            decoy.min_distance = d;
            const uint32_t expected = book_reference(&s, &decoy);
            assert(expected == decoy_words[b]);
            const int holds = d > 1u && cost <= least_kept_sum(&s, kept, CELLS, d - 1u);
            const uint32_t found = mbe_ecc_soft_search(&s, &decoy);
            assert(found == (holds ? seed : expected));
            taken += holds;
            scanned += !holds;
        }
        assert(taken > 0 && scanned > 0);
        decoy.min_distance = 8u;
        const uint32_t at_eight = mbe_ecc_soft_search(&s, &decoy);
        assert(at_eight == seed);
    }
}

static void
test_seed_early_return(void) {
    if (mbe_cpu_dispatch_enabled() && mbe_cpu_has_avx2()) {
        const int isas[2] = {MBE_CPU_ISA_SSE2, MBE_CPU_ISA_AVX2};
        for (int i = 0; i < 2; ++i) {
            const int selected = mbe_cpu_select_isa(isas[i]);
            assert(selected == 0);
            (void)selected;
            check_edges_all_books();
            check_early_return_taken();
            check_early_return_taken_golay24();
        }
        const int restored = mbe_cpu_select_isa(MBE_CPU_ISA_AUTO);
        assert(restored == 0);
        (void)restored;
    } else {
        check_edges_all_books();
        check_early_return_taken();
        check_early_return_taken_golay24();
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
    test_verdict_limits();
    test_verdict_confident_cells();
    test_verdict_twelfth();
    test_verdict_scaled();
    test_verdict_equal_reliabilities();
    test_verdict_intact();
    test_verdict_random();
    test_verdict_cases();
    test_lost_frame_status();
    test_lost_frame_after_tone();
    test_lost_frame_contexts();
    test_null_result();
    test_imbe_and_format_ignore_the_flag();
    test_mixed_streams();
    test_dstar_corrections_never_mute();
    test_verdict_weaker_cell_breaks_tie();
    test_verdict_complement_limit();
    test_verdict_false_tone();
    test_book_distances();
    test_hamming_hard_decisions_are_code_words();
    test_seed_early_return();
    puts("test_ambe_soft_decisions: OK");
    return 0;
}
