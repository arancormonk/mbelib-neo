// SPDX-License-Identifier: GPL-2.0-or-later
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 */

/**
 * @file
 * @brief DVSI test-vector import: deinterleave structure and bit preservation.
 */

#include <assert.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "mbe_quality_dvsi.h"
#include "mbe_quality_frames.h"
#include "mbelib-neo/mbelib.h"

struct layout {
    const char* codec;
    int bytes;
    int width;
    int rows;
    int lsb_first;
    int row_bits[8];
    uint32_t mapping_fnv1a; /* pins the whole input bit -> frame cell permutation */
};

/* The mappings were validated against DVSI's AMBE-3000 test vectors: every
 * clean P25, rate-33 and D-STAR frame decodes with zero corrected Golay and
 * Hamming errors, and the decoded audio matches DVSI's. The hashes catch any
 * later edit to the tables, which the structural checks alone could miss. */
static const struct layout layouts[] = {
    {"imbe7200", 18, 23, 8, 0, {23, 23, 23, 23, 15, 15, 15, 7}, 0xB1BED725u},
    {"ambe2450", 9, 24, 4, 0, {24, 23, 11, 14}, 0x4AC573E0u},
    {"ambe2400", 9, 24, 4, 1, {24, 23, 11, 14}, 0x77B5C5C4u},
};

static void
set_input_bit(const struct layout* l, unsigned char* bytes, int bit) {
    int shift = l->lsb_first ? (bit & 7) : (7 - (bit & 7));
    bytes[bit >> 3] ^= (unsigned char)(1u << shift);
}

/* Map each input bit to the single frame cell it lands in. */
static void
one_hot_map(const struct layout* l, int cell_of[144]) {
    for (int bit = 0; bit < l->bytes * 8; ++bit) {
        unsigned char bytes[18] = {0};
        char frame[184];
        set_input_bit(l, bytes, bit);
        int count = mbe_quality_frame_from_dvsi(l->codec, bytes, (size_t)l->bytes, frame, sizeof(frame));
        assert(count == l->rows * l->width);
        int found = -1;
        for (int c = 0; c < count; ++c) {
            assert(frame[c] == 0 || frame[c] == 1);
            if (frame[c]) {
                assert(found < 0);
                found = c;
            }
        }
        assert(found >= 0);
        cell_of[bit] = found;
    }
}

static void
test_bijection(const struct layout* l) {
    int cell_of[144];
    char used[184] = {0};
    one_hot_map(l, cell_of);
    for (int bit = 0; bit < l->bytes * 8; ++bit) {
        int row = cell_of[bit] / l->width;
        int col = cell_of[bit] % l->width;
        assert(!used[cell_of[bit]]);
        used[cell_of[bit]] = 1;
        assert(col < l->row_bits[row]);
    }
    int total = 0;
    for (int r = 0; r < l->rows; ++r) {
        total += l->row_bits[r];
    }
    assert(total == l->bytes * 8);

    uint32_t hash = 2166136261u;
    for (int bit = 0; bit < l->bytes * 8; ++bit) {
        hash ^= (uint32_t)cell_of[bit];
        hash *= 16777619u;
    }
    assert(hash == l->mapping_fnv1a);
}

/* DVSI's D-STAR file bytes are the 9 data bytes of a D-STAR DV frame: input
 * bit i (bit i & 7 of byte i >> 3, D-STAR's air order) lands in the one cell
 * mbe_decodeDStarDVData() sets for the same bytes. The link gates
 * (tools/quality/link_gates.py) send D-STAR's bits in this order, and
 * tests/test_quality_tools.py pins their cells with this layout's hash. */
static void
test_dstar_dv_data(const struct layout* l) {
    int cell_of[144];
    assert(l->bytes == 9 && l->lsb_first);
    one_hot_map(l, cell_of);
    for (int bit = 0; bit < 72; ++bit) {
        unsigned char bytes[9] = {0};
        char fr[4][24];
        memset(fr, 2, sizeof(fr));
        set_input_bit(l, bytes, bit);
        const int status = mbe_decodeDStarDVData(bytes, fr);
        assert(status == 0);
        int found = -1;
        for (int row = 0; row < 4; ++row) {
            for (int col = 0; col < 24; ++col) {
                assert(fr[row][col] == 0 || fr[row][col] == 1);
                if (fr[row][col]) {
                    assert(found < 0);
                    found = (row * 24) + col;
                }
            }
        }
        assert(found == cell_of[bit]);
    }
}

/* TIA-102.BABA 7.5: bits of one code vector are at least 3 dibits apart. */
static void
test_p25_symbol_separation(void) {
    int cell_of[144];
    one_hot_map(&layouts[0], cell_of);
    for (int a = 0; a < 144; ++a) {
        for (int b = a + 1; b < 144; ++b) {
            if (cell_of[a] / 23 == cell_of[b] / 23) {
                assert((b / 2) - (a / 2) >= 3);
            }
        }
    }
}

static void
interleave(const struct layout* l, const char* frame, unsigned char* bytes) {
    int cell_of[144];
    one_hot_map(l, cell_of);
    memset(bytes, 0, (size_t)l->bytes);
    for (int bit = 0; bit < l->bytes * 8; ++bit) {
        if (frame[cell_of[bit]]) {
            set_input_bit(l, bytes, bit);
        }
    }
}

static int
process_errors(const char* codec, char* frame) {
    float pcm[160];
    mbe_process_result result;
    mbe_parms cur, prev, enhanced;
    mbe_initMbeParms(&cur, &prev, &enhanced);
    char data[88];
    int status;
    if (strcmp(codec, "imbe7200") == 0) {
        status = mbe_processImbe7200x4400Framef(pcm, &result, (const char (*)[23])frame, data, &cur, &prev, &enhanced);
    } else if (strcmp(codec, "ambe2450") == 0) {
        status = mbe_processAmbe3600x2450Framef(pcm, &result, (const char (*)[24])frame, data, &cur, &prev, &enhanced);
    } else {
        status = mbe_processAmbe3600x2400Framef(pcm, &result, (const char (*)[24])frame, data, &cur, &prev, &enhanced);
    }
    assert(status >= 0);
    return result.total_errors;
}

/* Fixture frames survive interleave+import bit-exactly and decode cleanly. */
static void
test_round_trip(const struct layout* l) {
    unsigned int seed = 12345u;
    for (int trial = 0; trial < 32; ++trial) {
        char data[88];
        char frame[184];
        char imported[184];
        unsigned char bytes[18];
        size_t data_bits = l->width == 23 ? 88u : 49u;
        for (size_t i = 0; i < data_bits; ++i) {
            seed = (seed * 1103515245u) + 12345u;
            data[i] = (char)((seed >> 16) & 1u);
        }
        int count = mbe_quality_frame_from_data(l->codec, data, data_bits, frame, sizeof(frame));
        assert(count == l->rows * l->width);
        interleave(l, frame, bytes);
        assert(mbe_quality_frame_from_dvsi(l->codec, bytes, (size_t)l->bytes, imported, sizeof(imported)) == count);
        assert(memcmp(frame, imported, (size_t)count) == 0);
        assert(process_errors(l->codec, imported) == 0);

        /* A flipped channel bit is carried through, not corrected. */
        set_input_bit(l, bytes, trial % (l->bytes * 8));
        char flipped[184];
        assert(mbe_quality_frame_from_dvsi(l->codec, bytes, (size_t)l->bytes, flipped, sizeof(flipped)) == count);
        int differing = 0;
        for (int c = 0; c < count; ++c) {
            differing += frame[c] != flipped[c];
        }
        assert(differing == 1);
    }
}

/* The soft value of the hard file's MSB-first bit n: DVSI writes one 4-bit
 * value per bit, two per byte, high nibble first. */
static int
soft_nibble(const unsigned char* soft, int n) {
    return (n & 1) ? (soft[n >> 1] & 15) : (soft[n >> 1] >> 4);
}

/* Each soft value lands, unchanged, in the frame cell of its hard bit, so the
 * decisions (8..15 is 1) equal the hard import of the same channel bits. */
static void
test_soft_import(const struct layout* l) {
    int cell_of[144];
    one_hot_map(l, cell_of);
    unsigned int seed = 777u;
    for (int trial = 0; trial < 16; ++trial) {
        unsigned char soft[72];
        unsigned char hard[18] = {0};
        for (int i = 0; i < l->bytes * 4; ++i) {
            seed = (seed * 1103515245u) + 12345u;
            soft[i] = (unsigned char)(seed >> 16);
        }
        for (int n = 0; n < l->bytes * 8; ++n) {
            if (soft_nibble(soft, n) >= 8) {
                hard[n >> 3] |= (unsigned char)(0x80u >> (n & 7));
            }
        }
        unsigned char frame[184];
        char hard_frame[184];
        int count = mbe_quality_soft_frame_from_dvsi(l->codec, soft, (size_t)l->bytes * 4u, frame, sizeof(frame));
        assert(count == l->rows * l->width);
        assert(mbe_quality_frame_from_dvsi(l->codec, hard, (size_t)l->bytes, hard_frame, sizeof(hard_frame)) == count);
        for (int c = 0; c < count; ++c) {
            assert(frame[c] <= 15);
            assert((frame[c] >= 8) == (hard_frame[c] == 1));
        }
        for (int n = 0; n < l->bytes * 8; ++n) {
            /* one_hot_map numbers D-STAR's bits LSB first within a byte. */
            int bit = l->lsb_first ? ((n & ~7) | (7 - (n & 7))) : n;
            assert(frame[cell_of[bit]] == soft_nibble(soft, n));
        }
    }
}

static void
test_soft_arguments(void) {
    unsigned char soft[72] = {0};
    unsigned char frame[184];
    assert(mbe_quality_soft_frame_from_dvsi("imbe7100", soft, 72, frame, sizeof(frame)) == MBE_STATUS_INVALID_ARGUMENT);
    assert(mbe_quality_soft_frame_from_dvsi(NULL, soft, 72, frame, sizeof(frame)) == MBE_STATUS_INVALID_ARGUMENT);
    assert(mbe_quality_soft_frame_from_dvsi("imbe7200", soft, 18, frame, sizeof(frame)) == MBE_STATUS_INVALID_ARGUMENT);
    assert(mbe_quality_soft_frame_from_dvsi("ambe2400", NULL, 36, frame, sizeof(frame)) == MBE_STATUS_INVALID_ARGUMENT);
    assert(mbe_quality_soft_frame_from_dvsi("ambe2400", soft, 36, NULL, sizeof(frame)) == MBE_STATUS_INVALID_ARGUMENT);
    memset(frame, 7, sizeof(frame));
    assert(mbe_quality_soft_frame_from_dvsi("imbe7200", soft, 72, frame, 183) == MBE_STATUS_INVALID_ARGUMENT);
    assert(frame[0] == 7);
    assert(mbe_quality_soft_frame_from_dvsi("ambe2450", soft, 36, frame, sizeof(frame)) == 96);
}

static void
test_arguments(void) {
    unsigned char bytes[18] = {0};
    char frame[184];
    assert(mbe_quality_dvsi_frame_bytes("imbe7100") == MBE_STATUS_INVALID_ARGUMENT);
    assert(mbe_quality_dvsi_frame_bytes(NULL) == MBE_STATUS_INVALID_ARGUMENT);
    assert(mbe_quality_frame_from_dvsi("imbe7200", bytes, 17, frame, sizeof(frame)) == MBE_STATUS_INVALID_ARGUMENT);
    assert(mbe_quality_frame_from_dvsi("ambe2400", NULL, 9, frame, sizeof(frame)) == MBE_STATUS_INVALID_ARGUMENT);
    assert(mbe_quality_frame_from_dvsi("ambe2400", bytes, 9, NULL, sizeof(frame)) == MBE_STATUS_INVALID_ARGUMENT);
    memset(frame, 7, sizeof(frame));
    assert(mbe_quality_frame_from_dvsi("imbe7200", bytes, 18, frame, 183) == MBE_STATUS_INVALID_ARGUMENT);
    assert(frame[0] == 7);
}

int
main(void) {
    for (size_t i = 0; i < sizeof(layouts) / sizeof(layouts[0]); ++i) {
        test_bijection(&layouts[i]);
        test_round_trip(&layouts[i]);
        test_soft_import(&layouts[i]);
    }
    test_dstar_dv_data(&layouts[2]);
    test_soft_arguments();
    test_p25_symbol_separation();
    test_arguments();
    puts("DVSI import: ok");
    return 0;
}
