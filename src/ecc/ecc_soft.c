// SPDX-License-Identifier: GPL-2.0-or-later
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 */

/** @file Exact weighted soft ECC over immutable, enumeration-ordered codebooks. */
#include <stdint.h>
#include <string.h>
#include "mbe_result.h"
#include "mbelib-neo/mbelib.h"

#include "mbe_ecc.h"
#include "mbe_ecc_codebooks.h"

#include "mbe_ecc_soft_search.h"

#define COUNT(array) ((unsigned)(sizeof(array) / sizeof((array)[0])))
static const struct mbe_soft_code golay_code = {
    soft_golay, COUNT(soft_golay), soft_golay_data, COUNT(soft_golay_data), 23, 0x7ff800u, 7u};
static const struct mbe_soft_code hamming_code = {
    soft_hamming, COUNT(soft_hamming), soft_hamming_data, COUNT(soft_hamming_data), 15, 0x7fffu, 3u};
static const struct mbe_soft_code provoice_code = {
    soft_provoice, COUNT(soft_provoice), soft_provoice_data, COUNT(soft_provoice_data), 15, 0x7fffu, 3u};
/* Extended Golay (24,12): bit 0 the overall parity, bits 1 to 23 the (23,12) word. */
static const struct mbe_soft_code golay24_code = {
    soft_golay24, COUNT(soft_golay24), soft_golay24_data, COUNT(soft_golay24_data), 24, 0xfff000u, 8u};

const struct mbe_soft_code*
mbe_ecc_soft_book(enum mbe_soft_book book) {
    switch (book) {
        case MBE_SOFT_BOOK_GOLAY2312: return &golay_code;
        case MBE_SOFT_BOOK_HAMMING1511: return &hamming_code;
        case MBE_SOFT_BOOK_HAMMING1511_7100X4400: return &provoice_code;
        case MBE_SOFT_BOOK_GOLAY2412: return &golay24_code;
        default: return NULL;
    }
}

static void
soft_input_init(struct mbe_soft_input* s, const mbe_soft_bit* in, const char* hard, int width) {
    s->received = 0;
    s->hard = 0;
    memset(s->weights, 0, sizeof(s->weights));
    for (int i = 0; i < width; ++i) {
        s->received |= (uint32_t)in[i].bit << i;
        s->hard |= (uint32_t)hard[i] << i;
        s->weights[i] = in[i].reliability;
    }
}

/* Each public function passes its own book with its own hard decoder, so no
 * book can reach another code's hard decoder. */
static int
soft_decode(const mbe_soft_bit* in, char* out, const struct mbe_soft_code* code, int (*hard)(const char*, char*)) {
    if (!out) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    const int width = code->width;
    /* The hard words below hold 1 to 23 bits. Stated here, the bound also
     * shows GCC that the loop writes the bits the hard decoder reads: without
     * it GCC 12 to 16 at -O2 find hard_in possibly uninitialized. */
    if (width < 1 || width > 23) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    int status = mbe_validate_soft_bits(in, (size_t)width);
    if (status < 0) {
        return status;
    }
    char hard_in[23], hard_out[23];
    for (int i = 0; i < width; ++i) {
        hard_in[i] = (char)in[i].bit;
    }
    (void)hard(hard_in, hard_out);
    struct mbe_soft_input s;
    soft_input_init(&s, in, hard_out, width);
    uint32_t best = mbe_ecc_soft_search(&s, code);
    int diffs = (int)mbe_soft_bit_count((best ^ s.received) & code->data_mask);
    /* Golay corrects/reports data only; preserve the received parity bits. */
    best = (best & code->data_mask) | (s.received & ~code->data_mask);
    for (int i = 0; i < width; ++i) {
        out[i] = (char)((best >> i) & 1u);
    }
    return diffs;
}

int
mbe_golay2312Soft(const mbe_soft_bit* in, char* out) {
    return soft_decode(in, out, &golay_code, mbe_golay2312);
}

int
mbe_hamming1511Soft(const mbe_soft_bit* in, char* out) {
    return soft_decode(in, out, &hamming_code, mbe_hamming1511);
}

int
mbe_7100x4400hamming1511Soft(const mbe_soft_bit* in, char* out) {
    return soft_decode(in, out, &provoice_code, mbe_7100x4400hamming1511);
}

uint32_t
mbe_golay2412_soft(const mbe_soft_bit cells[24]) {
    /* The hard decision reads cells 1 to 23 alone; its data bits pick the
     * codeword that seeds the search and wins equal costs. */
    char hard_in[23], hard_out[23];
    for (int i = 0; i < 23; ++i) {
        hard_in[i] = (char)(cells[i + 1].bit & 1u);
    }
    (void)mbe_golay2312(hard_in, hard_out);
    struct mbe_soft_input s;
    s.received = 0;
    s.hard = 0;
    for (int i = 0; i < 24; ++i) {
        s.received |= (uint32_t)(cells[i].bit & 1u) << i;
        s.weights[i] = cells[i].reliability;
    }
    for (int i = 0; i < 23; ++i) {
        s.hard |= (uint32_t)hard_out[i] << (i + 1);
    }
    return mbe_ecc_soft_search(&s, &golay24_code);
}
