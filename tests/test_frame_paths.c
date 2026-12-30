// SPDX-License-Identifier: GPL-2.0-or-later AND ISC
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 *
 * D-STAR parameter bit positions from mbelib (https://github.com/szechyjs/mbelib), ISC license:
 * Copyright (C) 2010 mbelib Author
 * GPG Key ID: 0xEA5EFE2C (9E7A 5527 9CDC EBF7 BF1B  D772 4F98 E863 EA5E FE2C)
 * Permission notice and disclaimer: docs/upstream-mbelib-attribution.md
 */

/**
 * @file
 * @brief API-level coverage for complete AMBE/IMBE frame processing paths.
 */

#include <assert.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "mbe_quality_frames.h"
#include "mbelib-neo/mbelib.h"
#include "running_extrema.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static void
assert_float_pcm_sane(const float* pcm) {
    for (int i = 0; i < 160; ++i) {
        assert(isfinite(pcm[i]));
        assert(pcm[i] > -20000.0f);
        assert(pcm[i] < 20000.0f);
    }
}

static int
float_array_equal_exact(const float* a, const float* b, size_t count) {
    for (size_t i = 0; i < count; ++i) {
        uint32_t a_bits, b_bits;
        memcpy(&a_bits, &a[i], sizeof(a_bits));
        memcpy(&b_bits, &b[i], sizeof(b_bits));
        if (a_bits != b_bits) {
            return 0;
        }
    }
    return 1;
}

/* A call's status: the call is made by the caller, outside assert(). */
static void
assert_status(int got, int want) {
    assert(got == want);
}

/* A call's status, at least 0: the call is made by the caller, outside assert(). */
static void
assert_status_ok(int got) {
    assert(got >= 0);
}

static void
assert_status_terminated(const char* status, size_t size) {
    int terminated = 0;
    for (size_t i = 0; i < size; ++i) {
        if (status[i] == '\0') {
            terminated = 1;
            break;
        }
    }
    assert(terminated);
}

static void
assert_result_total(const mbe_process_result* result, int ret) {
    assert(ret == result->total_errors);
    assert(result->total_errors == result->c0_errors + result->protected_errors);
}

static void
init_params(mbe_parms* cur, mbe_parms* prev, mbe_parms* enh) {
    mbe_initMbeParms(cur, prev, enh);
    mbe_setThreadRngSeed(0x12345678u);
}

static void
soft_from_bits(const char* hard, mbe_soft_bit* soft, size_t count) {
    assert_status(mbe_softBitsFromHard(hard, soft, count, 255u), 0);
}

static void
test_ambe2400_frame_paths(void) {
    char frame[4][24] = {{0}};
    char hard_d[49] = {0};
    char soft_d[49] = {0};
    mbe_soft_bit soft_frame[4][24];
    mbe_process_result hard_result;
    mbe_process_result soft_result;
    mbe_process_result data_result;
    float out_f[160];
    short out_s[160];
    char status[256];
    int ret;
    mbe_parms cur, prev, enh;

    frame[0][0] = 1;
    frame[1][7] = 1;
    frame[2][3] = 1;
    frame[3][11] = 1;
    const char (*const_frame)[24] = (const char (*)[24])frame;
    soft_from_bits(&frame[0][0], &soft_frame[0][0], (size_t)4 * 24u);
    const mbe_soft_bit(*const_soft_frame)[24] = (const mbe_soft_bit(*)[24])soft_frame;

    int hard_ret = mbe_decodeAmbe3600x2400Frame(const_frame, hard_d, &hard_result);
    int soft_ret = mbe_decodeAmbe3600x2400SoftFrame(const_soft_frame, soft_d, &soft_result);
    assert_result_total(&hard_result, hard_ret);
    assert_result_total(&soft_result, soft_ret);
    assert((hard_result.flags & MBE_PROCESS_FLAG_C0_VALID) != 0u);
    assert((soft_result.flags & MBE_PROCESS_FLAG_SOFT_INPUT) != 0u);
    assert((soft_result.flags & MBE_PROCESS_FLAG_C0_VALID) != 0u);

    init_params(&cur, &prev, &enh);
    memset(status, 0, sizeof(status));
    data_result = hard_result;
    ret = mbe_processAmbe2400Dataf(out_f, &data_result, hard_d, &cur, &prev, &enh);
    assert_result_total(&data_result, ret);
    mbe_formatProcessResult(status, sizeof(status), &data_result);
    assert_float_pcm_sane(out_f);
    assert_status_terminated(status, sizeof(status));

    init_params(&cur, &prev, &enh);
    memset(status, 0, sizeof(status));
    data_result = hard_result;
    ret = mbe_processAmbe2400Data(out_s, &data_result, hard_d, &cur, &prev, &enh);
    assert_result_total(&data_result, ret);
    mbe_formatProcessResult(status, sizeof(status), &data_result);
    assert_status_terminated(status, sizeof(status));

    init_params(&cur, &prev, &enh);
    data_result = hard_result;
    ret = mbe_processAmbe2400Dataf(out_f, &data_result, hard_d, &cur, &prev, &enh);
    assert_result_total(&data_result, ret);
    assert_float_pcm_sane(out_f);

    init_params(&cur, &prev, &enh);
    data_result = hard_result;
    ret = mbe_processAmbe2400Data(out_s, &data_result, hard_d, &cur, &prev, &enh);
    assert_result_total(&data_result, ret);

    init_params(&cur, &prev, &enh);
    memset(status, 0, sizeof(status));
    ret = mbe_processAmbe3600x2400Framef(out_f, &hard_result, const_frame, hard_d, &cur, &prev, &enh);
    assert_result_total(&hard_result, ret);
    mbe_formatProcessResult(status, sizeof(status), &hard_result);
    assert_float_pcm_sane(out_f);
    assert_status_terminated(status, sizeof(status));

    init_params(&cur, &prev, &enh);
    memset(status, 0, sizeof(status));
    ret = mbe_processAmbe3600x2400Frame(out_s, &hard_result, const_frame, hard_d, &cur, &prev, &enh);
    assert_result_total(&hard_result, ret);
    mbe_formatProcessResult(status, sizeof(status), &hard_result);
    assert_status_terminated(status, sizeof(status));

    init_params(&cur, &prev, &enh);
    ret = mbe_processAmbe3600x2400SoftFramef(out_f, &soft_result, const_soft_frame, soft_d, &cur, &prev, &enh);
    assert_result_total(&soft_result, ret);
    assert((soft_result.flags & MBE_PROCESS_FLAG_SOFT_INPUT) != 0u);
    assert_float_pcm_sane(out_f);

    init_params(&cur, &prev, &enh);
    ret = mbe_processAmbe3600x2400SoftFrame(out_s, &soft_result, const_soft_frame, soft_d, &cur, &prev, &enh);
    assert_result_total(&soft_result, ret);
    assert((soft_result.flags & MBE_PROCESS_FLAG_SOFT_INPUT) != 0u);
}

static void
test_imbe7200_frame_paths(void) {
    char frame[8][23] = {{0}};
    char hard_d[88] = {0};
    char soft_d[88] = {0};
    mbe_soft_bit soft_frame[8][23];
    mbe_process_result hard_result;
    mbe_process_result soft_result;
    mbe_process_result data_result;
    float out_f[160];
    short out_s[160];
    char status[256];
    int ret;
    mbe_parms cur, prev, enh;

    frame[0][22] = 1;
    frame[2][5] = 1;
    frame[5][9] = 1;
    frame[7][2] = 1;
    const char (*const_frame)[23] = (const char (*)[23])frame;
    soft_from_bits(&frame[0][0], &soft_frame[0][0], (size_t)8 * 23u);
    const mbe_soft_bit(*const_soft_frame)[23] = (const mbe_soft_bit(*)[23])soft_frame;

    int hard_ret = mbe_decodeImbe7200x4400Frame(const_frame, hard_d, &hard_result);
    int soft_ret = mbe_decodeImbe7200x4400SoftFrame(const_soft_frame, soft_d, &soft_result);
    assert_result_total(&hard_result, hard_ret);
    assert_result_total(&soft_result, soft_ret);
    assert((hard_result.flags & MBE_PROCESS_FLAG_C0_VALID) != 0u);
    assert((hard_result.flags & MBE_PROCESS_FLAG_C4_VALID) != 0u);
    assert((soft_result.flags & MBE_PROCESS_FLAG_SOFT_INPUT) != 0u);
    assert((soft_result.flags & MBE_PROCESS_FLAG_C4_VALID) != 0u);

    init_params(&cur, &prev, &enh);
    memset(status, 0, sizeof(status));
    data_result = hard_result;
    ret = mbe_processImbe4400Dataf(out_f, &data_result, hard_d, &cur, &prev, &enh);
    assert_result_total(&data_result, ret);
    mbe_formatProcessResult(status, sizeof(status), &data_result);
    assert_float_pcm_sane(out_f);
    assert_status_terminated(status, sizeof(status));

    init_params(&cur, &prev, &enh);
    memset(status, 0, sizeof(status));
    data_result = hard_result;
    ret = mbe_processImbe4400Data(out_s, &data_result, hard_d, &cur, &prev, &enh);
    assert_result_total(&data_result, ret);
    mbe_formatProcessResult(status, sizeof(status), &data_result);
    assert_status_terminated(status, sizeof(status));

    init_params(&cur, &prev, &enh);
    data_result = hard_result;
    ret = mbe_processImbe4400Dataf(out_f, &data_result, hard_d, &cur, &prev, &enh);
    assert_result_total(&data_result, ret);
    assert_float_pcm_sane(out_f);

    init_params(&cur, &prev, &enh);
    data_result = hard_result;
    ret = mbe_processImbe4400Data(out_s, &data_result, hard_d, &cur, &prev, &enh);
    assert_result_total(&data_result, ret);

    init_params(&cur, &prev, &enh);
    memset(status, 0, sizeof(status));
    ret = mbe_processImbe7200x4400Framef(out_f, &hard_result, const_frame, hard_d, &cur, &prev, &enh);
    assert_result_total(&hard_result, ret);
    mbe_formatProcessResult(status, sizeof(status), &hard_result);
    assert_float_pcm_sane(out_f);
    assert_status_terminated(status, sizeof(status));

    init_params(&cur, &prev, &enh);
    memset(status, 0, sizeof(status));
    ret = mbe_processImbe7200x4400Frame(out_s, &hard_result, const_frame, hard_d, &cur, &prev, &enh);
    assert_result_total(&hard_result, ret);
    mbe_formatProcessResult(status, sizeof(status), &hard_result);
    assert_status_terminated(status, sizeof(status));

    init_params(&cur, &prev, &enh);
    ret = mbe_processImbe7200x4400SoftFramef(out_f, &soft_result, const_soft_frame, soft_d, &cur, &prev, &enh);
    assert_result_total(&soft_result, ret);
    assert((soft_result.flags & MBE_PROCESS_FLAG_SOFT_INPUT) != 0u);
    assert_float_pcm_sane(out_f);

    init_params(&cur, &prev, &enh);
    ret = mbe_processImbe7200x4400SoftFrame(out_s, &soft_result, const_soft_frame, soft_d, &cur, &prev, &enh);
    assert_result_total(&soft_result, ret);
    assert((soft_result.flags & MBE_PROCESS_FLAG_SOFT_INPUT) != 0u);
}

static void
test_imbe7100_frame_paths(void) {
    char frame[7][24] = {{0}};
    char hard_d[88] = {0};
    char soft_d[88] = {0};
    mbe_soft_bit soft_frame[7][24];
    mbe_process_result hard_result;
    mbe_process_result soft_result;
    float out_f[160];
    short out_s[160];
    char status[256];
    int ret;
    mbe_parms cur, prev, enh;

    frame[0][18] = 1;
    frame[1][4] = 1;
    frame[4][6] = 1;
    frame[6][2] = 1;
    const char (*const_frame)[24] = (const char (*)[24])frame;
    soft_from_bits(&frame[0][0], &soft_frame[0][0], (size_t)7 * 24u);
    const mbe_soft_bit(*const_soft_frame)[24] = (const mbe_soft_bit(*)[24])soft_frame;

    int hard_ret = mbe_decodeImbe7100x4400Frame(const_frame, hard_d, &hard_result);
    int soft_ret = mbe_decodeImbe7100x4400SoftFrame(const_soft_frame, soft_d, &soft_result);
    assert_result_total(&hard_result, hard_ret);
    assert_result_total(&soft_result, soft_ret);
    assert((hard_result.flags & MBE_PROCESS_FLAG_C0_VALID) != 0u);
    assert((hard_result.flags & MBE_PROCESS_FLAG_C4_VALID) != 0u);
    assert((soft_result.flags & MBE_PROCESS_FLAG_SOFT_INPUT) != 0u);
    assert((soft_result.flags & MBE_PROCESS_FLAG_C4_VALID) != 0u);

    init_params(&cur, &prev, &enh);
    memset(status, 0, sizeof(status));
    ret = mbe_processImbe7100x4400Framef(out_f, &hard_result, const_frame, hard_d, &cur, &prev, &enh);
    assert_result_total(&hard_result, ret);
    mbe_formatProcessResult(status, sizeof(status), &hard_result);
    assert_float_pcm_sane(out_f);
    assert_status_terminated(status, sizeof(status));

    init_params(&cur, &prev, &enh);
    memset(status, 0, sizeof(status));
    ret = mbe_processImbe7100x4400Frame(out_s, &hard_result, const_frame, hard_d, &cur, &prev, &enh);
    assert_result_total(&hard_result, ret);
    mbe_formatProcessResult(status, sizeof(status), &hard_result);
    assert_status_terminated(status, sizeof(status));

    init_params(&cur, &prev, &enh);
    ret = mbe_processImbe7100x4400SoftFramef(out_f, &soft_result, const_soft_frame, soft_d, &cur, &prev, &enh);
    assert_result_total(&soft_result, ret);
    assert((soft_result.flags & MBE_PROCESS_FLAG_SOFT_INPUT) != 0u);
    assert_float_pcm_sane(out_f);

    init_params(&cur, &prev, &enh);
    ret = mbe_processImbe7100x4400SoftFrame(out_s, &soft_result, const_soft_frame, soft_d, &cur, &prev, &enh);
    assert_result_total(&soft_result, ret);
    assert((soft_result.flags & MBE_PROCESS_FLAG_SOFT_INPUT) != 0u);
}

enum fixture_mode { IMBE7200, IMBE7100, AMBE2450, AMBE2400 };

/* NaN, read from the bit pattern: a float compared with itself is folded
 * away where the compiler assumes finite math. */
static int
is_nan_bits(float x) {
    uint32_t bits;
    memcpy(&bits, &x, sizeof(bits));
    return (bits & UINT32_C(0x7FFFFFFF)) > UINT32_C(0x7F800000);
}

/* The rule of the D-STAR, AMBE 3600x2450 and P25 short entry points,
 * rendered independently: 7x, NaN 0, rounded to nearest with halves away
 * from zero (roundf), saturated at int16's range (-32768, +32767). */
static short
round_pcm_sample(float sample) {
    /* Stored to a volatile float: excess precision (x87) must not keep a
     * product the float product is not. */
    volatile float scaled = sample * 7.0f;
    float value = scaled;
    if (is_nan_bits(value)) {
        value = 0.0f;
    }
    value = roundf(value);
    if (value > 32767.0f) {
        value = 32767.0f;
    } else if (value < -32768.0f) {
        value = -32768.0f;
    }
    return (short)value;
}

/* The 16-bit samples a codec's short entry points return for its float output:
 * the D-STAR, AMBE 3600x2450 and P25 (IMBE 7200x4400) paths round to nearest,
 * the ProVoice (IMBE 7100x4400) paths truncate as mbe_floattoshort() does.
 * Returns how many samples differ from truncation. */
static int
short_from_float(enum fixture_mode mode, const float* pcm, short* out) {
    short truncated[160];
    int differ = 0;
    mbe_floattoshort(pcm, truncated);
    for (int i = 0; i < 160; ++i) {
        out[i] = (mode == IMBE7100) ? truncated[i] : round_pcm_sample(pcm[i]);
        differ += out[i] != truncated[i];
    }
    return differ;
}

static const struct {
    const char* name;
    size_t data_count;
    size_t frame_count;
    int columns;
    int ecc_rows;
} fixture_modes[] = {
    {"imbe7200", 88, 184, 23, 7},
    {"imbe7100", 88, 168, 24, 6},
    {"ambe2450", 49, 96, 24, 2},
    {"ambe2400", 49, 96, 24, 2},
};

static void
tagged_data(char* data, size_t count, unsigned tag) {
    /* Nonperiodic payloads expose misplaced bits in the variable-K permutation. */
    unsigned state = 0x9e3779b9u ^ tag;
    for (size_t i = 0; i < count; ++i) {
        state ^= state << 13;
        state ^= state >> 17;
        state ^= state << 5;
        data[i] = (char)(state & 1u);
    }
}

/* D-STAR's fr[2][10], at index 58 of the 96 cells: the scrambled even
 * parity of C1 for parameter bits `data`, computed apart from the library.
 * The (23,12) word of bits 12 to 23 is the data times x^11 plus the
 * remainder by the generator polynomial 0xC75; the sequence is seeded from
 * bits 0 to 11 (pr[0] = 16 * data, pr[k] = 173 pr[k - 1] + 13849 mod 65536)
 * and its 24th step's top bit scrambles the parity. */
#define DSTAR_PARITY_CELL ((2 * 24) + 10)

static char
dstar_c1_parity(const char data[49]) {
    uint32_t c0 = 0, c1 = 0;
    for (int i = 0; i < 12; ++i) {
        c0 = (c0 << 1) | (uint32_t)(data[i] & 1);
        c1 = (c1 << 1) | (uint32_t)(data[12 + i] & 1);
    }
    uint32_t rem = c1 << 11;
    for (int b = 22; b >= 11; --b) {
        if ((rem >> b) & 1u) {
            rem ^= 0xC75u << (b - 11);
        }
    }
    const uint32_t word = (c1 << 11) | rem;
    uint32_t parity = 0;
    for (int i = 0; i < 23; ++i) {
        parity ^= (word >> i) & 1u;
    }
    uint32_t pr = 16u * c0;
    for (int k = 1; k <= 24; ++k) {
        pr = ((173u * pr) + 13849u) & 0xffffu;
    }
    return (char)(parity ^ (pr >> 15));
}

/* The fixture builder's D-STAR frames are the public encoder's, and rate
 * 33's layout in every cell but fr[2][10], which carries C1's scrambled
 * parity in place of parameter bit 24. */
static void
test_fixture_dstar_frames(void) {
    for (unsigned tag = 0; tag < 512; ++tag) {
        char data[49], dstar[96], r33[96], encoded[4][24];
        tagged_data(data, sizeof(data), 0x2400u + tag);
        assert_status(mbe_quality_frame_from_data("ambe2400", data, sizeof(data), dstar, sizeof(dstar)), 96);
        assert_status(mbe_quality_frame_from_data("ambe2450", data, sizeof(data), r33, sizeof(r33)), 96);
        assert_status(mbe_encodeAmbe3600x2400Frame(data, encoded), 0);
        for (int c = 0; c < 96; ++c) {
            assert(dstar[c] == encoded[c / 24][c % 24]);
            if (c != DSTAR_PARITY_CELL) {
                assert(dstar[c] == r33[c]);
            }
        }
        assert(r33[DSTAR_PARITY_CELL] == data[24]);
        assert(encoded[2][10] == dstar_c1_parity(data));
        assert(dstar[DSTAR_PARITY_CELL] == dstar_c1_parity(data));
    }
}

static int
decode_fixture(enum fixture_mode mode, const char* frame, char* data, mbe_process_result* result, int soft) {
    mbe_soft_bit reliability[184];
    if (soft) {
        soft_from_bits(frame, reliability, fixture_modes[mode].frame_count);
    }
    switch (mode) {
        case IMBE7200:
            return soft ? mbe_decodeImbe7200x4400SoftFrame((const mbe_soft_bit(*)[23])reliability, data, result)
                        : mbe_decodeImbe7200x4400Frame((const char (*)[23])frame, data, result);
        case IMBE7100:
            return soft ? mbe_decodeImbe7100x4400SoftFrame((const mbe_soft_bit(*)[24])reliability, data, result)
                        : mbe_decodeImbe7100x4400Frame((const char (*)[24])frame, data, result);
        case AMBE2450:
            return soft ? mbe_decodeAmbe3600x2450SoftFrame((const mbe_soft_bit(*)[24])reliability, data, result)
                        : mbe_decodeAmbe3600x2450Frame((const char (*)[24])frame, data, result);
        case AMBE2400:
            return soft ? mbe_decodeAmbe3600x2400SoftFrame((const mbe_soft_bit(*)[24])reliability, data, result)
                        : mbe_decodeAmbe3600x2400Frame((const char (*)[24])frame, data, result);
    }
    assert(0);
    return MBE_STATUS_INVALID_ARGUMENT;
}

static void
assert_same_result(const mbe_process_result* hard, const mbe_process_result* other, int soft) {
    assert(hard->c0_errors == other->c0_errors);
    assert(hard->protected_errors == other->protected_errors);
    assert(hard->c4_errors == other->c4_errors);
    assert(hard->total_errors == other->total_errors);
    assert(other->flags == (hard->flags | (soft ? MBE_PROCESS_FLAG_SOFT_INPUT : 0u)));
}

static void
assert_decoded_fixture(enum fixture_mode mode, const char* frame, const char* expected, int c0, int protected, int c4) {
    /* Each decode starts on a buffer of no bits, so that the comparison shows it wrote every one. */
    char data[88];
    mbe_process_result hard, soft;
    memset(data, 2, sizeof(data));
    int ret = decode_fixture(mode, frame, data, &hard, 0);
    assert_result_total(&hard, ret);
    assert(ret == c0 + protected);
    assert(hard.c0_errors == c0);
    assert(hard.protected_errors == protected);
    assert(hard.c4_errors == c4);
    assert(hard.flags
           == (MBE_PROCESS_FLAG_C0_VALID | (mode <= IMBE7100 ? MBE_PROCESS_FLAG_C4_VALID : 0u)
               | (mode == IMBE7100 ? MBE_PROCESS_FLAG_PROVOICE : 0u)));
    assert(memcmp(data, expected, fixture_modes[mode].data_count) == 0);
    memset(data, 2, sizeof(data));
    ret = decode_fixture(mode, frame, data, &soft, 1);
    assert_result_total(&soft, ret);
    assert_same_result(&hard, &soft, 1);
    assert(memcmp(data, expected, fixture_modes[mode].data_count) == 0);
}

static void
test_fixture_validation(void) {
    char data[89] = {0};
    char frame[184];
    char saved[184];
    memset(frame, 0x5a, sizeof(frame));
    memcpy(saved, frame, sizeof(saved));
    assert_status(mbe_quality_frame_from_data(NULL, data, 88, frame, sizeof(frame)), MBE_STATUS_INVALID_ARGUMENT);
    assert(memcmp(frame, saved, sizeof(frame)) == 0);
    assert_status(mbe_quality_frame_from_data("IMBE7200", data, 88, frame, sizeof(frame)), MBE_STATUS_INVALID_ARGUMENT);
    assert(memcmp(frame, saved, sizeof(frame)) == 0);
    assert_status(mbe_quality_frame_from_data("", data, 88, frame, sizeof(frame)), MBE_STATUS_INVALID_ARGUMENT);
    assert(memcmp(frame, saved, sizeof(frame)) == 0);
    for (int mode = IMBE7200; mode <= AMBE2400; ++mode) {
        const char* codec = fixture_modes[mode].name;
        size_t count = fixture_modes[mode].data_count;
        size_t capacity = fixture_modes[mode].frame_count;
        assert_status(mbe_quality_frame_from_data(codec, NULL, count, frame, capacity), MBE_STATUS_INVALID_ARGUMENT);
        assert(memcmp(frame, saved, sizeof(frame)) == 0);
        assert_status(mbe_quality_frame_from_data(codec, data, count, NULL, capacity), MBE_STATUS_INVALID_ARGUMENT);
        assert_status(mbe_quality_frame_from_data(codec, data, 0, frame, capacity), MBE_STATUS_INVALID_ARGUMENT);
        assert(memcmp(frame, saved, sizeof(frame)) == 0);
        assert_status(mbe_quality_frame_from_data(codec, data, count - 1, frame, capacity),
                      MBE_STATUS_INVALID_ARGUMENT);
        assert(memcmp(frame, saved, sizeof(frame)) == 0);
        assert_status(mbe_quality_frame_from_data(codec, data, count + 1, frame, capacity),
                      MBE_STATUS_INVALID_ARGUMENT);
        assert(memcmp(frame, saved, sizeof(frame)) == 0);
        assert_status(mbe_quality_frame_from_data(codec, data, count, frame, capacity - 1),
                      MBE_STATUS_INVALID_ARGUMENT);
        assert(memcmp(frame, saved, sizeof(frame)) == 0);
        for (size_t i = 0; i < count; ++i) {
            data[i] = (i & 1u) ? (char)-1 : 2;
            assert_status(mbe_quality_frame_from_data(codec, data, count, frame, capacity), MBE_STATUS_INVALID_BITS);
            assert(memcmp(frame, saved, sizeof(frame)) == 0);
            data[i] = 0;
        }
    }
}

static void
test_fixture_ecc(void) {
    char data[88], frame[184], damaged[184];
    for (int mode = IMBE7200; mode <= AMBE2400; ++mode) {
        for (unsigned tag = 0; tag < 3; ++tag) {
            tagged_data(data, fixture_modes[mode].data_count, tag);
            int count = mbe_quality_frame_from_data(fixture_modes[mode].name, data, fixture_modes[mode].data_count,
                                                    frame, sizeof(frame));
            assert(count == (int)fixture_modes[mode].frame_count);
            for (int i = 0; i < count; ++i) {
                assert(frame[i] == 0 || frame[i] == 1);
            }
            if (mode == AMBE2400) {
                /* D-STAR's fr[2][10] carries C1's scrambled parity, which
                 * decodes as parameter bit 24 in place of the bit sent. */
                assert(frame[DSTAR_PARITY_CELL] == dstar_c1_parity(data));
                data[24] = dstar_c1_parity(data);
            }
            assert_decoded_fixture((enum fixture_mode)mode, frame, data, 0, 0, 0);
            for (int row = 0; row < fixture_modes[mode].ecc_rows; ++row) {
                int first = 0;
                int end = row < 4 ? 23 : 15;
                if (mode == IMBE7100 && row < 2) {
                    first = 1;
                    end = row == 0 ? 19 : 24;
                } else if (mode >= AMBE2450 && row == 0) {
                    end = 24; /* Include the AMBE C0 overall parity bit. */
                }
                for (int column = first; column < end; ++column) {
                    memcpy(damaged, frame, (size_t)count);
                    damaged[row * fixture_modes[mode].columns + column] ^= 1;
                    /* Golay reports corrected data bits, not parity-bit damage.
                     * Both AMBE rates count every damaged bit of either
                     * codeword (TIA-102.BABA-1 5.5; D-STAR's error-level
                     * mute adds them up, #155). */
                    int errors = row >= 4 || column - first >= 11;
                    if (mode >= AMBE2450) {
                        errors = 1;
                    }
                    assert_decoded_fixture((enum fixture_mode)mode, damaged, data, row == 0 ? errors : 0,
                                           row != 0 ? errors : 0, mode <= IMBE7100 && row == 4);
                }
            }
        }
    }
}

/*
 * Every pattern of two and of three bit errors in each Golay (23,12) vector of
 * a P25 frame decodes to the parameter bits that were sent, by hard decisions
 * and by fully reliable soft ones (test_fixture_ecc() holds the single
 * errors). The frame comes from the public encoder. An error in c1..c3 is a
 * flip of a modulated bit, which the demodulation leaves at its place. The
 * counts are those the library reports for these vectors, the corrected data
 * bits (columns 11 to 22). Three errors are what the code is sure to correct
 * by hard decisions, and by soft ones that are all equally reliable, so this
 * is every pattern within that radius; what the soft decoder recovers beyond
 * it from unequal reliabilities is test_ecc's.
 *
 * With hard decisions DVSI's decoder often does not play a frame of its P25
 * test vectors as sent when one of the frame's Golay vectors holds exactly two
 * bit errors; this library does not follow it there (docs/dvsi-parity.md,
 * "December 2026: P25 under channel errors").
 */
static void
test_imbe7200_golay_error_patterns(void) {
    /* The damaged frame is one object of 8 x 23 bits, as the decoders read it. */
    char data[88], frame[8][23], damaged[184];
    for (unsigned tag = 0; tag < 3; ++tag) {
        tagged_data(data, sizeof(data), 0x25u + tag);
        const int status = mbe_encodeImbe7200x4400Frame(data, frame);
        assert_status_ok(status);
        for (size_t row = 0; row < 4; ++row) {
            char* const vector = damaged + (row * 23u);
            for (size_t a = 0; a < 23; ++a) {
                for (size_t b = a + 1; b < 23; ++b) {
                    /* c == b: the pair alone; c > b: the triple. */
                    for (size_t c = b; c < 23; ++c) {
                        memcpy(damaged, frame, sizeof(damaged));
                        vector[a] ^= 1;
                        vector[b] ^= 1;
                        int errors = (a >= 11) + (b >= 11);
                        if (c > b) {
                            vector[c] ^= 1;
                            errors += (c >= 11);
                        }
                        assert_decoded_fixture(IMBE7200, damaged, data, row == 0 ? errors : 0, row != 0 ? errors : 0,
                                               0);
                    }
                }
            }
        }
    }
}

/*
 * Route the AMBE 2450 sequence through TIA-102.BABA-1 frame types so every API
 * path is compared across them: frames 2-3 are the standard DVSI silence
 * vector (synthesized, history frozen), so frame 4 is voice decoded against
 * frame 1's history; frame 6 is an erasure (b0 = 121, u0 tone bits clear,
 * repeated), so frame 7 is voice decoded against frame 5's history.
 */
static void
override_parameters(enum fixture_mode mode, int n, char* parameters) {
    static const unsigned char dvsi_silence[7] = {0xF8, 0x01, 0xA9, 0x9F, 0x8C, 0xE0, 0x80};
    if (mode != AMBE2450) {
        return;
    }
    if (n == 2 || n == 3) {
        for (int i = 0; i < 49; ++i) {
            parameters[i] = (char)((dvsi_silence[i / 8] >> (7 - (i % 8))) & 1);
        }
    } else if (n == 6) {
        memset(parameters, 0, 49);
        parameters[0] = 1; /* b0 = 1111001b = 121 */
        parameters[1] = 1;
        parameters[2] = 1;
        parameters[3] = 1;
        parameters[39] = 1;
    }
}

/* The overridden AMBE 2450 frames must actually take the silence and erasure paths. */
static void
assert_override_flags(enum fixture_mode mode, int n, const mbe_process_result* result) {
    if (mode != AMBE2450) {
        return;
    }
    if (n == 2 || n == 3) {
        assert((result->flags & MBE_PROCESS_FLAG_SILENCE) != 0u);
    } else if (n == 6) {
        assert((result->flags & (MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_REPEAT))
               == (MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_REPEAT));
    } else {
        assert((result->flags & (MBE_PROCESS_FLAG_SILENCE | MBE_PROCESS_FLAG_REPEAT)) == 0u);
    }
}

/*
 * Run each API over the same sequence, not just a cold first frame. The first
 * three frames establish synthesis history; later frames exercise corrected
 * C0/protected (and IMBE C4) context without comparing noisy modes to each other.
 */
#define DEFINE_FRAME_EQUIVALENCE(NAME, MODE, COLS, FRAME_API, DATA_API)                                                \
    static void NAME(void) {                                                                                           \
        char frames[8][184], parameters[8][88], decoded[88];                                                           \
        float expected_f[8][160], pcm[160];                                                                            \
        short expected_s[8][160], pcm_s[160];                                                                          \
        mbe_process_result expected_result[8], result;                                                                 \
        mbe_soft_bit soft[184];                                                                                        \
        mbe_parms cur, prev, enh;                                                                                      \
        int rounded = 0;                                                                                               \
        for (int n = 0; n < 8; ++n) {                                                                                  \
            tagged_data(parameters[n], fixture_modes[MODE].data_count, (unsigned)n);                                   \
            memset(parameters[n], 0, 6); /* Keep the fundamental in the ordinary speech range. */                      \
            override_parameters(MODE, n, parameters[n]);                                                               \
            assert_status(mbe_quality_frame_from_data(fixture_modes[MODE].name, parameters[n],                         \
                                                      fixture_modes[MODE].data_count, frames[n], sizeof(frames[n])),   \
                          (int)fixture_modes[MODE].frame_count);                                                       \
            if ((MODE) == AMBE2400) {                                                                                  \
                /* D-STAR's fr[2][10] carries C1's scrambled parity: bit 24 decodes as that. */                        \
                assert(frames[n][DSTAR_PARITY_CELL] == dstar_c1_parity(parameters[n]));                                \
                parameters[n][24] = dstar_c1_parity(parameters[n]);                                                    \
            }                                                                                                          \
            if (n == 4) {                                                                                              \
                frames[n][(MODE) == IMBE7100 ? 12 : 11] ^= 1;                                                          \
            } else if (n == 5) {                                                                                       \
                frames[n][(COLS) + ((MODE) == IMBE7100 ? 12 : 11)] ^= 1;                                               \
            } else if (n == 6 && (MODE) <= IMBE7100) {                                                                 \
                frames[n][(size_t)4 * (COLS)] ^= 1;                                                                    \
            }                                                                                                          \
        }                                                                                                              \
        for (int path = 0; path < 6; ++path) {                                                                         \
            init_params(&cur, &prev, &enh);                                                                            \
            for (int n = 0; n < 8; ++n) {                                                                              \
                int ret;                                                                                               \
                soft_from_bits(frames[n], soft, fixture_modes[MODE].frame_count);                                      \
                switch (path) {                                                                                        \
                    case 0:                                                                                            \
                        ret = FRAME_API##Framef(pcm, &result, (const char (*)[COLS])frames[n], decoded, &cur, &prev,   \
                                                &enh);                                                                 \
                        break;                                                                                         \
                    case 1:                                                                                            \
                        ret = FRAME_API##Frame(pcm_s, &result, (const char (*)[COLS])frames[n], decoded, &cur, &prev,  \
                                               &enh);                                                                  \
                        break;                                                                                         \
                    case 2:                                                                                            \
                        ret = FRAME_API##SoftFramef(pcm, &result, (const mbe_soft_bit(*)[COLS])soft, decoded, &cur,    \
                                                    &prev, &enh);                                                      \
                        break;                                                                                         \
                    case 3:                                                                                            \
                        ret = FRAME_API##SoftFrame(pcm_s, &result, (const mbe_soft_bit(*)[COLS])soft, decoded, &cur,   \
                                                   &prev, &enh);                                                       \
                        break;                                                                                         \
                    default:                                                                                           \
                        ret = decode_fixture(MODE, frames[n], decoded, &result, 0);                                    \
                        assert(ret >= 0);                                                                              \
                        ret = path == 4 ? DATA_API##Dataf(pcm, &result, decoded, &cur, &prev, &enh)                    \
                                        : DATA_API##Data(pcm_s, &result, decoded, &cur, &prev, &enh);                  \
                        break;                                                                                         \
                }                                                                                                      \
                assert_result_total(&result, ret);                                                                     \
                assert_override_flags(MODE, n, &result);                                                               \
                assert(memcmp(decoded, parameters[n], fixture_modes[MODE].data_count) == 0);                           \
                if ((path & 1) == 0) {                                                                                 \
                    assert_float_pcm_sane(pcm);                                                                        \
                    rounded += short_from_float(MODE, pcm, pcm_s);                                                     \
                }                                                                                                      \
                if (path == 0) {                                                                                       \
                    memcpy(expected_f[n], pcm, sizeof(pcm));                                                           \
                    memcpy(expected_s[n], pcm_s, sizeof(pcm_s));                                                       \
                    expected_result[n] = result;                                                                       \
                } else {                                                                                               \
                    assert_same_result(&expected_result[n], &result, path == 2 || path == 3);                          \
                    assert(memcmp(expected_s[n], pcm_s, sizeof(pcm_s)) == 0);                                          \
                    if ((path & 1) == 0) {                                                                             \
                        assert(float_array_equal_exact(expected_f[n], pcm, 160));                                      \
                    }                                                                                                  \
                }                                                                                                      \
            }                                                                                                          \
        }                                                                                                              \
        /* The fixture tells rounding from truncation on the rounding paths. */                                        \
        assert(((MODE) == IMBE7100) ? rounded == 0 : rounded > 0);                                                     \
    }

DEFINE_FRAME_EQUIVALENCE(test_imbe7200_equivalence, IMBE7200, 23, mbe_processImbe7200x4400, mbe_processImbe4400)
DEFINE_FRAME_EQUIVALENCE(test_imbe7100_equivalence, IMBE7100, 24, mbe_processImbe7100x4400, mbe_processImbe4400)
DEFINE_FRAME_EQUIVALENCE(test_ambe2450_equivalence, AMBE2450, 24, mbe_processAmbe3600x2450, mbe_processAmbe2450)
DEFINE_FRAME_EQUIVALENCE(test_ambe2400_equivalence, AMBE2400, 24, mbe_processAmbe3600x2400, mbe_processAmbe2400)
#undef DEFINE_FRAME_EQUIVALENCE

/* TIA-102.BABA eq 46's fundamental for P25 pitch code b0, as the decoder
 * computes it, in float; and the pitch the P25 decoder stores for it, eq 46's
 * f0 floored to a grid of 2^-19 cycle per sample, as w0, in double and
 * rounded to float once (imbe7200x4400.c, imbe_grid_fundamental()). */
static float
imbe_nominal_w0(int b0) {
    return (float)(4 * M_PI) / (float)((float)b0 + 39.5);
}

static float
imbe_p25_w0(int b0) {
    const double steps = floor(2097152.0 / (double)((2 * b0) + 79));
    return (float)(2.0 * M_PI * steps / 524288.0);
}

/* The grid's largest relative deficit from eq 46 over b0 0..207 is 2.26e-4
 * (b0 201): no P25 pitch is further than that below the nominal one, and none
 * above it. */
#define IMBE_GRID_DEFICIT_MAX 2.26e-4

/* Whether a lies within an ulp of float of b (not bit for bit: a fast-math
 * build may evaluate the library's expressions otherwise than this test). */
static int
within_an_ulp(float a, float b) {
    const double ulp = (double)nextafterf(fabsf(b), INFINITY) - (double)fabsf(b);
    return fabs((double)a - (double)b) <= ulp;
}

static void
test_imbe_fundamental_roundtrip(void) {
    static const unsigned b0_indices[] = {0, 1, 2, 3, 4, 5, 85, 86};
    char data[88], frame7200[184], frame7100[184], decoded[88];
    float pcm7200[160], pcm7100[160], warm_pcm[160];
    mbe_parms warm_cur, warm_prev, warm_enh, cur, prev, enh;
    mbe_process_result result7200, result7100;
    char warm_data[88] = {0};

    init_params(&warm_cur, &warm_prev, &warm_enh);
    for (int n = 0; n < 3; ++n) {
        mbe_initProcessResult(&result7200);
        const int warm_ret =
            mbe_processImbe4400Dataf(warm_pcm, &result7200, warm_data, &warm_cur, &warm_prev, &warm_enh);
        assert(warm_ret == 0);
        (void)warm_ret;
    }
    /* Exhaustive b0 covers every K transition, including out-of-speech indices.
     * Seven bit planes uniquely tag all payload positions and vary the status
     * bit. Framef below verifies each round trip; soft ECC is covered separately. */
    for (unsigned b0 = 0; b0 < 256; ++b0) {
        for (unsigned tag = 0; tag < 7; ++tag) {
            for (unsigned i = 0; i < sizeof(data); ++i) {
                data[i] = (char)((i >> tag) & 1u);
            }
            for (unsigned i = 0; i < 8; ++i) {
                data[b0_indices[i]] = (char)((b0 >> (7u - i)) & 1u);
            }
            data[87] = (char)(tag & 1u);
            const int bits7200 =
                mbe_quality_frame_from_data("imbe7200", data, sizeof(data), frame7200, sizeof(frame7200));
            const int bits7100 =
                mbe_quality_frame_from_data("imbe7100", data, sizeof(data), frame7100, sizeof(frame7100));
            assert(bits7200 == 184 && bits7100 == 168);
            (void)bits7200;
            (void)bits7100;

            cur = warm_cur;
            prev = warm_prev;
            enh = warm_enh;
            mbe_setThreadRngSeed(0x12345678u);
            const int ret7200 = mbe_processImbe7200x4400Framef(pcm7200, &result7200, (const char (*)[23])frame7200,
                                                               decoded, &cur, &prev, &enh);
            assert(ret7200 == 0);
            (void)ret7200;
            assert(memcmp(decoded, data, sizeof(data)) == 0);
            assert(((result7200.flags & MBE_PROCESS_FLAG_REPEAT) != 0u) == (b0 > 207));
            const mbe_parms p25 = prev;
            /* The soft P25 frame wrapper stores the same pitch. */
            if (tag == 0u) {
                mbe_soft_bit soft7200[184];
                soft_from_bits(frame7200, soft7200, sizeof(soft7200) / sizeof(soft7200[0]));
                cur = warm_cur;
                prev = warm_prev;
                enh = warm_enh;
                const int soft_ret = mbe_processImbe7200x4400SoftFramef(
                    pcm7100, &result7100, (const mbe_soft_bit(*)[23])soft7200, decoded, &cur, &prev, &enh);
                assert(soft_ret == 0);
                (void)soft_ret;
                assert(b0 > 207 || within_an_ulp(prev.w0, imbe_p25_w0((int)b0)));
            }
            cur = warm_cur;
            prev = warm_prev;
            enh = warm_enh;
            mbe_setThreadRngSeed(0x12345678u);
            const int ret7100 = mbe_processImbe7100x4400Framef(pcm7100, &result7100, (const char (*)[24])frame7100,
                                                               decoded, &cur, &prev, &enh);
            assert(ret7100 == 0);
            (void)ret7100;
            assert(memcmp(decoded, data, sizeof(data)) == 0);
            /* Only the ProVoice context flag tells the two results apart. */
            assert((result7100.flags & MBE_PROCESS_FLAG_PROVOICE) != 0u);
            result7100.flags &= ~MBE_PROCESS_FLAG_PROVOICE;
            assert_same_result(&result7200, &result7100, 0);
            assert_float_pcm_sane(pcm7200);
            assert_float_pcm_sane(pcm7100);
            /* The same model but for the pitch: P25 plays DVSI's for b0,
             * ProVoice the nominal one (L and K are the nominal pitch's for
             * both); a repeated frame repeats the same model, which the two
             * render each its own way (P25 under DVSI's low band, ProVoice
             * under the second-order filter at 100 Hz; docs/dvsi-parity.md,
             * "DVSI's low band"), so their samples are not compared. */
            assert(p25.L == prev.L && p25.K == prev.K);
            assert(float_array_equal_exact(p25.log2Ml, prev.log2Ml, 57));
            if (b0 > 207) {
                assert(float_array_equal_exact(&p25.w0, &prev.w0, 1));
            } else {
                /* ProVoice: eq 46's pitch in float. P25: eq 46 on the 2^-19
                 * grid, at or below it by no more than the grid's largest
                 * deficit. */
                const float nominal = imbe_nominal_w0((int)b0);
                assert(within_an_ulp(prev.w0, nominal));
                assert(within_an_ulp(p25.w0, imbe_p25_w0((int)b0)));
                const double ratio = (double)p25.w0 / (4.0 * M_PI / ((double)b0 + 39.5));
                assert(ratio <= 1.0 + 1.0e-7 && 1.0 - ratio <= IMBE_GRID_DEFICIT_MAX * (1.0 + 1.0e-4));
            }
        }
    }
}

/*
 * A repeat plays the repeated model's pitch: a ProVoice stream that repeats
 * its own history (frames with no valid pitch code after ProVoice voice
 * frames) plays and keeps eq 46's nominal pitch, a P25 stream DVSI's. At b0
 * 127, where the two lie 1.19e-4 apart.
 */
static void
test_imbe_repeat_keeps_its_pitch(void) {
    static const unsigned b0_indices[] = {0, 1, 2, 3, 4, 5, 85, 86};
    for (int provoice = 0; provoice < 2; ++provoice) {
        mbe_parms cur, prev, enh;
        init_params(&cur, &prev, &enh);
        for (int f = 0; f < 5; ++f) {
            const unsigned b0 = (f < 3) ? 127u : 250u;
            char data[88] = {0}, frame[184], decoded[88];
            float pcm[160];
            mbe_process_result result;
            for (unsigned i = 0; i < 8; ++i) {
                data[b0_indices[i]] = (char)((b0 >> (7u - i)) & 1u);
            }
            const int bits = mbe_quality_frame_from_data(provoice ? "imbe7100" : "imbe7200", data, sizeof(data), frame,
                                                         sizeof(frame));
            assert(bits == (provoice ? 168 : 184));
            (void)bits;
            const int ret = provoice ? mbe_processImbe7100x4400Framef(pcm, &result, (const char (*)[24])frame, decoded,
                                                                      &cur, &prev, &enh)
                                     : mbe_processImbe7200x4400Framef(pcm, &result, (const char (*)[23])frame, decoded,
                                                                      &cur, &prev, &enh);
            assert(ret == 0);
            (void)ret;
            assert(((result.flags & MBE_PROCESS_FLAG_REPEAT) != 0u) == (b0 > 207u));
            const float want = provoice ? imbe_nominal_w0(127) : imbe_p25_w0(127);
            assert(within_an_ulp(prev.w0, want));
            assert(within_an_ulp(enh.w0, want));
        }
    }
    /* The two pitches are told apart. */
    assert(!within_an_ulp(imbe_nominal_w0(127), imbe_p25_w0(127)));
}

static void
assert_ambe2400_tone_spectrum(const float pcm[20][160], double frequency, int tones_enabled) {
    double energy = 0.0;
    double real = 0.0;
    double imag = 0.0;
    /* The last 16 frames contain an integer number of cycles for IDs 5/6/7. */
    const int count = 16 * 160;
    for (int n = 0; n < count; ++n) {
        double sample = pcm[4 + n / 160][n % 160];
        double phase = 2.0 * 3.14159265358979323846 * frequency * n / 8000.0;
        if (!tones_enabled) {
            assert(sample == 0.0);
        }
        energy += sample * sample;
        real += sample * cos(phase);
        imag += sample * sin(phase);
    }
    if (tones_enabled) {
        assert(energy > 0.0);
        assert(2.0 * (real * real + imag * imag) / (count * energy) > 0.9999);
    }
}

/*
 * Whether the library computes its floats as written. With
 * MBELIB_ENABLE_FAST_MATH, CMake builds the library with fast-math and defines
 * MBELIB_TEST_LIBRARY_FAST_MATH for this test (the compilers' own macros cover
 * a test compiled that way itself): the compiler may then compile a function
 * inlined into one caller otherwise than where this test calls it (MSVC's
 * link-time code generation), so a reference this test renders through the
 * library can differ from the library's own samples by a few units in the last
 * place. Such comparisons are exact in an IEEE build only.
 */
#if defined(MBELIB_TEST_LIBRARY_FAST_MATH) || defined(__FAST_MATH__) || defined(_M_FP_FAST)
#define K_LIBRARY_FAST_MATH 1
#else
#define K_LIBRARY_FAST_MATH 0
#endif

/* Library samples against a reference rendered through the library: bit for
 * bit, or, where `tolerant` (K_LIBRARY_FAST_MATH, passed in so that the bound
 * is computed in both modes), within 1e-5 * (1 + peak), peak the largest
 * magnitude the reference holds. */
static int
samples_match_reference(const float* out, const float* want, size_t count, int tolerant) {
    double peak = 0.0;
    for (size_t i = 0; i < count; ++i) {
        peak = running_max(peak, fabs((double)want[i]));
    }
    const double bound = 1e-5 * (1.0 + peak);
    for (size_t i = 0; i < count; ++i) {
        if (!float_array_equal_exact(&out[i], &want[i], 1)
            && !(tolerant && fabs((double)out[i] - (double)want[i]) <= bound)) {
            return 0;
        }
    }
    return 1;
}

/*
 * Sample t, counted from the first tone frame's start, of the D-STAR single
 * tone of ID 5..7 at `volume` as the library starts every tone that follows a
 * frame that is not a tone frame, a fresh pulse train (DVSI's decoders start a
 * tone so only after a frame with no voiced band, and continue a voiced
 * frame's train into the tone): A cos(2 pi F (t - 16) + p),
 * F = 2048 ID / 2^19 cycle per sample (harmonic ID / 16 + 1 = 1 of the
 * fundamental 2048 ID / 1 steps of 2^-19), p the phase of DVSI's fixed
 * high-pass at F (a third-order Butterworth at 75 Hz: 3 pi / 2 - atan(x) -
 * atan2(x, 1 - x^2), x = F 8000 / 75), A the amplitude of the volume's level (3.540 + 0.35495
 * (volume - 255) dB re an rms of 32768, over the output gain of 7). In double,
 * from the documented formula alone, so that a wrong start phase fails.
 */
static double
ambe2400_fresh_tone(int id, int volume, int t) {
    const double f = (double)(2048 * id) / 524288.0;
    const double x = f * 8000.0 / 75.0;
    const double p = (1.5 * M_PI) - atan(x) - atan2(x, 1.0 - (x * x));
    const double db = 3.540 + (0.35495 * (double)(volume - 255));
    const double amplitude = sqrt(2.0) * 32768.0 * pow(10.0, db / 20.0) / 7.0;
    return amplitude * cos((2.0 * M_PI * f * (double)(t - 16)) + p);
}

/* The tone's amplitude at `volume` (ambe2400_fresh_tone()). */
static double
ambe2400_tone_amplitude(int volume) {
    return sqrt(2.0) * 32768.0 * pow(10.0, (3.540 + (0.35495 * (double)(volume - 255))) / 20.0) / 7.0;
}

/* The frames after the first, by the linked renderer from the state the
 * first left: the stream goes on from the phases its first frame set. */
static void
ambe2400_tone_oracle(float tone[20][160], const char data[49], int id, const mbe_parms* after_first) {
    mbe_parms state = *after_first;
    for (int n = 1; n < 20; ++n) {
        mbe_synthesizeTonefdstar(tone[n], data, &state, id);
    }
}

static void
test_ambe2400_accepted_tones(void) {
    static const int low_indices[] = {9, 42, 43, 10, 11};
    static const double frequencies[] = {156.25, 187.5, 218.75};

    static const struct {
        int c0;
        int protected;
        int accepted;
    } cases[] = {
        /* A tone frame with any correctable errors plays, as on DVSI's
         * AMBE-3000 (#155). */
        {0, 0, 1}, {1, 1, 1}, {2, 0, 1}, {1, 2, 1}, {3, 0, 1}, {0, 3, 1},
    };

    char data[49], frame[96], damaged[96], decoded[49];
    float tone[20][160], pcm[20][160];
    mbe_process_result context, result, frame_result[20];
    mbe_parms cur, prev, enh;

    for (int id = 5; id <= 7; ++id) {
        memset(data, 0, sizeof(data));
        memset(data, 1, 6); /* b0 = 126: bits 0..5 = 1, bit 48 = 0. */
        data[8] = 1;        /* Selector bits 6..8 = 001. */
        for (int bit = 0; bit < 5; ++bit) {
            data[low_indices[bit]] = (char)((id >> (4 - bit)) & 1);
        }
        assert_status(mbe_quality_frame_from_data("ambe2400", data, sizeof(data), frame, sizeof(frame)), 96);
        /* fr[2][10] carries C1's scrambled parity, which decodes as bit 24. */
        assert(frame[DSTAR_PARITY_CELL] == dstar_c1_parity(data));
        data[24] = dstar_c1_parity(data);

        init_params(&cur, &prev, &enh);
        double tone_energy = 0.0;
        for (int n = 0; n < 20; ++n) {
            mbe_synthesizeTonefdstar(tone[n], data, &cur, id);
            for (int i = 0; i < 160; ++i) {
                tone_energy += (double)tone[n][i] * tone[n][i];
            }
        }
        /* The linked renderer is the oracle in both ordinary and NOTONES builds;
         * NOTONES is a private library definition, not a test compile definition. */
        int tones_enabled = tone_energy > 0.0;

        for (size_t c = 0; c < sizeof(cases) / sizeof(cases[0]); ++c) {
            memcpy(damaged, frame, sizeof(damaged));
            for (int bit = 0; bit < cases[c].c0; ++bit) {
                damaged[12 + bit] ^= 1; /* Golay counts corrected data bits, not pairs of parity errors. */
            }
            for (int bit = 0; bit < cases[c].protected; ++bit) {
                damaged[24 + 11 + bit] ^= 1;
            }
            int total = cases[c].c0 + cases[c].protected;
            assert_status(mbe_decodeAmbe3600x2400Frame((const char (*)[24])damaged, decoded, &context), total);
            assert(memcmp(decoded, data, sizeof(data)) == 0);
            assert(context.c0_errors == cases[c].c0);
            assert(context.protected_errors == cases[c].protected);

            /* Framef supplies real ECC context; Dataf must honor that same context. */
            for (int path = 0; path < 2; ++path) {
                init_params(&cur, &prev, &enh);
                for (int n = 0; n < 20; ++n) {
                    int ret;
                    if (path == 0) {
                        ret = mbe_processAmbe3600x2400Framef(pcm[n], &result, (const char (*)[24])damaged, decoded,
                                                             &cur, &prev, &enh);
                    } else {
                        result = context;
                        ret = mbe_processAmbe2400Dataf(pcm[n], &result, decoded, &cur, &prev, &enh);
                    }
                    assert_result_total(&result, ret);
                    assert(ret == total);
                    assert(memcmp(decoded, data, sizeof(data)) == 0);
                    if (n == 0 && cases[c].accepted) {
                        ambe2400_tone_oracle(tone, data, id, &cur);
                    }
                    /* A rejected tone plays as a lost frame: a repeat, muted from the 4th in a
                     * row on, after the 4th's fade-out to DVSI-level noise (int16 0 or +-1). */
                    const unsigned lost = MBE_PROCESS_FLAG_TONE | MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_REPEAT
                                          | ((n >= 3) ? MBE_PROCESS_FLAG_MUTE : 0u);
                    assert(result.flags
                           == (MBE_PROCESS_FLAG_C0_VALID | (cases[c].accepted ? MBE_PROCESS_FLAG_TONE : lost)));
                    assert_float_pcm_sane(pcm[n]);
                    if (cases[c].accepted && tones_enabled) {
                        /* The first tone frame fades the tone in over its first 80
                         * samples (under the last frame's fading speech): past them
                         * the fresh tone, within 3e-4 of its amplitude of the formula
                         * (computed here in double), then the frames the renderer
                         * continues. */
                        const int from = (n == 0) ? 80 : 0;
                        const double amplitude = ambe2400_tone_amplitude(0);
                        for (int i = from; i < 160; ++i) {
                            const double want = ambe2400_fresh_tone(id, 0, (160 * n) + i);
                            assert(fabs((double)pcm[n][i] - want) < 3e-4 * amplitude);
                        }
                        if (n > 0) {
                            assert(samples_match_reference(pcm[n], tone[n], 160, K_LIBRARY_FAST_MATH));
                        }
                    } else if (cases[c].accepted) {
                        /* No tones: silence past the first frame's fading speech,
                         * every sample +0 or -0 by its bits. */
                        const int from = (n == 0) ? 80 : 0;
                        for (int i = from; i < 160; ++i) {
                            uint32_t bits;
                            memcpy(&bits, &pcm[n][i], sizeof(bits));
                            assert((bits & 0x7FFFFFFFu) == 0u);
                        }
                    } else if (n >= 4) {
                        short muted[160];
                        (void)short_from_float(AMBE2400, pcm[n], muted);
                        for (int i = 0; i < 160; ++i) {
                            assert(muted[i] >= -1 && muted[i] <= 1);
                        }
                    }
                    if (path == 0) {
                        frame_result[n] = result;
                    } else {
                        assert_same_result(&frame_result[n], &result, 0);
                    }
                }
                if (cases[c].accepted) {
                    assert_ambe2400_tone_spectrum((const float (*)[160])pcm, frequencies[id - 5], tones_enabled);
                }
            }
        }
    }
}

/* A voice frame's 49 parameter bits (b0 40) for the error-count checks. */
static void
ambe_voice_bits(char ambe_d[49]) {
    for (int i = 0; i < 49; ++i) {
        ambe_d[i] = (char)(((i * 7) + 3) % 5 == 0);
    }
    static const int b0_pos[7] = {0, 1, 2, 3, 37, 38, 39};
    for (int k = 0; k < 7; ++k) {
        ambe_d[b0_pos[k]] = (char)((40 >> (6 - k)) & 1);
    }
}

/* Channel errors at C0 positions (ambe_fr[0][p]: 0 the extended parity bit,
 * 1..11 the Golay parity bits, 12..23 data) and C1 positions (ambe_fr[1][p]:
 * 0..10 parity, 11..22 data). */
struct ambe_error_case {
    int c0[4], n0;
    int c1[3], n1;
    int want_c0, want_total;
};

static const struct ambe_error_case ambe2450_error_cases[] = {
    {{0}, 0, {0}, 0, 0, 0},
    {{16}, 1, {0}, 0, 1, 1},              /* one C0 data bit */
    {{4}, 1, {0}, 0, 1, 1},               /* one C0 Golay parity bit */
    {{0}, 1, {0}, 0, 1, 1},               /* the extended parity bit alone */
    {{2, 9, 20}, 3, {0}, 0, 3, 3},        /* three, two of them parity bits */
    {{2, 9, 20, 0}, 4, {0}, 0, 4, 4},     /* three plus the extended parity bit: detected */
    {{0}, 0, {3, 8}, 2, 0, 2},            /* two C1 parity bits */
    {{0}, 0, {1, 5, 17}, 3, 0, 3},        /* three in C1, two of them parity */
    {{5, 14, 21}, 3, {2, 6, 15}, 3, 3, 6} /* eps0 3, epsT 6 */
};

static void
ambe_flip(char fr[4][24], const struct ambe_error_case* c) {
    for (int i = 0; i < c->n0; ++i) {
        fr[0][c->c0[i]] ^= 1;
    }
    for (int i = 0; i < c->n1; ++i) {
        fr[1][c->c1[i]] ^= 1;
    }
}

/* Rate 33 counts, per TIA-102.BABA-1 5.5, the bit errors corrected or
 * detected in each Golay codeword, parity bits included; C0's extended parity
 * makes a fourth error detectable. A hard frame repeats only when C0 shows
 * four errors: DVSI's AMBE-3000 does not apply eq 57-58's second condition
 * (eps0 >= 2 and epsT >= 6). D-STAR's frame decoder and its public ECC
 * helpers also count every corrected bit of a word, parity bits included. */
static void
test_ambe_error_counts(void) {
    char ambe_d[49], clean[4][24], frame[4][24], data[49];
    ambe_voice_bits(ambe_d);
    assert_status(mbe_encodeAmbe3600x2450Frame(ambe_d, clean), 0);
    for (size_t i = 0; i < sizeof(ambe2450_error_cases) / sizeof(ambe2450_error_cases[0]); ++i) {
        const struct ambe_error_case* c = &ambe2450_error_cases[i];
        memcpy(frame, clean, sizeof(frame));
        ambe_flip(frame, c);
        mbe_process_result result;
        int ret = mbe_decodeAmbe3600x2450Frame((const char (*)[24])frame, data, &result);
        assert(ret == c->want_total);
        assert(result.c0_errors == c->want_c0 && result.total_errors == c->want_total);
        if (c->want_c0 < 4) {
            assert(memcmp(data, ambe_d, sizeof(data)) == 0);
        }

        /* Repeat decision after one clean frame. */
        mbe_parms cur, prev, enh;
        float pcm[160];
        init_params(&cur, &prev, &enh);
        assert_status_ok(mbe_processAmbe3600x2450Framef(pcm, NULL, (const char (*)[24])clean, data, &cur, &prev, &enh));
        mbe_initProcessResult(&result);
        assert_status_ok(
            mbe_processAmbe3600x2450Framef(pcm, &result, (const char (*)[24])frame, data, &cur, &prev, &enh));
        assert(((result.flags & MBE_PROCESS_FLAG_REPEAT) != 0) == (c->want_c0 >= 4));
    }

    /* D-STAR counts corrected bits, parity bits included, as 5.5 does: a data
     * bit and a parity bit in C0 count 2. */
    assert_status(mbe_encodeAmbe3600x2400Frame(ambe_d, clean), 0);
    memcpy(frame, clean, sizeof(frame));
    frame[0][16] ^= 1;
    frame[0][4] ^= 1;
    mbe_process_result result;
    assert_status(mbe_decodeAmbe3600x2400Frame((const char (*)[24])frame, data, &result), 2);
    assert(result.c0_errors == 2);
}

/* Flip `count` distinct cells of a row among its first `width`. */
static void
flip_distinct_cells(char* row, int width, int count, uint32_t* rng) {
    uint32_t flipped = 0u;
    int done = 0;
    while (done < count) {
        *rng = (*rng * 1664525u) + 1013904223u;
        const int cell = (int)((*rng >> 16) % (uint32_t)width);
        if ((flipped & (1u << cell)) == 0u) {
            flipped |= 1u << cell;
            row[cell] ^= 1;
            ++done;
        }
    }
}

/* D-STAR's public C0 and data ECC helpers count as its frame decoder does:
 * every corrected or detected bit of the word, parity bits included. A parity
 * cell alone wrong is corrected and counted, and the extended cell is left
 * alone when it is right. */
static void
test_ambe2400_counted_ecc_helpers(void) {
    char ambe_d[49], clean[4][24], frame[4][24], data[49];
    ambe_voice_bits(ambe_d);
    assert_status(mbe_encodeAmbe3600x2400Frame(ambe_d, clean), 0);

    /* One Golay parity cell of C0 (cell 1): restored, cell 0 untouched. */
    memcpy(frame, clean, sizeof(frame));
    frame[0][1] ^= 1;
    assert_status(mbe_eccAmbe3600x2400C0(frame), 1);
    assert(memcmp(frame[0], clean[0], sizeof(frame[0])) == 0);

    /* Two parity cells. */
    memcpy(frame, clean, sizeof(frame));
    frame[0][1] ^= 1;
    frame[0][2] ^= 1;
    assert_status(mbe_eccAmbe3600x2400C0(frame), 2);
    assert(memcmp(frame[0], clean[0], sizeof(frame[0])) == 0);

    /* Three errors plus the extended cell: the detected, uncorrectable 4. */
    memcpy(frame, clean, sizeof(frame));
    frame[0][2] ^= 1;
    frame[0][9] ^= 1;
    frame[0][20] ^= 1;
    frame[0][0] ^= 1;
    assert_status(mbe_eccAmbe3600x2400C0(frame), 4);

    /* One wrong parity cell of C1 (a scrambled cell flips the same bit of the
     * demodulated word): counted, and the 49 bits come out right. */
    memcpy(frame, clean, sizeof(frame));
    frame[1][3] ^= 1;
    assert_status(mbe_eccAmbe3600x2400C0(frame), 0);
    assert_status(mbe_demodulateAmbe3600x2400Data(frame), 0);
    assert_status(mbe_eccAmbe3600x2400Data(frame, data), 1);
    assert(memcmp(data, ambe_d, sizeof(data)) == 0);

    /* Random frames with up to three errors a word: the helpers report what
     * the frame decoder does. The clean frame's decode is the reference (the
     * spare bit, ambe_d[24], carries C1's scrambled parity on air). */
    uint32_t rng = 0x5a17c3e9u;
    for (int trial = 0; trial < 2048; ++trial) {
        char bits[49], want[49];
        for (int i = 0; i < 49; ++i) {
            rng = (rng * 1664525u) + 1013904223u;
            bits[i] = (char)(rng >> 31);
        }
        assert_status(mbe_encodeAmbe3600x2400Frame(bits, frame), 0);
        assert_status(mbe_decodeAmbe3600x2400Frame((const char (*)[24])frame, bits, NULL), 0);
        const int n0 = trial % 4;
        const int n1 = (trial / 4) % 4;
        flip_distinct_cells(frame[0], 24, n0, &rng);
        flip_distinct_cells(frame[1], 23, n1, &rng);
        mbe_process_result result;
        assert_status(mbe_decodeAmbe3600x2400Frame((const char (*)[24])frame, want, &result), n0 + n1);
        assert(result.c0_errors == n0 && result.protected_errors == n1);
        assert(memcmp(want, bits, sizeof(want)) == 0);
        assert_status(mbe_eccAmbe3600x2400C0(frame), result.c0_errors);
        assert_status(mbe_demodulateAmbe3600x2400Data(frame), 0);
        assert_status(mbe_eccAmbe3600x2400Data(frame, data), result.protected_errors);
        assert(memcmp(data, want, sizeof(data)) == 0);
    }
}

/* Fully reliable soft decisions count as hard ones; an unreliable flip counts
 * by its reliability (rounded), so a lone weak flip is not an error. */
static void
test_ambe2450_soft_error_counts(void) {
    char ambe_d[49], clean[4][24], frame[4][24], hard_d[49], soft_d[49];
    mbe_soft_bit soft[4][24];
    ambe_voice_bits(ambe_d);
    assert_status(mbe_encodeAmbe3600x2450Frame(ambe_d, clean), 0);
    for (size_t i = 0; i < sizeof(ambe2450_error_cases) / sizeof(ambe2450_error_cases[0]); ++i) {
        const struct ambe_error_case* c = &ambe2450_error_cases[i];
        memcpy(frame, clean, sizeof(frame));
        ambe_flip(frame, c);
        mbe_process_result hard, weak;
        int hard_ret = mbe_decodeAmbe3600x2450Frame((const char (*)[24])frame, hard_d, &hard);
        soft_from_bits(&frame[0][0], &soft[0][0], 96u);
        assert_status(mbe_decodeAmbe3600x2450SoftFrame((const mbe_soft_bit(*)[24])soft, soft_d, &weak), hard_ret);
        assert(weak.c0_errors == hard.c0_errors && memcmp(hard_d, soft_d, sizeof(hard_d)) == 0);
        /* The same flips marked unreliable (40 of 255): each counts 0.16,
         * rounded per codeword. */
        for (int k = 0; k < c->n0; ++k) {
            soft[0][c->c0[k]].reliability = 40u;
        }
        for (int k = 0; k < c->n1; ++k) {
            soft[1][c->c1[k]].reliability = 40u;
        }
        int want = (((c->n0 * 40) + 127) / 255) + (((c->n1 * 40) + 127) / 255);
        assert_status(mbe_decodeAmbe3600x2450SoftFrame((const mbe_soft_bit(*)[24])soft, soft_d, &weak), want);
        assert(memcmp(soft_d, ambe_d, sizeof(soft_d)) == 0);
    }
}

/* Count disagreement with the returned data's complete codewords. Exercise
 * arbitrary received words, including soft ties and uncorrectable inputs,
 * so C1's parity count cannot accidentally use received or C0 data bits. */
static void
test_ambe2450_counted_codewords(void) {
    uint32_t rng = 0x631927a5u;
    for (int trial = 0; trial < 512; ++trial) {
        char frame[4][24], data[49], dstar[49], corrected[4][24];
        mbe_soft_bit soft[4][24];
        for (int i = 0; i < 4; ++i) {
            for (int j = 0; j < 24; ++j) {
                rng = rng * 1664525u + 1013904223u;
                frame[i][j] = (char)(rng >> 31);
                soft[i][j].bit = (uint8_t)frame[i][j];
                soft[i][j].reliability = trial % 3 == 0 ? 0u : (uint8_t)(rng >> 16);
            }
        }
        for (int use_soft = 0; use_soft < 2; ++use_soft) {
            mbe_process_result result;
            if (use_soft) {
                /* D-STAR's C1 parity cell (fr[2][10]) takes part in its soft
                 * decode; with no confidence there, D-STAR decodes as rate 33
                 * does (test_ambe_soft_decisions holds the cell's part). */
                mbe_soft_bit blind[4][24];
                memcpy(blind, soft, sizeof(blind));
                blind[2][10].reliability = 0u;
                assert_status_ok(mbe_decodeAmbe3600x2450SoftFrame((const mbe_soft_bit(*)[24])soft, data, &result));
                assert_status_ok(mbe_decodeAmbe3600x2400SoftFrame((const mbe_soft_bit(*)[24])blind, dstar, NULL));
            } else {
                assert_status_ok(mbe_decodeAmbe3600x2450Frame((const char (*)[24])frame, data, &result));
                assert_status_ok(mbe_decodeAmbe3600x2400Frame((const char (*)[24])frame, dstar, NULL));
            }
            assert(memcmp(data, dstar, sizeof(data)) == 0);
            assert_status(mbe_encodeAmbe3600x2450Frame(data, corrected), 0);
            int cost[2] = {0, 0};
            for (int i = 0; i < 2; ++i) {
                for (int j = 0; j < 24 - i; ++j) {
                    if (frame[i][j] != corrected[i][j]) {
                        cost[i] += use_soft ? soft[i][j].reliability : 255;
                    }
                }
                cost[i] = (cost[i] + 127) / 255;
            }
            assert(result.c0_errors == cost[0]);
            assert(result.total_errors == cost[0] + cost[1]);
        }
    }
}

/* The legacy in-place layout puts the 49 output bits at the frame's start.
 * Packing C2 then overwrites received C1 parity, so counting must retain the
 * original word even though its data was decoded only once. */
static void
test_ambe2450_ecc_alias(void) {
    uint32_t rng = 0xd3b6e8a1u;
    for (int trial = 0; trial < 32; ++trial) {
        char frame[4][24], aliased[4][24], data[49];
        for (int i = 0; i < 4; ++i) {
            for (int j = 0; j < 24; ++j) {
                rng = rng * 1664525u + 1013904223u;
                frame[i][j] = (char)(rng >> 31);
            }
        }
        memcpy(aliased, frame, sizeof(frame));
        int errors = mbe_eccAmbe3600x2450Data(frame, data);
        assert_status(mbe_eccAmbe3600x2450Data(aliased, (char*)aliased), errors);
        assert(memcmp(data, aliased, sizeof(data)) == 0);
    }
}

/* A codec path whose muted 16-bit output test_muted_short_noise() checks. */
struct muted_short_path {
    const char* name;
    enum fixture_mode mode;
    int (*dataf)(float*, mbe_process_result*, const char[49], mbe_parms*, mbe_parms*, mbe_parms*);
    int (*data)(short*, mbe_process_result*, const char[49], mbe_parms*, mbe_parms*, mbe_parms*);
    int errors;            /* corrected bits per frame, enough for the error rate to mute */
    float noise_amplitude; /* of the mute noise, on the 16-bit scale */
    float output_gain;     /* the most the path's output filter can raise a sample of it (the sum of the magnitudes
                              of its impulse response; 1 for none) */
};

#define MUTED_SHORT_FRAMES 200

/* A voice frame of either AMBE codec: b0's top bit (bit 0) clear keeps b0
 * below 64, clear of the tone, erasure and silence codes. */
static void
muted_short_voice_frame(char ambe_d[49], uint32_t* state) {
    for (int i = 0; i < 49; ++i) {
        *state ^= *state << 13;
        *state ^= *state >> 17;
        *state ^= *state << 5;
        ambe_d[i] = (char)(*state & 1u);
    }
    ambe_d[0] = 0;
}

/* One pass over the stream through the float (pcm_f) or the short (pcm_s)
 * entry point, from a freshly initialized and seeded state. */
static void
muted_short_pass(const struct muted_short_path* path, float (*pcm_f)[160], short (*pcm_s)[160], unsigned* flags) {
    mbe_parms cur, prev, enh;
    uint32_t state = 0x6d757465u;
    init_params(&cur, &prev, &enh);
    for (int n = 0; n < MUTED_SHORT_FRAMES; ++n) {
        char ambe_d[49];
        mbe_process_result result;
        muted_short_voice_frame(ambe_d, &state);
        mbe_initProcessResult(&result);
        result.flags = MBE_PROCESS_FLAG_C0_VALID;
        result.protected_errors = path->errors;
        result.total_errors = path->errors;
        const int ret = pcm_f ? path->dataf(pcm_f[n], &result, ambe_d, &cur, &prev, &enh)
                              : path->data(pcm_s[n], &result, ambe_d, &cur, &prev, &enh);
        assert(ret == path->errors);
        flags[n] = result.flags;
    }
}

/*
 * A muted frame's noise: in the float output it stays within the path's noise
 * amplitude (under one 16-bit step), and the short entry point rounds it to 0
 * on about two thirds of the samples and +-1 on the rest, as DVSI's muted
 * output is. The first muted frame of a run may carry the last frame fading
 * out over its first 80 samples, so only its second half counts; rate 33 runs
 * its output through DVSI's fixed high-pass over time, which rings that fade
 * out past them, so there the whole first muted frame is left out, and the
 * noise is bounded by its amplitude times that filter's gain over time. The
 * short pass, run separately on the same stream, flags every frame as the
 * float pass does and returns the rounding of its samples.
 */
static void
test_muted_short_noise(const struct muted_short_path* path) {
    static float pcm_f[MUTED_SHORT_FRAMES][160];
    static short pcm_s[MUTED_SHORT_FRAMES][160];
    unsigned flags_f[MUTED_SHORT_FRAMES], flags_s[MUTED_SHORT_FRAMES];
    size_t counts[3] = {0, 0, 0}; /* -1, 0, +1 */
    int muted = 0;
    size_t total = 0;
    muted_short_pass(path, pcm_f, NULL, flags_f);
    muted_short_pass(path, NULL, pcm_s, flags_s);
    for (int n = 0; n < MUTED_SHORT_FRAMES; ++n) {
        short want[160];
        assert(flags_s[n] == flags_f[n]);
        (void)short_from_float(path->mode, pcm_f[n], want);
        assert(memcmp(want, pcm_s[n], sizeof(want)) == 0);
        if ((flags_f[n] & MBE_PROCESS_FLAG_MUTE) == 0u) {
            continue;
        }
        ++muted;
        const int onset = (n == 0) || (flags_f[n - 1] & MBE_PROCESS_FLAG_MUTE) == 0u;
        const int filtered = path->output_gain > 1.0f;
        for (int i = onset ? (filtered ? 160 : 80) : 0; i < 160; ++i) {
            assert(fabsf(pcm_f[n][i]) * 7.0f <= path->noise_amplitude * path->output_gain * 1.0001f);
            assert(pcm_s[n][i] >= -1 && pcm_s[n][i] <= 1);
            ++counts[pcm_s[n][i] + 1];
            ++total;
        }
    }
    assert(muted > 100);
    const double zero = (double)counts[1] / (double)total;
    const double minus = (double)counts[0] / (double)total;
    const double plus = (double)counts[2] / (double)total;
    printf("%s muted short output over %d frames: 0 %.3f, -1 %.3f, +1 %.3f\n", path->name, muted, zero, minus, plus);
    assert(zero > 0.62 && zero < 0.71);
    assert(minus > 0.13 && minus < 0.20);
    assert(plus > 0.13 && plus < 0.20);
}

/*
 * P25's 16-bit entry points on frames that repeat and frames that mute: a
 * stream of four voice frames, then four lost frames (b0 255: repeats 1 to 3,
 * the 4th muted, the TIA-102.BABA 7.8 noise), through the
 * data path, the hard frame path and the soft frame path, each with and
 * without a result pointer. The 16-bit twin runs on its own states with the
 * thread's generator seeded alike before each call; every sample must be the
 * rounding to nearest of the float twin's, and the repeats and the muted
 * frames must each hold samples that rounding and truncation tell apart.
 */
static void
test_imbe7200_short_on_repeats_and_mutes(void) {
    char data[8][88], frames[8][184];
    for (int n = 0; n < 8; ++n) {
        if (n < 4) {
            tagged_data(data[n], 88, 0x51u + (unsigned)n);
            memset(data[n], 0, 6);
        } else {
            memset(data[n], 0, 88);
            memset(data[n], 1, 6);
            data[n][85] = 1;
            data[n][86] = 1;
        }
        assert_status(mbe_quality_frame_from_data("imbe7200", data[n], 88, frames[n], sizeof(frames[n])), 184);
    }
    int cases = 0;
    for (int path = 0; path < 3; ++path) {
        for (int with_result = 0; with_result < 2; ++with_result) {
            mbe_parms fc, fp, fe, sc, sp, se;
            mbe_initMbeParms(&fc, &fp, &fe);
            mbe_initMbeParms(&sc, &sp, &se);
            int repeat_tells = 0, mute_tells = 0, repeats = 0, mutes = 0;
            for (int n = 0; n < 8; ++n) {
                float pcm[160];
                short pcm_s[160], want[160];
                char decoded[88];
                mbe_soft_bit soft[184];
                mbe_process_result rf, rs;
                mbe_process_result* const res_f = with_result ? &rf : NULL;
                mbe_process_result* const res_s = with_result ? &rs : NULL;
                mbe_initProcessResult(&rf);
                mbe_initProcessResult(&rs);
                soft_from_bits(frames[n], soft, 184);
                int ret_f, ret_s;
                mbe_setThreadRngSeed(0x7100u + (uint32_t)n);
                if (path == 0) {
                    ret_f = mbe_processImbe4400Dataf(pcm, res_f, data[n], &fc, &fp, &fe);
                } else if (path == 1) {
                    ret_f = mbe_processImbe7200x4400Framef(pcm, res_f, (const char (*)[23])frames[n], decoded, &fc, &fp,
                                                           &fe);
                } else {
                    ret_f = mbe_processImbe7200x4400SoftFramef(pcm, res_f, (const mbe_soft_bit(*)[23])soft, decoded,
                                                               &fc, &fp, &fe);
                }
                mbe_setThreadRngSeed(0x7100u + (uint32_t)n);
                if (path == 0) {
                    ret_s = mbe_processImbe4400Data(pcm_s, res_s, data[n], &sc, &sp, &se);
                } else if (path == 1) {
                    ret_s = mbe_processImbe7200x4400Frame(pcm_s, res_s, (const char (*)[23])frames[n], decoded, &sc,
                                                          &sp, &se);
                } else {
                    ret_s = mbe_processImbe7200x4400SoftFrame(pcm_s, res_s, (const mbe_soft_bit(*)[23])soft, decoded,
                                                              &sc, &sp, &se);
                }
                assert(ret_f >= 0 && ret_f == ret_s);
                /* The events by the stream's own accounting: the float twin's flags where it has a result. */
                const int repeat = n >= 4 && n < 7, mute = n == 7;
                if (with_result) {
                    assert(rf.flags == rs.flags);
                    assert(((rf.flags & MBE_PROCESS_FLAG_REPEAT) != 0u) == (n >= 4));
                    assert(((rf.flags & MBE_PROCESS_FLAG_MUTE) != 0u) == mute);
                }
                const int tells = short_from_float(IMBE7200, pcm, want);
                for (int i = 0; i < 160; ++i) {
                    assert(pcm_s[i] == want[i]);
                }
                repeats += repeat;
                mutes += mute;
                repeat_tells += repeat ? tells : 0;
                mute_tells += mute ? tells : 0;
            }
            assert(repeats == 3 && mutes == 1 && repeat_tells > 0 && mute_tells > 0);
            ++cases;
        }
    }
    printf(
        "P25 16-bit entry points on repeats and mutes: %d cases (data, hard and soft frame paths, with and without a "
        "result), every sample the rounding of the float twin's, rounding told from truncation in both\n",
        cases);
}

int
main(void) {
    test_ambe2450_ecc_alias();
    test_ambe2450_counted_codewords();
    test_fixture_dstar_frames();
    test_ambe_error_counts();
    test_ambe2400_counted_ecc_helpers();
    test_ambe2450_soft_error_counts();
    test_ambe2400_frame_paths();
    test_imbe7200_frame_paths();
    test_imbe7100_frame_paths();
    test_fixture_validation();
    test_fixture_ecc();
    test_imbe7200_golay_error_patterns();
    test_imbe7200_equivalence();
    test_imbe7100_equivalence();
    test_ambe2450_equivalence();
    test_ambe2400_equivalence();
    test_imbe_fundamental_roundtrip();
    test_imbe_repeat_keeps_its_pitch();
    test_imbe7200_short_on_repeats_and_mutes();
    test_ambe2400_accepted_tones();
    /* D-STAR's error level mutes nine corrected bits a frame from the 84th
     * frame on, 117 of the 200. */
    static const struct muted_short_path dstar = {
        "ambe2400", AMBE2400, mbe_processAmbe2400Dataf, mbe_processAmbe2400Data, 9, 0.75f, 1.0f,
    };
    test_muted_short_noise(&dstar);
    static const struct muted_short_path rate33 = {
        "ambe2450", AMBE2450, mbe_processAmbe2450Dataf, mbe_processAmbe2450Data, 7, 0.75f, 2.7327f,
    };
    test_muted_short_noise(&rate33);
    return 0;
}
