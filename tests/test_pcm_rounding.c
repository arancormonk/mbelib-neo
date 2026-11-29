// SPDX-License-Identifier: GPL-2.0-or-later
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 */

/**
 * @file
 * @brief The AMBE and P25 paths' 16-bit conversion, mbe_floattoshort_nearest(),
 *        against an independent reference in integer arithmetic.
 *
 * The library compiles one variant of the conversion (scalar, SSE2, AVX2 or
 * NEON, chosen at compile time), and this test checks whichever one it holds:
 * exact halves of the scaled value and the floats next to each half on both
 * sides, both signs, small and large magnitudes up to full scale, the edges of
 * int16's range (32766.5, the floats under 32767.5, 32767.5, 32768, -32767.5,
 * the floats above -32768.5, -32768.5 and beyond), floats past 2^31,
 * infinities, NaN, signed zero and subnormals, a strided sweep over every
 * float bit pattern, each value in every lane position, at unaligned
 * addresses, with canaries around the frame. The nearest conversion rounds 7 x
 * (the float product) to nearest, halves away from zero, and saturates at
 * -32768 and +32767; mbe_floattoshort() must still limit at 0.95 of full
 * scale and truncate on the same inputs.
 */

#include <assert.h>
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "mbe_pcm_convert.h"
#include "mbelib-neo/mbelib.h"

#define FRAME          160
#define LIMIT          (32767.0f * 0.95f)
#define INPUT_CAPACITY 600000
#define CANARY         12345

static float inputs[INPUT_CAPACITY];
static size_t input_count;

/* NaN, read from the bit pattern: a float compared with itself is folded
 * away where the compiler assumes finite math. */
static int
is_nan_bits(float x) {
    uint32_t bits;
    memcpy(&bits, &x, sizeof(bits));
    return (bits & UINT32_C(0x7FFFFFFF)) > UINT32_C(0x7F800000);
}

/* The scaled sample, 7 x as a float. The product is stored to a volatile
 * float, so that excess precision (x87) cannot keep a value the float
 * product is not. */
static float
reference_scaled(float sample) {
    volatile float scaled = sample * 7.0f;
    return scaled;
}

/* The scaled, limited sample of the truncating conversion (0.95 of full
 * scale). */
static float
reference_limited(float sample) {
    const float value = reference_scaled(sample);
    if (is_nan_bits(value)) {
        return 0.0f;
    }
    if (value > LIMIT) {
        return LIMIT;
    }
    if (value < -LIMIT) {
        return -LIMIT;
    }
    return value;
}

/* The nearest conversion in integer arithmetic, from the scaled float's bit
 * pattern: its magnitude as m 2^e (m the 24-bit significand), rounded to the
 * nearest integer with halves away from zero (the bit below the binary point
 * set rounds up), then saturated at -32768 and +32767. NaN is 0; an infinity
 * and any magnitude of 2^16 or more saturate. */
static short
reference_nearest(float sample) {
    const float scaled = reference_scaled(sample);
    uint32_t bits;
    memcpy(&bits, &scaled, sizeof(bits));
    const int negative = (bits >> 31) != 0u;
    const uint32_t magnitude = bits & UINT32_C(0x7FFFFFFF);
    if (magnitude > UINT32_C(0x7F800000)) {
        return 0;
    }
    int64_t rounded;
    if (magnitude >= UINT32_C(0x47800000)) { /* 2^16 and above, infinity included */
        rounded = 65536;
    } else {
        const int exponent = (int)(magnitude >> 23);
        const uint64_t significand = (exponent == 0) ? (magnitude & UINT32_C(0x7FFFFF))
                                                     : ((magnitude & UINT32_C(0x7FFFFF)) | UINT32_C(0x800000));
        /* value = significand 2^(e - 150), e - 150 < 0 here */
        const int shift = 150 - ((exponent == 0) ? 1 : exponent);
        if (shift > 40) {
            rounded = 0; /* under a quarter in magnitude */
        } else {
            const uint64_t whole = significand >> shift;
            const uint64_t half_bit = (significand >> (shift - 1)) & 1u;
            rounded = (int64_t)(whole + half_bit);
        }
    }
    const int64_t value = negative ? -rounded : rounded;
    return (short)((value > 32767) ? 32767 : ((value < -32768) ? -32768 : value));
}

static short
reference_truncate(float sample) {
    return (short)reference_limited(sample);
}

static void
add_input(float value) {
    assert(input_count < INPUT_CAPACITY);
    inputs[input_count] = value;
    ++input_count;
}

static void
add_bits(uint32_t bits) {
    float value;
    memcpy(&value, &bits, sizeof(value));
    add_input(value);
}

/* An input whose scaled value is exactly `target`, searched among the floats
 * next to target / 7. Returns 0 when no such input exists nearby. */
static int
input_scaling_to(float target, float* found) {
    float x = target / 7.0f;
    for (int step = 0; step < 16; ++step) {
        x = nextafterf(x, -INFINITY);
    }
    for (int step = 0; step < 33; ++step) {
        const float scaled = x * 7.0f;
        uint32_t a, b;
        memcpy(&a, &scaled, sizeof(a));
        memcpy(&b, &target, sizeof(b));
        if (a == b) {
            *found = x;
            return 1;
        }
        x = nextafterf(x, INFINITY);
    }
    return 0;
}

struct half_coverage {
    size_t exact, below, above;
};

/* The inputs around the half h (both signs): the floats within four steps of
 * h / 7 and, where they exist, inputs scaling exactly to h and to the floats
 * just below and just above it. */
static void
add_half(float h, struct half_coverage* coverage) {
    for (int sign = 0; sign < 2; ++sign) {
        const float half = sign ? -h : h;
        const float targets[3] = {nextafterf(half, -INFINITY), half, nextafterf(half, INFINITY)};
        float x = half / 7.0f;
        for (int step = 0; step < 4; ++step) {
            x = nextafterf(x, -INFINITY);
        }
        for (int step = 0; step < 9; ++step) {
            add_input(x);
            x = nextafterf(x, INFINITY);
        }
        for (int t = 0; t < 3; ++t) {
            float found;
            if (input_scaling_to(targets[t], &found)) {
                add_input(found);
                coverage->below += (t == 0);
                coverage->exact += (t == 1);
                coverage->above += (t == 2);
            }
        }
    }
}

static void
build_inputs(void) {
    struct half_coverage coverage = {0, 0, 0};
    input_count = 0;
    /* Every half up to 1024.5, then halves spread up to full scale, every half
     * around the old limit (31128.65) and every half from 32700.5 to 32769.5,
     * where the nearest conversion saturates. */
    for (int k = 0; k <= 1024; ++k) {
        add_half((float)k + 0.5f, &coverage);
    }
    for (int k = 1025; k < 32700; k += 37) {
        add_half((float)k + 0.5f, &coverage);
    }
    for (int k = 31100; k < 31140; ++k) {
        add_half((float)k + 0.5f, &coverage);
    }
    for (int k = 32700; k < 32770; ++k) {
        add_half((float)k + 0.5f, &coverage);
    }
    printf("halves: %zu exact, %zu just below, %zu just above\n", coverage.exact, coverage.below, coverage.above);
    assert(coverage.exact > 1000 && coverage.below > 1000 && coverage.above > 1000);

    /* Around the old limit, around full scale on both sides (32767 / 7 and
     * -32768 / 7), beyond them and the special values. */
    static const float edges[] = {LIMIT / 7.0f, 32767.0f / 7.0f, -32768.0f / 7.0f, 32767.5f / 7.0f, 32768.5f / 7.0f};
    for (size_t e = 0; e < sizeof(edges) / sizeof(edges[0]); ++e) {
        float x = edges[e];
        for (int step = 0; step < 8; ++step) {
            x = nextafterf(x, -INFINITY);
        }
        for (int step = 0; step < 17; ++step) {
            add_input(x);
            add_input(-x);
            x = nextafterf(x, INFINITY);
        }
    }
    static const float specials[] = {0.0f,   1.0f,    1000.0f, 4447.0f, 4448.0f, 4681.0f, 4682.0f,  1e6f,
                                     3.1e8f, 3.07e8f, 6.2e8f,  1e30f,   FLT_MAX, FLT_MIN, INFINITY, 2.1474836e9f};
    for (size_t i = 0; i < sizeof(specials) / sizeof(specials[0]); ++i) {
        add_input(specials[i]);
        add_input(-specials[i]);
    }
    static const uint32_t special_bits[] = {0x00000001u, 0x80000001u, 0x007fffffu, 0x807fffffu, 0x7fc00000u,
                                            0xffc00001u, 0x7f800001u, 0xff800001u, 0x7fffffffu, 0xffffffffu};
    for (size_t i = 0; i < sizeof(special_bits) / sizeof(special_bits[0]); ++i) {
        add_bits(special_bits[i]);
    }
    /* Every 16411th float bit pattern, finite or not. */
    for (uint64_t bits = 0; bits <= UINT32_MAX; bits += 16411u) {
        add_bits((uint32_t)bits);
    }
}

static int
check_frame(const float* in, const short* nearest, const short* truncated, int offset, size_t base) {
    for (int i = 0; i < FRAME; ++i) {
        const short want_nearest = reference_nearest(in[i]);
        const short want_truncated = reference_truncate(in[i]);
        if (nearest[i] != want_nearest || truncated[i] != want_truncated) {
            uint32_t bits;
            memcpy(&bits, &in[i], sizeof(bits));
            fprintf(stderr,
                    "offset %d frame at %zu lane %d input 0x%08x: nearest %d (want %d), truncated %d (want %d)\n",
                    offset, base, i, (unsigned)bits, nearest[i], want_nearest, truncated[i], want_truncated);
            return 1;
        }
    }
    return 0;
}

static void
fill_canaries(short* buffer, int count) {
    for (int i = 0; i < count; ++i) {
        buffer[i] = CANARY;
    }
}

static int
canaries_intact(const short* out) {
    return out[-1] == CANARY && out[FRAME] == CANARY;
}

/* Every input in every lane position: the frames start `offset` inputs early,
 * so input j sits in lane (j + offset) of its frame, and the buffers sit at
 * odd addresses. */
static int
check_all_lanes(void) {
    for (int offset = 0; offset < 8; ++offset) {
        float storage[FRAME + 8];
        short near_storage[FRAME + 16];
        short trunc_storage[FRAME + 16];
        float* in = storage + offset;
        short* nearest = near_storage + offset + 1;
        short* truncated = trunc_storage + offset + 1;
        for (size_t base = 0; base < input_count + (size_t)offset; base += FRAME) {
            for (int i = 0; i < FRAME; ++i) {
                const size_t index = base + (size_t)i;
                in[i] = (index >= (size_t)offset && index - (size_t)offset < input_count)
                            ? inputs[index - (size_t)offset]
                            : 0.0f;
            }
            fill_canaries(near_storage, FRAME + 16);
            fill_canaries(trunc_storage, FRAME + 16);
            mbe_floattoshort_nearest(in, nearest);
            mbe_floattoshort(in, truncated);
            if (!canaries_intact(nearest) || !canaries_intact(truncated)) {
                fprintf(stderr, "conversion wrote outside the frame (offset %d)\n", offset);
                return 1;
            }
            if (check_frame(in, nearest, truncated, offset, base)) {
                return 1;
            }
        }
    }
    return 0;
}

/* One sample through both conversions, in lane `lane` of a frame of zeros. */
static void
convert_one(float sample, int lane, short* nearest, short* truncated) {
    float in[FRAME];
    short out_nearest[FRAME];
    short out_truncated[FRAME];
    for (int i = 0; i < FRAME; ++i) {
        in[i] = 0.0f;
    }
    in[lane] = sample;
    mbe_floattoshort_nearest(in, out_nearest);
    mbe_floattoshort(in, out_truncated);
    *nearest = out_nearest[lane];
    *truncated = out_truncated[lane];
}

/* Named cases, each in every lane of an 8-sample block. */
static void
check_named_cases(void) {
    static const struct {
        float scaled;
        short nearest, truncated;
    } cases[] = {
        {0.5f, 1, 0},
        {-0.5f, -1, 0},
        {1.5f, 2, 1},
        {-1.5f, -2, -1},
        {2.5f, 3, 2}, /* away from zero, not to even */
        {-2.5f, -3, -2},
        {0.49999997f, 0, 0},
        {-0.49999997f, 0, 0},
        {0.50000006f, 1, 0},
        {1.4999999f, 1, 1},
        {1000.5f, 1001, 1000},
        {-1000.5f, -1001, -1000},
        {31127.5f, 31128, 31127},
        /* Past the old limit (31128.65) the truncating conversion stays at
         * its limit and the nearest one goes on to int16's range. */
        {31128.5f, 31129, 31128},
        {31129.5f, 31130, 31128},
        {-31129.5f, -31130, -31128},
        {32766.5f, 32767, 31128},
        {-32766.5f, -32767, -31128},
        {32767.0f, 32767, 31128},
        {-32767.0f, -32767, -31128},
        {-32767.5f, -32768, -31128}, /* -32768, not -32767 */
        {32767.5f, 32767, 31128},    /* would round to 32768: saturates */
        {32767.496f, 32767, 31128},  /* the largest 7 x of a float under 32767.5 (32767.49609375; the float just
                                      * under 32767.5, 32767.498046875, is no float's 7 x) */
        {32768.0f, 32767, 31128},
        {-32768.0f, -32768, -31128},
        {-32768.496f, -32768, -31128}, /* the float just above -32768.5 (-32768.49609375), a 7 x */
        {-32768.5f, -32768, -31128},   /* would round to -32769: saturates */
        {-32769.0f, -32768, -31128},
    };

    for (size_t c = 0; c < sizeof(cases) / sizeof(cases[0]); ++c) {
        float x;
        const int found = input_scaling_to(cases[c].scaled, &x);
        assert(found);
        for (int lane = 0; lane < 8; ++lane) {
            short nearest, truncated;
            convert_one(x, 152 + lane, &nearest, &truncated);
            assert(nearest == cases[c].nearest);
            assert(truncated == cases[c].truncated);
        }
        (void)found;
    }

    /* Inputs given by their bits, whose float product 7 x is a half or next to
     * one while the exact product is not: with excess precision (x87) a
     * product kept unrounded, 4.4999999404 for 0x3f249249, rounds to 4, where
     * the float product, exactly 4.5, rounds to 5. */
    static const struct {
        uint32_t bits;
        short nearest, truncated;
    } raw[] = {
        {0x3f249246u, 4, 4}, {0x3f249247u, 4, 4},   {0x3f249248u, 4, 4},   {0x3f249249u, 5, 4},   {0x3f24924au, 5, 4},
        {0x3f24924bu, 5, 4}, {0xbf249249u, -5, -4}, {0xbf249248u, -4, -4}, {0xbf24924au, -5, -4},
    };

    for (size_t c = 0; c < sizeof(raw) / sizeof(raw[0]); ++c) {
        float x;
        memcpy(&x, &raw[c].bits, sizeof(x));
        assert(reference_nearest(x) == raw[c].nearest);
        for (int lane = 0; lane < 8; ++lane) {
            short nearest, truncated;
            convert_one(x, 152 + lane, &nearest, &truncated);
            assert(nearest == raw[c].nearest);
            assert(truncated == raw[c].truncated);
        }
    }

    /* The truncating conversion's limit, 31128.65, rounds to 31129 in the
     * nearest one and truncates to 31128; 7 x 4448 is 31136, which the
     * nearest conversion keeps. Beyond full scale (4682: 32774; 2^31 and
     * more, 1e30, infinity) the nearest conversion saturates at +32767 and
     * -32768, the truncating one stays at +-31128. */
    static const struct {
        float x;
        short nearest, negative, truncated;
    } beyond[] = {
        {LIMIT / 7.0f, 31129, -31129, 31128}, {4448.0f, 31136, -31136, 31128}, {4681.0f, 32767, -32767, 31128},
        {4682.0f, 32767, -32768, 31128},      {3.07e8f, 32767, -32768, 31128}, {6.2e8f, 32767, -32768, 31128},
        {2.1474836e9f, 32767, -32768, 31128}, {1e30f, 32767, -32768, 31128},   {INFINITY, 32767, -32768, 31128},
    };

    for (size_t i = 0; i < sizeof(beyond) / sizeof(beyond[0]); ++i) {
        for (int lane = 0; lane < 8; ++lane) {
            short nearest, truncated;
            convert_one(beyond[i].x, lane, &nearest, &truncated);
            assert(nearest == beyond[i].nearest && truncated == beyond[i].truncated);
            convert_one(-beyond[i].x, lane, &nearest, &truncated);
            assert(nearest == beyond[i].negative && truncated == -beyond[i].truncated);
        }
    }
    /* -32768 / 7 as a float (the D-STAR, P25 and AMBE 3600x2450 paths' lower
     * float limit): 7 x is -32768.00146484375 exactly, -32768 in float. */
    for (int lane = 0; lane < 8; ++lane) {
        short nearest, truncated;
        convert_one(-4681.14306640625f, lane, &nearest, &truncated);
        assert(nearest == -32768 && truncated == -31128);
    }
    for (int lane = 0; lane < 8; ++lane) {
        short nearest, truncated;
        convert_one(NAN, lane, &nearest, &truncated);
        assert(nearest == 0 && truncated == 0);
        convert_one(-NAN, lane, &nearest, &truncated);
        assert(nearest == 0 && truncated == 0);
    }
    /* NULL buffers are ignored. */
    const float in[FRAME] = {0.0f};
    short out[FRAME];
    mbe_floattoshort_nearest(NULL, out);
    mbe_floattoshort_nearest(in, NULL);
}

int
main(void) {
    check_named_cases();
    build_inputs();
    printf("%zu inputs\n", input_count);
    if (check_all_lanes()) {
        return 1;
    }
    puts("mbe_floattoshort_nearest(): the integer reference (7x rounded, halves away from zero, saturated at int16); "
         "mbe_floattoshort() limits at 0.95 and truncates");
    return 0;
}
