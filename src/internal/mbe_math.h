// SPDX-License-Identifier: GPL-2.0-or-later
/*
 * Copyright (C) 2025 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 */

/**
 * @file
 * @brief Lightweight math helpers for performance-sensitive code paths.
 */

#ifndef MBELIB_NEO_INTERNAL_MBE_MATH_H
#define MBELIB_NEO_INTERNAL_MBE_MATH_H

#include <float.h> // IWYU pragma: keep (FLT_EVAL_METHOD where __FLT_EVAL_METHOD__ is missing)
#include <math.h>  // IWYU pragma: keep (sinf/cosf where no builtin sincosf exists)

#ifndef __has_builtin
#define __has_builtin(x) 0
#endif

/* Whether float arithmetic may carry excess precision: x87 (GCC and Clang
 * report __FLT_EVAL_METHOD__ 2 whenever they use it, fast-math included), or
 * an evaluation method the compiler leaves open (MSVC, which lacks the macro,
 * reports FLT_EVAL_METHOD -1 under /fp:fast). */
#if defined(__FLT_EVAL_METHOD__)
#define MBE_FLOAT_EXCESS_PRECISION (__FLT_EVAL_METHOD__ != 0)
#elif defined(FLT_EVAL_METHOD)
#define MBE_FLOAT_EXCESS_PRECISION (FLT_EVAL_METHOD != 0)
#else
#define MBE_FLOAT_EXCESS_PRECISION 0
#endif

/**
 * @brief Compute both sine and cosine of an angle.
 *
 * Uses a combined intrinsic when available for better performance and
 * accuracy; otherwise falls back to separate `sinf` and `cosf` calls.
 *
 * @param x Input angle in radians.
 * @param s Output pointer receiving `sinf(x)`.
 * @param c Output pointer receiving `cosf(x)`.
 */
static inline void
mbe_sincosf(float x, float* s, float* c) {
    /* GCC provides __builtin_sincosf even where __has_builtin cannot say so. */
#if __has_builtin(__builtin_sincosf) || (defined(__GNUC__) && !defined(__clang__))
    __builtin_sincosf(x, s, c);
#else
    *s = sinf(x);
    *c = cosf(x);
#endif
}

/**
 * @brief x rounded to float.
 *
 * Under x87 excess precision (MBE_FLOAT_EXCESS_PRECISION) the compiler may keep
 * a float result's extra bits, even through a store it can see, or round it,
 * case by case, so a comparison against it can fall on either side. Storing
 * through a volatile rounds it as plain float arithmetic does; elsewhere this
 * is the value itself.
 */
static inline float
mbe_round_to_float(float x) {
#if MBE_FLOAT_EXCESS_PRECISION
    volatile float rounded = x;
    return rounded;
#else
    return x;
#endif
}

/**
 * @brief a * b rounded to float by itself, in every build.
 *
 * For the decoders' error state (the error rate, D-STAR's error level, IMBE's
 * repeat threshold), on which they decide to mute or repeat: every build must
 * store the same value. Written as `a * b + c`, the product may be contracted
 * into a fused multiply-add where the target has one (the release-like builds
 * tuned for an FMA host, AArch64), which rounds once where the others round
 * twice, and x87 keeps the product wider than float; the stored value then
 * differs in its last place and a frame at a limit is muted in one build and
 * played in another. A value read back from a volatile float cannot be fused
 * into the sum that follows it, and x87 rounds it on the store. The sum goes
 * through mbe_round_to_float(): the sum of two floats leaves nothing to fuse.
 */
static inline float
mbe_separate_product(float a, float b) {
    volatile float product = a * b;
    return product;
}

/**
 * @brief a / b rounded to float by itself, in every build.
 *
 * As mbe_separate_product(): under fast-math a compiler may turn `c * (a / b)`
 * into `(c * a) / b`, whose last place differs.
 */
static inline float
mbe_separate_quotient(float a, float b) {
    volatile float quotient = a / b;
    return quotient;
}

/**
 * @brief x rounded to double.
 *
 * As mbe_round_to_float() for a double: under x87 excess precision a double
 * result can stay in an 80-bit register, so a comparison can see a value the
 * store then rounds otherwise (just under 1 tested, 1.0 stored). Storing
 * through a volatile rounds it first; elsewhere this is the value itself.
 */
static inline double
mbe_round_to_double(double x) {
#if MBE_FLOAT_EXCESS_PRECISION
    volatile double rounded = x;
    return rounded;
#else
    return x;
#endif
}

/**
 * @brief Position (prev_L / L) * l at which spectral-amplitude prediction
 * interpolates the previous frame's log2 amplitudes.
 *
 * Decoders and encoders truncate this position to pick the interpolation taps,
 * and an exact integer position lands on either side of the truncation
 * depending on rounding. Plain float arithmetic rounds each step. Under x87
 * excess precision (MBE_FLOAT_EXCESS_PRECISION) the compiler may keep extra
 * bits or not, case by case, so a decoder and an encoder could pick different
 * taps; there each step is rounded to float explicitly, which gives the same
 * value as plain float arithmetic.
 */
static inline float
mbe_prediction_position(int prev_L, int L, int l) {
    const float ratio = mbe_round_to_float((float)prev_L / (float)L);
    return mbe_round_to_float(ratio * (float)l);
}

/**
 * @brief The highest slot of the previous frame's log2 amplitudes that the
 * prediction of a frame of L harmonics takes an upper tap from.
 *
 * Above the previous frame's harmonic count prev_L the previous top amplitude
 * stands (TIA-102.BABA eqs 57 and 79; TIA-102.BABA-1 eqs 15 and 45). A decoder
 * writes it into the slots prev_L + 1 .. L of the previous model where the
 * count rises (an encoder into its copy), so there the limit is L. Where the
 * count does not rise, no slot above prev_L holds it (they keep an older
 * frame's amplitudes, the initial values, or D-STAR's held history), and the
 * limit is prev_L. The top harmonic's position (prev_L / L) L is prev_L
 * there, or rounds just past it, or just under it. In the first two cases
 * its lower tap is slot prev_L, at the limit, and the upper tap reads that
 * slot again, which is the previous top amplitude. In the third (27 of the
 * pairs of counts from 9 to 56; 11 harmonics after 13 give 12.999999) the
 * taps are slots prev_L - 1 and prev_L, both inside the model. So the limit
 * bounds the upper tap; it is not always the highest slot read. With both
 * counts at most MBE_MAX_HARMONIC_BANDS the limit is too.
 */
static inline int
mbe_prediction_top(int prev_L, int L) {
    return (L > prev_L) ? L : prev_L;
}

#endif /* MBELIB_NEO_INTERNAL_MBE_MATH_H */
