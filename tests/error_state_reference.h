// SPDX-License-Identifier: GPL-2.0-or-later
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 */

/* The decoders' error state as every build stores it: each product and each
 * sum rounded to float by itself. A test's own `a * b + c` is no reference:
 * on a target with a fused multiply-add (AArch64, an FMA host's native build)
 * the compiler may round the product and the sum once, and x87 keeps the
 * product wider than float. A value read back from a volatile float is
 * rounded on the store and cannot be fused into the sum that follows it. */
#ifndef MBELIB_TESTS_ERROR_STATE_REFERENCE_H
#define MBELIB_TESTS_ERROR_STATE_REFERENCE_H

static inline float
reference_product(float a, float b) {
    volatile float product = a * b;
    return product;
}

static inline float
reference_sum(float a, float b) {
    volatile float sum = a + b;
    return sum;
}

/* The error rate after a frame with `count` errors: 0.95 r + w n, w 0.001064
 * for AMBE (D-STAR and rate 33) and 0.000365 for IMBE. */
static inline float
reference_error_rate(float prior, float weight, int count) {
    return reference_sum(reference_product(0.95f, prior), reference_product(weight, (float)count));
}

/* D-STAR's error level after a frame with `count` errors: 0.99 level + n. */
static inline float
reference_error_level(float prior, int count) {
    return reference_sum(reference_product(0.99f, prior), (float)count);
}

/* IMBE's repeat threshold at an error rate: 10 + 40 r. */
static inline float
reference_repeat_threshold(float rate) {
    return reference_sum(10.0f, reference_product(40.0f, rate));
}

#endif /* MBELIB_TESTS_ERROR_STATE_REFERENCE_H */
