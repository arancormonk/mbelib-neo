// SPDX-License-Identifier: GPL-2.0-or-later
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 */

/* The running maximum or minimum of a loop, kept by a comparison: m unless v
 * is larger (smaller). A NaN v leaves m, as fmax() and fmin() do; m starts
 * as a number in every caller.
 *
 * Tests keep a loop's maximum or minimum with these, never as
 * m = fmax(m, v) or fmin(): GCC 12.1 and 12.2 for AArch64 stop with an
 * internal compiler error (in vect_transform_reduction) on such a reduction
 * when the loop also handles a narrower type, such as float samples read
 * into a double maximum (GCC PR 108608, fixed in 12.3). Debian 12 and
 * Raspberry Pi OS ship GCC 12.2. */
#ifndef MBELIB_TESTS_RUNNING_EXTREMA_H
#define MBELIB_TESTS_RUNNING_EXTREMA_H

static inline double
running_max(double m, double v) {
    return (v > m) ? v : m;
}

static inline double
running_min(double m, double v) {
    return (v < m) ? v : m;
}

static inline float
running_maxf(float m, float v) {
    return (v > m) ? v : m;
}

#endif /* MBELIB_TESTS_RUNNING_EXTREMA_H */
