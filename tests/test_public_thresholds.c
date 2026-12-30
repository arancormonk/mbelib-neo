// SPDX-License-Identifier: GPL-2.0-or-later
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 */

/* A caller of the public muting thresholds, compiled apart from the library
 * and, with GCC, in ISO C's excess-precision mode (CMakeLists.txt), as a
 * caller's own build may compile it. A threshold stored in a model must
 * compare equal to its macro in the caller's code, as mbe_requiresMuting()
 * treats it. Where float constants are evaluated wider than float (32-bit
 * x87), a macro that is not the exact float it stores reads as its decimal and
 * compares above or below the stored threshold. */
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include "mbelib-neo/mbelib.h"

static mbe_parms cur;
static mbe_parms prev;
static mbe_parms enhanced;

/* The caller's comparisons with the macro itself, so each is a constant of
 * this translation unit's evaluation method. */
#define CHECK_THRESHOLD(macro)                                                                                         \
    do {                                                                                                               \
        mbe_initMbeParms(&cur, &prev, &enhanced);                                                                      \
        cur.mutingThreshold = (macro);                                                                                 \
        cur.errorRate = (macro);                                                                                       \
        volatile float stored = cur.errorRate;                                                                         \
        const float rate = stored;                                                                                     \
        assert(!mbe_requiresMuting(&cur));                                                                             \
        assert(!(rate > (macro)));                                                                                     \
        assert(!(rate < (macro)));                                                                                     \
        cur.errorRate = nextafterf(rate, 1.0f);                                                                        \
        assert(mbe_requiresMuting(&cur));                                                                              \
        assert(cur.errorRate > (macro));                                                                               \
    } while (0)

int
main(void) {
    CHECK_THRESHOLD(MBE_MUTING_THRESHOLD_IMBE);
    CHECK_THRESHOLD(MBE_MUTING_THRESHOLD_AMBE);
    puts("public muting thresholds: a caller's comparisons agree with the library");
    return 0;
}
