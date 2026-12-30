// SPDX-License-Identifier: GPL-2.0-or-later
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 */
/*
 * Checks mbe_tone_lookup_freqs() against TIA-102.BABA-1, clause 7.2, Table 9.
 *
 * The expectation is the table turned around: for each frequency, the indices whose row names it. Expected values are
 * whole hundredths of a hertz, which hold every frequency of the table exactly (31.25 Hz is 3125 hundredths).
 */
#include <assert.h>
#include <limits.h>
#include <stdio.h>

#include "mbe_tone.h"

struct tone_use {
    int hz;
    int ids[4]; /* 0 marks an unused place: index 0 has no frequency */
};

/* The "Frequency 1" column. */
static const struct tone_use high_uses[] = {
    {440, {160}},
    {480, {161}},
    {490, {163}},
    {620, {162}},
    {1052, {145, 148, 151, 158}},
    {1162, {144, 146, 149, 152}},
    {1209, {129, 132, 135, 142}},
    {1279, {147, 150, 153, 159}},
    {1336, {128, 130, 133, 136}},
    {1430, {154, 155, 156, 157}},
    {1477, {131, 134, 137, 143}},
    {1633, {138, 139, 140, 141}},
};

/* The "Frequency 2" column. */
static const struct tone_use low_uses[] = {
    {350, {160, 163}},
    {440, {161}},
    {480, {162}},
    {606, {145, 146, 147, 154}},
    {672, {148, 149, 150, 155}},
    {697, {129, 130, 131, 138}},
    {743, {151, 152, 153, 156}},
    {770, {132, 133, 134, 139}},
    {820, {144, 157, 158, 159}},
    {852, {135, 136, 137, 140}},
    {941, {128, 141, 142, 143}},
};

/* Hundredths of a hertz that a column gives an index, 0 when no row names it. */
static long
column_centihertz(const struct tone_use* uses, size_t count, int tone_id) {
    long found = 0;
    for (size_t i = 0; i < count; i++) {
        for (size_t k = 0; k < 4; k++) {
            if (uses[i].ids[k] != 0 && uses[i].ids[k] == tone_id) {
                assert(found == 0); /* one frequency for each index in a column */
                found = 100L * uses[i].hz;
            }
        }
    }
    return found;
}

static int
is_near(float actual, long expected_centihertz) {
    const double difference = (double)actual - (double)expected_centihertz / 100.0;
    return difference > -0.001 && difference < 0.001;
}

static void
check_lookup(int tone_id, long expected1, long expected2) {
    float freq1 = -1.0f;
    float freq2 = -1.0f;
    const int found = mbe_tone_lookup_freqs(tone_id, &freq1, &freq2);

    assert(found == (expected1 != 0 ? 1 : 0));
    assert(is_near(freq1, expected1));
    assert(is_near(freq2, expected2));
}

/* Hundredths of a hertz of a single-frequency tone: the rows for 5, for 6 and for 7 - 122. 0 for any other index. */
static long
single_centihertz(int tone_id) {
    if (tone_id == 5) {
        return 15625;
    }
    if (tone_id == 6) {
        return 18750;
    }
    return (tone_id > 6 && tone_id < 123) ? 3125L * tone_id : 0;
}

/* Checks one index and returns how many frequencies the table gives it. */
static int
check_index(int tone_id) {
    const long single = single_centihertz(tone_id);
    const long high = column_centihertz(high_uses, sizeof high_uses / sizeof high_uses[0], tone_id);
    const long low = column_centihertz(low_uses, sizeof low_uses / sizeof low_uses[0], tone_id);

    if (single != 0) {
        assert(high == 0 && low == 0);
        check_lookup(tone_id, single, single);
        return 1;
    }
    check_lookup(tone_id, high, low);
    if (high == 0) {
        assert(low == 0);
        return 0;
    }
    assert(low != 0 && high > low);
    return 2;
}

int
main(void) {
    int counts[3] = {0, 0, 0}; /* indices with no frequency, with one and with two */

    for (int tone_id = -300; tone_id <= 700; tone_id++) {
        counts[check_index(tone_id)]++;
    }

    /* 128 to 163 are two frequencies, 5 to 122 one, and the rest of the 1001 indices none. */
    assert(counts[0] == 847);
    assert(counts[1] == 118);
    assert(counts[2] == 36);

    check_lookup(INT_MIN, 0, 0);
    check_lookup(INT_MAX, 0, 0);

    printf("tone table: %d single, %d dual, %d without a frequency\n", counts[1], counts[2], counts[0]);
    return 0;
}
