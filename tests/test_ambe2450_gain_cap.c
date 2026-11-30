// SPDX-License-Identifier: GPL-2.0-or-later
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 */

/*
 * Rate 33's gain cap (docs/dvsi-parity.md, "Rate 33: the gain cap"): the gain
 * a frame decodes is min(13, Dg[b2] + 0.5 gamma(-1)), the capped value the
 * next frame's recursion reads, decided on the stored float by its bit
 * pattern. Through the public decoder: the recursion, its boundary and an
 * untrusted history; through the data and frame paths, float and 16-bit, hard
 * and soft: a stream that holds the top gain index plays at the capped level.
 * The gain levels used are the test's own copy of TIA-102.BABA-1 Annex E's
 * values (AmbeDg[] in the library); every sum is formed in float as the
 * decoder forms it, through volatile storage.
 */
#include <assert.h>
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "ambe3600x2450_internal.h"
#include "mbelib-neo/mbelib.h"

/* The test's own copy of the gain levels it reads (index: value). */
#define DG_0     (-2.0f)
#define DG_5     1.438136f
#define DG_16    3.432367f
#define DG_31    6.874496f

#define CAP_BITS UINT32_C(0x41500000) /* 13.0f */

static uint32_t
bits_of(float x) {
    uint32_t b;
    memcpy(&b, &x, sizeof(b));
    return b;
}

static float
float_of(uint32_t b) {
    float x;
    memcpy(&x, &b, sizeof(x));
    return x;
}

static int
same_float(float a, float b) {
    return bits_of(a) == bits_of(b);
}

/* The decoder's sum Dg + 0.5 history, formed in float and stored. */
static float
recursion_sum(float dg, float history) {
    volatile float half = 0.5f * history;
    volatile float sum = dg + half;
    return sum;
}

/* What the rule stores: the sum, or 13.0f where the sum is a positive value
 * above 13.0f (+infinity included); a NaN and every value at or under 13 as
 * they are. */
static float
capped(float sum) {
    const uint32_t b = bits_of(sum);
    return (b > CAP_BITS && b <= UINT32_C(0x7F800000)) ? 13.0f : sum;
}

/* A voice frame's 49 parameter bits: pitch code 40, V/UV row `row`, gain
 * index b2, every vector index 0. */
static void
voice_bits(char d[49], int b2, int row) {
    const int b[9] = {40, row, b2, 0, 0, 0, 0, 0, 0};
    mbe_ambe2450_pack(b, d);
}

/* One decode through the public decoder from history `prev`; returns the
 * stored gain (the history is left as decoded, not committed). */
static float
decode_gain(int b2, int row, float history) {
    mbe_parms cur, prev, enhanced;
    char d[49];
    mbe_initMbeParms(&cur, &prev, &enhanced);
    prev.gamma = history;
    voice_bits(d, b2, row);
    const int kind = mbe_decodeAmbe2450Parms(d, &cur, &prev);
    assert(kind == MBE_AMBE2450_FRAME_VOICE);
    (void)kind;
    return cur.gamma;
}

/* Repeated frames at the top index rise to 13.0 exactly and stay; the frames
 * before the cap are the uncapped recursion bit for bit; the frame after a
 * capped one decodes Dg[k] + 6.5, capped, for several k. */
static void
test_recursion(void) {
    mbe_parms cur, prev, enhanced;
    char d[49];
    float expected = 0.0f;
    int first_capped = -1;
    mbe_initMbeParms(&cur, &prev, &enhanced);
    assert(same_float(prev.gamma, 0.0f));
    voice_bits(d, 31, 0);
    for (int f = 0; f < 24; ++f) {
        const float sum = recursion_sum(DG_31, expected);
        expected = capped(sum);
        const int kind = mbe_decodeAmbe2450Parms(d, &cur, &prev);
        assert(kind == MBE_AMBE2450_FRAME_VOICE);
        (void)kind;
        assert(same_float(cur.gamma, expected));
        if (first_capped < 0 && bits_of(sum) > CAP_BITS) {
            first_capped = f;
        }
        if (first_capped < 0) {
            assert(same_float(cur.gamma, sum)); /* under the cap: the recursion as it was */
        } else {
            assert(bits_of(cur.gamma) == CAP_BITS);
        }
        mbe_moveMbeParms(&cur, &prev);
    }
    assert(first_capped > 0 && first_capped < 20);

    static const struct {
        int k;
        float dg;
    } next[] = {{0, DG_0}, {5, DG_5}, {16, DG_16}, {31, DG_31}};

    for (size_t i = 0; i < sizeof(next) / sizeof(next[0]); ++i) {
        const float got = decode_gain(next[i].k, 0, 13.0f);
        const float want = capped(recursion_sum(next[i].dg, 13.0f));
        assert(same_float(got, want));
        (void)got;
        (void)want;
    }
    const float after16 = decode_gain(16, 0, 13.0f), after31 = decode_gain(31, 0, 13.0f);
    const float sum16 = recursion_sum(DG_16, 13.0f);
    assert(same_float(after16, sum16) && bits_of(after31) == CAP_BITS);
    (void)after16;
    (void)after31;
    (void)sum16;
    printf("r33 gain cap: the recursion caps at 13 from frame %d and carries 13 (Dg[k] + 6.5 after it)\n",
           first_capped);
}

/* The boundary: a history giving exactly 13.0 (Dg[0] = -2 and 30.0), one float
 * step above (13 + 2^-20, capped to 13) and one below (13 - 2^-20, kept). */
static void
test_boundary(void) {
    const float up = float_of(bits_of(30.0f) + 1u), down = float_of(bits_of(30.0f) - 1u);
    const float at = decode_gain(0, 0, 30.0f);
    const float above = decode_gain(0, 0, up);
    const float below = decode_gain(0, 0, down);
    const float above_sum = recursion_sum(DG_0, up);
    assert(bits_of(at) == CAP_BITS);
    assert(bits_of(above_sum) == CAP_BITS + 1u);
    assert(bits_of(above) == CAP_BITS);
    assert(bits_of(below) == CAP_BITS - 1u);
    (void)at;
    (void)above;
    (void)below;
    (void)above_sum;
    puts("r33 gain cap: 13.0 kept, 13 + 2^-20 capped, 13 - 2^-20 kept");
}

/* An untrusted history: +infinity and a huge finite value give 13.0; a NaN
 * stays a NaN; -infinity, -1e30 and -3 give the uncapped sum. */
static void
test_untrusted_history(void) {
    const float inf = float_of(UINT32_C(0x7F800000)), minus_inf = float_of(UINT32_C(0xFF800000));
    const uint32_t from_inf = bits_of(decode_gain(31, 0, inf));
    const uint32_t from_huge = bits_of(decode_gain(5, 0, 1.0e30f));
    const uint32_t from_max = bits_of(decode_gain(5, 0, FLT_MAX));
    const uint32_t nan = bits_of(decode_gain(5, 0, float_of(UINT32_C(0x7FC00000))));
    const uint32_t from_minus_inf = bits_of(decode_gain(5, 0, minus_inf));
    const uint32_t from_negative_huge = bits_of(decode_gain(5, 0, -1.0e30f));
    const uint32_t from_negative = bits_of(decode_gain(5, 0, -3.0f));
    const uint32_t want_negative_huge = bits_of(recursion_sum(DG_5, -1.0e30f));
    const uint32_t want_negative = bits_of(recursion_sum(DG_5, -3.0f));
    assert(from_inf == CAP_BITS && from_huge == CAP_BITS && from_max == CAP_BITS);
    assert((nan & UINT32_C(0x7F800000)) == UINT32_C(0x7F800000) && (nan & UINT32_C(0x007FFFFF)) != 0u);
    assert(from_minus_inf == UINT32_C(0xFF800000));
    assert(from_negative_huge == want_negative_huge && from_negative == want_negative);
    (void)from_inf;
    (void)from_huge;
    (void)from_max;
    (void)nan;
    (void)from_minus_inf;
    (void)from_negative_huge;
    (void)from_negative;
    (void)want_negative_huge;
    (void)want_negative;
    puts("r33 gain cap: an untrusted history: +inf and huge values capped, NaN and negative values as before");
}

/* The other frames that decode a gain take the cap too: a band-grid row (18)
 * and a silence frame (pitch code 124, V/UV row 16). */
static void
test_other_rows(void) {
    const uint32_t grid = bits_of(decode_gain(31, 18, 30.0f));
    assert(grid == CAP_BITS);
    (void)grid;
    mbe_parms cur, prev, enhanced;
    char d[49];
    const int b[9] = {124, 16, 31, 0, 0, 0, 0, 0, 0};
    mbe_initMbeParms(&cur, &prev, &enhanced);
    prev.gamma = 30.0f;
    mbe_ambe2450_pack(b, d);
    const int kind = mbe_decodeAmbe2450Parms(d, &cur, &prev);
    assert(kind == MBE_AMBE2450_FRAME_VOICE);
    (void)kind;
    assert(bits_of(cur.gamma) == CAP_BITS);
    puts("r33 gain cap: band-grid rows and silence frames take it");
}

/*
 * The played value and the stored value, each pinned: a frame at the top index
 * from a history of 12.4 sums to 13.0745 (between 13.0 and 13.125) and stores
 * 13.0; its decoded log2 magnitudes, which the synthesis plays, lie above those
 * of the same frame from a history of 11.0 (an uncapped sum, Dg[31] + 5.5) by
 * 13.0 less that sum, the recursion with the cap at 13.0 computed in the test,
 * and its magnitudes by 2 to that power: within 1e-4 in every build (the two
 * decodes' arithmetic differs only in the gain added; a played ceiling of
 * 13.125 would put them 0.0745 further apart).
 */
static void
test_played_ceiling(void) {
    mbe_parms cur[2], prev[2], enhanced;
    char d[49];
    const float histories[2] = {12.4f, 11.0f};
    voice_bits(d, 31, 0);
    for (int i = 0; i < 2; ++i) {
        mbe_initMbeParms(&cur[i], &prev[i], &enhanced);
        prev[i].gamma = histories[i];
        const int kind = mbe_decodeAmbe2450Parms(d, &cur[i], &prev[i]);
        assert(kind == MBE_AMBE2450_FRAME_VOICE);
        (void)kind;
    }
    const float sum_cap = recursion_sum(DG_31, 12.4f), sum_ref = recursion_sum(DG_31, 11.0f);
    assert(sum_cap > 13.0f && sum_cap < 13.125f && sum_ref < 13.0f);
    assert(bits_of(cur[0].gamma) == CAP_BITS && same_float(cur[1].gamma, sum_ref));
    const double want = 13.0 - (double)sum_ref;
    double worst = 0.0;
    int within = 1;
    for (int l = 1; l <= cur[0].L; ++l) {
        const double step = (double)cur[0].log2Ml[l] - (double)cur[1].log2Ml[l];
        const double ratio = (double)cur[0].Ml[l] / (double)cur[1].Ml[l];
        const double e1 = fabs(step - want), e2 = fabs(ratio / exp2(want) - 1.0);
        within &= (e1 < 1.0e-4) && (e2 < 1.0e-4); /* a NaN error fails */
        worst = (e1 > worst) ? e1 : worst;
        worst = (e2 > worst) ? e2 : worst;
    }
    assert(within);
    printf("r33 gain cap: played at 13.0, not the sum 13.0745 (the step against an uncapped frame %.7f, %.1e off)\n",
           want, worst);
    (void)sum_cap;
    (void)worst;
    (void)within;
}

enum path { DATAF, DATA, FRAMEF, FRAME, SOFTF, SOFT, PATHS };

/* One frame of `bits` through a path; float output in out (16-bit as float). */
static void
play(enum path p, const char bits[49], mbe_parms s[3], float out[160]) {
    mbe_process_result r;
    char fr[4][24], ad[49];
    mbe_soft_bit soft[4][24];
    short pcm[160];
    mbe_initProcessResult(&r);
    memset(fr, 0, sizeof(fr));
    const int enc = mbe_encodeAmbe3600x2450Frame(bits, fr);
    assert(enc == 0);
    (void)enc;
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 24; ++j) {
            soft[i][j].bit = (uint8_t)(fr[i][j] & 1);
            soft[i][j].reliability = 200;
        }
    }
    int rc = -1;
    switch (p) {
        case DATAF: rc = mbe_processAmbe2450Dataf(out, &r, bits, &s[0], &s[1], &s[2]); break;
        case DATA: rc = mbe_processAmbe2450Data(pcm, &r, bits, &s[0], &s[1], &s[2]); break;
        case FRAMEF:
            rc = mbe_processAmbe3600x2450Framef(out, &r, (const char (*)[24])fr, ad, &s[0], &s[1], &s[2]);
            break;
        case FRAME: rc = mbe_processAmbe3600x2450Frame(pcm, &r, (const char (*)[24])fr, ad, &s[0], &s[1], &s[2]); break;
        case SOFTF:
            rc = mbe_processAmbe3600x2450SoftFramef(out, &r, (const mbe_soft_bit(*)[24])soft, ad, &s[0], &s[1], &s[2]);
            break;
        case SOFT:
            rc = mbe_processAmbe3600x2450SoftFrame(pcm, &r, (const mbe_soft_bit(*)[24])soft, ad, &s[0], &s[1], &s[2]);
            break;
        default: break;
    }
    assert(rc >= 0);
    (void)rc;
    if (p == DATA || p == FRAME || p == SOFT) {
        for (int i = 0; i < 160; ++i) {
            out[i] = (float)pcm[i];
        }
    }
}

static int
same_samples(const float* a, const float* b) {
    for (int i = 0; i < 160; ++i) {
        if (!same_float(a[i], b[i])) {
            return 0;
        }
    }
    return 1;
}

/*
 * A stream that holds the top gain index (16 frames at b2 = 31) reaches the
 * cap in its history; its next frame plays exactly as from the same state with
 * the history set by hand to the uncapped recursion's fixed point (2 Dg[31],
 * 13.748992), both storing 13.0, and otherwise than from the same state with a
 * history of 12.0: the capped level is what plays. Every data and frame path,
 * float and 16-bit, hard and soft.
 */
static void
test_frame_paths(void) {
    char d[49];
    voice_bits(d, 31, 0);
    for (int p = 0; p < PATHS; ++p) {
        mbe_parms s[3];
        float out[160], a[160], b[160], c[160];
        mbe_setThreadRngSeed(0x5EEDu);
        mbe_initMbeParms(&s[0], &s[1], &s[2]);
        for (int f = 0; f < 16; ++f) {
            play((enum path)p, d, s, out);
        }
        assert(bits_of(s[1].gamma) == CAP_BITS);
        mbe_parms uncapped[3], lower[3];
        memcpy(uncapped, s, sizeof(uncapped));
        memcpy(lower, s, sizeof(lower));
        uncapped[1].gamma = 2.0f * DG_31; /* the uncapped recursion's fixed point */
        lower[1].gamma = 12.0f;
        play((enum path)p, d, s, a);
        play((enum path)p, d, uncapped, b);
        play((enum path)p, d, lower, c);
        const int alike = same_samples(a, b), apart = !same_samples(a, c);
        assert(alike && apart);
        assert(bits_of(s[1].gamma) == CAP_BITS && bits_of(uncapped[1].gamma) == CAP_BITS);
        (void)alike;
        (void)apart;
    }
    puts("r33 gain cap: a stream at the top index plays at the capped level on every path");
}

int
main(void) {
    test_recursion();
    test_boundary();
    test_untrusted_history();
    test_other_rows();
    test_played_ceiling();
    test_frame_paths();
    return 0;
}
