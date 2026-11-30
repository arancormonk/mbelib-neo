// SPDX-License-Identifier: GPL-2.0-or-later
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 */

/* The phases a D-STAR tone entered after a heard voiced frame starts at,
 * computed here from the states as they come in, apart from the decoder's
 * code (docs/dvsi-parity.md, "D-STAR tone transitions"): the fresh start
 * moved on by psi = phi + 40 (f_v - f_t) cycles of the tone's fundamental f_t,
 * each component by its harmonic number of f_t, phi the train's phase at the
 * voiced frame's end and f_v its pitch, both after the octave step (halved at
 * a ratio f_v / f_t strictly inside (1.6, 2.4), doubled strictly inside
 * (0.4, 0.6)). Here in binary64: the voice code is found by trying every code
 * (a code of the table by its stored pitch's bits, a code off the grid within
 * ORACLE_LAW_ULPS of the law's pitch as this file computes it), the pitch the
 * offset uses read back from the stored pitch (the whole number of 2^-19 cycle
 * per sample whose pitch the decoder stores) or from this file's law, the
 * ratio compared in floating point (with every pair at least
 * ORACLE_OCTAVE_MARGIN from the brackets, checked), the tone's fundamental and
 * harmonic numbers from Annex J's table in D-STAR's order (or a single tone's
 * rule), and psi as a whole number of 2^-32 cycle: the phase rounded to one
 * (a half up), the glide (a whole number) added. */
#ifndef MBELIB_TESTS_DSTAR_TONE_TRAIN_ORACLE_H
#define MBELIB_TESTS_DSTAR_TONE_TRAIN_ORACLE_H

#include <assert.h>
#include <math.h>
#include <stdint.h>
#include <string.h>

#include "ambe3600x2400_internal.h"
#include "mbe_adaptive.h"
#include "mbe_subframe.h"
#include "mbe_tone.h"
#include "mbe_unvoiced_fft.h"
#include "mbelib-neo/mbelib.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* The least relative distance of a code/tone pair's ratio from 0.4, 0.6, 1.6
 * and 2.4 that the oracle accepts: the smallest over all 124 x 138 pairs is
 * 1.22e-4 (code 80, single tone 10: 8193 / 20480). */
#define ORACLE_OCTAVE_MARGIN  1.0e-4

/* How far a stored pitch of a code off the grid may lie from the law's, in
 * ulps of the float (the decoder's own window), and how far the build's own
 * decode may (checked, a quarter of the window). */
#define ORACLE_LAW_ULPS       32u
#define ORACLE_LAW_BUILD_ULPS 16u

struct train_oracle {
    int continues;   /* whether the tone continues the train */
    int code;        /* the voice code of the last frame, or -1 */
    int on_grid;     /* the code's pitch is a whole number of 2^-19 cycle per sample */
    double rate;     /* the voice's pitch, in 2^-19 cycle per sample */
    unsigned tone;   /* the tone's fundamental, in 2^-19 cycle per sample */
    unsigned h1, h2; /* the components' harmonic numbers of it, in D-STAR's order */
    double ratio;    /* rate / tone */
    double margin;   /* the ratio's least relative distance from the brackets */
    int octave;      /* 1 halved, -1 doubled, 0 glides */
    uint32_t offset; /* psi, in 2^-32 cycle */
};

static uint32_t
oracle_bits(const float* x) {
    uint32_t bits;
    memcpy(&bits, x, sizeof(bits));
    return bits;
}

/* The pitch law of a code, here: f0 the float nearest 2^(OFFSET - SLOPE (b0 +
 * 0.5)) (the two constants as floats, the rest in binary64), w0 the float
 * nearest 2 pi f0. Every code's two lie at least 0.015 of a float step from a
 * rounding edge in exact arithmetic, far beyond binary64's error here. */
static void
oracle_law(int b0, float* f0, float* w0) {
    const double offset = (double)MBE_AMBE2400_LOG2_F0_OFFSET;
    const double slope = (double)MBE_AMBE2400_LOG2_F0_SLOPE;
    *f0 = (float)exp2(offset - (slope * ((double)b0 + 0.5)));
    *w0 = (float)(2.0 * M_PI * (double)*f0);
}

/* Whether the code's stored pitch (the library's decode) lies on the 2^-19
 * grid: the float 2 pi n / 2^19 for the whole number n nearest it. */
static int
oracle_grid(float w0, double* n) {
    *n = floor(((double)w0 * 524288.0 / (2.0 * M_PI)) + 0.5);
    const float grid = (float)(2.0 * M_PI * *n / 524288.0);
    return oracle_bits(&grid) == oracle_bits(&w0);
}

/* The voice code 0..123 whose stored pitch and harmonic count a model has,
 * found by trying every code, or -1; *rate its pitch in 2^-19 cycle per
 * sample. A code the decoder stores on the grid matches by its bits; any other
 * within ORACLE_LAW_ULPS of the law's pitch (oracle_law()), which the build's
 * own decode of that code lies within ORACLE_LAW_BUILD_ULPS of (checked). */
static int
oracle_code(const mbe_parms* mp, double* rate, int* on_grid) {
    const uint32_t have = oracle_bits(&mp->w0);
    for (int b0 = 0; b0 <= 123; ++b0) {
        float f0, w0, law_f0, law_w0;
        double n;
        mbe_ambe2400_code_pitch(b0, &f0, &w0);
        if (oracle_grid(w0, &n)) {
            if (oracle_bits(&w0) == have && mp->L == mbe_ambe2400_harmonic_count(f0)) {
                *rate = n;
                *on_grid = 1;
                return b0;
            }
            continue;
        }
        oracle_law(b0, &law_f0, &law_w0);
        const uint32_t ref = oracle_bits(&law_w0), built = oracle_bits(&w0);
        assert(((built > ref) ? built - ref : ref - built) <= ORACLE_LAW_BUILD_ULPS);
        const uint32_t distance = (have > ref) ? have - ref : ref - have;
        if (distance <= ORACLE_LAW_ULPS && mp->L == mbe_ambe2400_harmonic_count(law_f0)) {
            *rate = (double)law_f0 * 524288.0;
            *on_grid = 0;
            return b0;
        }
    }
    return -1;
}

static int
oracle_voiced(const mbe_parms* mp) {
    for (int l = 1; l <= mp->L && l <= 56; ++l) {
        if (mp->Vl[l] == 1) {
            return 1;
        }
    }
    return 0;
}

/* The tone's fundamental and its components' harmonic numbers in D-STAR's
 * order: a dual tone's from Annex J's table (DTMF 128 + 4 column + row as the
 * AMBE+2 ID of the same pair, the row tone, l1, first; call progress 144..147
 * as IDs 160..163, the upper component, l2, first), a single tone's harmonic
 * ID / 16 + 1 of floor(2048 ID / l). The library's played components are
 * checked against them. */
static int
oracle_tone(int index, unsigned* tone, unsigned* h1, unsigned* h2) {
    static const unsigned char dtmf[16] = {
        129, 132, 135, 142, 130, 133, 136, 128, 131, 134, 137, 143, 138, 139, 140, 141,
    };
    struct mbe_tone_harmonics dual;
    if (index >= 5 && index <= 122) {
        *h1 = (unsigned)index / 16u + 1u;
        *h2 = *h1;
        *tone = (2048u * (unsigned)index) / *h1;
    } else if (index >= 128 && index <= 143 && mbe_tone_dual_harmonics(dtmf[index - 128], &dual)) {
        *tone = dual.f0;
        *h1 = dual.l1;
        *h2 = dual.l2;
    } else if (index >= 144 && index <= 147 && mbe_tone_dual_harmonics(index + 16, &dual)) {
        *tone = dual.f0;
        *h1 = dual.l2;
        *h2 = dual.l1;
    } else {
        return 0;
    }
    unsigned first, second;
    const int found = mbe_tone_dstar_played_steps(index, &first, &second);
    assert(found && first == *h1 * *tone && second == *h2 * *tone);
    return 1;
}

static double
oracle_margin(double ratio) {
    static const double brackets[4] = {0.4, 0.6, 1.6, 2.4};
    double least = 1.0e9;
    for (int i = 0; i < 4; ++i) {
        const double m = fabs(ratio - brackets[i]) / brackets[i];
        least = (m < least) ? m : least;
    }
    return least;
}

/* Whether the last frame's states hold what the rule reads: heard (no mute bit
 * in prev's Vl[0], repeat count 0), both models of one pitch and count and
 * with no frame mark, both with a band whose Vl is 1, and in enh the subframe
 * mark, a pulse count at most 32.0f and a train phase of [0, 1) by their
 * bits. */
static int
oracle_eligible(const mbe_parms* prev, const mbe_parms* enh) {
    const float mark = MBE_SUBFRAME_STATE_MARK;
    const int heard = (prev->Vl[0] & (1 << 17)) == 0 && prev->repeatCount == 0;
    const int same = oracle_bits(&prev->w0) == oracle_bits(&enh->w0) && prev->L == enh->L;
    const int unmarked = mbe_frame_mark(prev) == MBE_FRAME_MARK_NONE && mbe_frame_mark(enh) == MBE_FRAME_MARK_NONE;
    const int stored = oracle_bits(&enh->noiseOverlap[MBE_SUBFRAME_STATE_SLOT]) == oracle_bits(&mark)
                       && oracle_bits(&enh->noiseOverlap[0]) <= 0x42000000u
                       && oracle_bits(&enh->noiseOverlap[MBE_PULSE_HISTORY + 1]) < 0x3F800000u;
    return heard && same && unmarked && stored && oracle_voiced(prev) && oracle_voiced(enh);
}

/* Whether a tone of `index` entered after the last frame (`prev` the decoded
 * model, `enh` the model as synthesized; three distinct states) continues
 * its train, and the offset it starts at. */
static void
oracle_train(const mbe_parms* prev, const mbe_parms* enh, int index, struct train_oracle* o) {
    memset(o, 0, sizeof(*o));
    o->code = oracle_code(enh, &o->rate, &o->on_grid);
    if (!oracle_tone(index, &o->tone, &o->h1, &o->h2)) {
        return;
    }
    if (o->code < 0 || !oracle_eligible(prev, enh)) {
        return;
    }
    o->continues = 1;
    o->ratio = o->rate / (double)o->tone;
    o->margin = oracle_margin(o->ratio);
    assert(o->margin >= ORACLE_OCTAVE_MARGIN);
    double scale = 4294967296.0;
    double rate = o->rate;
    if (o->ratio > 1.6 && o->ratio < 2.4) {
        o->octave = 1;
        scale *= 0.5;
        rate *= 0.5;
    } else if (o->ratio > 0.4 && o->ratio < 0.6) {
        o->octave = -1;
        scale *= 2.0;
        rate *= 2.0;
    }
    /* The phase after the octave step in 2^-32 cycle, rounded to a whole
     * number (a half up; exact: a float times a power of two, plus a half);
     * doubled, the whole cycles drop out modulo 2^32 below. */
    const double phase = floor(((double)enh->noiseOverlap[MBE_PULSE_HISTORY + 1] * scale) + 0.5);
    /* 40 (rate - tone) 2^-19 cycles in 2^-32 cycle: a whole number (rate is
     * a whole number, or a float's multiple of 2^-12 times at most 2), exact
     * in binary64 (under 2^36). */
    const double glide = 40.0 * 8192.0 * (rate - (double)o->tone);
    const int64_t whole = (int64_t)glide;
    const double back = (double)whole;
    uint64_t glide_bits, back_bits;
    memcpy(&glide_bits, &glide, sizeof(glide_bits));
    memcpy(&back_bits, &back, sizeof(back_bits));
    assert(glide_bits == back_bits); /* a whole number, by its bits */
    o->offset = (uint32_t)((uint64_t)(int64_t)phase + (uint64_t)whole);
}

/* The tone state a tone of `index` starts from after the last frame (the
 * states before the tone frame): the fresh start, moved on by the train where
 * the oracle says it continues. `o` may be NULL. */
static void
oracle_tone_start(mbe_parms* tone_state, const mbe_parms* prev, const mbe_parms* enh, int index,
                  struct train_oracle* o) {
    struct train_oracle local;
    struct train_oracle* use = (o != NULL) ? o : &local;
    oracle_train(prev, enh, index, use);
    mbe_startToneDstar(tone_state, index); /* the fresh start */
    if (!use->continues) {
        return;
    }
    uint32_t phase1;
    memcpy(&phase1, &tone_state->swn, sizeof(phase1));
    phase1 += use->h1 * use->offset;
    memcpy(&tone_state->swn, &phase1, sizeof(phase1));
    if (use->h2 != use->h1) {
        tone_state->tonePhase += use->h2 * use->offset;
    }
}

#endif /* MBELIB_TESTS_DSTAR_TONE_TRAIN_ORACLE_H */
