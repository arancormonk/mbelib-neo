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
    /* Each through float first: the constants are binary32, and where float
     * constants are evaluated wider their spelling is the decimal itself. */
    const double offset = (double)(float)MBE_AMBE2400_LOG2_F0_OFFSET;
    const double slope = (double)(float)MBE_AMBE2400_LOG2_F0_SLOPE;
    *f0 = (float)exp2(offset - (slope * ((double)b0 + 0.5)));
    *w0 = (float)(2.0 * M_PI * (double)*f0);
}

/* A code's stored pitch as this file computes it (the centre the decoder's
 * window is around), its pitch in 2^-19 cycle per sample and its harmonic count:
 * a code the library's decode stores on the 2^-19 grid (the float 2 pi n /
 * 2^19, n the whole number nearest, within 2 ulps of the library's pattern, so
 * that a rounding mode does not move the decision) takes 2 pi n / 2^19 and n;
 * any other the law's w0 and f0 2^19 (oracle_law()), which the library's own
 * decode must lie within ORACLE_LAW_BUILD_ULPS of (checked). The count is the
 * law's f0's (mbe_ambe2400_harmonic_count()). */
static void
oracle_centre(int b0, uint32_t* centre, double* rate, int* on_grid, int* L) {
    float f0, w0, law_f0, law_w0;
    mbe_ambe2400_code_pitch(b0, &f0, &w0);
    oracle_law(b0, &law_f0, &law_w0);
    *L = mbe_ambe2400_harmonic_count(law_f0);
    const double n = floor(((double)w0 * 524288.0 / (2.0 * M_PI)) + 0.5);
    const float grid = (float)(2.0 * M_PI * n / 524288.0);
    const uint32_t g = oracle_bits(&grid), built = oracle_bits(&w0);
    *on_grid = ((g > built) ? g - built : built - g) <= 2u;
    if (*on_grid) {
        *centre = g;
        *rate = n;
        return;
    }
    *centre = oracle_bits(&law_w0);
    assert(((built > *centre) ? built - *centre : *centre - built) <= ORACLE_LAW_BUILD_ULPS);
    *rate = (double)law_f0 * 524288.0;
}

/* The voice code 0..123 whose stored pitch lies within ORACLE_LAW_ULPS of
 * the code's centre (oracle_centre()), found by trying every code, with that
 * code's harmonic count, or -1; *rate its pitch in 2^-19 cycle per sample. */
static int
oracle_code(const mbe_parms* mp, double* rate, int* on_grid) {
    const uint32_t have = oracle_bits(&mp->w0);
    for (int b0 = 0; b0 <= 123; ++b0) {
        uint32_t centre;
        int L;
        oracle_centre(b0, &centre, rate, on_grid, &L);
        const uint32_t distance = (have > centre) ? have - centre : centre - have;
        if (distance <= ORACLE_LAW_ULPS && mp->L == L) {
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

/* Whether a model holds what a heard, unrepeated D-STAR voice decode stores in
 * every field the rule reads: Vl[0] 0, repeat count 0, the mark word PHIl[0]
 * the pattern of +0, every voicing word of 1..L 0 or 1 and one of them 1 (its
 * pitch and count: oracle_code()). */
static int
oracle_voice_model(const mbe_parms* mp) {
    if (mp->Vl[0] != 0 || mp->repeatCount != 0 || oracle_bits(&mp->PHIl[0]) != 0u || mp->L < 1 || mp->L > 56) {
        return 0;
    }
    for (int l = 1; l <= mp->L; ++l) {
        if (mp->Vl[l] != 0 && mp->Vl[l] != 1) {
            return 0;
        }
    }
    return oracle_voiced(mp);
}

/* Whether a stored pulse count is a whole number 0..32: by its bits at most
 * 32.0f's and not negative, and equal by its bits to the float of its whole
 * part. */
static int
oracle_whole_count(const float* count) {
    if (oracle_bits(count) > 0x42000000u) {
        return 0;
    }
    const float whole = (float)(int)*count;
    return oracle_bits(&whole) == oracle_bits(count);
}

/* Whether the decoded model's voicing is the one some b1 (0..15) gives the
 * code at its law fundamental, by the library's per-harmonic decision
 * (mbe_ambe2400_harmonic_voiced()), and the synthesized model holds the same
 * voicing word at every harmonic 1..L. */
static int
oracle_voicing(const mbe_parms* prev, const mbe_parms* enh, int code) {
    float f0, w0;
    oracle_law(code, &f0, &w0);
    int reachable = 0;
    for (int b1 = 0; b1 < 16 && !reachable; ++b1) {
        int same = 1;
        for (int l = 1; l <= prev->L; ++l) {
            same &= prev->Vl[l] == mbe_ambe2400_harmonic_voiced(b1, l, f0);
        }
        reachable = same;
    }
    for (int l = 1; l <= prev->L; ++l) {
        if (enh->Vl[l] != prev->Vl[l]) {
            return 0;
        }
    }
    return reachable;
}

/* Whether the last frame's states hold what the rule reads: both models a
 * voice decode's (oracle_voice_model()) of one pitch pattern and one code, the
 * decoded voicing one b1 gives and kept in the synthesized model, and in enh
 * the subframe mark, a whole pulse count 0..32 and a train phase of [0, 1) by
 * their bits. */
static int
oracle_eligible(const mbe_parms* prev, const mbe_parms* enh, int code) {
    const float mark = MBE_SUBFRAME_STATE_MARK;
    double rate;
    int on_grid;
    const int same = oracle_bits(&prev->w0) == oracle_bits(&enh->w0) && oracle_code(prev, &rate, &on_grid) == code;
    const int stored = oracle_bits(&enh->noiseOverlap[MBE_SUBFRAME_STATE_SLOT]) == oracle_bits(&mark)
                       && oracle_whole_count(&enh->noiseOverlap[0])
                       && oracle_bits(&enh->noiseOverlap[MBE_PULSE_HISTORY + 1]) < 0x3F800000u;
    return same && stored && oracle_voice_model(prev) && oracle_voice_model(enh) && oracle_voicing(prev, enh, code);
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
    if (o->code < 0 || !oracle_eligible(prev, enh, o->code)) {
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
