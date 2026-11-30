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
 * (0.4, 0.6)). Here in binary64: the voice code is found by trying every code,
 * its played fundamental read back from the stored pitch (the whole number of
 * 2^-19 cycle per sample whose pitch the decoder stores, or the law's
 * fundamental for a code off that grid), the ratio compared in floating point
 * (with every pair at least ORACLE_OCTAVE_MARGIN from the brackets, checked),
 * and psi formed as a sum of exact terms, rounded to 2^-32 cycle once. */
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
#define ORACLE_OCTAVE_MARGIN 1.0e-4

struct train_oracle {
    int continues;   /* whether the tone continues the train */
    int code;        /* the voice code of the last frame, or -1 */
    int on_grid;     /* the code's pitch is a whole number of 2^-19 cycle per sample */
    double rate;     /* the voice's pitch, in 2^-19 cycle per sample */
    unsigned tone;   /* the tone's fundamental, in 2^-19 cycle per sample */
    unsigned h1, h2; /* the components' harmonic numbers of it */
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

/* The voice code 0..123 whose stored pitch and harmonic count a model has,
 * found by trying every code, or -1. */
static int
oracle_code(const mbe_parms* mp) {
    for (int b0 = 0; b0 <= 123; ++b0) {
        float f0, w0;
        mbe_ambe2400_code_pitch(b0, &f0, &w0);
        if (oracle_bits(&w0) == oracle_bits(&mp->w0) && mp->L == mbe_ambe2400_harmonic_count(f0)) {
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

/* The tone's fundamental and harmonic numbers, from the AMBE+2 tone its index
 * plays (Annex J's dual tones; a single tone's harmonic ID / 16 + 1 of
 * floor(2048 ID / l)), checked against the played components. */
static int
oracle_tone(int index, unsigned* tone, unsigned* h1, unsigned* h2) {
    unsigned first, second;
    if (!mbe_tone_dstar_played_steps(index, &first, &second)) {
        return 0;
    }
    struct mbe_tone_harmonics dual;
    if (index <= 122) {
        const unsigned l = (unsigned)index / 16u + 1u;
        *tone = (2048u * (unsigned)index) / l;
    } else {
        static const unsigned char dtmf[16] = {129, 132, 135, 142, 130, 133, 136, 128,
                                               131, 134, 137, 143, 138, 139, 140, 141};
        const int id = (index <= 143) ? dtmf[index - 128] : index + 16;
        const int found = mbe_tone_dual_harmonics(id, &dual);
        assert(found);
        *tone = dual.f0;
    }
    *h1 = first / *tone;
    *h2 = second / *tone;
    assert(*h1 * *tone == first && *h2 * *tone == second);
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

/* The voice's pitch in 2^-19 cycle per sample: the whole number n whose pitch
 * 2 pi n / 2^19, rounded to float, the model stores, or the law's fundamental
 * of the code times 2^19 (a code off the grid). */
static double
oracle_rate(const mbe_parms* mp, int code, int* on_grid) {
    const double n = floor(((double)mp->w0 * 524288.0 / (2.0 * M_PI)) + 0.5);
    const float grid = (float)(2.0 * M_PI * n / 524288.0);
    *on_grid = oracle_bits(&grid) == oracle_bits(&mp->w0);
    if (*on_grid) {
        return n;
    }
    float f0, w0;
    mbe_ambe2400_code_pitch(code, &f0, &w0);
    return (double)f0 * 524288.0;
}

/* Whether a tone of `index` entered after the last frame (`prev` the decoded
 * model, `enh` the model as synthesized; three distinct states) continues
 * its train, and the offset it starts at. */
static void
oracle_train(const mbe_parms* prev, const mbe_parms* enh, int index, struct train_oracle* o) {
    memset(o, 0, sizeof(*o));
    o->code = oracle_code(enh);
    if (!oracle_tone(index, &o->tone, &o->h1, &o->h2)) {
        return;
    }
    const float phase = enh->noiseOverlap[MBE_PULSE_HISTORY + 1];
    const float mark = MBE_SUBFRAME_STATE_MARK;
    const int heard = (prev->Vl[0] & (1 << 17)) == 0 && prev->repeatCount == 0;
    const int same = oracle_bits(&prev->w0) == oracle_bits(&enh->w0) && prev->L == enh->L;
    const int stored = oracle_bits(&enh->noiseOverlap[MBE_SUBFRAME_STATE_SLOT]) == oracle_bits(&mark)
                       && oracle_bits(&phase) < 0x3F800000u;
    if (o->code < 0 || !heard || !same || !stored || !oracle_voiced(prev) || !oracle_voiced(enh)) {
        return;
    }
    o->continues = 1;
    o->rate = oracle_rate(enh, o->code, &o->on_grid);
    o->ratio = o->rate / (double)o->tone;
    o->margin = oracle_margin(o->ratio);
    assert(o->margin >= ORACLE_OCTAVE_MARGIN);
    double phi = (double)phase;
    double rate = o->rate;
    if (o->ratio > 1.6 && o->ratio < 2.4) {
        o->octave = 1;
        phi *= 0.5;
        rate *= 0.5;
    } else if (o->ratio > 0.4 && o->ratio < 0.6) {
        o->octave = -1;
        phi = (2.0 * phi) - floor(2.0 * phi);
        rate *= 2.0;
    }
    /* Each term exact in binary64; the cycles past the whole ones, rounded
     * to 2^-32 once (a half up). */
    const double psi = phi + (40.0 * (rate - (double)o->tone) / 524288.0);
    const double word = floor(((psi - floor(psi)) * 4294967296.0) + 0.5);
    o->offset = (uint32_t)((uint64_t)word & 0xFFFFFFFFu);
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
