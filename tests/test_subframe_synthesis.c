// SPDX-License-Identifier: GPL-2.0-or-later AND ISC
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 *
 * ProVoice bit conversion from mbelib (https://github.com/szechyjs/mbelib), ISC license:
 * Copyright (C) 2010 mbelib Author
 * GPG Key ID: 0xEA5EFE2C (9E7A 5527 9CDC EBF7 BF1B  D772 4F98 E863 EA5E FE2C)
 * Permission notice and disclaimer: docs/upstream-mbelib-attribution.md
 */

/**
 * @file
 * @brief Speech synthesis in 10 ms subframes: the mid-frame model, the pulse
 * train and its state, and the frame marks the decoders set.
 */
#include <assert.h>
#include <fenv.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "ambe3600x2400_internal.h"
#include "ambe3600x2450_internal.h"
#include "ambe_common.h"
#include "imbe4400_internal.h"
#include "mbe_adaptive.h"
#include "mbe_low_band.h"
#include "mbe_math.h"
#include "mbe_p25_tone_model.h"
#include "mbe_pcm_convert.h"
#include "mbe_pulsed.h"
#include "mbe_repeat.h"
#include "mbe_subframe.h"
#include "mbe_tone.h"
#include "mbe_unvoiced_fft.h"
#include "mbelib-neo/mbelib.h"
#include "running_extrema.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Where noiseOverlap holds the pulse phase (mbe_subframe.h). */
#define PHASE_SLOT (1 + MBE_PULSE_HISTORY)

/* Whether the library is built with fast-math (CMake defines
 * MBELIB_TEST_LIBRARY_FAST_MATH): it may then evaluate an expression otherwise
 * than this test does. */
#if defined(MBELIB_TEST_LIBRARY_FAST_MATH) || defined(__FAST_MATH__) || defined(_M_FP_FAST)
#define MID_PITCH_FAST_MATH 1
#else
#define MID_PITCH_FAST_MATH 0
#endif

/* Whether the library's evaluation of the mid-frame pitch, an expression in
 * double, may differ from this test's evaluation of the same expression by
 * the last bit: under fast-math, under excess precision (x87, or an
 * evaluation method left open), and where the target fuses multiply-adds,
 * which the compiler may contract in one translation unit and not in the
 * other. Elsewhere IEEE arithmetic gives the two the same bits. */
#if MID_PITCH_FAST_MATH || !defined(FLT_EVAL_METHOD) || (FLT_EVAL_METHOD != 0) || defined(__FP_FAST_FMA)
#define MID_PITCH_INEXACT 1
#else
#define MID_PITCH_INEXACT 0
#endif

/* Whether this test can reproduce the library's float rendering of a pulse op
 * for op and so compare it bit for bit (test_r33_pulse_times_by_bits()): the
 * library built without fast-math, float expressions evaluated in float
 * (FLT_EVAL_METHOD 0), or, in an unoptimized build, wider but stored at each
 * statement as the library stores them, and no multiply-add contracted where
 * the target fuses them (CMake defines MBELIB_TEST_FP_CONTRACT_OFF where it
 * builds library and tests with -ffp-contract=off, the Debug builds of GCC and
 * Clang), nor in the library alone (MBELIB_TEST_LIBRARY_NATIVE_FMA: a natively
 * tuned Release library on a host that fuses them, whose samples came out up
 * to 6.5e-7 of the pair's peak from this test's). Elsewhere the test compares within a
 * tolerance, which cannot tell the pulse times formed in double from the same
 * times formed in float. */
#if MID_PITCH_FAST_MATH || !defined(FLT_EVAL_METHOD)
#define PULSE_REPLICA_EXACT 0
#elif (FLT_EVAL_METHOD == 0 || (FLT_EVAL_METHOD == 2 && !defined(__OPTIMIZE__)))                                       \
    && (!defined(__FP_FAST_FMA) || defined(MBELIB_TEST_FP_CONTRACT_OFF)) && !defined(MBELIB_TEST_LIBRARY_NATIVE_FMA)
#define PULSE_REPLICA_EXACT 1
#else
#define PULSE_REPLICA_EXACT 0
#endif

/* Whether float expressions may be evaluated wider than float (x87 excess
 * precision, or an evaluation method left open), so that a float quotient the
 * library forms need not be rounded to float before it is used. */
#if !defined(FLT_EVAL_METHOD) || (FLT_EVAL_METHOD != 0)
#define HOLD_QUOTIENT_WIDE 1
#else
#define HOLD_QUOTIENT_WIDE 0
#endif

/* Whether the floating-point overflow flag tells what the library computed:
 * in IEEE arithmetic the compiler has not rearranged (not fast-math, not
 * optimized), on the compilers whose unoptimized code keeps the flags. */
#if (defined(__GNUC__) || defined(__clang__)) && defined(FE_OVERFLOW) && !defined(__FAST_MATH__)                       \
    && !defined(__OPTIMIZE__)
#define MID_MODEL_OVERFLOW_IS_VISIBLE 1
#else
#define MID_MODEL_OVERFLOW_IS_VISIBLE 0
#endif

/* Flush-to-zero and denormals-are-zero, the floating-point environment audio
 * hosts commonly run in, where the target has the switches (SSE). Returns the
 * state to put back. */
#if defined(__SSE2__) || defined(_M_X64) || (defined(_M_IX86_FP) && (_M_IX86_FP >= 2))
#include <xmmintrin.h>

static unsigned
flush_denormals(void) {
    const unsigned saved = _mm_getcsr();
    _mm_setcsr(saved | 0x8040u);
    return saved;
}

static void
restore_denormals(unsigned saved) {
    _mm_setcsr(saved);
}
#else
static unsigned
flush_denormals(void) {
    return 0u;
}

static void
restore_denormals(unsigned saved) {
    (void)saved;
}
#endif

static float
w0_of(double hz) {
    return (float)(2.0 * M_PI * hz / 8000.0);
}

/* Harmonic l's amplitude, decoded as log2Ml and rendered as Ml alike (a model
 * no enhancement has shaped; 0 for none, whose log2Ml is the initial state's). */
static void
set_amplitude(mbe_parms* mp, int l, float amplitude) {
    mp->Ml[l] = amplitude;
    mp->log2Ml[l] = (amplitude > 0.0f) ? (float)log2((double)amplitude) : 0.0f;
}

/* A model of L harmonics at `hz`, the first `voiced` of them voiced. Sets
 * the model's fields only (element 0 of Vl, Ml and log2Ml to 0, as no model
 * uses it): a model handed to the library whole starts from an initialized
 * state (blank_model()). */
static void
set_model(mbe_parms* mp, double hz, int L, int voiced, float amplitude) {
    mp->w0 = w0_of(hz);
    mp->L = L;
    mp->Vl[0] = 0;
    mp->Ml[0] = 0.0f;
    mp->log2Ml[0] = 0.0f;
    for (int l = 1; l <= 56; ++l) {
        mp->Vl[l] = (l <= voiced) ? 1 : 0;
        set_amplitude(mp, l, (l <= L) ? amplitude : 0.0f);
    }
    mbe_set_frame_mark(mp, MBE_FRAME_MARK_NONE);
}

/* A model in an initialized state (mbe_initMbeParms()), so that every field
 * the library may read has a value, then set as set_model() sets it. */
static void
blank_model(mbe_parms* mp, double hz, int L, int voiced, float amplitude) {
    mbe_parms prev, enhanced;
    mbe_initMbeParms(mp, &prev, &enhanced);
    set_model(mp, hz, L, voiced, amplitude);
}

/* A model's amplitudes, as rendered (Ml) and as decoded (log2Ml, which the
 * phases are regenerated from). */
static void
copy_amplitudes(mbe_parms* dst, const mbe_parms* src) {
    memcpy(dst->Ml, src->Ml, sizeof(dst->Ml));
    memcpy(dst->log2Ml, src->log2Ml, sizeof(dst->log2Ml));
}

/* A stream's next frame: its state, with `model`'s pitch, voicing and amplitudes. */
static mbe_parms
with_model(const mbe_parms* state, const mbe_parms* model) {
    mbe_parms cur = *state;
    cur.w0 = model->w0;
    cur.L = model->L;
    memcpy(cur.Vl, model->Vl, sizeof(cur.Vl));
    copy_amplitudes(&cur, model);
    mbe_set_frame_mark(&cur, MBE_FRAME_MARK_NONE);
    return cur;
}

/* The next frame of a stream: `last` is the frame before it as synthesized,
 * `model` the new frame's model and mark. Renders the voiced part alone (no
 * transform plan), at unit gain, the way `rendering` says, and leaves the new
 * state in `last`. */
static void
next_frame_as(float out[160], mbe_parms* last, const mbe_parms* model, int from_silence,
              enum mbe_voiced_synthesis rendering) {
    mbe_parms cur = *last;
    cur.w0 = model->w0;
    cur.L = model->L;
    memcpy(cur.Vl, model->Vl, sizeof(cur.Vl));
    copy_amplitudes(&cur, model);
    mbe_set_frame_mark(&cur, mbe_frame_mark(model));
    memset(out, 0, 160 * sizeof(float));
    mbe_synthesize_subframes(out, &cur, last, NULL, 1.0f,
                             from_silence ? MBE_SYNTHESIS_FROM_SILENCE : MBE_SYNTHESIS_CONTINUES, rendering);
    *last = cur;
}

/* next_frame_as() for a model carrying a word in PHIl[0] in place of a mark
 * (a rate-33 pulsed-row word): the word goes with the model as stored. */
static void
next_frame_with_word(float out[160], mbe_parms* last, const mbe_parms* model, int from_silence,
                     enum mbe_voiced_synthesis rendering) {
    mbe_parms cur = *last;
    cur.w0 = model->w0;
    cur.L = model->L;
    memcpy(cur.Vl, model->Vl, sizeof(cur.Vl));
    copy_amplitudes(&cur, model);
    cur.PHIl[0] = model->PHIl[0];
    memset(out, 0, 160 * sizeof(float));
    mbe_synthesize_subframes(out, &cur, last, NULL, 1.0f,
                             from_silence ? MBE_SYNTHESIS_FROM_SILENCE : MBE_SYNTHESIS_CONTINUES, rendering);
    *last = cur;
}

static void
next_frame_from(float out[160], mbe_parms* last, const mbe_parms* model, int from_silence) {
    next_frame_as(out, last, model, from_silence, MBE_VOICED_SYNTHESIS_DVSI);
}

static void
next_frame(float out[160], mbe_parms* last, const mbe_parms* model) {
    next_frame_from(out, last, model, 0);
}

static void
fresh_stream(mbe_parms* last) {
    mbe_parms prev, enhanced;
    mbe_initMbeParms(last, &prev, &enhanced);
    set_model(last, 100.0, 30, 0, 0.0f);
}

/* Cycles since the last pulse at the end of the frame `mp` holds. */
static double
pulse_phase(const mbe_parms* mp) {
    return (double)mp->noiseOverlap[PHASE_SLOT];
}

/* Whether the pulse phase a frame stored lies in [0, 1) as stored, read from
 * its bits (a comparison modulo a cycle takes 1.0 for 0). */
static int
stored_phase_in_range(const mbe_parms* mp) {
    uint32_t bits;
    memcpy(&bits, &mp->noiseOverlap[PHASE_SLOT], sizeof(bits));
    return bits < UINT32_C(0x3F800000); /* +0 up to, not including, 1.0f */
}

/* a - b in cycles, wrapped to [-0.5, 0.5). */
static double
cycles_apart(double a, double b) {
    const double d = a - b;
    return d - floor(d + 0.5);
}

static double
cycles_of(double hz, double samples) {
    return hz * samples / 8000.0;
}

static double
component_amplitude(const float* x, int n, double hz) {
    double re = 0.0, im = 0.0;
    for (int i = 0; i < n; ++i) {
        const double t = 2.0 * M_PI * hz * i / 8000.0;
        re += x[i] * cos(t);
        im += x[i] * sin(t);
    }
    return 2.0 * sqrt(re * re + im * im) / n;
}

/* Phase (cosine convention) of the component at `hz`, with the time origin at
 * sample `origin`. */
static double
component_phase(const float* x, int n, double hz, int origin) {
    double re = 0.0, im = 0.0;
    for (int i = 0; i < n; ++i) {
        const double t = 2.0 * M_PI * hz * (i - origin) / 8000.0;
        re += x[i] * cos(t);
        im -= x[i] * sin(t);
    }
    return atan2(im, re);
}

static int
all_finite(const float* x, int n) {
    for (int i = 0; i < n; ++i) {
        uint32_t bits;
        memcpy(&bits, &x[i], sizeof(bits));
        if ((bits & 0x7FFFFFFFu) >= 0x7F800000u) {
            return 0;
        }
    }
    return 1;
}

/* Whether x is a positive normal float, by its bit pattern (as the library's
 * positive_normal() reads a pitch or a magnitude). */
static int
positive_normal_bits(float x) {
    uint32_t bits;
    memcpy(&bits, &x, sizeof(bits));
    return bits >= UINT32_C(0x00800000) && bits < UINT32_C(0x7F800000);
}

/* Whether x is +0, by its bit pattern. */
static int
is_plus_zero(float x) {
    uint32_t bits;
    memcpy(&bits, &x, sizeof(bits));
    return bits == 0u;
}

static int
same_bits(const float* a, const float* b, int n) {
    for (int i = 0; i < n; ++i) {
        uint32_t x, y;
        memcpy(&x, &a[i], sizeof(x));
        memcpy(&y, &b[i], sizeof(y));
        if (x != y) {
            return 0;
        }
    }
    return 1;
}

/* The low band every subframe rendering plays, from its statement
 * (mbe_low_band.h, mbe_adaptive.h; docs/dvsi-parity.md, "DVSI's low band"), in
 * double. D-STAR's and P25's renderings: a third-order Butterworth high-pass
 * at 75 Hz, H(s) = s^3 / ((s + 1)(s^2 + s + 1)) at s = j hz / 75, and the
 * adaptive cut, (f / corner)^2 on a band under the corner; rate 33's: the same
 * cut, and in place of H its ratio to the filter over time that runs on the
 * rate-33 output (H through the bilinear transform at 8 kHz prewarped at 75
 * Hz: H at the warped frequency 75 tan(pi hz / 8000) / tan(pi 75 / 8000)), so
 * H(hz) / H(warped), each factor as below (not the library's closed form);
 * ProVoice's (and every other value's): a second-order Butterworth high-pass
 * at 100 Hz, H(s) = s^2 / (s^2 + sqrt2 s + 1) at s = j hz / 100, and no cut. */
struct reference_band {
    int dvsi;      /* DVSI's filter and the cut: 1, or 2 for rate 33's ratio */
    double corner; /* the cut's corner, Hz; 0 for none */
};

static int
reference_dvsi_band(enum mbe_voiced_synthesis rendering) {
    if (rendering == MBE_VOICED_SYNTHESIS_DVSI_AMBE2450) {
        return 2;
    }
    return rendering == MBE_VOICED_SYNTHESIS_DVSI || rendering == MBE_VOICED_SYNTHESIS_DVSI_IMBE;
}

/* A rendering's low band with no cut (a stream whose corner lies under every
 * harmonic the test reads). */
static struct reference_band
reference_band_of(enum mbe_voiced_synthesis rendering) {
    const struct reference_band band = {reference_dvsi_band(rendering), 0.0};
    return band;
}

static double
reference_second_order_gain(double hz) {
    if (!(hz > 0.0)) {
        return 0.0;
    }
    const double x = hz / 100.0;
    return (x * x) / sqrt((x * x * x * x) + 1.0);
}

static double
reference_second_order_phase(double hz) {
    if (!(hz > 0.0)) {
        return 0.0;
    }
    const double x = hz / 100.0;
    return M_PI - atan2(sqrt(2.0) * x, 1.0 - (x * x));
}

/* The third-order filter from its pole-zero form, |H| and arg H as the
 * product of its three factors (not the library's closed form). */
static double
reference_third_order_gain(double hz) {
    if (!(hz > 0.0)) {
        return 0.0;
    }
    const double x = hz / 75.0;
    const double first = sqrt(1.0 + (x * x));                                  /* |j x + 1| */
    const double second = sqrt(((1.0 - (x * x)) * (1.0 - (x * x))) + (x * x)); /* |(j x)^2 + j x + 1| */
    return (x * x * x) / (first * second);
}

static double
reference_third_order_phase(double hz) {
    if (!(hz > 0.0)) {
        return 0.0;
    }
    const double x = hz / 75.0;
    return (1.5 * M_PI) - atan2(x, 1.0) - atan2(x, 1.0 - (x * x));
}

/* A harmonic's frequency as the library's low band compares it with the
 * corner (the arithmetic its rule states: w0 times 8000 / (2 pi) in float,
 * rounded to float, times l, rounded again). */
static float
reference_knee_hz(float w0, int l) {
    volatile float per_harmonic = w0 * (8000.0f / (2.0f * (float)M_PI));
    volatile float hz = per_harmonic * (float)l;
    return hz;
}

/* The cut's scale on harmonic l of pitch w0: (f / corner)^2 under the corner
 * (f compared as the library forms it), 1 at or above it or with no cut. */
static double
reference_cut(const struct reference_band* band, float w0, int l) {
    const double hz = (double)reference_knee_hz(w0, l);
    if (!band->dvsi || !(band->corner > 0.0) || !(hz < band->corner)) {
        return 1.0;
    }
    return (hz / band->corner) * (hz / band->corner);
}

/* The frequency a band's filter is taken at: under DVSI's low band the one
 * float the cut is compared at too (reference_knee_hz()), else l w0 8000 /
 * (2 pi) in double. */
static double
reference_band_hz(const struct reference_band* band, float w0, int l) {
    return band->dvsi ? (double)reference_knee_hz(w0, l) : (double)w0 * l * 8000.0 / (2.0 * M_PI);
}

/* The frequency at which the filter over time responds as H does at hz. */
static double
reference_warped_hz(double hz) {
    return 75.0 * tan(M_PI * hz / 8000.0) / tan(M_PI * 75.0 / 8000.0);
}

static double
reference_band_gain(const struct reference_band* band, double hz) {
    if (band->dvsi == 2) {
        return reference_third_order_gain(hz) / reference_third_order_gain(reference_warped_hz(hz));
    }
    return band->dvsi ? reference_third_order_gain(hz) : reference_second_order_gain(hz);
}

static double
reference_band_phase(const struct reference_band* band, double hz) {
    if (band->dvsi == 2) {
        return reference_third_order_phase(hz) - reference_third_order_phase(reference_warped_hz(hz));
    }
    return band->dvsi ? reference_third_order_phase(hz) : reference_second_order_phase(hz);
}

/* The adaptive low cut's tracker, from its statement (mbe_low_band.h): 110 Hz
 * at a stream's start; one frame on, a frame whose model has every band 1..L
 * voiced, a positive pitch, no tone mark, no silence mark and is no AMBE
 * silence model moves it toward its fundamental, T + 0.043 (f0 - T), in double
 * from the stored floats, kept within 50 to 500 Hz and rounded to float once,
 * as the library carries it; the corner a frame applies is min(T, 200) of the
 * tracker the frame before left, its own model and its mid-frame model at that
 * corner, the last frame's own model at the corner that frame applied. */
struct reference_tracker {
    float track;  /* the tracker; 0 before the stream's first frame (110 then) */
    float corner; /* the corner the last frame applied; 0 before the first frame */
};

static float
reference_track(const struct reference_tracker* tracker) {
    return (tracker->track > 0.0f) ? tracker->track : 110.0f;
}

static float
reference_corner_now(const struct reference_tracker* tracker) {
    const float track = reference_track(tracker);
    return (track < 200.0f) ? track : 200.0f;
}

/* Whether a model is the AMBE silence model in `rendering`: 2 pi / 32 (as
 * this test rounds it to float) with 14 harmonics in D-STAR's rendering, 15 in
 * rate 33's. */
static int
reference_silence_model(const mbe_parms* mp, enum mbe_voiced_synthesis rendering) {
    const float silence = (float)(2.0 * M_PI / 32.0);
    uint32_t a, b;
    memcpy(&a, &mp->w0, sizeof(a));
    memcpy(&b, &silence, sizeof(b));
    if (a != b) {
        return 0;
    }
    return (rendering == MBE_VOICED_SYNTHESIS_DVSI && mp->L == 14)
           || (rendering == MBE_VOICED_SYNTHESIS_DVSI_AMBE2450 && mp->L == 15);
}

/* Whether a frame's model, as the synthesis is handed it, moves the tracker in
 * `rendering`: every band 1..L voiced, a positive pitch, not marked as a tone
 * model; not marked as a silence frame (MBE_FRAME_MARK_PREVIOUS_HELD), but for
 * P25's rendering, which gives every voiced model its own mark before it is
 * read; and no AMBE silence model. */
static int
reference_moves_tracker(const mbe_parms* mp, enum mbe_voiced_synthesis rendering) {
    /* A pitch is one when it is positive, finite and normal, by its bit
     * pattern: a subnormal is zero under flush-to-zero, and infinity and NaN
     * are no pitch (the library's class of a pitch). */
    uint32_t pitch_bits;
    memcpy(&pitch_bits, &mp->w0, sizeof(pitch_bits));
    if (pitch_bits - UINT32_C(0x00800000) >= UINT32_C(0x7F000000) || mbe_frame_mark(mp) == MBE_FRAME_MARK_TONE
        || mp->L < 1) {
        return 0;
    }
    for (int l = 1; l <= mp->L; ++l) {
        if (mp->Vl[l] != 1) {
            return 0;
        }
    }
    if (mbe_frame_mark(mp) == MBE_FRAME_MARK_PREVIOUS_HELD && rendering != MBE_VOICED_SYNTHESIS_DVSI_IMBE) {
        return 0;
    }
    return !reference_silence_model(mp, rendering);
}

/* The tracker one frame on by the rule, before it is rounded: f0 = w0 8000 /
 * (2 pi) and T + 0.043 (f0 - T) in double from the stored floats, kept within
 * 50 to 500 Hz (for a model that moves it). */
static double
reference_track_exact(float track, const mbe_parms* model) {
    const double f0 = (double)model->w0 * (8000.0 / (2.0 * M_PI));
    return fmin(fmax((double)track + (0.043 * (f0 - (double)track)), 50.0), 500.0);
}

/* The tracker one frame on, rounded to float once (volatile, so that x87
 * rounds it too); a frame that does not move it leaves it. */
static float
rule_track(float track, const mbe_parms* model, enum mbe_voiced_synthesis rendering) {
    if (!reference_moves_tracker(model, rendering)) {
        return track;
    }
    volatile float rounded = (float)reference_track_exact(track, model);
    return rounded;
}

/* The smaller of the spacings either side of a positive float. */
static double
float_spacing(float x) {
    const double above = (double)nextafterf(x, INFINITY) - (double)x;
    const double below = (double)x - (double)nextafterf(x, 0.0f);
    return (above < below) ? above : below;
}

/* How near a rounding tie, in units of the float spacing, the exact step may lie
 * for the tolerance below to accept the float on its other side. */
#define TRACK_TIE_BAND 1.0e-7

/* The comparisons of a tracker step whose exact value lies within
 * TRACK_TIE_BAND of a tie (counted on every build; test_low_cut_ties() states
 * how many the test's inputs give). */
static long g_track_near_ties;
static long g_track_steps;

/* Whether a frame stored the tracker the rule gives from `track` on `model`:
 * the same bits where the build lets this test form the step as the library
 * does (MID_PITCH_INEXACT 0: IEEE double, no contraction, no excess
 * precision); elsewhere (fast-math, fused multiply-adds, excess precision,
 * where the library's double may differ from this test's by a few units in
 * its last place, about 1e-9 of a float spacing here) the stored value must
 * be the exact step rounded to nearest: within half its spacing and
 * TRACK_TIE_BAND of it. The one exception, as docs/testing.md states it: where
 * the exact step lies within TRACK_TIE_BAND of the spacing from a tie between
 * two floats, either float passes, the wrong one an ulp off included. Every
 * step compared is checked for that (g_track_near_ties). A frame that does not
 * move the tracker must store `track` itself. */
static int
track_is(float stored, float track, const mbe_parms* model, enum mbe_voiced_synthesis rendering) {
    const float want = rule_track(track, model, rendering);
    const int moves = reference_moves_tracker(model, rendering);
    if (moves) {
        const double exact = reference_track_exact(track, model);
        const double spacing = float_spacing(want);
        const double tie = (double)want + ((exact > (double)want) ? 0.5 : -0.5) * spacing;
        g_track_steps++;
        g_track_near_ties += fabs(exact - tie) <= TRACK_TIE_BAND * spacing;
    }
    if (same_bits(&stored, &want, 1)) {
        return 1;
    }
    if (!MID_PITCH_INEXACT || !moves) {
        return 0;
    }
    const double exact = reference_track_exact(track, model);
    return stored > 0.0f && fabs((double)stored - exact) <= (0.5 + TRACK_TIE_BAND) * float_spacing(stored);
}

/* The three models' bands of a frame in `rendering` (the last frame's own, the
 * mid-frame one, this frame's own) from the tracker the frame starts from; the
 * reference's tracker is taken one frame on after the frame
 * (reference_tracker_next()). */
static void
reference_tracker_frame(const struct reference_tracker* tracker, enum mbe_voiced_synthesis rendering,
                        struct reference_band band[3]) {
    const double now = (double)reference_corner_now(tracker);
    const int dvsi = reference_dvsi_band(rendering);
    band[0].dvsi = band[1].dvsi = band[2].dvsi = dvsi;
    band[0].corner = dvsi ? ((tracker->corner > 0.0f) ? (double)tracker->corner : now) : 0.0;
    band[1].corner = band[2].corner = dvsi ? now : 0.0;
}

/* Whether a frame stored the tracker and corner the reference gives one frame
 * on from `tracker` on the frame's model `cur` (track_is(): by bits where the
 * build allows, else to half an ulp; the corner, min(T, 200) of the tracker
 * before, by bits), and 0 in both slots in a rendering without the low cut;
 * then the reference takes the stored tracker, so that each frame is checked
 * as one step from the state the frame before left. */
static int
reference_tracker_next(struct reference_tracker* tracker, const mbe_parms* mp, const mbe_parms* cur,
                       enum mbe_voiced_synthesis rendering) {
    const float stored_track = mp->noiseOverlap[MBE_LOW_CUT_TRACK_SLOT];
    const float stored_corner = mp->noiseOverlap[MBE_LOW_CUT_CORNER_SLOT];
    if (!reference_dvsi_band(rendering)) {
        uint32_t a, b;
        memcpy(&a, &stored_track, sizeof(a));
        memcpy(&b, &stored_corner, sizeof(b));
        return a == 0u && b == 0u;
    }
    const float corner = reference_corner_now(tracker);
    const int ok =
        track_is(stored_track, reference_track(tracker), cur, rendering) && same_bits(&stored_corner, &corner, 1);
    tracker->track = stored_track;
    tracker->corner = corner;
    return ok;
}

/* The voiced harmonics the reference's waveform streams (run_waveform()) cut,
 * by model: [0] the last frame's own model where its corner is not the frame's
 * (the tracker moved in the frame before), [1] the mid-frame model, [2] the
 * frame's own model; so that a test can say the cut reached all three. */
static long g_low_cut_counts[3];

static void
count_low_cut(const struct mbe_subframe_model models[3], const struct reference_band band[3]) {
    for (int i = 0; i < 3; ++i) {
        if (!band[i].dvsi || (i == 0 && fabs(band[0].corner - band[1].corner) < 1.0e-3)) {
            continue;
        }
        for (int l = 1; l <= models[i].L; ++l) {
            if (models[i].voiced[l] == 1 && reference_cut(&band[i], models[i].w0, l) < 1.0) {
                g_low_cut_counts[i]++;
            }
        }
    }
}

/* P25 parameter bits with pitch code b0. */
static void
set_imbe_b0(char imbe_d[88], int b0) {
    static const int index[8] = {0, 1, 2, 3, 4, 5, 85, 86};
    for (int i = 0; i < 8; ++i) {
        imbe_d[index[i]] = (char)((b0 >> (7 - i)) & 1);
    }
}

/* The frame marks: only an exact stored value counts, and one replaces another. */
static void
test_frame_marks(void) {
    static const enum mbe_frame_mark marks[] = {MBE_FRAME_MARK_NONE,         MBE_FRAME_MARK_PITCH_CARRIES,
                                                MBE_FRAME_MARK_PITCH_ABSENT, MBE_FRAME_MARK_PREVIOUS_HELD,
                                                MBE_FRAME_MARK_TONE,         MBE_FRAME_MARK_ONSET_COLUMNS,
                                                MBE_FRAME_MARK_MID_COLUMN_0, MBE_FRAME_MARK_MID_COLUMNS_0_1,
                                                MBE_FRAME_MARK_LATE_ONSET};

    static const uint32_t others[] = {0x7FC00000u, 0x7F800000u, 0xFF800000u, 0x80000000u, 0x3F800001u, 0x40400001u,
                                      0x40A00001u, 0x40C00001u, 0x40E00001u, 0x40BFFFFFu, 0x40900000u, 0x41000000u,
                                      0x429E0000u, 0xBF800000u, 0xC0000000u, 0x00000001u};
    mbe_parms mp;
    memset(&mp, 0, sizeof(mp));
    assert(mbe_frame_mark(&mp) == MBE_FRAME_MARK_NONE);
    for (size_t i = 0; i < sizeof(marks) / sizeof(marks[0]); ++i) {
        mbe_set_frame_mark(&mp, marks[i]);
        assert(mbe_frame_mark(&mp) == marks[i]);
        /* Stored as the mark's value in float. */
        const float stored = (float)marks[i];
        assert(same_bits(&mp.PHIl[0], &stored, 1));
        assert(mbe_voicing_onset_delay(&mp) == ((marks[i] == MBE_FRAME_MARK_LATE_ONSET) ? MBE_VOICING_ONSET_LATE : 0));
    }
    for (size_t i = 0; i < sizeof(others) / sizeof(others[0]); ++i) {
        memcpy(&mp.PHIl[0], &others[i], sizeof(others[i]));
        assert(mbe_frame_mark(&mp) == MBE_FRAME_MARK_NONE);
        assert(mbe_voicing_onset_delay(&mp) == 0);
    }
    mbe_set_voicing_onset_delay(&mp, 1);
    assert(mbe_frame_mark(&mp) == MBE_FRAME_MARK_LATE_ONSET);
    mbe_set_voicing_onset_delay(&mp, 0);
    assert(mbe_frame_mark(&mp) == MBE_FRAME_MARK_NONE);
}

/* A steady voiced model renders as its harmonics: each at 2 Ml times the
 * roll-off's gain and the voiced gain passed in, with the phase the frame
 * stores (PHIl) plus the roll-off's at the frame's end. 187.5 Hz has a period
 * of 128/3 samples, so the pulses fall between samples. */
static void
test_steady_model_is_its_harmonics(void) {
    static float out[10 * 160];
    mbe_parms last, model;
    fresh_stream(&last);
    set_model(&model, 187.5, 18, 18, 0.0f);
    for (int l = 1; l <= model.L; ++l) {
        set_amplitude(&model, l, 8.0f + (float)((l * 7) % 5));
    }
    for (int f = 0; f < 10; ++f) {
        next_frame(out + ((size_t)f * 160u), &last, &model);
    }
    /* Thirty periods from the third frame on. The low cut's corner stays under
     * the fundamental (the tracker rises toward 187.5 Hz from 110 and never
     * reaches it), so no harmonic is cut: D-STAR's filter alone. */
    const struct reference_band band = reference_band_of(MBE_VOICED_SYNTHESIS_DVSI);
    assert(last.noiseOverlap[MBE_LOW_CUT_TRACK_SLOT] < 187.0f);
    for (int l = 1; l <= model.L; ++l) {
        const double hz = 187.5 * l;
        const double want = 2.0 * (double)model.Ml[l] * reference_band_gain(&band, hz);
        const double got = component_amplitude(out + 320, 1280, hz);
        assert(fabs(got / want - 1.0) < 2e-3);
        const double phase = component_phase(&out[1344], 256, hz, 256); /* the last 256 samples */
        const double stored = (double)last.PHIl[l] + reference_band_phase(&band, hz);
        assert(fabs(atan2(sin(phase - stored), cos(phase - stored))) < 0.02);
    }
    /* The gain argument scales the voiced part. */
    float unit[160], scaled[160];
    mbe_parms a = last, b = last, a_prev = last, b_prev = last;
    memset(unit, 0, sizeof(unit));
    memset(scaled, 0, sizeof(scaled));
    mbe_synthesize_subframes(unit, &a, &a_prev, NULL, 1.0f, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI);
    mbe_synthesize_subframes(scaled, &b, &b_prev, NULL, 1.25f, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI);
    for (int n = 0; n < 160; ++n) {
        assert(fabs((double)scaled[n] - 1.25 * (double)unit[n]) <= 1e-4 * (1.0 + fabs((double)unit[n])));
    }
}

/* The first voiced frame after one with no voiced band starts the train at
 * the frame's start, at its own pitch, whatever phases the stream held; the
 * frame's last pulse, and so its phase, follow from that alone. */
static void
test_onset_starts_the_train(void) {
    float out[2][160];
    mbe_parms stream[2], voiced;
    set_model(&voiced, 230.0, 15, 15, 16.0f);
    for (int history = 0; history < 2; ++history) {
        mbe_parms* last = &stream[history];
        fresh_stream(last);
        set_model(last, 150.0, 20, 0, 4.0f);
        for (int l = 1; l <= 56; ++l) {
            last->PSIl[l] = history ? 1.7f * (float)l : 0.0f;
            last->PHIl[l] = history ? 3.1f * (float)l : 0.0f;
        }
        /* A phase and pulses a frame with no voiced band cannot have left. */
        last->noiseOverlap[0] = history ? 3.0f : 0.0f;
        last->noiseOverlap[1] = history ? -12.0f : 0.0f;
        last->noiseOverlap[PHASE_SLOT] = history ? 0.4f : 0.0f;
        next_frame(out[history], last, &voiced);
    }
    const mbe_parms* first = &stream[0];
    const float* a = out[0];
    assert(same_bits(out[0], out[1], 160));
    assert(fabs(cycles_apart(pulse_phase(first), cycles_of(230.0, 160.0))) < 1e-5);
    /* Pulses every 8000/230 samples from the frame's start: five of them. */
    assert(first->noiseOverlap[0] == 5.0f);
    assert(first->noiseOverlap[5] == -160.0f);
    assert(fabs((double)first->noiseOverlap[4] - (-160.0 + 8000.0 / 230.0)) < 1e-3);
    /* Harmonic l's phase at the frame's end, as the next frame reads it. */
    for (int l = 1; l <= 15; ++l) {
        const double expect =
            (double)l * (2.0 * M_PI * pulse_phase(first) - (double)MBE_PULSE_PEAK * (double)voiced.w0);
        assert(fabs((double)first->PSIl[l] - expect) < 1e-3 * (1.0 + fabs(expect)));
    }
    /* Nothing sounds before the first response rises. */
    assert(a[0] == 0.0f);
    double early = 0.0, late = 0.0;
    for (int n = 0; n < 160; ++n) {
        *((n < 80) ? &early : &late) += (double)a[n] * (double)a[n];
    }
    assert(early > 0.0 && late > early);
}

/* A frame marked as a late onset (rate 33's V/UV row 15) starts its voiced
 * bands in its second subframe, in the rate-33 rendering whatever the frame
 * before: after a frame with no voiced band no pulse comes before sample 80;
 * after a voiced frame the mid-frame model voices nothing too, and the pulse
 * train runs on, not restarted, through the first subframe at the previous
 * frame's pitch and through the second at this frame's. In the other
 * renderings the mark acts after a frame with no voiced band alone, as before
 * the rate-33 rows' reading: after a voiced frame it changes nothing. */
static void
test_late_onset(void) {
    const enum mbe_voiced_synthesis rate33 = MBE_VOICED_SYNTHESIS_DVSI_AMBE2450;
    float out[160], plain[160];
    mbe_parms last, voiced;
    fresh_stream(&last);
    set_model(&last, 150.0, 20, 0, 4.0f);
    set_model(&voiced, 230.0, 15, 15, 16.0f);
    mbe_set_frame_mark(&voiced, MBE_FRAME_MARK_LATE_ONSET);
    mbe_parms other = last;
    float other_out[160];
    next_frame_as(out, &last, &voiced, 0, rate33);
    next_frame(other_out, &other, &voiced);
    /* The train and the state as D-STAR's rendering leaves them, and both
     * silent over the first subframe; the samples differ by the band response
     * (rate 33 renders its filter's ratio to the filter over time, which runs
     * on its output, in place of the analog filter's phase and gain). */
    assert(same_bits(last.noiseOverlap, other.noiseOverlap, 96));
    for (int n = 0; n < 80; ++n) {
        assert(other_out[n] == 0.0f);
    }
    assert(other_out[100] != 0.0f);
    assert(fabs(cycles_apart(pulse_phase(&last), cycles_of(230.0, 80.0))) < 1e-5);
    assert(last.noiseOverlap[0] == 3.0f);
    assert(last.noiseOverlap[3] == -80.0f);
    for (int n = 0; n < 80; ++n) {
        assert(out[n] == 0.0f);
    }
    assert(out[100] != 0.0f);

    /* After a voiced frame at 200 Hz. */
    mbe_parms before;
    set_model(&before, 200.0, 18, 18, 16.0f);
    next_frame_as(out, &last, &before, 0, rate33);
    const double phase = pulse_phase(&last);
    mbe_parms marked = last, unmarked = last, other_marked = last, other_unmarked = last;
    next_frame_as(out, &marked, &voiced, 0, rate33);
    assert(fabs(cycles_apart(pulse_phase(&marked), phase + cycles_of(200.0, 80.0) + cycles_of(230.0, 80.0))) < 1e-5);
    struct mbe_subframe_model mid;
    mbe_subframe_mid_model(&last, &voiced, 1, MBE_SYNTHESIS_CONTINUES, rate33, &mid);
    assert(!mid.any_voiced);
    next_frame(other_out, &other_marked, &voiced);
    mbe_set_frame_mark(&voiced, MBE_FRAME_MARK_NONE);
    next_frame_as(plain, &unmarked, &voiced, 0, rate33);
    assert(!same_bits(out, plain, 160));
    next_frame(plain, &other_unmarked, &voiced);
    assert(same_bits(other_out, plain, 160) && same_bits(other_marked.noiseOverlap, other_unmarked.noiseOverlap, 96));
}

/* Through voiced speech the pitch moves linearly from one model's to the
 * next: over a frame the pulse phase advances by the mean pitch of each
 * subframe, the mid-frame pitch being, in D-STAR's rendering, the geometric
 * mean of the two frames' times 1 + MBE_DSTAR_MID_PITCH_EXCESS (named: its
 * value is test_dstar_mid_pitch()'s). */
static void
test_pitch_step_keeps_the_train(void) {
    float out[160];
    mbe_parms last, model;
    fresh_stream(&last);
    set_model(&model, 200.0, 18, 18, 16.0f);
    for (int f = 0; f < 4; ++f) {
        next_frame(out, &last, &model);
    }
    static const double steps[] = {230.0, 180.0, 207.0};
    double hz = 200.0;
    for (size_t i = 0; i < sizeof(steps) / sizeof(steps[0]); ++i) {
        const double before = pulse_phase(&last);
        const double mid = sqrt(hz * steps[i]) * (1.0 + MBE_DSTAR_MID_PITCH_EXCESS);
        set_model(&model, steps[i], 16, 16, 16.0f);
        next_frame(out, &last, &model);
        const double advance = cycles_of(0.5 * (hz + mid), 80.0) + cycles_of(0.5 * (mid + steps[i]), 80.0);
        assert(fabs(cycles_apart(pulse_phase(&last), before + advance)) < 1e-4);
        /* The pulse spacing stays between the two pitch periods. */
        const int count = (int)last.noiseOverlap[0];
        const double shorter = 8000.0 / fmax(hz, steps[i]), longer = 8000.0 / fmin(hz, steps[i]);
        assert(count >= 3);
        for (int k = 1; k < count; ++k) {
            const double spacing = (double)last.noiseOverlap[k] - (double)last.noiseOverlap[k + 1];
            assert(spacing > shorter - 0.05 && spacing < longer + 0.05);
        }
        assert(all_finite(out, 160));
        hz = steps[i];
    }
}

/*
 * An independent rendering of a frame's voiced part, in double, from the rules
 * docs/dvsi-parity.md states: where the pulses fall (the pulse phase passing a
 * whole number, the pitch moving linearly across each subframe; found here by
 * bisection), and what each plays (both models of the subframe under the
 * linear crossfade, each through a window that rises over 16 samples, stays
 * whole until one pitch period after the pulse and falls over the 16 after).
 * The models' pitch, voicing and magnitudes are the library's, which
 * test_mid_model checks on their own; their phases are regenerated here from
 * the frames' log2Ml (reference_phases()).
 */
struct reference_train {
    double phase;    /* cycles since the last pulse */
    int count;       /* pulses kept */
    double time[96]; /* in samples from the stream's start */
};

/* Whether harmonic l of pitch w0 is rendered: below Nyquist in the library's
 * arithmetic, the product l w0 formed and compared in float (a harmonic just
 * under pi in double can round to pi in float and is then not rendered).
 * Stored through a volatile float so that this test rounds it under x87 excess
 * precision too; the library's comparison may keep the wider value there, so
 * the test that puts a harmonic on that edge runs in IEEE builds only. */
static int
below_nyquist(float w0, int l) {
    volatile float w = w0 * (float)l;
    return w < (float)M_PI;
}

static double
reference_window(double t, double period) {
    if (t < 0.0 || t >= period + 16.0) {
        return 0.0;
    }
    if (t < 16.0) {
        return 0.5 * (1.0 - cos(M_PI * t / 16.0));
    }
    return (t < period) ? 1.0 : 0.5 * (1.0 + cos(M_PI * (t - period) / 16.0));
}

/*
 * The phases US 5,701,390's edge-detection kernel regenerates from log2
 * amplitudes envelope[1..L], in double: 0 at l = 0, each value below log2(1e-6)
 * taken as that, falling by 0.72 per harmonic past L, mirrored below l = 1;
 * phase l is 0.44 times the sum over odd m up to 19 of (B[l + m] - B[l - m]) / m.
 */
static void
reference_phases(const double envelope[57], int L, double phase[57]) {
    double B[1 + 56 + 2 * 19]; /* B[19 + l], l from -19 to 75 */
    B[19] = 0.0;
    for (int l = 1; l <= L; ++l) {
        B[19 + l] = fmax(envelope[l], log2(1e-6));
    }
    for (int l = L + 1; l <= 75; ++l) {
        B[19 + l] = B[19 + L] - (0.72 * (double)(l - L));
    }
    for (int l = 1; l <= 19; ++l) {
        B[19 - l] = B[19 + l];
    }
    phase[0] = 0.0;
    for (int l = 1; l <= 56; ++l) {
        double sum = 0.0;
        for (int m = 1; m <= 19; m += 2) {
            sum += (B[19 + l + m] - B[19 + l - m]) / (double)m;
        }
        phase[l] = 0.44 * sum;
    }
}

/* Values v[1..L] at a position among L harmonics: linear between the two
 * harmonics around it, the first's under 1 and the last's from L on. */
static double
reference_value_at(const double v[57], int L, double position) {
    if (position < 1.0) {
        return v[1];
    }
    if (position >= (double)L) {
        return v[L];
    }
    const int below = (int)position;
    return v[below] + ((position - below) * (v[below + 1] - v[below]));
}

/* The IMBE renderings, P25's and ProVoice's. */
static int reference_imbe(enum mbe_voiced_synthesis rendering);

/* Values v[1..L] at the position l L / mid_L among L harmonics, the stated
 * arithmetic of the AMBE renderings' reading (docs/dvsi-parity.md, "Synthesis
 * in subframes"): l L divided by mid_L in integers, the quotient the harmonic
 * below and the remainder r the upper one's weight r / mid_L; harmonic 1 under
 * a quotient of 1, harmonic L from a quotient of L on, and a whole position
 * that harmonic's own value. */
static double
reference_value_by_position(const double v[57], int L, int l, int mid_L) {
    const int scaled = l * L, below = scaled / mid_L, rest = scaled % mid_L;
    if (below < 1) {
        return v[1];
    }
    if (below >= L) {
        return v[L];
    }
    if (rest == 0) {
        return v[below];
    }
    return v[below] + (((double)rest / (double)mid_L) * (v[below + 1] - v[below]));
}

/* What the mid-frame model of `rendering`, of pitch w0 and L harmonics,
 * reads of a frame's values v[] for its harmonic l: in P25's and ProVoice's
 * renderings at the harmonic's frequency, l w0 / w0_frame harmonics of the
 * frame, in double; in every other (D-STAR's and rate 33's) at the same
 * position among the frame's harmonics, l L_frame / L, in integers
 * (reference_value_by_position()). */
static double
reference_mid_value(const mbe_parms* mp, const double v[57], enum mbe_voiced_synthesis rendering, double w0, int L,
                    int l) {
    if (reference_imbe(rendering)) {
        return reference_value_at(v, mp->L, (w0 * (double)l) / (double)mp->w0);
    }
    return reference_value_by_position(v, mp->L, l, L);
}

/* Whether a model is a P25 tone model as the decoder plays one, formed here:
 * marked as a tone, its Vl[0] a tone word (flag 1 << 24, b0 in bits 16-23, l2
 * in 8-15, l1 in 0-7) naming one of b0's rows of the decoder's tone table (the
 * library's data, read through mbe_imbe4400_tone_row() and, for the row's
 * kind, mbe_imbe4400_tone_row_progress()), the model at b0's pitch on the
 * 2^-19 grid (formed here) by its bits and at eq 47's and 48's L and K (formed
 * here), exactly l1 and l2 voiced at a positive normal magnitude, a dual tone
 * of one amplitude's two in the ratio of the droops (a call-progress row's
 * free), every other harmonic unvoiced at 0 by its bits, log2Ml finite. */
/* sinc^2(pi l / 256), the tone player's droop at harmonic l, formed here. */
static double
reference_droop(int l) {
    const double x = M_PI * (double)l / 256.0;
    return (sin(x) / x) * (sin(x) / x);
}

/* A tone harmonic's level in the test's tone models: 100 times its droop, so
 * that two harmonics stand in the ratio the player writes. */
static float
tone_level(int l) {
    return (float)(100.0 * reference_droop(l));
}

static int
reference_tone_model(const mbe_parms* mp) {
    const int word = mp->Vl[0], b0 = (word >> 16) & 0xFF, l1 = word & 0xFF, l2 = (word >> 8) & 0xFF;
    if (mbe_frame_mark(mp) != MBE_FRAME_MARK_TONE || (word >> 24) != 1 || b0 > 207) {
        return 0;
    }
    int row = 0, progress = 0;
    for (int i = 0, rb0 = 0, rl1 = 0, rl2 = 0; mbe_imbe4400_tone_row(i, &rb0, NULL, &rl1, &rl2); ++i) {
        /* A row of the word's code, or a call-progress row of its group of
         * four codes ((b0 + 40) / 4, formed here). */
        const int kind = mbe_imbe4400_tone_row_progress(i);
        const int tested = rb0 == b0 || (kind == 1 && (rb0 + 40) / 4 == (b0 + 40) / 4);
        const int named = tested && rl1 == l1 && rl2 == l2;
        row |= named;
        progress |= named && kind == 1;
    }
    const float nominal = (float)(4 * M_PI) / (float)((float)b0 + 39.5);
    const int L = (int)(0.9254 * (int)((M_PI / nominal) + 0.25));
    const int K = (L < 37) ? (L + 2) / 3 : 12;
    const float pitch = (float)(2.0 * M_PI * floor(2097152.0 / (double)((2 * b0) + 79)) / 524288.0);
    if (!row || !same_bits(&pitch, &mp->w0, 1) || mp->L != L || mp->K != K || l1 < 1 || l1 > l2 || l2 > L) {
        return 0;
    }
    int shaped = 1;
    for (int k = 1; k <= mp->L && shaped; ++k) {
        const int tone = k == l1 || k == l2;
        uint32_t bits, log_bits;
        memcpy(&bits, &mp->Ml[k], sizeof(bits));
        memcpy(&log_bits, &mp->log2Ml[k], sizeof(log_bits));
        shaped =
            (mp->Vl[k] == (tone ? 1 : 0))
            && (tone ? (bits >= 0x00800000u && bits < 0x7F800000u) : same_bits(&mp->Ml[k], &(const float){0.0f}, 1))
            && (log_bits & 0x7FFFFFFFu) < 0x7F800000u;
    }
    if (shaped && progress) {
        /* a call-progress row's two levels are its own, each in [2^-64, 2^30] */
        uint32_t b1, b2;
        memcpy(&b1, &mp->Ml[l1], sizeof(b1));
        memcpy(&b2, &mp->Ml[l2], sizeof(b2));
        shaped = b1 >= 0x1F800000u && b1 <= 0x4E800000u && b2 >= 0x1F800000u && b2 <= 0x4E800000u;
    }
    if (shaped && l1 != l2 && !progress) {
        /* the player's ratio, droop(l2) / droop(l1), within 2^-20 */
        const double m1 = (double)mp->Ml[l1], m2 = (double)mp->Ml[l2];
        const double d1 = reference_droop(l1), d2 = reference_droop(l2);
        shaped = fabs((m2 * d1) - (m1 * d2)) <= (m1 * d2) / 1048576.0;
    }
    return shaped;
}

/* The phase kernel's input for band l of a frame in a rendering, before the
 * kernel's floor: its log2Ml as stored (not a finite number: the floor
 * exactly; finite, within +-1000), but in P25's rendering, for a band the
 * frame holds as unvoiced (Vl 0) with a finite log2Ml and not in a tone model
 * (reference_tone_model()), with the unvoiced factor 0.2046 / sqrt(w0) taken
 * out (the half-rate standard's log-magnitude domain: 2.289 + 0.5 log2(w0)
 * more), at the frame's own pitch. */
static double
reference_phase_input(const mbe_parms* mp, int l, enum mbe_voiced_synthesis rendering) {
    uint32_t bits;
    memcpy(&bits, &mp->log2Ml[l], sizeof(bits));
    if ((bits & 0x7FFFFFFFu) >= 0x7F800000u) {
        return (double)MBE_PHASE_LOG2_FLOOR;
    }
    const double stored = fmax(-1000.0, fmin(1000.0, (double)mp->log2Ml[l]));
    const int p25 = rendering == MBE_VOICED_SYNTHESIS_DVSI_IMBE;
    const int shifted = p25 && mp->Vl[l] == 0 && !reference_tone_model(mp);
    return stored + (shifted ? (0.5 * log2((double)mp->w0)) - log2((double)0.2046f) : 0.0);
}

/* The phases of a frame's own model, from its log2Ml as the rendering reads
 * it (reference_phase_input()). */
static void
reference_own_phases(const mbe_parms* mp, enum mbe_voiced_synthesis rendering, double phase[57]) {
    double envelope[57] = {0.0};
    for (int l = 1; l <= mp->L; ++l) {
        envelope[l] = reference_phase_input(mp, l, rendering);
    }
    reference_phases(envelope, mp->L, phase);
}

/* A frame's phase inputs v[1..L] in a rendering (reference_phase_input()),
 * every entry set. */
static void
reference_phase_inputs(const mbe_parms* mp, enum mbe_voiced_synthesis rendering, double v[57]) {
    for (int l = 0; l < 57; ++l) {
        v[l] = 0.0;
    }
    for (int l = 1; l <= mp->L; ++l) {
        v[l] = reference_phase_input(mp, l, rendering);
    }
}

/* The phases of the mid-frame model of `rendering`, of pitch w0 and L
 * harmonics, between two frames: from the mean of the two frames' phase
 * inputs (reference_phase_input()), each read where the rendering reads it
 * (reference_mid_value(): at the frequency in the IMBE renderings, at the
 * position in integers in the others). */
static void
reference_mid_phases(const mbe_parms* prev, const mbe_parms* cur, double w0, int L, enum mbe_voiced_synthesis rendering,
                     double phase[57]) {
    double envelope[57] = {0.0}, a[57], b[57];
    reference_phase_inputs(prev, rendering, a);
    reference_phase_inputs(cur, rendering, b);
    for (int l = 1; l <= L; ++l) {
        envelope[l] =
            0.5
            * (reference_mid_value(prev, a, rendering, w0, L, l) + reference_mid_value(cur, b, rendering, w0, L, l));
    }
    reference_phases(envelope, L, phase);
}

/* A frame's log2 magnitudes in the domain the mid-frame model interpolates
 * in: log2 Ml, an unvoiced band's with its factor 0.2046 / sqrt(w0) taken out;
 * a band with no positive magnitude far under any other. */
static void
reference_common_log2(const mbe_parms* mp, double common[57]) {
    const double unvoiced = log2((double)MBE_UNVOICED_MAGNITUDE_FACTOR / sqrt((double)mp->w0));
    for (int l = 0; l < 57; ++l) {
        common[l] = -1000.0; /* every entry set, a band past L included */
    }
    for (int l = 1; l <= mp->L; ++l) {
        common[l] =
            positive_normal_bits(mp->Ml[l]) ? log2((double)mp->Ml[l]) - ((mp->Vl[l] == 0) ? unvoiced : 0.0) : -1000.0;
    }
}

/* The mid-frame model's magnitudes in `rendering`, of pitch w0 and L
 * harmonics with band states voiced[] (0 unvoiced): the mean of the two
 * frames' common log2 magnitudes (reference_common_log2()), each read where the
 * rendering reads it (reference_mid_value()), an unvoiced band's factor at
 * w0 put back; none where the mean lies under -200. */
static void
reference_mid_magnitudes(const mbe_parms* prev, const mbe_parms* cur, double w0, int L, const unsigned char voiced[57],
                         enum mbe_voiced_synthesis rendering, double magnitude[57]) {
    double a[57], b[57];
    reference_common_log2(prev, a);
    reference_common_log2(cur, b);
    const double unvoiced = log2((double)MBE_UNVOICED_MAGNITUDE_FACTOR / sqrt(w0));
    for (int l = 1; l <= L; ++l) {
        const double mean =
            0.5
            * (reference_mid_value(prev, a, rendering, w0, L, l) + reference_mid_value(cur, b, rendering, w0, L, l));
        magnitude[l] = (mean > -200.0) ? exp2(mean + ((voiced[l] == 0) ? unvoiced : 0.0)) : 0.0;
    }
}

/* What a model plays t samples after a pulse, its harmonics at `phase`, under
 * its low band (`band`: the filter, and the cut at the model's corner). */
static double
reference_response(const struct mbe_subframe_model* model, const struct reference_band* band, const double phase[57],
                   double t) {
    double sum = 0.0;
    if (!model->any_voiced) {
        return 0.0;
    }
    for (int l = 1; l <= model->L; ++l) {
        const double w = (double)model->w0 * l;
        const double hz = reference_band_hz(band, model->w0, l);
        if (model->voiced[l] != 1 || !below_nyquist(model->w0, l)) {
            continue;
        }
        sum += 2.0 * (double)model->magnitude[l] * reference_band_gain(band, hz) * reference_cut(band, model->w0, l)
               * cos((w * (t - 16.0)) + phase[l] + reference_band_phase(band, hz));
    }
    return reference_window(t, 2.0 * M_PI / (double)model->w0) * sum;
}

/* Whether a pitch lies on P25's grid, n steps of 2^-19 cycle per sample, by
 * its bits: the float of 2 pi n / 2^19, formed here, for the n nearest it. */
static int
reference_grid_steps(float w0, long* n) {
    const double position = (double)w0 * 524288.0 / (2.0 * M_PI);
    if (!(position >= 0.5 && position < 262144.5)) {
        return 0;
    }
    *n = (long)floor(position + 0.5);
    if (*n < 1 || *n > 262144) {
        return 0;
    }
    const float grid = (float)(2.0 * M_PI * (double)*n / 524288.0);
    return same_bits(&grid, &w0, 1);
}

/* The pulses of one subframe from sample `start`, between models a and b, in
 * `rendering`: the rate moves linearly from a's fundamental to b's (after an
 * octave step where the period ratio asks for it); in P25's rendering, between
 * two voiced models on the 2^-19 grid with no octave step (decided on the
 * whole numbers: n_a / n_b strictly inside (1.6, 2.4) or (0.4, 0.6)), from n_a
 * steps to 2 floor((n_a + n_b) / 2) - n_a, so that the subframe advances the
 * train by 80 floor((n_a + n_b) / 2) steps; a crossing exactly at the end is
 * the next subframe's. */
static void
reference_advance(struct reference_train* train, double start, const struct mbe_subframe_model* a,
                  const struct mbe_subframe_model* b, enum mbe_voiced_synthesis rendering) {
    double from = (double)a->w0 / (2.0 * M_PI), to = (double)b->w0 / (2.0 * M_PI);
    long na = 0, nb = 0;
    int floored = 0;
    if (rendering == MBE_VOICED_SYNTHESIS_DVSI_IMBE && a->any_voiced && b->any_voiced
        && reference_grid_steps(a->w0, &na) && reference_grid_steps(b->w0, &nb)
        && !((5 * na > 8 * nb && 5 * na < 12 * nb) || (5 * na > 2 * nb && 5 * na < 3 * nb))) {
        from = (double)na / 524288.0;
        const long mean = (na + nb) / 2; /* both positive: the floor */
        const long end = (2 * mean) - na;
        to = (double)end / 524288.0;
        floored = 1;
    }
    if (!a->any_voiced && !b->any_voiced) {
        /* A new train starts after this subframe: nothing of the old one sounds on. */
        train->phase = 0.0;
        train->count = 0;
        return;
    }
    if (!b->any_voiced) {
        to = from;
    } else if (!a->any_voiced) {
        from = to;
    } else if (floored) {
        /* the floored sweep: no octave step */
    } else if (from / to > 1.6 && from / to < 2.4) {
        /* The new period about twice the old: the old train an octave down. */
        train->phase /= 2.0;
        from /= 2.0;
    } else if (from / to > 0.4 && from / to < 0.6) {
        /* About half: an octave up, its phase doubled within a cycle. */
        train->phase = fmod(2.0 * train->phase, 1.0);
        from *= 2.0;
    }
    const double first = train->phase;
    const double end = first + (80.0 * from) + ((to - from) * 80.0 * 80.0 / 160.0);
    for (int k = (first > 0.0) ? 1 : 0; (double)k < end; ++k) {
        double lo = 0.0, hi = 80.0;
        for (int step = 0; step < 60; ++step) {
            const double t = 0.5 * (lo + hi);
            if (first + (from * t) + ((to - from) * t * t / 160.0) < (double)k) {
                lo = t;
            } else {
                hi = t;
            }
        }
        assert(train->count < 96);
        train->time[train->count++] = start + hi;
    }
    train->phase = end - floor(end);
}

/* One subframe from sample `start`: every pulse so far plays model a going out
 * and model b coming in, at their phases. */
static void
reference_render(double* out, double start, const struct reference_train* train, const struct mbe_subframe_model* a,
                 const struct reference_band* a_band, const double a_phase[57], const struct mbe_subframe_model* b,
                 const struct reference_band* b_band, const double b_phase[57]) {
    for (int n = 0; n < 80; ++n) {
        const double fade = (double)n / 80.0;
        double sum = 0.0;
        for (int i = 0; i < train->count; ++i) {
            const double t = start + (double)n - train->time[i];
            sum += ((1.0 - fade) * reference_response(a, a_band, a_phase, t))
                   + (fade * reference_response(b, b_band, b_phase, t));
        }
        out[n] = sum;
    }
}

/* Whether a frame has a voiced band. */
static int
reference_voiced(const mbe_parms* mp) {
    for (int l = 1; l <= mp->L; ++l) {
        if (mp->Vl[l] == 1) {
            return 1;
        }
    }
    return 0;
}

static double away_from_whole(double x);

/* The IMBE renderings, P25's and ProVoice's: P25's 500 Hz columns and marks. */
static int
reference_imbe(enum mbe_voiced_synthesis rendering) {
    return rendering == MBE_VOICED_SYNTHESIS_DVSI_IMBE || rendering == MBE_VOICED_SYNTHESIS_DVSI_PROVOICE;
}

/*
 * The pulsed state of D-STAR's and P25's renderings, from the rule's statement
 * (docs/dvsi-parity.md, "D-STAR and P25: the pulsed state"), apart from the
 * library's own helpers: the 56 patterns of US 7,970,606's Table 2 typed here
 * as the table prints them (code b0 - 128 for P25, b0 - 64 for D-STAR; eight
 * channels of 500 Hz for the frame's own subframe, then eight for its
 * mid-frame subframe, lowest first, P pulsed), and the pitch of each code as
 * the codec's public decoder gives it.
 */
static const char* const k_pulsed_rows[56] = {
    "UUUUUUUP UUUUUUUU", "UUUUUUPU UUUUUUUU", "UUUUUUPP UUUUUUUU", "UUUUUPUU UUUUUUUU", "UUUUUPPP UUUUUUUU",
    "UUUUPPPP UUUUUUUU", "UUUPUUUU UUUUUUUU", "UUUPPUUU UUUUUUUU", "UUUUUUUU PUUUUUUU", "UUUUUUUU UUUPPUUU",
    "UUUUUUUU UUUPUUUU", "UUUUUUUU UUPPPPPU", "UUUUUUUU UUPUUUUU", "UUUUUUUU UUPPUUUU", "UUUUUUUU UUPPPUUU",
    "UUUUUUUU UUUPPPUU", "UUUUUUUU UUUUUUUP", "UUUUUUUU UUUUUPPP", "UUUUUUUU UUUUUUPU", "UUUUUUUU UUUUUPUU",
    "UUUUUUUU UUUUUUPP", "UUUUUUUU UUUUPPPP", "UUUUUUUU UUUUPUUU", "UUUUUUUU UUUUPPUU", "PUUUUUUU UUUUUUUU",
    "UUPPPUUU UUUUUUUU", "PPPUUUUU UUUUUUUU", "UUUPPPUU UUUUUUUU", "PPUUUUUU UUUUUUUU", "PPPPUUUU UUUUUUUU",
    "UUUPPPPP UUUUUUUU", "UUPPUUUU UUUUUUUU", "PPPPPPPP UUUUUUUU", "UUUUPUUU UUUUUUUU", "UUPPPPPP UUUUUUUU",
    "PPPPPUUU UUUUUUUU", "UUPUUUUU UUUUUUUU", "PPPPPPUU UUUUUUUU", "UPPPPPPP UUUUUUUU", "PPPPPPPU UUUUUUUU",
    "UUUUUUUU PPPPPPPP", "UUUUUUUU PPPPPUUU", "UUUUUUUU PPPUUUUU", "UUUUUUUU UPPPPPPP", "UUUUUUUU PPUUUUUU",
    "UUUUUUUU UUUPPPPP", "UUUUUUUU UUPPPPPP", "UUUUUUUU PPPPPPUU", "PPPPPPPP PPPPPPPP", "PPPPPPPP UUPPPPPP",
    "PPPUUUUU PPPUUUUU", "UUUPPPPP UUUPPPPP", "UUPPPPPP UUPPPPPP", "PPPPPPPP PPPUUUUU", "PPUUUUUU PPUUUUUU",
    "UUPUUUUU UUPUUUUU",
};

/* Whether channel k (0..7) of a code's own (mid 0) or mid-frame (mid 1) pattern is pulsed. */
static int
reference_pattern(int code, int mid, int k) {
    return k_pulsed_rows[code][(mid ? 9 : 0) + k] == 'P';
}

static int
reference_pattern_pulses(int code, int mid) {
    int any = 0;
    for (int k = 0; k < 8 && code >= 0; ++k) {
        any |= reference_pattern(code, mid, k);
    }
    return any;
}

/* The pitch the codec's public decoder gives pitch code b0 (D-STAR's when
 * `dstar`, else P25's), for a frame with no voiced band. */
static float
decoded_pitch(int dstar, int b0) {
    mbe_parms cur, prev, enhanced;
    mbe_initMbeParms(&cur, &prev, &enhanced);
    if (dstar) {
        char ambe_d[49] = {0};
        for (int i = 0; i < 6; ++i) {
            ambe_d[i] = (char)((b0 >> (6 - i)) & 1);
        }
        ambe_d[48] = (char)(b0 & 1);
        const int status = mbe_decodeAmbe2400Parms(ambe_d, &cur, &prev);
        assert(status == 0);
        (void)status;
    } else {
        char imbe_d[88] = {0};
        set_imbe_b0(imbe_d, b0);
        const int status = mbe_decodeImbe4400Parms(imbe_d, &cur, &prev);
        assert(status == 0);
        (void)status;
    }
    return cur.w0;
}

/* The pitch of reserved code `code` (0..55) in the codec of a rendering:
 * P25's for the IMBE renderings (ProVoice's too, which has no code: so a
 * ProVoice stream meets P25's reserved pitches), D-STAR's for the others. */
static float
reserved_pitch(enum mbe_voiced_synthesis rendering, int code) {
    static float pitches[2][56];
    static int filled = 0;
    if (!filled) {
        for (int c = 0; c < 56; ++c) {
            pitches[0][c] = decoded_pitch(0, 128 + c);
            pitches[1][c] = decoded_pitch(1, 64 + c);
        }
        filled = 1;
    }
    return pitches[reference_imbe(rendering) ? 0 : 1][code];
}

/* The reserved code of a model, or -1: in D-STAR's and P25's renderings, a
 * model with no voiced band at a reserved code's decoded pitch, bit for bit;
 * in rate 33's and ProVoice's none. */
static int
reference_code(const mbe_parms* mp, enum mbe_voiced_synthesis rendering) {
    if (rendering == MBE_VOICED_SYNTHESIS_DVSI_AMBE2450 || rendering == MBE_VOICED_SYNTHESIS_DVSI_PROVOICE) {
        return -1;
    }
    for (int l = 1; l <= mp->L; ++l) {
        if (mp->Vl[l] == 1) {
            return -1;
        }
    }
    for (int c = 0; c < 56; ++c) {
        const float pitch = reserved_pitch(rendering, c);
        if (same_bits(&pitch, &mp->w0, 1)) {
            return c;
        }
    }
    return -1;
}

/*
 * What a frame of the pulsed state leaves the next, as this test keeps it:
 * whether its mid-frame model emitted, whether its own code was read, and
 * P25's validity counter (US 7,970,606, FIG. 8): 0 for a fresh stream; a
 * model with a voiced band leaves it, one with no voiced band at the pitch of
 * the default code b0 25 or of a reserved code raises it by one to 3 at most,
 * one with no voiced band at the pitch of any other P25 code (b0 0..207, as
 * the public decoder gives it) lowers it by one to -10 at least, and one at a
 * pitch no code decodes to leaves it; P25 reads a frame's code only while the
 * counter the frame before left is 0 or more. D-STAR reads every code and
 * keeps no counter.
 */
struct reference_stream {
    int emitted, read, count;
};

/* The pitch P25's public decoder gives its default code, b0 25. */
static float
p25_default_pitch(void) {
    static float pitch = 0.0f;
    if (!(pitch > 0.0f)) {
        pitch = decoded_pitch(0, 25);
    }
    return pitch;
}

/* The codes the rendering reads: the last frame's (codes[0]) where that frame
 * read it, this frame's (codes[1]) where the counter allows; -1 for none. */
static void
reference_read_codes(const mbe_parms* last, const mbe_parms* cur, enum mbe_voiced_synthesis rendering,
                     const struct reference_stream* stream, int codes[2]) {
    const int p25 = rendering == MBE_VOICED_SYNTHESIS_DVSI_IMBE;
    codes[0] = (!p25 || stream->read) ? reference_code(last, rendering) : -1;
    codes[1] = (!p25 || stream->count >= 0) ? reference_code(cur, rendering) : -1;
}

/* The P25 pitch code (0..207) whose pitch, as the public decoder gives it,
 * w0 is bit for bit, or -1. */
static int
reference_p25_pitch_code(float w0) {
    static float pitches[208];
    static int filled = 0;
    if (!filled) {
        for (int b0 = 0; b0 < 208; ++b0) {
            pitches[b0] = decoded_pitch(0, b0);
        }
        filled = 1;
    }
    for (int b0 = 0; b0 < 208; ++b0) {
        if (same_bits(&pitches[b0], &w0, 1)) {
            return b0;
        }
    }
    return -1;
}

/* The counter a P25 frame leaves after `count`. */
static int
reference_next_count(const mbe_parms* cur, int count) {
    if (reference_voiced(cur)) {
        return count;
    }
    const int b0 = reference_p25_pitch_code(cur->w0);
    if (b0 < 0) {
        return count;
    }
    if (b0 == 25 || (b0 >= 128 && b0 <= 183)) {
        return (count < 3) ? count + 1 : 3;
    }
    return (count > -10) ? count - 1 : -10;
}

/* The pulsed bands (1) of a model under a code's pattern, from the rule: in a
 * model with no voiced band, an unvoiced band whose 500 Hz channel (the
 * eighth open above 3500 Hz), or the channel of 250 Hz higher, is pulsed. The
 * band's frequency is l w0 4000 / pi Hz in double, as the rule states it, the
 * float pitch widened: a harmonic just under a channel's edge (749.999964 Hz)
 * lies in the channel below, where the product in float would round it onto
 * the edge. */
static int
reference_channel_bands(const struct mbe_subframe_model* model, const int channels[8], int pulsed[57]) {
    int any = 0, some = 0;
    memset(pulsed, 0, 57 * sizeof(int));
    for (int k = 0; k < 8; ++k) {
        some |= channels[k];
    }
    if (!some || model->any_voiced) {
        return 0;
    }
    for (int l = 1; l <= model->L; ++l) {
        const double hz = (double)l * (double)model->w0 * (4000.0 / M_PI);
        if (model->voiced[l] != 0) {
            continue;
        }
        const int own = (int)fmin(floor(hz / 500.0), 7.0);
        const int reach = (int)fmin(floor((hz + 250.0) / 500.0), 7.0);
        if (channels[own] || channels[reach]) {
            pulsed[l] = 1;
            any = 1;
        }
    }
    return any;
}

static int
reference_pulse_bands(const struct mbe_subframe_model* model, int code, int mid, int pulsed[57]) {
    int channels[8] = {0};
    for (int k = 0; k < 8 && code >= 0; ++k) {
        channels[k] = reference_pattern(code, mid, k);
    }
    return reference_channel_bands(model, channels, pulsed);
}

/* The follower's pair of channels (#231): channel k (0..6) pulsed where the
 * last frame's code pulses channels k and k + 1 of its own pattern, channel 7
 * never. */
static int
reference_pair_bands(const struct mbe_subframe_model* model, int code, int pulsed[57]) {
    int channels[8] = {0};
    for (int k = 0; k < 7 && code >= 0; ++k) {
        channels[k] = reference_pattern(code, 0, k) && reference_pattern(code, 0, k + 1);
    }
    return reference_channel_bands(model, channels, pulsed);
}

/* A pulsed band's magnitude, in the library's arithmetic (pulse_bands()): the
 * unvoiced factor MBE_UNVOICED_MAGNITUDE_FACTOR / sqrt(w0) in float, rounded to
 * float (mbe_round_to_float()), the model's magnitude divided by it in double,
 * the quotient rounded to float, and the result capped at 1e30f, the largest
 * magnitude a model takes. Under fast-math the library may evaluate this
 * otherwise; the tests that use it compare within a tolerance there. */
static double
reference_pulsed_magnitude(const struct mbe_subframe_model* model, int l) {
    const float factor = mbe_round_to_float(MBE_UNVOICED_MAGNITUDE_FACTOR / sqrtf(model->w0));
    const double magnitude = (double)model->magnitude[l] / (double)factor;
    const float capped = (magnitude < (double)1.0e30f) ? (float)magnitude : 1.0e30f;
    return (double)capped;
}

/* What a model's pulsed bands play t samples after its pulse: the voiced
 * response, each band at its magnitude with the unvoiced factor taken out
 * (reference_pulsed_magnitude()). */
static double
reference_pulsed_response(const struct mbe_subframe_model* model, const struct reference_band* band,
                          const int pulsed[57], const double phase[57], double t) {
    double sum = 0.0;
    for (int l = 1; l <= model->L; ++l) {
        const double w = (double)model->w0 * l;
        const double hz = reference_band_hz(band, model->w0, l);
        if (!pulsed[l] || !below_nyquist(model->w0, l)) {
            continue;
        }
        const double magnitude = reference_pulsed_magnitude(model, l);
        sum += 2.0 * magnitude * reference_band_gain(band, hz) * reference_cut(band, model->w0, l)
               * cos((w * (t - 16.0)) + phase[l] + reference_band_phase(band, hz));
    }
    return reference_window(t, 2.0 * M_PI / (double)model->w0) * sum;
}

/* The one pulse model a emits, 24 samples into the interval it starts, played
 * through its pulsed bands going out and model b's coming in, within the
 * interval's 80 samples. */
static void
reference_pulsed_render(double* out, const struct mbe_subframe_model* a, const struct reference_band* a_band,
                        const int a_pulsed[57], const double a_phase[57], const struct mbe_subframe_model* b,
                        const struct reference_band* b_band, const int b_pulsed[57], const double b_phase[57]) {
    for (int n = 24; n < 80; ++n) {
        const double fade = (double)n / 80.0;
        const double t = (double)n - 24.0;
        out[n] += ((1.0 - fade) * reference_pulsed_response(a, a_band, a_pulsed, a_phase, t))
                  + (fade * reference_pulsed_response(b, b_band, b_pulsed, b_phase, t));
    }
}

/* One pulse `pulse` samples after an interval's start (negative: before it)
 * played through one model's pulsed bands over that interval's 80 samples,
 * under that model's rising crossfade (n / 80) or its falling one. */
static void
reference_pulse_through(double* out, const struct mbe_subframe_model* model, const struct reference_band* band,
                        const int pulsed[57], const double phase[57], double pulse, int rising) {
    for (int n = 0; n < 80; ++n) {
        const double fade = (double)n / 80.0;
        out[n] +=
            (rising ? fade : 1.0 - fade) * reference_pulsed_response(model, band, pulsed, phase, (double)n - pulse);
    }
}

/*
 * What a frame's pulsed state plays, from the rule (reference_pulsed_frame()):
 * the bands each model pulses, which of the first two models emit, and the
 * three rules of D-STAR's rendering for #231 (docs/dvsi-parity.md, "D-STAR and
 * P25: the pulsed state", clauses 9 to 11): a pulse from before an interval
 * plays on through the model at that interval's start (`tails`), and in a
 * repeat of a coded model (`repeat`) each emitted pulse plays through the next
 * model alone, rising.
 */
struct reference_pulses {
    int pulsed[3][57];
    int emits[2];
    int tails[2];
    int repeat;
};

/* The frame's pulses (reference_pulses) over its 160 samples, from each model's
 * band (low band) and phases: in interval k an emitted pulse 24 samples into
 * it, through model k falling and model k + 1 rising (in a repeat through
 * model k + 1 alone, rising), and a pulse 56 samples before it (the one model k
 * - 1 emitted, or the last frame's mid-frame model) through model k alone,
 * falling. */
static void
reference_pulses_render(double pulses[160], const struct mbe_subframe_model models[3],
                        const struct reference_band band[3], const struct reference_pulses* p,
                        const double phases[3][57]) {
    for (int k = 0; k < 2; ++k) {
        double* out = pulses + ((size_t)k * 80u);
        if (p->emits[k] && p->repeat) {
            reference_pulse_through(out, &models[k + 1], &band[k + 1], p->pulsed[k + 1], phases[k + 1], 24.0, 1);
        } else if (p->emits[k]) {
            reference_pulsed_render(out, &models[k], &band[k], p->pulsed[k], phases[k], &models[k + 1], &band[k + 1],
                                    p->pulsed[k + 1], phases[k + 1]);
        }
        if (p->tails[k]) {
            reference_pulse_through(out, &models[k], &band[k], p->pulsed[k], phases[k], -56.0, 0);
        }
    }
}

/*
 * Rate 33's pulsed rows, from the rule's statement (docs/dvsi-parity.md, "Rate
 * 33: the pulsed rows"), apart from the library's helpers: the masks of V/UV
 * rows 18 to 31 typed here as the document prints them (the frame's own
 * subframe, then the mid-frame subframe, channel k from 500 k Hz, lowest first,
 * P pulsed), the word a frame carries in PHIl[0] (1024 + 2048 held + 128 (row
 * - 18) + b0) and in the state's slot 37 (the same, not held), formed here,
 * and the pulse times computed here. What the test takes from the library for
 * them: the band-grid model of a pitch code (its w0 and L) as the public
 * decoder, mbe_decodeAmbe2450Parms(), gives it.
 */
static const char* const k_row_masks[14] = {
    "PUUUUUUU UUUUUUUU", "PPUUUUUU UUUUUUUU", "PPPPPPPP UUUUUUUU", "UUPUUUUU UUUUUUUU", "UUUUUUUP UUUUUUUU",
    "UUUUUPPP UUUUUUUU", "PPPPPPPP PPPPPPPP", "UUPPPPPP UUPPPPPP", "UUUUUUUU PUUUUUUU", "UUUUUUUU UUPUUUUU",
    "UUUUUUUU PPPPPPPP", "UUUUUUUU PPUUUUUU", "UUUUUUUU UUUUUUUP", "UUUUUUUU UUUUUUPP",
};

#define TEST_ROW_SLOT      37
#define TEST_ROW_WORD_BASE 1024

/* The word of row (18..31), pitch code b0 (0..119) and held, as a whole number. */
static int
test_row_word(int row, int b0, int held) {
    return TEST_ROW_WORD_BASE + (2048 * held) + (128 * (row - 18)) + b0;
}

/* The fields of a word this test made (test_row_word()). */
static void
test_row_fields(int word, int* row, int* b0, int* held) {
    const int fields = word - TEST_ROW_WORD_BASE;
    *held = fields / 2048;
    *row = 18 + ((fields % 2048) / 128);
    *b0 = fields % 128;
}

/* A word's bits as a float. */
static uint32_t
test_row_word_bits(int word) {
    const float value = (float)word;
    uint32_t bits;
    memcpy(&bits, &value, sizeof(bits));
    return bits;
}

/* The band-grid model of rate-33 pitch code b0, as the public decoder gives a
 * voice frame of V/UV row 18 at that code. */
static void
r33_grid(int b0, float* w0, int* L) {
    static float pitches[120];
    static int counts[120];
    static int filled = 0;
    if (!filled) {
        for (int code = 0; code < 120; ++code) {
            mbe_parms cur, prev, enhanced;
            char ambe_d[49];
            int b[9] = {code, 18, 20, 100, 30, 10, 5, 5, 3};
            mbe_ambe2450_pack(b, ambe_d);
            mbe_initMbeParms(&cur, &prev, &enhanced);
            const int status = mbe_decodeAmbe2450Parms(ambe_d, &cur, &prev);
            assert(status == MBE_AMBE2450_FRAME_VOICE);
            (void)status;
            pitches[code] = cur.w0;
            counts[code] = cur.L;
        }
        filled = 1;
    }
    *w0 = pitches[b0];
    *L = counts[b0];
}

/* Whether channel k (0..7) of a row's own (mid 0) or mid-frame (mid 1) mask is pulsed. */
static int
reference_row_channel(int row, int mid, int k) {
    return k_row_masks[row - 18][(mid ? 9 : 0) + k] == 'P';
}

/* The pulsed bands (1) of a model under a row's mask: as for the codes
 * (reference_pulse_bands()), an unvoiced band of a model with no voiced band
 * whose channel, or the channel of 250 Hz more, is pulsed. */
static int
reference_row_bands(const struct mbe_subframe_model* model, int row, int mid, int pulsed[57]) {
    int any = 0;
    memset(pulsed, 0, 57 * sizeof(int));
    if (model->any_voiced) {
        return 0;
    }
    for (int l = 1; l <= model->L; ++l) {
        const double hz = (double)l * (double)model->w0 * (4000.0 / M_PI);
        if (model->voiced[l] != 0) {
            continue;
        }
        const int own = (int)fmin(floor(hz / 500.0), 7.0);
        const int reach = (int)fmin(floor((hz + 250.0) / 500.0), 7.0);
        if (reference_row_channel(row, mid, own) || reference_row_channel(row, mid, reach)) {
            pulsed[l] = 1;
            any = 1;
        }
    }
    return any;
}

/* The time of the pulse of model `index` (0 the last frame's own, at sample 0;
 * 1 the mid-frame model, at 80; 2 this frame's own, at 160), in samples from
 * the frame's start, as the rule states it: point + 1.016 b0 - 80.89 for rows
 * 18 to 23 and 26 to 31; for rows 24 and 25 point - 75.6 + 11.875 i, i b0 mod
 * 11 for the mid-frame model and b0 div 11 for an own one, and b0 div 11 at
 * both points for a repeat (held). Formed in thousandths of a sample, whole
 * numbers, and rounded to float once, as the rule asks the library to (the
 * exact time lies far from any float's rounding edge, so the two agree). */
static double
reference_row_time(int row, int b0, int held, int index) {
    const long point = 80000L * index;
    long thousandths;
    if (row == 24 || row == 25) {
        const int grid = (index == 1 && !held) ? (b0 % 11) : (b0 / 11);
        thousandths = point - 75600L + (11875L * grid);
    } else {
        thousandths = point + (1016L * b0) - 80890L;
    }
    volatile float rounded = (float)((double)thousandths / 1000.0);
    return (double)rounded;
}

/* Model `index`'s pulse (at `time`, frame samples) through its pulsed bands
 * alone, under its own crossfade weight: rising in the interval that ends at
 * its point (index - 1), falling in the one that starts there (index), from
 * its time (or the interval's start) until its response or the interval ends. */
static void
reference_row_render(double out[160], const struct mbe_subframe_model* model, const struct reference_band* band,
                     const int pulsed[57], const double phase[57], int index, double time) {
    for (int k = index - 1; k <= index; ++k) {
        if (k < 0 || k > 1) {
            continue;
        }
        const int rising = k == index - 1;
        for (int n = 0; n < 80; ++n) {
            const double fade = (double)n / 80.0;
            const double t = (80.0 * k) + (double)n - time;
            if (t < 0.0) {
                continue;
            }
            out[(80 * k) + n] +=
                (rising ? fade : (1.0 - fade)) * reference_pulsed_response(model, band, pulsed, phase, t);
        }
    }
}

/* What a stream of the rate-33 rendering carries for the pulsed rows: the row
 * and code of a frame whose own model had a pulsed band (row 0: none). */
struct reference_rows {
    int row, b0;
};

/*
 * The reference's pulsed rows of a frame's three models, in the rate-33
 * rendering alone (in every other no model has a pulsed row): the last frame's
 * own model under the own mask of the row `rows` carries (none from silence),
 * and, for a frame carrying a word (`word`, 0 for none) with no voiced band
 * (cur) on the band-grid model of its code, the mid-frame model under the
 * row's mid-frame mask (its own for a held word) and this frame's own model
 * under its own; each model with a pulsed band emits one pulse, at
 * reference_row_time(). Updates `rows` for the next frame.
 */
static void
reference_row_frame(const mbe_parms* cur, int word, const struct mbe_subframe_model models[3],
                    enum mbe_voiced_synthesis rendering, int from_silence, struct reference_rows* rows,
                    int pulsed[3][57], int emits[3], double time[3]) {
    const int r33 = rendering == MBE_VOICED_SYNTHESIS_DVSI_AMBE2450;
    int row = 0, b0 = 0, held = 0;
    for (int i = 0; i < 3; ++i) {
        emits[i] = 0;
        time[i] = 0.0;
        memset(pulsed[i], 0, 57 * sizeof(int));
    }
    if (r33 && !from_silence && rows->row != 0) {
        emits[0] = reference_row_bands(&models[0], rows->row, 0, pulsed[0]);
        time[0] = reference_row_time(rows->row, rows->b0, 0, 0);
    }
    rows->row = 0;
    if (!r33 || word < TEST_ROW_WORD_BASE || reference_voiced(cur)) {
        return;
    }
    test_row_fields(word, &row, &b0, &held);
    float grid_w0;
    int grid_L;
    r33_grid(b0, &grid_w0, &grid_L);
    if (!same_bits(&grid_w0, &cur->w0, 1) || grid_L != cur->L) {
        return;
    }
    emits[1] = reference_row_bands(&models[1], row, !held, pulsed[1]);
    emits[2] = reference_row_bands(&models[2], row, 0, pulsed[2]);
    time[1] = reference_row_time(row, b0, held, 1);
    time[2] = reference_row_time(row, b0, held, 2);
    if (emits[2]) {
        rows->row = row;
        rows->b0 = b0;
    }
}

/* Rate 33's mid-frame pitch between two voiced frames of different pitch a
 * and b, from its statement (docs/dvsi-parity.md, "Rate 33: mid-frame pitch"),
 * as the number of 2^-19 cycle steps before the floor, in double: P = a b /
 * (2 pi)^2 the product of the two fundamentals, y its mantissa in [1, 2)
 * (found here by halving and doubling, not frexp()), and q(y) the parabola
 * through sqrt(y) at y = 1, 1.5 and 2 in Lagrange's form (not the library's
 * expanded one), then 2^19 sqrt(P) q(y) / sqrt(y). */
static double
reference_r33_mid_steps(double a, double b) {
    const double p = (a * b) / (4.0 * M_PI * M_PI);
    double y = p;
    while (y >= 2.0) {
        y *= 0.5;
    }
    while (y < 1.0) {
        y *= 2.0;
    }
    const double q = (((y - 1.5) * (y - 2.0)) / 0.5) - ((sqrt(1.5) * (y - 1.0) * (y - 2.0)) / 0.25)
                     + ((sqrt(2.0) * (y - 1.0) * (y - 1.5)) / 0.5);
    return 524288.0 * sqrt(p) * q / sqrt(y);
}

/* P25's floored parabola with its excess (defined below). */
static double reference_p25_mid_pitch(double a, double b);

/* The mid-frame pitch between two voiced models of different pitch a and b
 * in `rendering`, from the rules' statements: rate 33's floored parabola
 * (reference_r33_mid_pitch()), every other rendering's geometric mean in
 * float. */
static float reference_r33_mid_pitch(float a, float b);

static float reference_dstar_mid_pitch(float a, float b);

static float
reference_voiced_mid_pitch(enum mbe_voiced_synthesis rendering, float a, float b) {
    if (rendering == MBE_VOICED_SYNTHESIS_DVSI_AMBE2450) {
        return reference_r33_mid_pitch(a, b);
    }
    if (rendering == MBE_VOICED_SYNTHESIS_DVSI_IMBE) {
        return (float)reference_p25_mid_pitch((double)a, (double)b);
    }
    return reference_imbe(rendering) ? sqrtf(a * b) : reference_dstar_mid_pitch(a, b);
}

/* D-STAR's mid-frame pitch between two voiced frames of different pitch a
 * and b, from its statement (docs/dvsi-parity.md, "D-STAR: mid-frame pitch"):
 * the geometric mean times 1 plus the excess, in double, rounded to float once
 * (volatile: also under x87); none (0) past the float range. The excess is
 * this test's own number, 5.0e-5, which test_dstar_mid_pitch() pins the
 * library's constant to. */
#define TEST_DSTAR_MID_PITCH_EXCESS 5.0e-5

static float
reference_dstar_mid_pitch(float a, float b) {
    const double pitch = sqrt((double)a * (double)b) * (1.0 + TEST_DSTAR_MID_PITCH_EXCESS);
    if (!(pitch <= (double)FLT_MAX)) {
        return 0.0f;
    }
    volatile float rounded = (float)pitch;
    return rounded;
}

/* A number of steps a rule floors, away from a whole number by more than any
 * build's double arithmetic or this test's other form of the parabola can move
 * it (1e-10 of itself; over every pair of rate-33 codes the margin is 9.5e-9
 * of itself): where this holds, the library and this test floor alike. */
static double
away_from_floor_edge(double steps) {
    assert(fabs(steps - floor(steps + 0.5)) > 1.0e-10 * steps);
    return steps;
}

/* That pitch floored to the grid: 2 pi floor(steps) / 2^19, rounded to float
 * once (volatile: also under x87); none (0) where the product of the two
 * fundamentals passes 2^64 or the floor is 0. */
static float
reference_r33_mid_pitch(float a, float b) {
    if (!((double)a * (double)b / (4.0 * M_PI * M_PI) <= 18446744073709551616.0)) {
        return 0.0f;
    }
    volatile float pitch = (float)((2.0 * M_PI * floor(reference_r33_mid_steps((double)a, (double)b))) / 524288.0);
    return pitch;
}

/* P25's mid-frame pitch between two voiced frames of pitches a and b (radians
 * per sample), from its statement: with fa fb = y s the product of the two
 * fundamentals in cycles per sample, y in [1, 2) and s a power of two (found
 * here by halving and doubling, not frexp()), the parabola q through sqrt at
 * 1, 1.5 and 2, raised by the fitted excess (1 + 2 (y - 1)) 2^-15, stands for
 * sqrt(y), so sqrt(fa fb) becomes q(y) sqrt(s); that in steps of 2^-19 cycle,
 * floored, as radians per sample. In double. A product of fundamentals past
 * 2^64 gives no pitch (0). */
static double
reference_p25_mid_pitch(double a, double b) {
    double y = (a / (2.0 * M_PI)) * (b / (2.0 * M_PI));
    if (y > 18446744073709551616.0) {
        return 0.0;
    }
    double scale = 1.0;
    while (y >= 2.0) {
        y *= 0.5;
        scale *= 2.0;
    }
    while (y < 1.0) {
        y *= 2.0;
        scale *= 0.5;
    }
    const double d = y - 1.5;
    const double q = sqrt(1.5) + ((sqrt(2.0) - 1.0) * d) + (2.0 * (sqrt(2.0) + 1.0 - (2.0 * sqrt(1.5))) * d * d)
                     + ((1.0 + (2.0 * (y - 1.0))) / 32768.0);
    return 2.0 * M_PI * floor(524288.0 * q * sqrt(scale)) / 524288.0;
}

/* The mid-frame model's harmonic count at its pitch w0, between two frames
 * of L harmonics `shorter` and `longer`: every harmonic up to 0.9254 of
 * Nyquist, in float as the library computes it, held between the two. */
static int
reference_mid_count(float w0, int shorter, int longer) {
    const float harmonics = floorf((0.9254f * (float)M_PI) / w0);
    return (harmonics < (float)shorter) ? shorter : ((harmonics > (float)longer) ? longer : (int)harmonics);
}

/* Whether L is the mid-frame model's harmonic count at `pitch`: the count of
 * reference_mid_count() at that pitch; where `inexact` (the library may round
 * the pitch an ulp otherwise than this test), the count at the pitch or at
 * either neighbouring float, which differ only where the quotient lies within
 * an ulp of a whole number. Any other count fails. */
static int
count_is(int L, float pitch, int shorter, int longer, int inexact) {
    if (L == reference_mid_count(pitch, shorter, longer)) {
        return 1;
    }
    return inexact
           && (L == reference_mid_count(nextafterf(pitch, 0.0f), shorter, longer)
               || L == reference_mid_count(nextafterf(pitch, INFINITY), shorter, longer));
}

/* Whether a lies within an ulp of float of b, both finite (an infinity or a
 * NaN is within an ulp of nothing; at FLT_MAX the ulp below it). */
static int
within_an_ulp(float a, float b) {
    uint32_t a_bits, b_bits;
    memcpy(&a_bits, &a, sizeof(a_bits));
    memcpy(&b_bits, &b, sizeof(b_bits));
    if ((a_bits & 0x7FFFFFFFu) >= 0x7F800000u || (b_bits & 0x7FFFFFFFu) >= 0x7F800000u) {
        return 0; /* an infinity or a NaN is within an ulp of nothing */
    }
    const float magnitude = fabsf(b);
    const double ulp = ((b_bits & 0x7FFFFFFFu) == 0x7F7FFFFFu)
                           ? (double)magnitude - (double)nextafterf(magnitude, 0.0f)
                           : (double)nextafterf(magnitude, INFINITY) - (double)magnitude;
    return fabs((double)a - (double)b) <= ulp;
}

/* Whether a lies within an ulp of float of the double b, b within the float
 * range: the ulp at b's nearest float, the largest finite one's at the top
 * of the range (no infinite tolerance there). Outside the range, no float
 * is within an ulp of b. */
static int
within_an_ulp_of(float a, double b) {
    if (!(fabs(b) <= (double)FLT_MAX)) {
        return 0;
    }
    const float nearest = (float)b;
    const float magnitude = fabsf(nearest);
    const double ulp = (magnitude < FLT_MAX) ? (double)nextafterf(magnitude, INFINITY) - (double)magnitude
                                             : (double)FLT_MAX - (double)nextafterf(FLT_MAX, 0.0f);
    return fabs((double)a - b) <= ulp;
}

/* The mid-frame pitch between two frames: the previous frame's own where a
 * silence frame holds it; the voiced frame's where only one is voiced, unless
 * the unvoiced one before is marked as carrying its pitch; else the geometric
 * mean (in float, sqrtf of the product, as every rendering takes it), but
 * that between two voiced frames of different pitch the rate-33 rendering
 * plays the floored parabola (reference_r33_mid_pitch()) and D-STAR's the
 * geometric mean with its excess (reference_dstar_mid_pitch()), and both the
 * pitch itself between two of one pitch; and P25's replaces it between any
 * two voiced frames by its floored parabola with the excess
 * (reference_p25_mid_pitch(), rounded to float once). */
static float
reference_mid_pitch(const mbe_parms* prev, const mbe_parms* cur, enum mbe_voiced_synthesis rendering,
                    const int codes[2]) {
    const int prev_voiced = reference_voiced(prev), cur_voiced = reference_voiced(cur);
    /* A tone frame's own pitch, and in P25's rendering the own pitch of the
     * frame after a tone model (the test's own predicate), whatever its mark. */
    if (mbe_frame_mark(cur) == MBE_FRAME_MARK_TONE
        || (rendering == MBE_VOICED_SYNTHESIS_DVSI_IMBE && reference_tone_model(prev))) {
        return cur->w0;
    }
    if (mbe_frame_mark(cur) == MBE_FRAME_MARK_PREVIOUS_HELD || (prev_voiced && !cur_voiced)) {
        return prev->w0;
    }
    if (cur_voiced && !prev_voiced && mbe_frame_mark(prev) != MBE_FRAME_MARK_PITCH_CARRIES) {
        return cur->w0;
    }
    /* Between two frames with no voiced band of which one has a reserved
     * code that is read: P25 this frame's pitch; D-STAR the frame before's,
     * unless this frame's own pattern pulses (then this frame's, or the
     * geometric mean if the frame before's own pattern pulses too). */
    const int cur_code = codes[1], prev_code = codes[0];
    if (!prev_voiced && !cur_voiced && (cur_code >= 0 || prev_code >= 0)) {
        if (rendering == MBE_VOICED_SYNTHESIS_DVSI_IMBE) {
            return cur->w0;
        }
        if (!reference_pattern_pulses(cur_code, 0)) {
            return prev->w0;
        }
        return reference_pattern_pulses(prev_code, 0) ? sqrtf(prev->w0 * cur->w0) : cur->w0;
    }
    if (rendering == MBE_VOICED_SYNTHESIS_DVSI_IMBE && prev_voiced && cur_voiced) {
        return (float)reference_p25_mid_pitch((double)prev->w0, (double)cur->w0);
    }
    if (prev_voiced && cur_voiced && !reference_imbe(rendering)) {
        /* The pitch where both frames have one; else rate 33's floored
         * parabola, whose floor a build decides alike only away from a whole
         * number, and D-STAR's geometric mean with its excess. */
        if (same_bits(&prev->w0, &cur->w0, 1)) {
            return cur->w0;
        }
        if (rendering == MBE_VOICED_SYNTHESIS_DVSI_AMBE2450) {
            (void)away_from_floor_edge(reference_r33_mid_steps((double)prev->w0, (double)cur->w0));
        }
        return reference_voiced_mid_pitch(rendering, prev->w0, cur->w0);
    }
    return sqrtf(prev->w0 * cur->w0);
}

/* The P25 onset rule, in double, from its statement: a voiced harmonic at `hz`
 * of a frame after one with no voiced band sounds at mid-frame when the 500 Hz
 * column holding hz, or the one holding hz + 250 Hz, is covered; columns
 * [0, 505), [505, 1005), ... [3005, 3505) Hz, none above, each covered when
 * the frame is voiced at harmonic 1 (for 0 Hz) or at the harmonic at or next
 * above the edge (unvoiced past L) at both its ends. */
static int
reference_onset_sounds(const mbe_parms* mp, double hz) {
    const double f0 = (double)mp->w0 * 8000.0 / (2.0 * M_PI);
    int covered[8] = {0}, edge_voiced[8];
    edge_voiced[0] = mp->Vl[1] == 1;
    for (int k = 1; k <= 7; ++k) {
        const int n = (int)ceil((505.0 + 500.0 * (k - 1)) / f0);
        edge_voiced[k] = (n <= mp->L) && (mp->Vl[n] == 1);
    }
    for (int k = 0; k < 7; ++k) {
        covered[k] = edge_voiced[k] && edge_voiced[k + 1];
    }
    int column = 0, reach = 0;
    for (int k = 0; k < 7; ++k) {
        column += (hz >= 505.0 + 500.0 * k);
        reach += (hz + 250.0 >= 505.0 + 500.0 * k);
    }
    return covered[column] || covered[reach];
}

/* x, a quantity a rule rounds to a whole number, away from one: where a build
 * may round it otherwise than this test, the rule's reading is decided only
 * there. */
static double
away_from_whole(double x) {
    assert(fabs(x - floor(x + 0.5)) > 1.0e-6 * fmax(1.0, fabs(x)));
    return x;
}

/* Whether a P25 frame reads its last band as unvoiced in the columns: more
 * than 36 harmonics, harmonic 34 voiced and harmonic 33 not. */
static int
reference_last_band_excepted(const mbe_parms* mp) {
    return mp->L > 36 && mp->Vl[34] == 1 && mp->Vl[33] != 1;
}

/* A frame's voicing sampled at the mid-frame rule's columns, s[0..7] and s[8]
 * past the last (unvoiced), from the rule's statement, in double: a frame with
 * no voiced band unvoiced throughout; D-STAR (`dstar`) both columns of 1 kHz
 * band j at the band's lowest harmonic at or above 1000 j Hz (harmonic 1 for
 * band 0), unvoiced past L or where the band holds no harmonic; P25 harmonic 1
 * for column 0 and the harmonic at or next above 505 + 500 (k - 1) Hz for
 * column k, unvoiced past L, and the last band unvoiced where
 * reference_last_band_excepted() says. */
static void
reference_samples(const mbe_parms* mp, int dstar, int s[9]) {
    const double f0 = (double)mp->w0 * 8000.0 / (2.0 * M_PI);
    memset(s, 0, 9 * sizeof(int));
    if (!reference_voiced(mp)) {
        return;
    }
    if (dstar) {
        for (int j = 0; j < 4; ++j) {
            const int n = (j == 0) ? 1 : (int)ceil(away_from_whole(1000.0 * j / f0));
            const int in_band = (j == 3) || ((double)n * f0 < 1000.0 * (j + 1));
            const int column = j + j;
            s[column] = s[column + 1] = in_band && n <= mp->L && mp->Vl[n] == 1;
        }
        return;
    }
    const int last = reference_last_band_excepted(mp) ? 33 : mp->L;
    s[0] = mp->Vl[1] == 1;
    for (int k = 1; k < 8; ++k) {
        const int n = (int)ceil(away_from_whole((505.0 + 500.0 * (k - 1)) / f0));
        s[k] = n <= last && mp->Vl[n] == 1;
    }
}

/* The column (0..7) of a frequency: D-STAR's 500 k Hz, P25's edges 505 + 500 k Hz. */
static int
reference_column(double hz, int dstar) {
    if (dstar) {
        return (int)fmin(floor(away_from_whole(hz / 500.0)), 7.0);
    }
    int k = 0;
    for (int i = 0; i < 7; ++i) {
        k += hz >= 505.0 + 500.0 * i;
    }
    assert(k == 7 || fabs(hz - (505.0 + 500.0 * k)) > 1.0e-3);
    return k;
}

/* M(k): a column voiced in both frames, or one that changes under a column that changes too. */
static int
reference_column_voiced(const int p[9], const int c[9], int k) {
    return (p[k] && c[k]) || ((p[k] != c[k]) && (p[k + 1] != c[k + 1]));
}

/* A frame's band state (0 unvoiced, 1 voiced, 2 none) at its harmonic nearest w. */
static int
reference_state_at(const mbe_parms* mp, double w) {
    const int nearest = (int)fmin(fmax(floor(w / (double)mp->w0 + 0.5), 1.0), (double)mp->L);
    return (mp->Vl[nearest] == 0) ? 0 : ((mp->Vl[nearest] == 1) ? 1 : 2);
}

/* A frame's state at its harmonic nearest w as its own model plays it: in
 * P25's rendering (`own_read`) a frame with a voiced band that is no tone
 * model plays its own model by the columns (reference_own_voicing()'s
 * reading, at that harmonic's frequency in the frame's pitch); else as
 * decoded (reference_state_at()). */
static int
reference_own_state_at(const mbe_parms* mp, double w, int own_read) {
    const int state = reference_state_at(mp, w);
    if (!own_read || state == 2 || !reference_voiced(mp) || reference_tone_model(mp)) {
        return state;
    }
    const int nearest = (int)fmin(fmax(floor(w / (double)mp->w0 + 0.5), 1.0), (double)mp->L);
    const double hz = (double)mp->w0 * nearest * 8000.0 / (2.0 * M_PI);
    int s[9];
    reference_samples(mp, 0, s);
    return s[reference_column(hz, 0)] || s[reference_column(hz + 250.0, 0)];
}

/* The rate-33 rendering's hold through a frame lacking a pitch: whether the
 * frame before is voiced at its harmonic at or next above 505 Hz. That hold
 * is the rendering's behaviour from before the columns, kept byte for byte, so
 * it is stated in the library's own float arithmetic: the position
 * ceil(505 Hz in radians per sample over w0), each step rounded to float
 * (volatile, also under x87), then made an index on its bit pattern, a position
 * at or past L (or infinite) read at L and one under 1 at 1, so that no
 * conversion sees a value out of range (at w0 = FLT_MIN the position is about
 * 3.4e37). A double quotient takes another harmonic at some pitches: at the
 * pitch whose bits are 0x3e0761b7 the float quotient is exactly 3 and the double
 * one 3.000000018. */
static int
reference_holds_505(const mbe_parms* prev) {
    const volatile float reach = 505.0f * ((2.0f * (float)M_PI) / 8000.0f);
    const volatile float quotient = reach / prev->w0;
    const volatile float position = ceilf(quotient);
    const float at = position;
    const float last = (float)prev->L;
    uint32_t bits, last_bits, one_bits;
    const float one = 1.0f;
    memcpy(&bits, &at, sizeof(bits));
    memcpy(&last_bits, &last, sizeof(last_bits));
    memcpy(&one_bits, &one, sizeof(one_bits));
    int n = 1;
    if (bits >= last_bits && bits <= UINT32_C(0x7F800000)) {
        n = prev->L;
    } else if (bits >= one_bits && bits < last_bits) {
        n = (int)at;
    }
    return prev->Vl[n] == 1;
}

/* Whether D-STAR's and P25's mid-frame rule of 500 Hz columns sets the
 * mid-frame model's voicing: in their renderings, for a frame with a voiced
 * band or marked as lacking a pitch, whatever the frame before (a tone model
 * included). */
static int
reference_by_columns(const mbe_parms* prev, const mbe_parms* cur, enum mbe_voiced_synthesis rendering) {
    if (rendering == MBE_VOICED_SYNTHESIS_DVSI_AMBE2450) {
        return 0;
    }
    (void)prev;
    return reference_voiced(cur) || mbe_frame_mark(cur) == MBE_FRAME_MARK_PITCH_ABSENT;
}

/* The state of the mid-frame model's band at angular frequency w by the
 * columns' rule: none where either frame's band has none; the same state in
 * both frames kept (in P25's rendering, each frame's state as its own model
 * plays it, by the columns: reference_own_state_at()); else voiced if and
 * only if the column holding the band's frequency, or the one holding it plus
 * 250 Hz, is voiced at mid-frame. */
static int
reference_column_state(const mbe_parms* prev, const mbe_parms* cur, double w, int dstar, int own_read) {
    const int before = reference_own_state_at(prev, w, own_read), now = reference_own_state_at(cur, w, own_read);
    if (before == 2 || now == 2) {
        return 2;
    }
    if (before == now) {
        return now;
    }
    int p[9], c[9];
    reference_samples(prev, dstar, p);
    reference_samples(cur, dstar, c);
    const double hz = w * 8000.0 / (2.0 * M_PI);
    return reference_column_voiced(p, c, reference_column(hz, dstar))
           || reference_column_voiced(p, c, reference_column(hz + 250.0, dstar));
}

/* The mid-frame model's band states (0 unvoiced, 1 voiced, 2 none) at pitch
 * w0 and L harmonics, from the rules as docs/dvsi-parity.md states them: in
 * D-STAR's and P25's renderings by the columns' rule
 * (reference_column_state()) where it applies (reference_by_columns()), else
 * each harmonic takes the voicing of the nearest harmonic of the frame whose
 * voicing holds at mid-frame (in the rate-33 rendering the previous frame's
 * when this one has no voiced band and is marked as lacking a pitch, and the
 * previous one is voiced at its harmonic at or next above 505 Hz; else this
 * frame's); a frame marked as a late onset voices none (in the rate-33
 * rendering whatever the frame before, in the others after a frame with no
 * voiced band); and in the rate-33 rendering a frame of V/UV row 17 or 13
 * voices the harmonics under Nyquist in the 500 Hz columns below 1 or 2 (by
 * the frequency of each, or of 250 Hz above it), whatever the voicing around.
 * The marks of the mid-frame voicing (the late onset's reading whatever the
 * frame before, rows 17 and 13) act in their own codec's rendering alone; the
 * columns' rule reads no mark of the frame before, PITCH_ABSENT only on this
 * frame. */
static void
reference_mid_voicing(const mbe_parms* prev, const mbe_parms* cur, double w0, int L,
                      enum mbe_voiced_synthesis rendering, unsigned char voiced[57]) {
    const enum mbe_frame_mark mark = mbe_frame_mark(cur);
    const int rate33 = rendering == MBE_VOICED_SYNTHESIS_DVSI_AMBE2450;
    const int late = mark == MBE_FRAME_MARK_LATE_ONSET && (rate33 || !reference_voiced(prev));
    const int by_columns = reference_by_columns(prev, cur, rendering);
    const mbe_parms* source = cur;
    if (rate33 && mark == MBE_FRAME_MARK_PITCH_ABSENT && !reference_voiced(cur)) {
        source = reference_holds_505(prev) ? prev : cur;
    }
    for (int l = 1; l <= L; ++l) {
        const double w = w0 * l;
        int state = by_columns ? reference_column_state(prev, cur, w, !reference_imbe(rendering),
                                                        rendering == MBE_VOICED_SYNTHESIS_DVSI_IMBE)
                               : reference_state_at(source, w);
        if (state == 1 && late) {
            state = 0;
        }
        int columns = (mark == MBE_FRAME_MARK_MID_COLUMN_0) ? 1 : ((mark == MBE_FRAME_MARK_MID_COLUMNS_0_1) ? 2 : 0);
        columns = rate33 ? columns : 0;
        if (columns > 0 && state != 2) {
            const double hz = w * 8000.0 / (2.0 * M_PI);
            state = (w < M_PI)
                    && (fmin(floor(hz / 500.0), 7.0) < columns || fmin(floor((hz + 250.0) / 500.0), 7.0) < columns);
        }
        voiced[l] = (unsigned char)state;
    }
}

/* A frame's own model at its end, formed here from its parameters, before
 * any rendering's reading: L harmonics; with a pitch that is no positive
 * normal float, no pitch and every band without a state; else the pitch, each
 * band's state from Vl (0 unvoiced, 1 voiced, anything else none) and its
 * magnitude Ml where that is positive and normal (at most 1e30, the bound by
 * bit pattern), 0 where it is not. No phases: the reference forms its own
 * (reference_own_phases()). */
static void
reference_own_model(const mbe_parms* mp, struct mbe_subframe_model* model) {
    memset(model, 0, sizeof(*model));
    assert(mp->L >= 1 && mp->L <= 56);
    model->L = mp->L;
    uint32_t bits;
    memcpy(&bits, &mp->w0, sizeof(bits));
    if (bits < 0x00800000u || bits >= 0x7F800000u) {
        memset(model->voiced, 2, sizeof(model->voiced));
        return;
    }
    model->w0 = mp->w0;
    for (int l = 1; l <= mp->L; ++l) {
        model->voiced[l] = (unsigned char)((mp->Vl[l] == 0) ? 0 : ((mp->Vl[l] == 1) ? 1 : 2));
        model->any_voiced |= model->voiced[l] == 1;
        memcpy(&bits, &mp->Ml[l], sizeof(bits));
        const float limit = 1.0e30f;
        uint32_t limit_bits;
        memcpy(&limit_bits, &limit, sizeof(limit_bits));
        model->magnitude[l] =
            (bits < 0x00800000u || bits >= 0x7F800000u) ? 0.0f : ((bits > limit_bits) ? limit : mp->Ml[l]);
    }
}

/* The unvoiced factor 0.2046 / sqrt(w0) as the library forms it: in float,
 * from the float constant, rounded to float (also under excess precision)
 * before it moves a magnitude. */
static float
reference_unvoiced_factor(float w0) {
    volatile float factor = 0.2046f / sqrtf(w0);
    return factor;
}

/* A P25 frame's own model voiced by the 500 Hz columns (P25's rendering
 * only), from the statement: a model with a voiced band that is no tone model
 * takes, for each band with a state, the voicing of the column holding its
 * frequency (in double) or the one holding that plus 250 Hz, the samples
 * reference_samples()'; a band that turns voiced takes its magnitude over the
 * unvoiced factor (reference_unvoiced_factor(), a float), one that turns
 * unvoiced times it, in double, rounded to float (at most 1e30). */
static void
reference_own_voicing(const mbe_parms* mp, enum mbe_voiced_synthesis rendering, struct mbe_subframe_model* model) {
    if (rendering != MBE_VOICED_SYNTHESIS_DVSI_IMBE || !reference_voiced(mp) || reference_tone_model(mp)) {
        return;
    }
    int s[9];
    reference_samples(mp, 0, s);
    const double factor = (double)reference_unvoiced_factor(mp->w0);
    model->any_voiced = 0;
    for (int l = 1; l <= model->L; ++l) {
        const int state = model->voiced[l];
        if (state == 0 || state == 1) {
            const double hz = (double)mp->w0 * l * 8000.0 / (2.0 * M_PI);
            const int voiced = s[reference_column(hz, 0)] || s[reference_column(hz + 250.0, 0)];
            if (voiced != state) {
                model->voiced[l] = (unsigned char)voiced;
                const double m = (double)model->magnitude[l];
                const double moved = voiced ? m / factor : m * factor;
                model->magnitude[l] = (moved < 1.0e30) ? (float)moved : 1.0e30f;
            }
        }
        model->any_voiced |= model->voiced[l] == 1;
    }
}

/* The library's own model in `rendering` against the reference's: the same
 * pitch, count and voicing (P25's by the columns), the magnitudes bit for bit
 * where the library is built without fast-math (MID_PITCH_FAST_MATH 0), and
 * within 4e-7 of themselves where it is built with it (dev-release, the Clang
 * LTO builds), where sqrtf() and the division may round otherwise (up to
 * 2.05e-7 seen there): there a conversion that formed the factor in double
 * instead of rounding it to float first (a difference of up to about 6e-8 of
 * the magnitude) would pass. */
static void
check_own_model(const mbe_parms* mp, enum mbe_voiced_synthesis rendering, const struct mbe_subframe_model* want) {
    struct mbe_subframe_model got;
    mbe_subframe_rendered_own_model(mp, rendering, &got);
    assert(got.L == want->L && got.any_voiced == want->any_voiced && same_bits(&got.w0, &want->w0, 1));
    for (int l = 1; l <= want->L; ++l) {
        assert(got.voiced[l] == want->voiced[l]);
        assert(same_bits(&got.magnitude[l], &want->magnitude[l], 1)
               || (MID_PITCH_FAST_MATH
                   && fabs((double)got.magnitude[l] - (double)want->magnitude[l])
                          <= 4.0e-7 * fabs((double)want->magnitude[l])));
    }
}

/* The mark a frame is rendered with: in P25's rendering the onset-columns
 * mark for any model with a voiced band that is not a tone model, none for one
 * with no voiced band that carried it, as the rendering marks the model it
 * renders; in the others the frame's own. */
static enum mbe_frame_mark
reference_rendered_mark(const mbe_parms* mp, enum mbe_frame_mark mark, enum mbe_voiced_synthesis rendering) {
    if (!reference_imbe(rendering) || mark == MBE_FRAME_MARK_TONE) {
        return mark;
    }
    if (reference_voiced(mp)) {
        return MBE_FRAME_MARK_ONSET_COLUMNS;
    }
    return (mark == MBE_FRAME_MARK_ONSET_COLUMNS) ? MBE_FRAME_MARK_NONE : mark;
}

/* Give frame f's model a decoded spectral shape (log2Ml, which its phases come
 * from) and render it with a high-band shelf on top (Ml), as enhancement shapes
 * a decoded model. */
static void
shape_model(mbe_parms* mp, size_t f) {
    for (int l = 1; l <= mp->L; ++l) {
        const double decoded = (double)mp->Ml[l] * exp2(0.8 * sin((0.7 * l) + (double)f));
        set_amplitude(mp, l, (float)decoded);
        mp->Ml[l] = (float)(decoded * ((2 * l > mp->L) ? 1.6 : 1.0));
    }
}

/* The frames a stream plays through pitch steps, changes of harmonic count,
 * level and voicing, onsets and the frame marks, against that rendering:
 * every sample, so that pulses, models, windows and crossfades have to agree
 * across the subframe and frame boundaries, not the stored state alone. The
 * mid-frame pitch the pulses follow is the reference's own
 * (reference_mid_pitch()), for the codec's rendering. In D-STAR's and P25's
 * renderings, which read the voicing in 500 Hz columns, every pitch is played
 * 0.1% above the one listed, so that no position the columns' rule rounds (a
 * band's lowest harmonic, a column edge) falls on a whole number, where this
 * test's arithmetic and the library's could round apart. */
/* A wave_frame's `reserved` at or below this: the decoded pitch of code
 * WAVE_CODE_PITCH - reserved (edge_pitch()). */
#define WAVE_CODE_PITCH (-100)

struct wave_frame {
    double hz;
    int L, voiced;
    float amplitude;
    enum mbe_frame_mark mark;
    int from_silence;
    int reserved; /* 1 + a reserved code (0..55) whose pitch the frame takes, as its codec decodes it; 0 for none;
                     negative for a pitch of edge_pitch(); a rate-33 pulsed-row word (test_row_word(), 1024 or
                     more), which the frame carries in PHIl[0] on the band-grid model of its code; or
                     TEST_R33_CODE_BASE + a rate-33 voice code (0..119), whose stored pitch the frame takes */
};

/* A wave_frame's `reserved` for a rate-33 voice code's stored pitch. */
#define TEST_R33_CODE_BASE 512

/* The pitch the rate-33 decoder stores for voice code b0 (its played
 * fundamental), from a decode of a voice frame at that code. */
static float
r33_code_pitch(int b0, int* L) {
    int b[9] = {b0, 0, 20, 100, 30, 10, 5, 5, 3};
    char ambe_d[49];
    mbe_parms cur, prev, enhanced;
    mbe_initMbeParms(&cur, &prev, &enhanced);
    mbe_ambe2450_pack(b, ambe_d);
    const int rc = mbe_decodeAmbe2450Parms(ambe_d, &cur, &prev);
    assert(rc == MBE_AMBE2450_FRAME_VOICE);
    (void)rc;
    *L = cur.L;
    return cur.w0;
}

/* The pitch of a wave_frame whose `reserved` is negative: -1 and -2 the bit
 * patterns 0x3E490FDA (an ulp under D-STAR's b0 124 pitch, 2 pi / 32: its 3rd
 * harmonic lies at 749.999964 Hz, under the 750 Hz a float product rounds
 * it to) and 0x3E3D3C19 (its 17th harmonic is under pi in double, at pi in
 * float), -3 the codec's default code for a frame with no voiced band (P25 b0
 * 25, D-STAR b0 34) and -4 the code this library's encoder sends such a frame
 * with (P25 b0 127, D-STAR b0 123), as its public decoder gives them. */
static float
edge_pitch(enum mbe_voiced_synthesis rendering, int which) {
    const uint32_t bits = (which == -1) ? UINT32_C(0x3E490FDA) : UINT32_C(0x3E3D3C19);
    float w0;
    if (which <= WAVE_CODE_PITCH) {
        /* A pitch code's decoded pitch, as the rendering's codec decodes it
         * (P25's for the IMBE family, on the 2^-19 grid; D-STAR's otherwise). */
        return decoded_pitch(!reference_imbe(rendering), WAVE_CODE_PITCH - which);
    }
    if (which == -3) {
        return decoded_pitch(!reference_imbe(rendering), reference_imbe(rendering) ? 25 : 34);
    }
    if (which == -4) {
        return decoded_pitch(!reference_imbe(rendering), reference_imbe(rendering) ? 127 : 123);
    }
    memcpy(&w0, &bits, sizeof(w0));
    return w0;
}

/* The rms over the stream of what the reference rendered, all of it and its
 * pulsed state's part. */
struct waveform_levels {
    double rms;
    double pulsed_rms;
};

static struct waveform_levels run_waveform(enum mbe_voiced_synthesis rendering, int inexact,
                                           const struct wave_frame* frames, size_t frame_count);

static void
test_waveform_through_changes(enum mbe_voiced_synthesis rendering, int inexact) {
    static const struct wave_frame frames[] = {
        {200.0, 18, 14, 16.0f, MBE_FRAME_MARK_NONE, 0, 0},          /* an onset */
        {200.0, 18, 14, 16.0f, MBE_FRAME_MARK_NONE, 0, 0},          /* steady */
        {230.0, 16, 16, 16.0f, MBE_FRAME_MARK_NONE, 0, 0},          /* pitch up, fewer harmonics */
        {180.0, 20, 12, 16.0f, MBE_FRAME_MARK_NONE, 0, 0},          /* pitch down, more of them, fewer voiced */
        {207.0, 17, 17, 40.0f, MBE_FRAME_MARK_NONE, 0, 0},          /* a level step */
        {100.0, 30, 0, 8.0f, MBE_FRAME_MARK_PITCH_CARRIES, 0, 0},   /* no voiced band, its pitch carried */
        {180.0, 20, 20, 16.0f, MBE_FRAME_MARK_NONE, 0, 0},          /* onset at the mean of the two pitches */
        {250.0, 14, 0, 8.0f, MBE_FRAME_MARK_PITCH_ABSENT, 0, 0},    /* the voicing before lasts to mid-frame */
        {150.0, 24, 20, 16.0f, MBE_FRAME_MARK_NONE, 0, 0},          /* and the train goes on */
        {150.0, 24, 3, 16.0f, MBE_FRAME_MARK_LATE_ONSET, 0, 0},     /* after a voiced frame too: the train runs on */
        {90.0, 38, 0, 8.0f, MBE_FRAME_MARK_NONE, 0, 0},             /* voicing ends with the frame's start */
        {127.5, 28, 23, 16.0f, MBE_FRAME_MARK_ONSET_COLUMNS, 0, 0}, /* a P25 onset: harmonics 20-23 from mid-frame */
        {127.5, 28, 23, 16.0f, MBE_FRAME_MARK_ONSET_COLUMNS, 0, 0}, /* inside the run the mark changes nothing */
        {90.0, 38, 0, 8.0f, MBE_FRAME_MARK_NONE, 0, 0},
        {160.0, 25, 3, 16.0f, MBE_FRAME_MARK_ONSET_COLUMNS, 0, 0}, /* harmonics 1-3 to 480 Hz: all from mid-frame */
        {100.0, 30, 0, 8.0f, MBE_FRAME_MARK_PITCH_CARRIES, 0, 0},
        {205.0, 17, 17, 16.0f, MBE_FRAME_MARK_ONSET_COLUMNS, 0, 0}, /* at the mean pitch: those under 3505 Hz */
        {90.0, 38, 0, 8.0f, MBE_FRAME_MARK_NONE, 0, 0},
        {170.0, 22, 8, 16.0f, MBE_FRAME_MARK_NONE, 0, 0},
        {165.0, 23, 0, 16.0f, MBE_FRAME_MARK_MID_COLUMN_0, 0, 0},    /* rate-33 row 17: column 0 at mid-frame, */
        {150.0, 24, 9, 16.0f, MBE_FRAME_MARK_MID_COLUMNS_0_1, 0, 0}, /* row 13 after it: columns 0-1, the train on */
        {150.0, 24, 9, 16.0f, MBE_FRAME_MARK_MID_COLUMNS_0_1, 0, 0}, /* and inside a voiced run */
        {140.0, 26, 10, 16.0f, MBE_FRAME_MARK_LATE_ONSET, 0, 0},     /* row 15 after a voiced frame */
        {130.0, 28, 0, 8.0f, MBE_FRAME_MARK_MID_COLUMN_0, 0, 0},
        {125.0, 29, 10, 16.0f, MBE_FRAME_MARK_LATE_ONSET, 0, 0}, /* row 15 after row 17: a new train at mid-frame */
        {90.0, 38, 0, 8.0f, MBE_FRAME_MARK_NONE, 0, 0},
        {120.0, 28, 3, 16.0f, MBE_FRAME_MARK_LATE_ONSET, 0, 0}, /* voiced bands from mid-frame */
        {60.0, 56, 40, 6.0f, MBE_FRAME_MARK_NONE, 0, 0},        /* the longest period: responses span frames */
        {60.0, 56, 40, 6.0f, MBE_FRAME_MARK_NONE, 0, 0},
        {110.0, 30, 30, 16.0f, MBE_FRAME_MARK_NONE, 0, 0},
        {250.0, 14, 0, 8.0f, MBE_FRAME_MARK_PITCH_ABSENT, 0, 0}, /* the train runs on through this frame, */
        {65.0, 52, 6, 16.0f, MBE_FRAME_MARK_LATE_ONSET, 0, 0},   /* then starts anew at mid-frame: its pulses, */
        {65.0, 52, 30, 16.0f, MBE_FRAME_MARK_NONE, 0, 0},        /* under a period longer than a subframe, stay out */
        {150.0, 24, 20, 16.0f, MBE_FRAME_MARK_NONE, 0, 0},
        {250.0, 15, 0, 1.6f, MBE_FRAME_MARK_PREVIOUS_HELD, 0, 0}, /* the model before stands at mid-frame, */
        {170.0, 22, 22, 16.0f, MBE_FRAME_MARK_NONE, 0, 0},        /* and the train runs on into the frame after */
        {140.0, 26, 4, 16.0f, MBE_FRAME_MARK_NONE, 0, 0},         /* voiced low only, held the same way */
        {250.0, 15, 0, 1.6f, MBE_FRAME_MARK_PREVIOUS_HELD, 0, 0},
        {250.0, 15, 0, 1.6f, MBE_FRAME_MARK_PREVIOUS_HELD, 0, 0}, /* a second such frame stops the train */
        {170.0, 22, 22, 16.0f, MBE_FRAME_MARK_NONE, 0, 0},        /* and a new one starts */
        {200.0, 18, 18, 16.0f, MBE_FRAME_MARK_NONE, 1, 0},        /* from silence: a new train at the start, */
        {200.0, 18, 18, 16.0f, MBE_FRAME_MARK_NONE, 0, 0},        /* and on from it */
        {160.0, 25, 9, 30.0f, MBE_FRAME_MARK_NONE, 1, 0},         /* from silence at another pitch and level */
        {250.0, 15, 6, 4.0f, MBE_FRAME_MARK_PREVIOUS_HELD, 1, 0}, /* the model before is not held: its own rises */
        {140.0, 26, 26, 16.0f, MBE_FRAME_MARK_NONE, 1, 0},        /* the train it ran is dropped */
        {100.0, 30, 0, 8.0f, MBE_FRAME_MARK_NONE, 0, 0},
        {120.0, 28, 3, 16.0f, MBE_FRAME_MARK_LATE_ONSET, 1, 0}, /* a late onset from silence */
        {250.0, 14, 0, 8.0f, MBE_FRAME_MARK_PITCH_ABSENT, 0, 0},
        {150.0, 24, 20, 16.0f, MBE_FRAME_MARK_NONE, 1, 0}, /* the marks before do not carry pulses in */
        {150.0, 24, 20, 16.0f, MBE_FRAME_MARK_NONE, 0, 0},
        {56.0, 56, 40, 16.0f, MBE_FRAME_MARK_NONE, 0, 0}, /* each subframe's period 1.64 times the last: octaves down */
        {170.0, 22, 20, 16.0f, MBE_FRAME_MARK_NONE, 0, 0}, /* 0.57 times: octaves up */
        {70.8, 52, 40, 16.0f, MBE_FRAME_MARK_NONE, 0, 0},  /* 1.55 times: a glide */
        {230.0, 16, 16, 6.0f, MBE_FRAME_MARK_NONE, 0, 0},  /* fully voiced high: the low cut's tracker rises, */
        {230.0, 16, 16, 6.0f, MBE_FRAME_MARK_NONE, 0, 0},
        {230.0, 16, 16, 6.0f, MBE_FRAME_MARK_NONE, 0, 0},
        {120.0, 30, 30, 6.0f, MBE_FRAME_MARK_NONE, 0, 0}, /* then low: each frame's fundamental under its corner, */
        {120.0, 30, 30, 6.0f, MBE_FRAME_MARK_NONE, 0, 0}, /* the last frame's own at the corner it had */
        {95.0, 38, 38, 6.0f, MBE_FRAME_MARK_NONE, 0, 0},
        {95.0, 38, 38, 6.0f, MBE_FRAME_MARK_NONE, 0, 0},
        {95.0, 38, 20, 6.0f, MBE_FRAME_MARK_NONE, 0, 0}, /* not fully voiced: the tracker holds */
        /* Decoded pitches of codes (in P25's rendering on the 2^-19 grid, where
         * each subframe advances the train by its two ends' mean fundamental
         * floored to the grid): a run at one code, steps of one code (an odd
         * and an even sum with the mid-frame value), and a step of 27 codes, at
         * the level of the frames before them (the tolerance is absolute: at
         * amplitude 16 a fully voiced frame of 27 harmonics differs by up to
         * 0.055 of a sample's 100 or more, with or without the floors, which
         * float pulse times and phases explain). */
        {0.0, 27, 27, 6.0f, MBE_FRAME_MARK_NONE, 0, WAVE_CODE_PITCH - 80},
        {0.0, 27, 27, 6.0f, MBE_FRAME_MARK_NONE, 0, WAVE_CODE_PITCH - 80},
        {0.0, 27, 27, 6.0f, MBE_FRAME_MARK_NONE, 0, WAVE_CODE_PITCH - 81},
        {0.0, 27, 27, 6.0f, MBE_FRAME_MARK_NONE, 0, WAVE_CODE_PITCH - 81},
        {0.0, 27, 20, 6.0f, MBE_FRAME_MARK_NONE, 0, WAVE_CODE_PITCH - 80},
        {0.0, 21, 21, 6.0f, MBE_FRAME_MARK_NONE, 0, WAVE_CODE_PITCH - 53},
        {0.0, 21, 21, 6.0f, MBE_FRAME_MARK_NONE, 0, WAVE_CODE_PITCH - 54},
        {0.0, 21, 12, 6.0f, MBE_FRAME_MARK_NONE, 0, WAVE_CODE_PITCH - 53},
    };
    long counts[3];
    memcpy(counts, g_low_cut_counts, sizeof(counts));
    const struct waveform_levels levels = run_waveform(rendering, inexact, frames, sizeof(frames) / sizeof(frames[0]));
    /* The comparison saw speech, at a level that makes the tolerance a
     * thousandth of it; no frame here has a reserved code. Under DVSI's low
     * band the cut reached each of a frame's three models (the last frame's
     * own at a corner other than the frame's), and none in ProVoice's. */
    assert(levels.rms > 50.0);
    assert(levels.pulsed_rms <= 0.0);
    for (int i = 0; i < 3; ++i) {
        assert(reference_dvsi_band(rendering) ? g_low_cut_counts[i] > counts[i] + 3 : g_low_cut_counts[i] == counts[i]);
    }
    if (rendering == MBE_VOICED_SYNTHESIS_DVSI_IMBE) {
        /* P25's tone path: a genuine dial-tone model at code 141 of its row's
         * group (hz < 0 here), then voice: the frame after it takes its own
         * model at mid-frame (pitch, count, voicing and phases), by the
         * reference's own predicate and rule; then a voiced frame after a
         * voiced one, ordinary again. */
        static const struct wave_frame tone_frames[] = {
            {150.0, 24, 20, 16.0f, MBE_FRAME_MARK_NONE, 0, 0},
            {-1.0, 41, 2, 16.0f, MBE_FRAME_MARK_TONE, 0, 0},
            {-1.0, 41, 2, 16.0f, MBE_FRAME_MARK_TONE, 0, 0},
            {0.0, 27, 27, 6.0f, MBE_FRAME_MARK_NONE, 0, WAVE_CODE_PITCH - 80},
            {0.0, 27, 27, 6.0f, MBE_FRAME_MARK_NONE, 0, WAVE_CODE_PITCH - 81},
            {-1.0, 41, 2, 16.0f, MBE_FRAME_MARK_TONE, 0, 0},
            {90.0, 38, 0, 8.0f, MBE_FRAME_MARK_NONE, 0, 0},
            {-1.0, 41, 2, 16.0f, MBE_FRAME_MARK_TONE, 0, 0},
            /* after dial, a frame at the reserved code 80's pitch voiced in
             * its first six harmonics only: P25's rendering voices it by its
             * 500 Hz columns, which the reference reads in its own
             * arithmetic */
            {0.0, 27, 6, 6.0f, MBE_FRAME_MARK_NONE, 0, WAVE_CODE_PITCH - 80},
            {0.0, 27, 27, 6.0f, MBE_FRAME_MARK_NONE, 0, WAVE_CODE_PITCH - 80},
        };
        const struct waveform_levels tone_levels =
            run_waveform(rendering, inexact, tone_frames, sizeof(tone_frames) / sizeof(tone_frames[0]));
        assert(tone_levels.rms > 10.0);
    }
}

/* The reserved codes of each kind: own pattern only, mid-frame pattern only,
 * both. */
static const int k_own_codes[] = {0,  1,  2,  3,  4,  5,  6,  7,  24, 25, 26, 27,
                                  28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39};
static const int k_mid_codes[] = {8,  9,  10, 11, 12, 13, 14, 15, 16, 17, 18, 19,
                                  20, 21, 22, 23, 40, 41, 42, 43, 44, 45, 46, 47};
static const int k_both_codes[] = {48, 49, 50, 51, 52, 53, 54, 55};

/* A frame of kind `kind` for the pulsed state's waveform stream: 0 a frame
 * with no voiced band and no code (lacking a pitch, as its decoder marks
 * one; at a pitch no code decodes to), 1 to 3 a frame with a code whose own
 * pattern only, mid-frame pattern only or both pulse (the `n`th of its kind,
 * cycling), 4 a voiced frame, 5 a tone model, 6 a frame of kind 3 marked as a
 * tone model, 7 a frame at the default code, 8 a frame with no voiced band at
 * the code this library's encoder sends such a frame with. A
 * frame with a code is marked as D-STAR's decoder marks it in D-STAR's
 * rendering (MBE_FRAME_MARK_PITCH_CARRIES when its own pattern pulses) and
 * carries no mark elsewhere. */
/* A frame with a reserved code of kind 1 to 3 (pulsed_wave_frame()'s kinds), the
 * `n`th of its kind, cycling. */
static struct wave_frame
code_frame(enum mbe_voiced_synthesis rendering, int code, int from_silence) {
    struct wave_frame frame = {125.0, 30, 0, 8.0f, MBE_FRAME_MARK_NONE, from_silence, 0};
    const float w0 = reserved_pitch(rendering, code);
    const int L = (int)floor(0.9254 * M_PI / (double)w0);
    frame.reserved = 1 + code;
    frame.L = (L > 56) ? 56 : L;
    frame.mark = (rendering == MBE_VOICED_SYNTHESIS_DVSI && reference_pattern_pulses(code, 0))
                     ? MBE_FRAME_MARK_PITCH_CARRIES
                     : MBE_FRAME_MARK_NONE;
    return frame;
}

static struct wave_frame
code_wave_frame(enum mbe_voiced_synthesis rendering, int kind, size_t n, int from_silence) {
    const int* codes = (kind == 1) ? k_own_codes : ((kind == 2) ? k_mid_codes : k_both_codes);
    const size_t count = (kind == 3) ? 8u : 24u;
    return code_frame(rendering, codes[(n * 7u) % count], from_silence);
}

static struct wave_frame
pulsed_wave_frame(enum mbe_voiced_synthesis rendering, int kind, size_t n, int from_silence) {
    struct wave_frame frame = {125.0, 30, 0, 8.0f, MBE_FRAME_MARK_PITCH_ABSENT, from_silence, 0};
    if (kind == 5) {
        /* A tone model: two voiced harmonics, its own model at mid-frame. */
        frame.hz = 200.0;
        frame.L = 18;
        frame.voiced = 2;
        frame.amplitude = 20.0f;
        frame.mark = MBE_FRAME_MARK_TONE;
        return frame;
    }
    if (kind == 6) {
        /* A caller's TONE mark on a frame with no voiced band at a reserved
         * pitch: its own model has the code, the model it puts at mid-frame
         * takes no pattern. */
        frame = code_wave_frame(rendering, 3, n, from_silence);
        frame.mark = MBE_FRAME_MARK_TONE;
        return frame;
    }
    if (kind == 8) {
        /* An ordinary code's pitch, outside the table: P25's counter falls. */
        const int L = (int)floor(0.9254 * M_PI / (double)edge_pitch(rendering, -4));
        frame.L = (L > 56) ? 56 : L;
        frame.mark = MBE_FRAME_MARK_NONE;
        frame.reserved = -4;
        return frame;
    }
    if (kind == 7) {
        /* The default code: no pattern, but P25's validity counter counts it. */
        frame.L = 14;
        frame.mark = MBE_FRAME_MARK_NONE;
        frame.reserved = -3;
        return frame;
    }
    if (kind == 4) {
        frame.hz = 150.0;
        frame.L = 24;
        frame.voiced = 20;
        frame.amplitude = 16.0f;
        frame.mark = MBE_FRAME_MARK_NONE;
        return frame;
    }
    return (kind == 0) ? frame : code_wave_frame(rendering, kind, n, from_silence);
}

/* The independent rendering through the pulsed state (test_waveform_through_changes()'s
 * reference with the rule of docs/dvsi-parity.md, "D-STAR and P25: the pulsed
 * state"): frames with no voiced band without a code, and with codes whose own
 * pattern, mid-frame pattern or both pulse, in every order of two and three (a
 * de Bruijn sequence), voiced frames before and after each kind, tone models
 * (MBE_FRAME_MARK_TONE, their own model at mid-frame) before and after frames
 * with codes, a caller's tone mark on a frame with a code (its mid-frame model
 * takes no pattern), and frames from silence; frames at the default code
 * (kind 7) first and with P25's validity counter walked down to its floor by
 * frames with no voiced band at an ordinary code's pitch (kind 8), up through
 * the codes it does not read and to its ceiling by default-code frames, and
 * kept where it stands by frames at a pitch no code decodes to (kind 0; the
 * reference keeps the counter, reference_next_count()). In rate 33's rendering and in ProVoice's
 * the same pitches have no code, and the reference plays no pulsed band
 * there. */
static void
test_waveform_through_pulsed_codes(enum mbe_voiced_synthesis rendering, int inexact) {
    static const char kinds[] = "777000100200301101201302102202303103203311121131221231321332223233300"
                                "4140441140424044224043404433404"
                                "1515525535051615262536361"
                                "888888888883333333333388888888888777777777723"
                                "8880000000000032";
    static const int silent[][2] = {{1, 1}, {3, 1}, {4, 1}, {2, 0}, {3, 1}, {2, 1}, {0, 0}};
    struct wave_frame frames[sizeof(kinds) + sizeof(silent) / sizeof(silent[0])];
    size_t count = 0;
    for (size_t i = 0; kinds[i] != '\0'; ++i) {
        frames[count] = pulsed_wave_frame(rendering, kinds[i] - '0', i, 0);
        count++;
    }
    for (size_t i = 0; i < sizeof(silent) / sizeof(silent[0]); ++i) {
        frames[count] = pulsed_wave_frame(rendering, silent[i][0], i + 3, silent[i][1]);
        count++;
    }
    const struct waveform_levels levels = run_waveform(rendering, inexact, frames, count);
    /* The comparison saw the pulses, at a level that makes the tolerance about
     * a thousandth of them, where the rendering has the pulsed state; where
     * it has none the same pitches play no pulse. */
    assert(levels.rms > 35.0);
    const int pulsed = rendering == MBE_VOICED_SYNTHESIS_DVSI || rendering == MBE_VOICED_SYNTHESIS_DVSI_IMBE;
    assert(pulsed ? levels.pulsed_rms > 30.0 : levels.pulsed_rms <= 0.0);
}

/* A rate-33 frame of V/UV row `row` at pitch code b0 (held: a repeat's word),
 * on the band-grid model of the code, with no voiced band (voiced: the first
 * `voiced` harmonics voiced, a word on a model it is not the word of). */
static struct wave_frame
row_wave_frame(int row, int b0, int held, int from_silence, int voiced) {
    float w0;
    int L;
    r33_grid(b0, &w0, &L);
    const struct wave_frame frame = {
        125.0, L, voiced, 8.0f, MBE_FRAME_MARK_NONE, from_silence, test_row_word(row, b0, held)};
    return frame;
}

/* The rows' waveform stream, built frame by frame. */
struct row_stream {
    struct wave_frame frames[3600];
    size_t count;
    int last_row, last_b0; /* the last pulsed-row frame appended (for its repeats) */
    size_t n;              /* how many of each kind so far, for cycling */
};

static void
row_push(struct row_stream* s, struct wave_frame frame) {
    assert(s->count < sizeof(s->frames) / sizeof(s->frames[0]));
    s->frames[s->count++] = frame;
}

static void
row_push_row(struct row_stream* s, int row, int b0, int from_silence) {
    row_push(s, row_wave_frame(row, b0, 0, from_silence, 0));
    s->last_row = row;
    s->last_b0 = b0;
}

/*
 * One frame of kind `kind`: P a frame with no voiced band and no word (V/UV
 * row 16, its coded pitch), O a frame of a row pulsing its own subframe only
 * (18-23), M one pulsing its mid-frame subframe only (26-31), B one pulsing
 * both (24, 25), V a voiced frame, S a silence frame (MBE_FRAME_MARK_PREVIOUS_HELD),
 * H a repeat of the last pulsed-row frame (its held word), W a word of rows
 * 18-25 on a model with a voiced band; lower case o, m, b, p and v the same
 * from silence. Rows and codes cycle so that the stream visits many.
 */
static void
row_push_kind(struct row_stream* s, char kind) {
    static const int codes[] = {0, 13, 37, 55, 64, 79, 80, 87, 98, 105, 119, 47, 71, 26, 110, 3};
    const size_t n = s->n++;
    const int from_silence = kind >= 'a' && kind <= 'z';
    const int b0 = codes[n % (sizeof(codes) / sizeof(codes[0]))];
    struct wave_frame plain = {125.0, 30, 0, 8.0f, MBE_FRAME_MARK_NONE, from_silence, 0};
    struct wave_frame voiced = {150.0, 24, 20, 16.0f, MBE_FRAME_MARK_NONE, from_silence, 0};
    const struct wave_frame silence = {250.0, 15, 0, 1.6f, MBE_FRAME_MARK_PREVIOUS_HELD, 0, 0};
    switch (kind) {
        case 'P':
        case 'p': row_push(s, plain); break;
        case 'V':
        case 'v': row_push(s, voiced); break;
        case 'S': row_push(s, silence); break;
        case 'O':
        case 'o': row_push_row(s, 18 + (int)(n % 6u), b0, from_silence); break;
        case 'M':
        case 'm': row_push_row(s, 26 + (int)(n % 6u), b0, from_silence); break;
        case 'B':
        case 'b': row_push_row(s, 24 + (int)(n % 2u), b0, from_silence); break;
        case 'H': row_push(s, row_wave_frame(s->last_row, s->last_b0, 1, 0, 0)); break;
        default: row_push(s, row_wave_frame(18 + (int)(n % 8u), b0, 0, 0, 5)); break;
    }
}

/*
 * The independent rendering through rate 33's pulsed rows
 * (test_waveform_through_changes()'s reference with the rule of
 * docs/dvsi-parity.md, "Rate 33: the pulsed rows"): each of the fourteen rows
 * at every code 0..119 (all 1,680 pairs, each after and before a frame with
 * no voiced band, so that each pair's playback is checked sample for sample,
 * not only its word), so that the pulses fall before their model's window (b0
 * 0: the mid-frame pulse at -0.89, before the frame; the own pulse at 79.11,
 * before its window), in the rising half, on either side of the point (b0 79
 * puts the single-row pulse 0.626 sample before it and b0 80 0.390 after it:
 * no legal code puts a pulse exactly on a model's point), in the falling half
 * and, for an own model, in the next frame (b0 80 and above), b0 0 and 119
 * among them (L 9 and 56, the grid's two ends), rows 24 and 25 at every pair of
 * grid indices that occurs; plain, own-pulsed, mid-pulsed and
 * both-pulsed frames in every order of two and three (a de Bruijn sequence);
 * voiced frames before and after each kind (the train exactly as without the
 * word: the reference's train is the one with no pulsed row); silence frames
 * after pulsed frames; repeats (held words) of each kind, twice for own-only
 * and both-pulsed rows, and the frame after; frames from silence of each kind
 * and after pulsed frames; and words on models with voiced bands, which play
 * as no word. In D-STAR's, P25's and ProVoice's renderings the same frames,
 * words included, play no pulsed row.
 */
static void
test_waveform_through_pulsed_rows(enum mbe_voiced_synthesis rendering, int inexact) {
    static const char* const sequences[] = {
        "PPPOPPMPPBPOOPOMPOBPMOPMMPMBPBOPBMPBBOOOMOOBOMMOMBOBMOBBMMMBMBBBPP",
        "VOVVMVVBVVPVVOOVVMMVVBBVOVMVBVP",
        "OSPBSPMSPOSSPBSVMSV",
        "OHHPBHHPMHPOHVBHSMHHP",
        "OoPBbPMmPOpPBvPMbPoMPbOP",
        "WPOWPWWVWBP",
    };
    static struct row_stream stream;
    memset(&stream, 0, sizeof(stream));
    row_push_kind(&stream, 'P');
    for (int row = 18; row <= 31; ++row) {
        for (int b0 = 0; b0 < 120; ++b0) {
            row_push_row(&stream, row, b0, 0);
            row_push_kind(&stream, 'P');
        }
    }
    for (size_t q = 0; q < sizeof(sequences) / sizeof(sequences[0]); ++q) {
        for (const char* k = sequences[q]; *k != '\0'; ++k) {
            row_push_kind(&stream, *k);
        }
    }
    const struct waveform_levels levels = run_waveform(rendering, inexact, stream.frames, stream.count);
    assert(levels.rms > 1.0);
    assert((rendering == MBE_VOICED_SYNTHESIS_DVSI_AMBE2450) ? levels.pulsed_rms > 1.0 : levels.pulsed_rms <= 0.0);
}

/*
 * D-STAR's pulsed bands at a channel's edge and at Nyquist, against the
 * independent rendering: after a frame with no voiced band at 0x3E490FDA (no
 * code), a code-12 frame (b0 76: no own pattern, so the mid-frame model takes
 * the frame before's pitch; its mid-frame pattern pulses channel 2, which the
 * 250 Hz reach makes [750, 1500) Hz): the mid-frame model's 3rd harmonic lies
 * at 749.999964 Hz and is not pulsed, where its frequency rounded to float
 * (750) would pulse it. In IEEE builds also, after a frame of 17 harmonics at
 * 0x3E3D3C19, a code-16 frame (b0 80, its mid-frame pattern channel 7): the
 * mid-frame model, at that pitch with 17 harmonics, renders no 17th harmonic,
 * which is under pi in double but at it in float.
 */
static void
test_pulsed_channel_edges(int inexact) {
    struct wave_frame frames[6];
    size_t count = 0;
    const struct wave_frame edge = {125.0, 14, 0, 8.0f, MBE_FRAME_MARK_NONE, 0, -1};
    frames[count++] = edge;
    frames[count++] = code_frame(MBE_VOICED_SYNTHESIS_DVSI, 12, 0);
    if (!inexact) {
        const struct wave_frame nyquist = {125.0, 17, 0, 8.0f, MBE_FRAME_MARK_NONE, 0, -2};
        frames[count++] = nyquist;
        frames[count++] = code_frame(MBE_VOICED_SYNTHESIS_DVSI, 16, 0);
    }
    const struct waveform_levels levels = run_waveform(MBE_VOICED_SYNTHESIS_DVSI, inexact, frames, count);
    assert(levels.pulsed_rms > 1.0);
}

/* The reference's pulsed state of a frame's three models (pulsed[i][l]) and
 * which of the first two emit, from the rule: each model's code from its own
 * pitch and voicing (the last frame's own model, this frame's own model, and
 * this frame's for the mid-frame one) where the rendering reads it
 * (reference_read_codes(): `codes`), the own pattern for the frames' own
 * models and the mid-frame pattern for the mid-frame model, which takes none
 * where the frame's mark puts another model there (the model before held, a
 * tone's own); a model with a pulsed band emits unless the model before it
 * did. In D-STAR's rendering alone (#231): a repeat (a repeat count of 1 to 3
 * on the model rendered) of a model whose code is not one whose own pattern
 * alone pulses gives its mid-frame model the code's own pattern and every
 * model with a pulsed band emits; a frame with no code of its own, no voiced
 * band at mid-frame or in its own model and no mark that puts another model
 * at mid-frame, at the pitch the public decoder gives b0 34 or b0 120 (bit
 * for bit),
 * after a frame whose own model has a pulsed band, gives its mid-frame model
 * the pair channels of that frame's own pattern
 * (reference_pair_bands()); the last frame's mid-frame pulse plays on through
 * its own model where that model has a pulsed band, and the last frame's own
 * model's pulse through the mid-frame model. `stream` carries what the frame
 * leaves the next. */
static void
reference_pulsed_frame(const mbe_parms* cur, const struct mbe_subframe_model models[3],
                       enum mbe_voiced_synthesis rendering, const int codes[2], struct reference_pulses* p,
                       struct reference_stream* stream) {
    const enum mbe_frame_mark mark = mbe_frame_mark(cur);
    const int replaced = mark == MBE_FRAME_MARK_PREVIOUS_HELD || mark == MBE_FRAME_MARK_TONE;
    const int dstar = rendering == MBE_VOICED_SYNTHESIS_DVSI;
    const int own_only = reference_pattern_pulses(codes[1], 0) && !reference_pattern_pulses(codes[1], 1);
    p->repeat = dstar && cur->repeatCount >= 1 && cur->repeatCount <= 3 && !own_only;
    const int any0 = reference_pulse_bands(&models[0], codes[0], 0, p->pulsed[0]);
    int any1 = reference_pulse_bands(&models[1], replaced ? -1 : codes[1], p->repeat ? 0 : 1, p->pulsed[1]);
    (void)reference_pulse_bands(&models[2], codes[1], 0, p->pulsed[2]);
    /* b0 34's and b0 120's pitches, as the public decoder gives them. */
    const float pitch34 = decoded_pitch(1, 34), pitch120 = decoded_pitch(1, 120);
    if (dstar && any0 && codes[1] < 0 && !replaced && !models[1].any_voiced && !models[2].any_voiced
        && (same_bits(&cur->w0, &pitch34, 1) || same_bits(&cur->w0, &pitch120, 1))) {
        any1 = reference_pair_bands(&models[1], codes[0], p->pulsed[1]);
    }
    p->emits[0] = any0 && (p->repeat || !stream->emitted);
    p->emits[1] = any1 && (p->repeat || !p->emits[0]);
    p->tails[0] = dstar && any0 && stream->emitted;
    p->tails[1] = dstar && p->emits[0];
    stream->emitted = p->emits[1];
    if (rendering == MBE_VOICED_SYNTHESIS_DVSI_IMBE) {
        stream->read = codes[1] >= 0;
        stream->count = reference_next_count(cur, stream->count);
    }
}

/* The noiseOverlap elements the pulsed state is stored in, and the values,
 * as this test pins them: whether the mid-frame model emitted (1.0f), whether
 * the frame's code was read (1.0f) and P25's validity counter (a whole number
 * as a float), the values every other case leaves 0. */
#define TEST_EMITTED_SLOT 34
#define TEST_READ_SLOT    35
#define TEST_COUNT_SLOT   36
#define TEST_ONE_BITS     UINT32_C(0x3F800000)

/* Whether a frame's stored pulsed-row word (slot 37) is the reference's: the
 * word, not held, of the row and code `rows` carries, or 0. */
static int
stored_row_as(const mbe_parms* mp, const struct reference_rows* rows) {
    uint32_t bits;
    memcpy(&bits, &mp->noiseOverlap[TEST_ROW_SLOT], sizeof(bits));
    return bits == ((rows->row != 0) ? test_row_word_bits(test_row_word(rows->row, rows->b0, 0)) : 0u);
}

/* Whether a frame's stored pulsed state is the reference's. */
static int
stored_as(const mbe_parms* mp, const struct reference_stream* stream, enum mbe_voiced_synthesis rendering) {
    uint32_t emitted, read, count;
    const float want_count = (rendering == MBE_VOICED_SYNTHESIS_DVSI_IMBE) ? (float)stream->count : 0.0f;
    uint32_t want_count_bits;
    memcpy(&emitted, &mp->noiseOverlap[TEST_EMITTED_SLOT], sizeof(emitted));
    memcpy(&read, &mp->noiseOverlap[TEST_READ_SLOT], sizeof(read));
    memcpy(&count, &mp->noiseOverlap[TEST_COUNT_SLOT], sizeof(count));
    memcpy(&want_count_bits, &want_count, sizeof(want_count_bits));
    const int p25 = rendering == MBE_VOICED_SYNTHESIS_DVSI_IMBE;
    return emitted == (stream->emitted ? TEST_ONE_BITS : 0u) && read == ((p25 && stream->read) ? TEST_ONE_BITS : 0u)
           && count == want_count_bits;
}

static void p25_frame(mbe_parms* mp, int b0, const char* word);

/* A dial-tone model (call-progress row 160, harmonics 4 and 5) as the P25
 * decoder plays it at pitch code b0 of the row's group: the code's decoded
 * pitch, L and K (the public decoder's), harmonics 4 and 5 voiced at 30 and
 * 70, every other harmonic unvoiced at 0, its word with the code, and the tone
 * mark; log2Ml finite (shape_model()'s, kept). */
static void
dial_model_at(mbe_parms* mp, int b0) {
    mbe_parms coded;
    p25_frame(&coded, b0, "");
    mp->w0 = coded.w0;
    mp->L = coded.L;
    mp->K = coded.K;
    for (int l = 1; l <= 56; ++l) {
        mp->Vl[l] = (l == 4 || l == 5) ? 1 : 0;
        mp->Ml[l] = (l == 4) ? 30.0f : ((l == 5) ? 70.0f : 0.0f);
        if (l > mp->L) {
            mp->log2Ml[l] = 0.0f;
        }
    }
    mp->Vl[0] = (1 << 24) | (b0 << 16) | (5 << 8) | 4;
    mbe_set_frame_mark(mp, MBE_FRAME_MARK_TONE);
    const int library_takes = mbe_imbe4400_tone_model(mp);
    assert(reference_tone_model(mp) && library_takes);
    (void)library_takes;
}

static struct waveform_levels
run_waveform(enum mbe_voiced_synthesis rendering, int inexact, const struct wave_frame* frames, size_t frame_count) {
    struct reference_train train = {0.0, 0, {0.0}};
    mbe_parms last;
    double energy = 0.0, pulsed_energy = 0.0, worst = 0.0;
    struct reference_stream stream = {0, 0, 0};
    struct reference_rows rows = {0, 0};
    struct reference_tracker tracker = {0.0f, 0.0f};

    fresh_stream(&last);
    for (size_t f = 0; f < frame_count; ++f) {
        struct mbe_subframe_model models[3];
        mbe_parms model, cur;
        float out[160];
        double want[160];
        const double start = 160.0 * (double)f;

        const double shift = (rendering == MBE_VOICED_SYNTHESIS_DVSI_AMBE2450) ? 1.0 : 1.001;
        set_model(&model, frames[f].hz * shift, frames[f].L, frames[f].voiced, frames[f].amplitude);
        const int word = (frames[f].reserved >= TEST_ROW_WORD_BASE) ? frames[f].reserved : 0;
        const int code = (frames[f].reserved >= TEST_R33_CODE_BASE && frames[f].reserved < TEST_ROW_WORD_BASE)
                             ? frames[f].reserved - TEST_R33_CODE_BASE
                             : -1;
        if (word != 0) {
            int row, b0, held, grid_L;
            test_row_fields(word, &row, &b0, &held);
            r33_grid(b0, &model.w0, &grid_L);
            assert(grid_L == model.L);
        } else if (code >= 0) {
            int code_L;
            model.w0 = r33_code_pitch(code, &code_L);
            assert(code_L == model.L);
        } else if (frames[f].reserved > 0) {
            model.w0 = reserved_pitch(rendering, frames[f].reserved - 1);
        } else if (frames[f].reserved < 0) {
            model.w0 = edge_pitch(rendering, frames[f].reserved);
        }
        shape_model(&model, f);
        mbe_set_frame_mark(&model, frames[f].mark);
        cur = last;
        cur.w0 = model.w0;
        cur.L = model.L;
        memcpy(cur.Vl, model.Vl, sizeof(cur.Vl));
        copy_amplitudes(&cur, &model);
        if (frames[f].hz < 0.0) {
            /* A genuine dial-tone model as the P25 decoder plays it at code
             * 141, of the dial row's group (143): its code's pitch, L and K,
             * harmonics 4 and 5 voiced at levels of their own, the others
             * unvoiced at 0, its word, the tone mark. */
            dial_model_at(&cur, 141);
            model = cur;
        }
        const enum mbe_frame_mark mark = reference_rendered_mark(&cur, frames[f].mark, rendering);
        mbe_set_frame_mark(&cur, mark);
        if (word != 0) {
            /* The word in place of a mark: no mark acts (P25's rendering
             * marks a voiced model all the same). */
            assert(mark == MBE_FRAME_MARK_NONE || mark == MBE_FRAME_MARK_ONSET_COLUMNS);
            if (mark == MBE_FRAME_MARK_NONE) {
                cur.PHIl[0] = (float)word;
            }
            model.PHIl[0] = (float)word;
        }
        /* The own models: the library's bands and magnitudes as decoded,
         * voiced in P25's rendering by the reference's columns, which the
         * library's must equal. */
        reference_own_model(&last, &models[0]);
        reference_own_voicing(&last, rendering, &models[0]);
        check_own_model(&last, rendering, &models[0]);
        /* A late onset: in the rate-33 rendering whatever the frame before,
         * in the others after a frame with no voiced band. */
        const int late = mark == MBE_FRAME_MARK_LATE_ONSET
                         && (rendering == MBE_VOICED_SYNTHESIS_DVSI_AMBE2450 || !reference_voiced(&last));
        mbe_subframe_mid_model(&last, &cur, late, MBE_SYNTHESIS_CONTINUES, rendering, &models[1]);
        reference_own_model(&cur, &models[2]);
        reference_own_voicing(&cur, rendering, &models[2]);
        check_own_model(&cur, rendering, &models[2]);
        /* The mid-frame pitch is the reference's own: bit for bit where IEEE
         * arithmetic gives the library and this test the same bits, within an
         * ulp elsewhere. So is its harmonic count, computed here from that
         * pitch (where the pitch may be an ulp off, away from a whole number
         * of harmonics only). */
        int codes[2];
        reference_read_codes(&last, &cur, rendering, &stream, codes);
        const float mid_pitch = reference_mid_pitch(&last, &cur, rendering, codes);
        assert(same_bits(&models[1].w0, &mid_pitch, 1) || (inexact && within_an_ulp(models[1].w0, mid_pitch)));
        assert(last.L >= 1 && last.L <= 56 && cur.L >= 1 && cur.L <= 56);
        /* A tone frame's own model stands at mid-frame (MBE_FRAME_MARK_TONE),
         * and in P25's rendering that of the frame after a tone model, the
         * test's own predicate (reference_tone_model()) on the last frame,
         * before any mark of this one. */
        const int after_tone = rendering == MBE_VOICED_SYNTHESIS_DVSI_IMBE && reference_tone_model(&last);
        const int tone = mark == MBE_FRAME_MARK_TONE || after_tone;
        const int held = mark == MBE_FRAME_MARK_PREVIOUS_HELD && !after_tone;
        const int mid_count = held ? last.L
                                   : (tone ? cur.L
                                           : reference_mid_count(mid_pitch, (last.L < cur.L) ? last.L : cur.L,
                                                                 (last.L < cur.L) ? cur.L : last.L));
        assert(tone || held ? models[1].L == mid_count
                            : count_is(models[1].L, mid_pitch, (last.L < cur.L) ? last.L : cur.L,
                                       (last.L < cur.L) ? cur.L : last.L, inexact));
        assert(mid_count >= 1 && mid_count <= 56);
        models[1].w0 = mid_pitch;
        models[1].L = mid_count;
        /* Its voicing is the reference's own, which the library's must equal. */
        if (!held) {
            unsigned char voiced[57] = {0};
            reference_mid_voicing(&last, &cur, (double)mid_pitch, models[1].L, rendering, voiced);
            /* The frame's own model at mid-frame: the reference's own rendered
             * model of this frame (models[2]: its own voicing, in P25's
             * rendering its own 500 Hz column voicing, and its own magnitudes),
             * not the library's. */
            for (int l = 1; l <= models[1].L && tone; ++l) {
                voiced[l] = models[2].voiced[l];
            }
            models[1].any_voiced = 0;
            for (int l = 1; l <= models[1].L; ++l) {
                assert(models[1].voiced[l] == voiced[l]);
                models[1].voiced[l] = voiced[l];
                models[1].any_voiced |= voiced[l] == 1;
            }
            for (int l = 1; l <= models[1].L && tone; ++l) {
                assert(same_bits(&models[1].magnitude[l], &models[2].magnitude[l], 1)
                       || (MID_PITCH_FAST_MATH
                           && fabs((double)models[1].magnitude[l] - (double)models[2].magnitude[l])
                                  <= 4.0e-7 * fabs((double)models[2].magnitude[l])));
                models[1].magnitude[l] = models[2].magnitude[l];
            }
        }
        /* The phases: each frame's own from its log2Ml, the mid-frame model's
         * from the two frames' met at its frequencies, except where it is the
         * last frame's own model held (and, from silence, this frame's). */
        double phases[3][57];
        reference_own_phases(&last, rendering, phases[0]);
        reference_own_phases(&cur, rendering, phases[2]);
        if (held) {
            memcpy(phases[1], frames[f].from_silence ? phases[2] : phases[0], sizeof(phases[1]));
        } else if (tone) {
            memcpy(phases[1], phases[2], sizeof(phases[1]));
        } else {
            reference_mid_phases(&last, &cur, (double)models[1].w0, models[1].L, rendering, phases[1]);
            /* Its magnitudes are the reference's own too, read where the
             * rendering reads them, so that the waveform compares them. */
            double magnitude[57];
            reference_mid_magnitudes(&last, &cur, (double)models[1].w0, models[1].L, models[1].voiced, rendering,
                                     magnitude);
            for (int l = 1; l <= models[1].L; ++l) {
                models[1].magnitude[l] = (float)magnitude[l];
            }
        }

        /* The train starts afresh after a frame with no voiced band, unless that
         * frame lacked a pitch or held the model before it to mid-frame, or, in
         * the rate-33 rendering alone, voiced column 0 at mid-frame (row 17).
         * A frame that starts from silence plays nothing of the last frame's
         * own model and starts a new train, whatever came before. */
        const enum mbe_frame_mark last_mark = mbe_frame_mark(&last);
        const int runs_on =
            last_mark == MBE_FRAME_MARK_PITCH_ABSENT || last_mark == MBE_FRAME_MARK_PREVIOUS_HELD
            || (rendering == MBE_VOICED_SYNTHESIS_DVSI_AMBE2450 && last_mark == MBE_FRAME_MARK_MID_COLUMN_0);
        if (frames[f].from_silence) {
            memset(&models[0].voiced, 2, sizeof(models[0].voiced));
            models[0].any_voiced = 0;
            /* A hold continues what was heard: from silence there is nothing
             * to hold, and the frame's own model stands at mid-frame. */
            if (mark == MBE_FRAME_MARK_PREVIOUS_HELD) {
                models[1] = models[2];
            }
            train.phase = 0.0;
            train.count = 0;
        } else if (!models[0].any_voiced && !runs_on) {
            train.phase = 0.0;
            train.count = 0;
        }
        /* The pulsed state: its own pulses, in pulsed bands only, beside the
         * voiced train, which models with pulsed bands and no voiced band leave
         * as models with no voiced band leave it. */
        struct reference_pulses p;
        reference_pulsed_frame(&cur, models, rendering, codes, &p, &stream);
        int row_pulsed[3][57], row_emits[3];
        double row_time[3];
        reference_row_frame(&cur, word, models, rendering, frames[f].from_silence, &rows, row_pulsed, row_emits,
                            row_time);
        /* Pulses more than two frames back sound no longer. */
        int kept = 0;
        for (int i = 0; i < train.count; ++i) {
            if (train.time[i] > start - 320.0) {
                train.time[kept++] = train.time[i];
            }
        }
        train.count = kept;
        /* The low band: the filter of the rendering, and the cut at each
         * model's corner, from the reference's own tracker. */
        struct reference_band band[3];
        reference_tracker_frame(&tracker, rendering, band);
        count_low_cut(models, band);
        reference_advance(&train, start, &models[0], &models[1], rendering);
        reference_render(want, start, &train, &models[0], &band[0], phases[0], &models[1], &band[1], phases[1]);
        reference_advance(&train, start + 80.0, &models[1], &models[2], rendering);
        reference_render(want + 80, start + 80.0, &train, &models[1], &band[1], phases[1], &models[2], &band[2],
                         phases[2]);
        double pulses[160] = {0.0};
        reference_pulses_render(pulses, models, band, &p, (const double (*)[57])phases);
        for (int i = 0; i < 3; ++i) {
            if (row_emits[i]) {
                reference_row_render(pulses, &models[i], &band[i], row_pulsed[i], phases[i], i, row_time[i]);
            }
        }
        for (int n = 0; n < 160; ++n) {
            want[n] += pulses[n];
            pulsed_energy += pulses[n] * pulses[n];
        }

        if (word != 0) {
            next_frame_with_word(out, &last, &model, frames[f].from_silence, rendering);
        } else {
            next_frame_as(out, &last, &model, frames[f].from_silence, rendering);
        }
        for (int n = 0; n < 160; ++n) {
            const double difference = fabs((double)out[n] - want[n]);
            worst = (difference > worst) ? difference : worst;
            energy += want[n] * want[n];
            assert(difference < 0.05 + (1.0e-4 * fabs(want[n])));
        }
        assert(fabs(cycles_apart(pulse_phase(&last), train.phase)) < 1e-4);
        assert(stored_as(&last, &stream, rendering));
        assert(stored_row_as(&last, &rows));
        const int tracked = reference_tracker_next(&tracker, &last, &cur, rendering);
        assert(tracked);
        (void)tracked;
    }
    assert(worst < 0.05);
    const struct waveform_levels levels = {sqrt(energy / (160.0 * (double)frame_count)),
                                           sqrt(pulsed_energy / (160.0 * (double)frame_count))};
    return levels;
}

/* How expected_phase() treats a subframe's step. */
enum octave_rule {
    GLIDE,        /* the linear crossing alone */
    OCTAVE_RULE,  /* the octave step where the period ratio asks for it */
    OCTAVE_FORCED /* the octave step whatever the ratio: halved for a longer period, doubled for a shorter */
};

/* The pulse phase a voiced frame at `to` Hz leaves after one at `from` Hz
 * that left `phase`, in D-STAR's rendering: two subframes, the mid-frame pitch
 * the geometric mean times 1 + MBE_DSTAR_MID_PITCH_EXCESS (the two differ);
 * each the octave step first as `octaves` says (the old train halved in phase
 * and rate when the new period is 1.6 to 2.4 times the old, doubled at 0.4 to
 * 0.6 times), then the linear crossing. */
static double
expected_phase(double phase, double from, double to, enum octave_rule octaves) {
    const double hz[3] = {from, sqrt(from * to) * (1.0 + MBE_DSTAR_MID_PITCH_EXCESS), to};
    for (int k = 0; k < 2; ++k) {
        double old_rate = hz[k] / 8000.0;
        const double new_rate = hz[k + 1] / 8000.0;
        const double ratio = old_rate / new_rate;
        const int forced = octaves == OCTAVE_FORCED;
        if ((octaves == OCTAVE_RULE && ratio > 1.6 && ratio < 2.4) || (forced && ratio > 1.0)) {
            phase *= 0.5;
            old_rate *= 0.5;
        } else if ((octaves == OCTAVE_RULE && ratio > 0.4 && ratio < 0.6) || (forced && ratio < 1.0)) {
            phase = fmod(2.0 * phase, 1.0);
            old_rate *= 2.0;
        }
        phase += 40.0 * (old_rate + new_rate);
        phase -= floor(phase);
    }
    return phase;
}

/* About an octave apart the pulse train does not glide: a step whose period
 * ratio in a subframe lies within 20% of 2 (or of 1/2) takes the old train an
 * octave down (up) first. Each case steps once between two steady voiced
 * models whose pitches give each subframe the ratio named; the stored phase is
 * the rule's where it applies and the glide's elsewhere, the two predictions
 * far enough apart to tell; and advancing the frame unrendered leaves the
 * train exactly as rendering it. */
static void
test_octave_steps(void) {
    static const struct {
        double ratio; /* new period over old, per subframe */
        double from;  /* Hz */
        int octave;   /* whether the rule applies */
    } cases[] = {
        {1.70, 245.0, 1}, {0.55, 104.0, 1}, {1.55, 245.0, 0}, {2.45, 290.0, 0}, {0.62, 104.0, 0}, {0.39, 61.0, 0},
    };

    float out[160];
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i) {
        const double from = cases[i].from;
        const double to = from / (cases[i].ratio * cases[i].ratio);
        mbe_parms last, model;
        fresh_stream(&last);
        set_model(&model, from, (int)(3800.0 / from) < 56 ? (int)(3800.0 / from) : 56, 9, 16.0f);
        for (int f = 0; f < 3; ++f) {
            next_frame(out, &last, &model);
        }
        /* A stored phase where an octave step and a glide part far enough:
         * each steady frame before moves it on. */
        for (int f = 0; f < 8
                        && fabs(cycles_apart(expected_phase(pulse_phase(&last), from, to, OCTAVE_FORCED),
                                             expected_phase(pulse_phase(&last), from, to, GLIDE)))
                               < 0.05;
             ++f) {
            next_frame(out, &last, &model);
        }
        const double before = pulse_phase(&last);
        const double rule = expected_phase(before, from, to, OCTAVE_RULE);
        const double glide = expected_phase(before, from, to, GLIDE);
        const double forced = expected_phase(before, from, to, OCTAVE_FORCED);
        assert(fabs(cycles_apart(forced, glide)) >= 0.05);
        assert(fabs(cycles_apart(rule, cases[i].octave ? forced : glide)) < 1e-12);
        mbe_parms step;
        set_model(&step, to, (int)(3800.0 / to) < 56 ? (int)(3800.0 / to) : 56, 9, 16.0f);
        mbe_parms advanced = with_model(&last, &step);
        mbe_advance_subframes(&advanced, &last, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI);
        next_frame(out, &last, &step);
        const double want = cases[i].octave ? rule : glide;
        assert(fabs(cycles_apart(pulse_phase(&last), want)) < 1e-5);
        assert(stored_phase_in_range(&last));
        assert(all_finite(out, 160));
        assert(same_bits(last.noiseOverlap, advanced.noiseOverlap, 96));
        assert(same_bits(&last.PSIl[1], &advanced.PSIl[1], 56) && same_bits(&last.PHIl[1], &advanced.PHIl[1], 56));
    }
}

/*
 * The pulse phase a frame stores lies in [0, 1) as stored: one whose last
 * interval ends within float's spacing below a whole cycle is stored as the
 * start of the next (0), whatever precision the arithmetic before the store
 * kept (x87 may compare the unrounded value with 1 and then store 1.0f). The
 * case: a voiced frame at w0 0.2 that left a phase of 0.9070417284965515,
 * then one at w0 0.1 marked MBE_FRAME_MARK_TONE (its own model at mid-frame):
 * the first interval an octave down (period ratio 2), the train reaches
 * 0.9999999917 cycle at the frame's end, which rounds to 1.0f. Rendered and
 * advanced unrendered alike.
 */
static void
test_stored_phase_range(void) {
    float out[160];
    mbe_parms last, model, step;
    fresh_stream(&last);
    set_model(&model, 100.0, 15, 15, 16.0f);
    model.w0 = 0.2f;
    for (int f = 0; f < 3; ++f) {
        next_frame(out, &last, &model);
    }
    last.noiseOverlap[PHASE_SLOT] = 0.9070417284965515f;
    set_model(&step, 100.0, 31, 31, 16.0f);
    step.w0 = 0.1f;
    mbe_set_frame_mark(&step, MBE_FRAME_MARK_TONE);
    mbe_parms advanced = with_model(&last, &step);
    mbe_set_frame_mark(&advanced, MBE_FRAME_MARK_TONE);
    mbe_advance_subframes(&advanced, &last, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI);
    next_frame(out, &last, &step);
    assert(fabs(cycles_apart(pulse_phase(&last), 0.0)) < 1e-6);
    assert(stored_phase_in_range(&last));
    assert(stored_phase_in_range(&advanced));
    assert(same_bits(last.noiseOverlap, advanced.noiseOverlap, 96));
}

/* An unvoiced frame marked as carrying its pitch gives the voiced frame after
 * it a first subframe at the geometric mean of the two pitches; unmarked, the
 * voiced frame's own pitch runs from the start. */
static void
test_unvoiced_pitch_carries(void) {
    float out[160];
    mbe_parms last, voiced;
    for (int carries = 0; carries < 2; ++carries) {
        fresh_stream(&last);
        set_model(&last, 100.0, 30, 0, 4.0f);
        mbe_set_frame_mark(&last, carries ? MBE_FRAME_MARK_PITCH_CARRIES : MBE_FRAME_MARK_NONE);
        set_model(&voiced, 180.0, 20, 20, 16.0f);
        next_frame(out, &last, &voiced);
        const double mid = carries ? sqrt(100.0 * 180.0) : 180.0;
        const double want = cycles_of(mid, 80.0) + cycles_of(0.5 * (mid + 180.0), 80.0);
        assert(fabs(cycles_apart(pulse_phase(&last), want)) < 1e-4);
    }
}

static int
same_model(const struct mbe_subframe_model* a, const struct mbe_subframe_model* b) {
    return same_bits(&a->w0, &b->w0, 1) && a->L == b->L && a->any_voiced == b->any_voiced
           && memcmp(a->voiced, b->voiced, sizeof(a->voiced)) == 0 && same_bits(a->magnitude, b->magnitude, 57)
           && same_bits(a->phase, b->phase, 57);
}

/* Whether the mid-frame model between `before` and `frame`, rendered the way
 * `rendering` says, has a voiced band. */
static int
mid_is_voiced_as(const mbe_parms* before, const mbe_parms* frame, enum mbe_voiced_synthesis rendering) {
    struct mbe_subframe_model mid;
    mbe_subframe_mid_model(before, frame, 0, MBE_SYNTHESIS_CONTINUES, rendering, &mid);
    return mid.any_voiced;
}

static int
mid_is_voiced(const mbe_parms* before, const mbe_parms* frame) {
    return mid_is_voiced_as(before, frame, MBE_VOICED_SYNTHESIS_DVSI);
}

/* DVSI's D-STAR and P25 decoders hold the voicing of the frame before a frame
 * that has no voiced band and no pitch through that frame's first half in the
 * 500 Hz columns that frame covers (voiced at both their ends): the pulse
 * train runs on at the old pitch through the whole frame, and a voiced frame
 * after it continues the train rather than starting a new one. In D-STAR's
 * rendering (bands of 1 kHz, both columns of each taking its bit) a frame
 * voiced to 1884 Hz at 157 Hz, b1 1100 as the decoder would give it, covers
 * columns 0 to 2: harmonics 1 to 9 (to 1413 Hz, the 9th's column 2), not 10 to
 * 12 (1570 Hz and up, in column 3, the top of the run, or 250 Hz below it). */
static void
test_voicing_held_by_columns_without_a_pitch(void) {
    float out[160], silent[160];
    mbe_parms last, voiced, unvoiced, after;

    fresh_stream(&last);
    set_model(&voiced, 157.0, 23, 12, 16.0f); /* voiced to 1884 Hz */
    for (int f = 0; f < 3; ++f) {
        next_frame(out, &last, &voiced);
    }
    const double before = pulse_phase(&last);
    set_model(&unvoiced, 8000.0 / 32.25, 14, 0, 9.0f);
    mbe_set_frame_mark(&unvoiced, MBE_FRAME_MARK_PITCH_ABSENT);
    assert(mid_is_voiced(&last, &unvoiced));

    struct mbe_subframe_model mid;
    mbe_subframe_mid_model(&last, &unvoiced, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI, &mid);
    assert(same_bits(&mid.w0, &voiced.w0, 1));
    for (int l = 1; l <= mid.L; ++l) {
        assert(mid.voiced[l] == ((l <= 9) ? 1 : 0));
    }

    mbe_parms held = last, cut = last;
    next_frame(out, &held, &unvoiced);
    assert(fabs(cycles_apart(pulse_phase(&held), before + cycles_of(157.0, 160.0))) < 1e-4);
    /* The voiced part plays through the first half and fades out by the end. */
    double first = 0.0, tail = 0.0;
    for (int n = 0; n < 160; ++n) {
        *((n < 80) ? &first : &tail) += (double)out[n] * (double)out[n];
    }
    assert(first > 0.0 && tail > 0.0 && tail < first);
    assert(fabs((double)out[159]) < 0.05 * sqrt(first / 80.0));

    /* The same frame unmarked ends the voicing at the frame's start. */
    mbe_set_frame_mark(&unvoiced, MBE_FRAME_MARK_NONE);
    assert(!mid_is_voiced(&last, &unvoiced));
    next_frame(silent, &cut, &unvoiced);
    assert(pulse_phase(&cut) == 0.0);
    for (int n = 80; n < 160; ++n) {
        assert(silent[n] == 0.0f);
    }

    /* A voiced frame next: the held train runs on, the cut one starts anew. */
    set_model(&after, 190.0, 19, 19, 16.0f);
    const double held_phase = pulse_phase(&held);
    next_frame(out, &held, &after);
    next_frame(out, &cut, &after);
    assert(fabs(cycles_apart(pulse_phase(&held), held_phase + cycles_of(190.0, 160.0))) < 1e-4);
    assert(fabs(cycles_apart(pulse_phase(&cut), cycles_of(190.0, 160.0))) < 1e-4);
    assert(fabs(cycles_apart(pulse_phase(&held), pulse_phase(&cut))) > 0.01);

    /* P25's columns start at 505 Hz (MBE_VOICING_REACH_HZ): three voiced
     * harmonics cover column 0 at a period of 47.25 samples (the third at
     * 507.9 Hz), which holds harmonics 1 and 2, and none at 47.75 (502.6 Hz).
     * There voiced harmonics 7 to 12 above the unvoiced ones (1173 to 2010 Hz)
     * cover column 3 (from 1505 Hz, harmonic 9, to 2005 Hz, harmonic 12) and
     * hold harmonics 8 (1340 Hz, within 250 Hz below it) to 11. D-STAR's
     * rendering holds column 0 from three harmonics at either period. */
    const enum mbe_voiced_synthesis p25 = MBE_VOICED_SYNTHESIS_DVSI_IMBE;
    mbe_set_frame_mark(&unvoiced, MBE_FRAME_MARK_PITCH_ABSENT);
    set_model(&last, 8000.0 / 47.25, 21, 3, 16.0f);
    mbe_subframe_mid_model(&last, &unvoiced, 0, MBE_SYNTHESIS_CONTINUES, p25, &mid);
    for (int l = 1; l <= mid.L; ++l) {
        assert(mid.voiced[l] == ((l <= 2) ? 1 : 0));
    }
    assert(mid_is_voiced(&last, &unvoiced));
    set_model(&last, 8000.0 / 47.75, 22, 3, 16.0f);
    assert(!mid_is_voiced_as(&last, &unvoiced, p25));
    assert(mid_is_voiced(&last, &unvoiced));
    for (int l = 7; l <= 12; ++l) {
        last.Vl[l] = 1;
    }
    mbe_subframe_mid_model(&last, &unvoiced, 0, MBE_SYNTHESIS_CONTINUES, p25, &mid);
    for (int l = 1; l <= mid.L; ++l) {
        assert(mid.voiced[l] == ((l >= 8 && l <= 11) ? 1 : 0));
    }
    /* A frame with a voiced band is not such a frame, whatever its mark: its
     * mid-frame model is that of the same frame unmarked. */
    struct mbe_subframe_model plain;
    set_model(&last, 157.0, 23, 12, 16.0f);
    unvoiced.Vl[2] = 1;
    mbe_subframe_mid_model(&last, &unvoiced, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI, &mid);
    mbe_set_frame_mark(&unvoiced, MBE_FRAME_MARK_NONE);
    mbe_subframe_mid_model(&last, &unvoiced, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI, &plain);
    assert(mid.any_voiced && same_model(&mid, &plain));
}

/* The mid-frame model: pitch, harmonic count, voicing and magnitudes. */
static void
test_mid_model(void) {
    const double k = (double)MBE_UNVOICED_MAGNITUDE_FACTOR;
    mbe_parms prev, cur, enhanced;
    struct mbe_subframe_model mid;
    mbe_initMbeParms(&cur, &prev, &enhanced);

    /* Both voiced: the geometric-mean pitch with D-STAR's excess, the voicing
     * of the columns' rule (reference_mid_voicing()), magnitudes the
     * geometric mean of the two frames'. */
    set_model(&prev, 151.0, 24, 24, 10.0f);
    set_model(&cur, 181.0, 20, 10, 20.0f);
    mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI, &mid);
    const double w0 = sqrt((double)prev.w0 * (double)cur.w0);
    assert(fabs((double)mid.w0 - (double)reference_dstar_mid_pitch(prev.w0, cur.w0)) < 1e-6);
    assert(mid.L == 22 && mid.any_voiced);
    unsigned char states[57] = {0};
    reference_mid_voicing(&prev, &cur, (double)mid.w0, mid.L, MBE_VOICED_SYNTHESIS_DVSI, states);
    double magnitudes[57];
    reference_mid_magnitudes(&prev, &cur, (double)mid.w0, mid.L, states, MBE_VOICED_SYNTHESIS_DVSI, magnitudes);
    for (int l = 1; l <= mid.L; ++l) {
        const int voiced = states[l] == 1;
        assert(mid.voiced[l] == voiced);
        /* An unvoiced band's magnitude carries its factor over sqrt(w0): out
         * of each frame's before the mean, into the mid-frame model's after;
         * each frame read at the band's position among its harmonics. */
        assert(fabs((double)mid.magnitude[l] / magnitudes[l] - 1.0) < 1e-4);
    }
    /* A band voiced in both frames; one voiced before and unvoiced now that
     * its column holds (harmonic 20, 3306 Hz: column 6 changes, as column 7
     * above it does); and one that its column lets go (harmonic 22, 3637 Hz:
     * column 7, the top of the run of changing columns). */
    assert(mid.voiced[5] == 1 && mid.voiced[20] == 1 && mid.voiced[22] == 0);
    assert(fabs((double)mid.magnitude[5] / sqrt(200.0) - 1.0) < 1e-4);
    assert(fabs((double)mid.magnitude[20] / sqrt(10.0 * 20.0 * sqrt((double)cur.w0) / k) - 1.0) < 1e-4);
    assert(fabs((double)mid.magnitude[22] / (sqrt(10.0 * 20.0 * sqrt((double)cur.w0) / k) * k / sqrt(w0)) - 1.0)
           < 1e-4);

    /* A magnitude is read log-linear between harmonics: in D-STAR's rendering
     * at the band's position among the frame's harmonics (3 of 22 at 3 24 / 22
     * of the frame before's 24), in P25's at its frequency (3 w0 / w0'). */
    for (int l = 1; l <= prev.L; ++l) {
        set_amplitude(&prev, l, 10.0f * (float)l);
    }
    for (int r = 0; r < 2; ++r) {
        const enum mbe_voiced_synthesis rendering = r ? MBE_VOICED_SYNTHESIS_DVSI_IMBE : MBE_VOICED_SYNTHESIS_DVSI;
        mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, rendering, &mid);
        assert(mid.L == 22 && mid.voiced[3] == 1);
        const double position = r ? 3.0 * (double)mid.w0 / (double)prev.w0 : 3.0 * 24.0 / 22.0;
        const int below = (int)position;
        const double at =
            exp2(log2(10.0 * below) + (position - below) * (log2(10.0 * (below + 1)) - log2(10.0 * below)));
        assert(fabs((double)mid.magnitude[3] / sqrt(at * 20.0) - 1.0) < 1e-4);
    }

    /* Only one frame with a voiced band: its pitch. Neither: between them. */
    set_model(&prev, 151.0, 24, 0, 10.0f);
    mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI, &mid);
    assert(same_bits(&mid.w0, &cur.w0, 1) && mid.any_voiced);
    set_model(&prev, 151.0, 24, 24, 10.0f);
    set_model(&cur, 181.0, 20, 0, 20.0f);
    mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI, &mid);
    assert(same_bits(&mid.w0, &prev.w0, 1) && !mid.any_voiced);
    set_model(&prev, 151.0, 24, 0, 10.0f);
    mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI, &mid);
    assert(fabs((double)mid.w0 - w0) < 1e-6 && !mid.any_voiced);
    assert(fabs((double)mid.magnitude[5] / sqrt(200.0) - 1.0) < 1e-4);

    /* A late onset has no voiced band at mid-frame; its bands are noise. */
    set_model(&cur, 181.0, 20, 20, 20.0f);
    mbe_subframe_mid_model(&prev, &cur, 1, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI, &mid);
    assert(!mid.any_voiced && mid.voiced[1] == 0 && mid.magnitude[1] > 0.0f);

    /* A band silent in either frame is silent at mid-frame. */
    prev.Ml[4] = 0.0f;
    prev.Ml[5] = 0.0f;
    mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI, &mid);
    int silent = 0;
    for (int l = 1; l <= mid.L; ++l) {
        silent += mid.magnitude[l] == 0.0f;
    }
    assert(silent >= 1 && silent <= 2);

    /* A frame's own model. */
    struct mbe_subframe_model own;
    cur.Vl[3] = 0;
    cur.Vl[4] = 7; /* neither voiced nor unvoiced: renders nothing */
    mbe_subframe_own_model(&cur, &own);
    assert(same_bits(&own.w0, &cur.w0, 1) && own.L == 20 && own.any_voiced);
    assert(own.voiced[2] == 1 && own.voiced[3] == 0 && own.voiced[4] > 1 && own.magnitude[2] == 20.0f);
}

/* The phase of the component at `hz` in the last 256 samples of ten frames,
 * against the frame's end, as test_steady_model_is_its_harmonics() reads it. */
static double
end_phase(const float* frames, double hz) {
    return component_phase(&frames[1344], 256, hz, 256);
}

static double
phase_apart(double a, double b) {
    return fabs(atan2(sin(a - b), cos(a - b)));
}

/*
 * A voiced harmonic's phase comes from the frame's decoded log2 amplitudes
 * (log2Ml), not from the amplitudes it renders (Ml), as DVSI's decoders
 * regenerate it: two steady streams with the same log2Ml, one rendered with a
 * high-band shelf (as enhancement adds one), play every harmonic at the same
 * phase and at their own amplitudes; two with the same Ml and differently
 * shaped log2Ml play the same amplitudes at other phases.
 */
static void
test_phases_follow_decoded_amplitudes(void) {
    static float out[3][10 * 160];
    mbe_parms model[3], last[3];
    struct mbe_subframe_model own[3];

    for (int k = 0; k < 3; ++k) {
        set_model(&model[k], 187.5, 18, 18, 0.0f);
        for (int l = 1; l <= 18; ++l) {
            set_amplitude(&model[k], l, (float)(12.0 * exp2(0.9 * sin(0.8 * l))));
        }
    }
    for (int l = 10; l <= 18; ++l) {
        model[1].Ml[l] *= 2.5f;
    }
    for (int l = 1; l <= 18; ++l) {
        model[2].log2Ml[l] = (float)(log2(12.0) + (0.9 * cos(1.3 * l)));
    }
    for (int k = 0; k < 3; ++k) {
        mbe_subframe_own_model(&model[k], &own[k]);
        fresh_stream(&last[k]);
        for (int f = 0; f < 10; ++f) {
            next_frame(out[k] + ((size_t)f * 160u), &last[k], &model[k]);
        }
    }
    assert(same_bits(own[0].phase, own[1].phase, 57) && !same_bits(own[0].magnitude, own[1].magnitude, 57));
    assert(same_bits(own[0].magnitude, own[2].magnitude, 57) && !same_bits(own[0].phase, own[2].phase, 57));
    assert(same_bits(last[0].PHIl, last[1].PHIl, 57));

    /* D-STAR's filter; the corner stays under 187.5 Hz, so no harmonic is cut. */
    const struct reference_band band = reference_band_of(MBE_VOICED_SYNTHESIS_DVSI);
    double moved = 0.0;
    for (int l = 1; l <= 18; ++l) {
        const double hz = 187.5 * l;
        for (int k = 0; k < 3; ++k) {
            assert(last[k].noiseOverlap[MBE_LOW_CUT_TRACK_SLOT] < 187.0f);
            const double want = 2.0 * (double)model[k].Ml[l] * reference_band_gain(&band, hz);
            assert(fabs(component_amplitude(out[k] + 320, 1280, hz) / want - 1.0) < 2e-3);
            const double stored = (double)last[k].PHIl[l] + reference_band_phase(&band, hz);
            assert(phase_apart(end_phase(out[k], hz), stored) < 0.02);
        }
        assert(phase_apart(end_phase(out[0], hz), end_phase(out[1], hz)) < 0.02);
        moved = running_max(moved, phase_apart(end_phase(out[0], hz), end_phase(out[2], hz)));
    }
    assert(moved > 0.3);
}

/* The mid-frame model's phases between frames of different pitch and harmonic
 * count: regenerated from the mean of the two frames' log2Ml, each read where
 * the rendering reads it (reference_mid_position(): in D-STAR's and rate 33's
 * at the band's position among the frame's harmonics, in P25's and ProVoice's
 * at its frequency; linear between the frame's harmonics around it, the end
 * harmonic's beyond either end), whatever amplitudes the frames render. */
static void
test_mid_model_phases(void) {
    mbe_parms prev, cur, enhanced;
    struct mbe_subframe_model mid, shelved;
    double want[57];

    mbe_initMbeParms(&cur, &prev, &enhanced);
    set_model(&prev, 150.0, 24, 24, 0.0f);
    set_model(&cur, 180.0, 20, 10, 0.0f);
    for (int l = 1; l <= 24; ++l) {
        set_amplitude(&prev, l, (float)(10.0 * exp2(sin(0.5 * l))));
    }
    for (int l = 1; l <= 20; ++l) {
        set_amplitude(&cur, l, (float)(20.0 * exp2(0.7 * cos(0.9 * l))));
    }
    for (int r = 0; r < 4; ++r) {
        static const enum mbe_voiced_synthesis renderings[4] = {
            MBE_VOICED_SYNTHESIS_DVSI, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450, MBE_VOICED_SYNTHESIS_DVSI_IMBE,
            MBE_VOICED_SYNTHESIS_DVSI_PROVOICE};

        mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, renderings[r], &mid);
        assert(mid.L == 22 && fabs((double)mid.w0 - sqrt((double)prev.w0 * (double)cur.w0)) < 2.0e-3 * (double)mid.w0);
        reference_mid_phases(&prev, &cur, (double)mid.w0, mid.L, renderings[r], want);
        for (int l = 1; l <= 56; ++l) {
            assert(fabs((double)mid.phase[l] - want[l]) < 1e-4);
        }
    }
    mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI, &mid);
    /* Harmonic 1 lies below the current frame's first and harmonic 22 above
     * its last: its end harmonics' values hold there. */
    assert(mid.w0 < cur.w0 && 22.0f * mid.w0 > 20.0f * cur.w0);

    /* A shelf on what both frames render moves the magnitudes, not the phases. */
    for (int l = 12; l <= 24; ++l) {
        prev.Ml[l] *= 3.0f;
        cur.Ml[l] *= 3.0f;
    }
    mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI, &shelved);
    assert(same_bits(mid.phase, shelved.phase, 57) && !same_bits(mid.magnitude, shelved.magnitude, 57));
}

/* ---- the mid-frame model's reading by position (D-STAR's and rate 33's renderings) ---- */

/* A frame's value at a float position among its L harmonics, in the
 * library's arithmetic (mbe_subframe.c, log2_magnitude_by_position() and
 * log2_magnitude_at()): the harmonic below on the position's bit pattern
 * (1.0f up to, not including, (float)L), the fraction in double; the first
 * harmonic's under 1 and the last's from L on. */
static double
library_value_at(const double v[57], int L, float position) {
    const float last = (float)L, one = 1.0f;
    uint32_t bits, last_bits, one_bits;
    memcpy(&bits, &position, sizeof(bits));
    memcpy(&last_bits, &last, sizeof(last_bits));
    memcpy(&one_bits, &one, sizeof(one_bits));
    if (bits >= one_bits && bits < last_bits) {
        const int below = (int)position;
        return v[below] + (((double)position - (double)below) * (v[below + 1] - v[below]));
    }
    return (bits >= last_bits && bits <= UINT32_C(0x7F800000)) ? v[L] : v[1];
}

/* The position the AMBE renderings read a frame of L harmonics at for the
 * mid-frame model's harmonic l of mid_L: l L / mid_L, the quotient of two
 * whole numbers rounded to float once (volatile: also under x87). */
static float
position_among(int l, int L, int mid_L) {
    volatile float position = (float)(l * L) / (float)mid_L;
    return position;
}

/* The position P25's and ProVoice's renderings read it at: the harmonic's
 * frequency w = l w0_mid in float over the frame's w0, each rounded to float. */
static float
position_by_frequency(float mid_w0, int l, float w0) {
    volatile float w = mid_w0 * (float)l;
    volatile float position = w / w0;
    return position;
}

/* The mid-frame model's magnitudes and phases as the library forms them for
 * a model of pitch model->w0, model->L harmonics and band states
 * model->voiced, reading each frame at `positions[f][l]` (f 0 the frame
 * before) with library_value_at(), or, where `positions` is NULL, at the
 * position l L_frame / L_mid decided in integers (reference_value_by_position(),
 * the arithmetic log2_magnitude_by_position() states): the common log2 magnitudes (log2 Ml, an unvoiced band's factor
 * 0.2046 / sqrt(w0) taken out, -1000 for a band with no positive normal
 * amplitude) and the phase sources (the rendering's phase inputs,
 * reference_phase_input(): log2Ml as stored, finite and small here, in P25's
 * rendering an unvoiced band's with the unvoiced factor taken out),
 * each frame's read so, meaned in double; a magnitude
 * exp2(mean plus the factor at the model's pitch for an unvoiced band) rounded
 * to float, none under a mean of -200; the phases the library's kernel
 * (mbe_regenerate_phases_log2(), named: this test states the reading, not the
 * kernel) of the mean phase sources rounded to float. */
static void
library_mid_amplitudes(const mbe_parms* frames[2], float positions[2][57], const struct mbe_subframe_model* model,
                       enum mbe_voiced_synthesis rendering, float magnitude[57], float phase[57]) {
    double common[2][57], source[2][57];
    float envelope[57] = {0.0f};
    for (int f = 0; f < 2; ++f) {
        for (int l = 0; l < 57; ++l) {
            common[f][l] = -1000.0; /* every entry set, a band past L included */
            source[f][l] = 0.0;
        }
    }
    for (int f = 0; f < 2; ++f) {
        const mbe_parms* mp = frames[f];
        const double unvoiced = log2((double)MBE_UNVOICED_MAGNITUDE_FACTOR / sqrt((double)mp->w0));
        for (int l = 1; l <= mp->L; ++l) {
            common[f][l] = positive_normal_bits(mp->Ml[l])
                               ? log2((double)mp->Ml[l]) - ((mp->Vl[l] == 0) ? unvoiced : 0.0)
                               : -1000.0;
            source[f][l] = reference_phase_input(mp, l, rendering);
        }
    }
    const double unvoiced = log2((double)MBE_UNVOICED_MAGNITUDE_FACTOR / sqrt((double)model->w0));
    memset(magnitude, 0, 57 * sizeof(float));
    for (int l = 1; l <= model->L; ++l) {
        double read[2], read_source[2];
        for (int f = 0; f < 2; ++f) {
            if (positions == NULL) {
                read[f] = reference_value_by_position(common[f], frames[f]->L, l, model->L);
                read_source[f] = reference_value_by_position(source[f], frames[f]->L, l, model->L);
            } else {
                read[f] = library_value_at(common[f], frames[f]->L, positions[f][l]);
                read_source[f] = library_value_at(source[f], frames[f]->L, positions[f][l]);
            }
        }
        const double mean = 0.5 * (read[0] + read[1]);
        /* The floor is tested on the mean before an unvoiced band's factor is
         * added: the library's order, which a mean just under the floor with a
         * large factor tells apart (test_mid_floor_before_factor()). */
        if (mean > -200.0) {
            magnitude[l] = (float)exp2(mean + ((model->voiced[l] == 0) ? unvoiced : 0.0));
        }
        envelope[l] = (float)(0.5 * (read_source[0] + read_source[1]));
    }
    mbe_regenerate_phases_log2(envelope, model->L, phase);
}

/* Whether a model's magnitudes and phases are these: bit for bit where the
 * build lets this test form them as the library does (MID_PITCH_INEXACT 0),
 * else the magnitudes within 1e-6 of themselves and the phases within 1e-5
 * rad (fast-math, contraction, x87 excess precision). */
static int
mid_amplitudes_are(const struct mbe_subframe_model* model, const float magnitude[57], const float phase[57],
                   int inexact) {
    if (!all_finite(&magnitude[1], model->L) || !all_finite(&phase[1], model->L)
        || !all_finite(&model->magnitude[1], model->L) || !all_finite(&model->phase[1], model->L)) {
        return 0; /* matching infinities or NaNs are no reading */
    }
    if (same_bits(&model->magnitude[1], &magnitude[1], model->L) && same_bits(&model->phase[1], &phase[1], model->L)) {
        return 1;
    }
    if (!inexact) {
        return 0;
    }
    for (int l = 1; l <= model->L; ++l) {
        /* Written so that an infinity or a NaN on either side fails. */
        if (!(fabs((double)model->magnitude[l] - (double)magnitude[l]) <= 1.0e-6 * fabs((double)magnitude[l]))
            || !(fabs((double)model->phase[l] - (double)phase[l]) <= 1.0e-5) || !all_finite(&magnitude[l], 1)) {
            return 0;
        }
    }
    return 1;
}

/* What test_mid_model_reads_by_position() saw, so that it can say its cases
 * were reached. */
struct position_cases {
    int mid_is_prev, mid_is_cur, mid_between, equal_counts, counts_one_apart, counts_far_apart;
    int under_one, past_last, same_float, other_float, voiced_apart;
};

static void
note_position_cases(const mbe_parms* prev, const mbe_parms* cur, const struct mbe_subframe_model* model,
                    float by_position[2][57], float by_frequency[2][57], struct position_cases* seen) {
    const int apart = abs(prev->L - cur->L);
    seen->mid_is_prev += model->L == prev->L && model->L != cur->L;
    seen->mid_is_cur += model->L == cur->L && model->L != prev->L;
    seen->mid_between += model->L != cur->L && model->L != prev->L;
    seen->equal_counts += apart == 0;
    seen->counts_one_apart += apart == 1;
    seen->counts_far_apart += apart > 1;
    for (int l = 1; l <= model->L; ++l) {
        for (int f = 0; f < 2; ++f) {
            const mbe_parms* mp = f ? cur : prev;
            seen->under_one += by_position[f][l] < 1.0f;
            seen->past_last += by_position[f][l] >= (float)mp->L;
            seen->same_float += same_bits(&by_position[f][l], &by_frequency[f][l], 1);
            seen->other_float += !same_bits(&by_position[f][l], &by_frequency[f][l], 1);
        }
        seen->voiced_apart += (l <= prev->L && l <= cur->L) && prev->Vl[l] != cur->Vl[l];
    }
}

/* A model of L harmonics at hz, the first `voiced` voiced, its rendered
 * amplitudes (Ml) and decoded ones (log2Ml) shaped differently, so that a
 * reading of the one in place of the other shows. */
static void
shaped_model(mbe_parms* mp, double hz, int L, int voiced, double seed) {
    blank_model(mp, hz, L, voiced, 1.0f);
    for (int l = 1; l <= L; ++l) {
        mp->Ml[l] = (float)(12.0 * exp2(0.9 * sin((0.7 * l) + seed)));
        mp->log2Ml[l] = (float)(3.0 + (1.1 * cos((0.45 * l) + seed)));
    }
}

/*
 * Rule 1 of the AMBE mid-frame change set (docs/dvsi-parity.md, "Synthesis in
 * subframes"): D-STAR's and rate 33's renderings read each frame's magnitudes
 * and phase sources for the mid-frame model's harmonic l of L_mid at the
 * position l L_frame / L_mid among the frame's harmonics, P25's and ProVoice's
 * at the harmonic's frequency. Over pairs of frames with equal harmonic
 * counts, counts one and several apart, the mid-frame count equal to either
 * frame's and between them, bands the two frames voice differently, positions
 * under 1 and at or past a frame's last harmonic: each rendering's magnitudes
 * and phases against this test's reading in the library's arithmetic
 * (library_mid_amplitudes()), and, where the two readings' positions are the
 * same float for both frames, D-STAR's equal to the reading by frequency. In
 * exact builds bit for bit, else to the tolerances of mid_amplitudes_are().
 * A mutation that reads by position in only the magnitudes or only the phases,
 * that reads so in P25's or ProVoice's rendering, inverts L_frame / L_mid,
 * divides by this frame's count in place of L_mid, or reads both frames at the
 * same index fails here.
 */
static void
test_mid_model_reads_by_position(int inexact) {
    static const struct {
        double hz[2];
        int L[2], voiced[2];
    } pairs[] = {
        {{200.0, 200.0}, {18, 18}, {18, 9}},  {{200.0, 196.0}, {18, 18}, {18, 18}},
        {{200.0, 190.0}, {18, 19}, {18, 10}}, {{190.0, 200.0}, {19, 18}, {19, 19}},
        {{150.0, 180.0}, {24, 20}, {24, 10}}, {{180.0, 150.0}, {20, 24}, {12, 24}},
        {{100.0, 160.0}, {37, 23}, {37, 23}}, {{230.0, 120.0}, {16, 30}, {16, 30}},
        {{120.0, 230.0}, {30, 16}, {20, 16}}, {{70.0, 66.0}, {52, 56}, {52, 40}},
        {{66.0, 70.0}, {56, 52}, {56, 52}},   {{300.0, 250.0}, {12, 14}, {12, 14}},
    };

    static const enum mbe_voiced_synthesis renderings[4] = {
        MBE_VOICED_SYNTHESIS_DVSI, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450, MBE_VOICED_SYNTHESIS_DVSI_IMBE,
        MBE_VOICED_SYNTHESIS_DVSI_PROVOICE};
    struct position_cases seen;
    memset(&seen, 0, sizeof(seen));
    int compared_by_frequency = 0;
    for (size_t i = 0; i < sizeof(pairs) / sizeof(pairs[0]); ++i) {
        mbe_parms prev, cur;
        shaped_model(&prev, pairs[i].hz[0], pairs[i].L[0], pairs[i].voiced[0], 0.3 * (double)i);
        shaped_model(&cur, pairs[i].hz[1], pairs[i].L[1], pairs[i].voiced[1], 1.0 + (0.5 * (double)i));
        const mbe_parms* frames[2] = {&prev, &cur};
        for (int r = 0; r < 4; ++r) {
            struct mbe_subframe_model model;
            mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, renderings[r], &model);
            assert(model.L >= 1 && model.L <= 56 && positive_normal_bits(model.w0));
            float by_position[2][57] = {{0.0f}}, by_frequency[2][57] = {{0.0f}};
            for (int l = 1; l <= model.L; ++l) {
                for (int f = 0; f < 2; ++f) {
                    by_position[f][l] = position_among(l, frames[f]->L, model.L);
                    by_frequency[f][l] = position_by_frequency(model.w0, l, frames[f]->w0);
                }
            }
            const int imbe = reference_imbe(renderings[r]);
            float magnitude[57], phase[57];
            library_mid_amplitudes(frames, imbe ? by_frequency : NULL, &model, renderings[r], magnitude, phase);
            assert(mid_amplitudes_are(&model, magnitude, phase, inexact));
            if (renderings[r] != MBE_VOICED_SYNTHESIS_DVSI) {
                continue;
            }
            note_position_cases(&prev, &cur, &model, by_position, by_frequency, &seen);
            /* Where both frames' positions are whole numbers that the reading
             * by frequency also lands on, both readings take those harmonics'
             * own values: the same magnitude. */
            float other[57], other_phase[57];
            library_mid_amplitudes(frames, by_frequency, &model, renderings[r], other, other_phase);
            for (int l = 1; l <= model.L; ++l) {
                if (((l * prev.L) % model.L) == 0 && ((l * cur.L) % model.L) == 0
                    && same_bits(&by_position[0][l], &by_frequency[0][l], 1)
                    && same_bits(&by_position[1][l], &by_frequency[1][l], 1)) {
                    compared_by_frequency++;
                    assert(same_bits(&model.magnitude[l], &other[l], 1)
                           || (inexact && fabs((double)model.magnitude[l] / (double)other[l] - 1.0) < 1.0e-6));
                }
            }
        }
    }
    assert(seen.mid_is_prev > 0 && seen.mid_is_cur > 0 && seen.mid_between > 0 && seen.equal_counts > 0);
    assert(seen.counts_one_apart > 0 && seen.counts_far_apart > 0 && seen.voiced_apart > 0);
    assert(seen.under_one > 0 && seen.past_last > 0 && seen.same_float > 0 && seen.other_float > 0);
    assert(compared_by_frequency > 0);
    (void)compared_by_frequency;
}

/* Whether a frame's models, its output and the phases it leaves are finite. */
static int
frame_is_finite(const float* out, const mbe_parms* cur, const mbe_parms* prev) {
    struct mbe_subframe_model model;
    mbe_subframe_own_model(cur, &model);
    int finite = all_finite(&model.phase[1], 56);
    mbe_subframe_mid_model(prev, cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI, &model);
    finite &= all_finite(&model.phase[1], 56);
    return finite && all_finite(out, 160) && all_finite(&cur->PSIl[1], 56) && all_finite(&cur->PHIl[1], 56)
           && all_finite(cur->noiseOverlap, 96) && all_finite(cur->previousUw, 256);
}

/*
 * log2Ml is a caller's state too: values no decoder produces (not numbers,
 * infinities, finite values far past any codec's) in either frame or both
 * render finite samples, models and phases, from silence or not, and leave a
 * state the next frame plays from; a value that is not a number counts as the
 * kernel's floor. Through the P25 data path too.
 */
static void
test_untrusted_log2_amplitudes(void) {
    static const uint32_t bits[] = {
        0x7FC00000u, 0xFFC00000u,           0x7F800000u, 0xFF800000u, 0x7F7FFFFFu, 0xFF7FFFFFu, 0x7149F2CAu /* 1e30 */,
        0xF149F2CAu, 0x49742400u /* 1e6 */, 0xC9742400u, 0x00000001u};
    mbe_fft_plan* plan = mbe_fft_plan_alloc();
    assert(plan != NULL);
    mbe_parms good;
    set_model(&good, 200.0, 18, 12, 16.0f);

    for (size_t i = 0; i < sizeof(bits) / sizeof(bits[0]); ++i) {
        mbe_parms bad = good;
        for (int l = 1; l <= 56; l += (i & 1u) ? 1 : 2) {
            memcpy(&bad.log2Ml[l], &bits[i], sizeof(bad.log2Ml[l]));
        }
        for (int which = 0; which < 3; ++which) {
            for (int from_silence = 0; from_silence < 2; ++from_silence) {
                mbe_parms last, cur;
                float out[160];
                fresh_stream(&last);
                next_frame(out, &last, &good);
                if (which != 1) {
                    memcpy(last.log2Ml, bad.log2Ml, sizeof(last.log2Ml));
                }
                cur = last;
                copy_amplitudes(&cur, (which != 0) ? &bad : &good);
                memset(out, 0, sizeof(out));
                mbe_synthesize_subframes(out, &cur, &last, plan, 1.0f,
                                         from_silence ? MBE_SYNTHESIS_FROM_SILENCE : MBE_SYNTHESIS_CONTINUES,
                                         MBE_VOICED_SYNTHESIS_DVSI);
                assert(frame_is_finite(out, &cur, &last));
                last = cur;
                cur = last;
                copy_amplitudes(&cur, &good);
                memset(out, 0, sizeof(out));
                mbe_synthesize_subframes(out, &cur, &last, plan, 1.0f, MBE_SYNTHESIS_CONTINUES,
                                         MBE_VOICED_SYNTHESIS_DVSI);
                assert(frame_is_finite(out, &cur, &last));
            }
        }

        /* The last synthesized frame of a P25 stream, as a caller's state can hold it. */
        mbe_parms cur, prev, enhanced;
        char imbe_d[88];
        float out[160];
        mbe_initMbeParms(&cur, &prev, &enhanced);
        memset(imbe_d, 1, sizeof(imbe_d));
        set_imbe_b0(imbe_d, 100);
        memcpy(enhanced.log2Ml, bad.log2Ml, sizeof(enhanced.log2Ml));
        for (int f = 0; f < 2; ++f) {
            const int rc = mbe_processImbe4400Dataf(out, NULL, imbe_d, &cur, &prev, &enhanced);
            assert(rc >= 0);
            (void)rc;
            assert(all_finite(out, 160));
        }
    }
    mbe_fft_plan_free(plan);

    /* Not a number: the floor, as a value below it is. */
    static const uint32_t nan_bits = 0x7FC00000u;
    struct mbe_subframe_model a, b, c;
    mbe_parms nan_state = good, floor_state = good, below = good;
    memcpy(&nan_state.log2Ml[5], &nan_bits, sizeof(nan_bits));
    floor_state.log2Ml[5] = MBE_PHASE_LOG2_FLOOR;
    below.log2Ml[5] = -40.0f;
    mbe_subframe_own_model(&nan_state, &a);
    mbe_subframe_own_model(&floor_state, &b);
    mbe_subframe_own_model(&below, &c);
    assert(same_bits(a.phase, b.phase, 57) && same_bits(b.phase, c.phase, 57));
}

/* A frame marked MBE_FRAME_MARK_PREVIOUS_HELD (a rate-33 silence frame, as
 * DVSI's decoder plays it) has the previous frame's own model at mid-frame,
 * whatever the voicing of either frame and whatever the late-onset flag; the
 * marks P25 and D-STAR set keep their rules. The pulse train runs on through
 * such a frame at the held pitch, and rendering and advancing it leave the
 * pulse train in the same place (not the unvoiced overlap: a rendered frame
 * leaves its own subframe's second half in previousUw, an advanced one none;
 * here, with no transform plan, the voiced part alone). */
static void
test_previous_model_held(void) {
    static const int voiced_before[3] = {24, 3, 0};
    float out[160];
    mbe_parms prev, cur, enhanced;
    struct mbe_subframe_model mid, own;
    mbe_initMbeParms(&cur, &prev, &enhanced);

    for (int k = 0; k < 3; ++k) {
        set_model(&prev, 150.0, 24, voiced_before[k], 10.0f);
        for (int l = 1; l <= 24; ++l) {
            set_amplitude(&prev, l, 4.0f + (float)l);
        }
        mbe_subframe_own_model(&prev, &own);
        for (int cur_voiced = 0; cur_voiced <= 15; cur_voiced += 15) {
            set_model(&cur, 250.0, 15, cur_voiced, 1.6f);
            mbe_set_frame_mark(&cur, MBE_FRAME_MARK_PREVIOUS_HELD);
            for (int late = 0; late < 2; ++late) {
                mbe_subframe_mid_model(&prev, &cur, late, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI, &mid);
                assert(same_model(&mid, &own));
            }
        }
        /* The same frame marked as P25's and D-STAR's decoders mark one with
         * no voiced band and no pitch meets the two frames' magnitudes. */
        set_model(&cur, 250.0, 15, 0, 1.6f);
        mbe_set_frame_mark(&cur, MBE_FRAME_MARK_PITCH_ABSENT);
        mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI, &mid);
        assert(!same_model(&mid, &own));
    }

    /* After three voiced frames: one held frame runs the train on at 157 Hz. */
    mbe_parms last, voiced, held;
    fresh_stream(&last);
    set_model(&voiced, 157.0, 23, 12, 16.0f);
    for (int f = 0; f < 3; ++f) {
        next_frame(out, &last, &voiced);
    }
    const double before = pulse_phase(&last);
    set_model(&held, 250.0, 15, 0, 1.6f);
    mbe_set_frame_mark(&held, MBE_FRAME_MARK_PREVIOUS_HELD);

    mbe_parms rendered = last, advanced = last;
    rendered.w0 = advanced.w0 = held.w0;
    rendered.L = advanced.L = held.L;
    memcpy(rendered.Vl, held.Vl, sizeof(held.Vl));
    memcpy(advanced.Vl, held.Vl, sizeof(held.Vl));
    copy_amplitudes(&rendered, &held);
    copy_amplitudes(&advanced, &held);
    mbe_set_frame_mark(&rendered, MBE_FRAME_MARK_PREVIOUS_HELD);
    mbe_set_frame_mark(&advanced, MBE_FRAME_MARK_PREVIOUS_HELD);
    memset(out, 0, sizeof(out));
    mbe_synthesize_subframes(out, &rendered, &last, NULL, 1.0f, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI);
    mbe_advance_subframes(&advanced, &last, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI);
    assert(same_bits(rendered.PSIl, advanced.PSIl, 57));
    assert(same_bits(rendered.PHIl, advanced.PHIl, 57));
    assert(same_bits(rendered.noiseOverlap, advanced.noiseOverlap, 96));
    assert(fabs(cycles_apart(pulse_phase(&rendered), before + cycles_of(157.0, 160.0))) < 1e-4);
    assert(rendered.noiseOverlap[0] >= 1.0f);

    /* A voiced frame next continues that train. */
    mbe_parms after;
    set_model(&after, 190.0, 19, 19, 16.0f);
    const double held_phase = pulse_phase(&rendered);
    next_frame(out, &rendered, &after);
    assert(fabs(cycles_apart(pulse_phase(&rendered), held_phase + cycles_of(190.0, 160.0))) < 1e-4);
}

/* Between two models a subframe crossfades linearly. A model with the voicing
 * and pitch of its neighbour but no amplitude keeps the pulse train and makes
 * the mid-frame model silent too (a band silent in either frame is), so the
 * steady frame fades in over its second subframe alone, and out over the first. */
static void
test_subframes_crossfade_linearly(void) {
    float flat[160], in[160], out[160];
    mbe_parms last, model, silent;
    fresh_stream(&last);
    set_model(&model, 187.5, 18, 18, 16.0f);
    for (int f = 0; f < 3; ++f) {
        next_frame(flat, &last, &model);
    }
    mbe_parms from_silence = last, to_silence = last;
    memset(from_silence.Ml, 0, sizeof(from_silence.Ml));
    silent = model;
    memset(silent.Ml, 0, sizeof(silent.Ml));
    next_frame(flat, &last, &model);
    next_frame(in, &from_silence, &model);
    next_frame(out, &to_silence, &silent);
    double peak = 0.0;
    for (int n = 0; n < 160; ++n) {
        peak = running_max(peak, fabs((double)flat[n]));
    }
    assert(peak > 1.0);
    for (int n = 0; n < 160; ++n) {
        const double rising = (n < 80) ? 0.0 : (double)(n - 80) / 80.0;
        const double falling = (n < 80) ? 1.0 - ((double)n / 80.0) : 0.0;
        assert(fabs((double)in[n] - rising * (double)flat[n]) < 1e-4 * peak);
        assert(fabs((double)out[n] - falling * (double)flat[n]) < 1e-4 * peak);
    }
    /* The train ran on through both. */
    assert(same_bits(from_silence.noiseOverlap, last.noiseOverlap, 96));
    assert(same_bits(to_silence.noiseOverlap, last.noiseOverlap, 96));
}

/* A frame the core mutes moves the pulse train and the noise generator on
 * exactly as a rendered frame does, in each rendering, and leaves no unvoiced
 * overlap for the next, where a rendered frame with unvoiced bands leaves its
 * own subframe's second half (so the two states are not the same): with no
 * transform plan (the voiced part alone) and with one. The pitch steps
 * between two voiced frames, so that the rate-33 mid-frame pitch differs from
 * the others'. */
static void
test_muted_frame_advances(enum mbe_voiced_synthesis rendering) {
    float out[160];
    mbe_parms last, model;
    fresh_stream(&last);
    set_model(&model, 210.0, 17, 9, 16.0f);
    next_frame(out, &last, &model);
    set_model(&model, 190.0, 19, 11, 12.0f);

    mbe_parms rendered = last, advanced = last;
    rendered.w0 = advanced.w0 = model.w0;
    rendered.L = advanced.L = model.L;
    memcpy(rendered.Vl, model.Vl, sizeof(model.Vl));
    memcpy(advanced.Vl, model.Vl, sizeof(model.Vl));
    copy_amplitudes(&rendered, &model);
    copy_amplitudes(&advanced, &model);
    memset(out, 0, sizeof(out));
    mbe_synthesize_subframes(out, &rendered, &last, NULL, 1.0f, MBE_SYNTHESIS_CONTINUES, rendering);
    mbe_advance_subframes(&advanced, &last, MBE_SYNTHESIS_CONTINUES, rendering);
    assert(same_bits(rendered.PSIl, advanced.PSIl, 57));
    assert(same_bits(rendered.PHIl, advanced.PHIl, 57));
    assert(same_bits(rendered.noiseOverlap, advanced.noiseOverlap, 96));
    assert(same_bits(&rendered.noiseSeed, &advanced.noiseSeed, 1));
    for (int n = 0; n < 256; ++n) {
        assert(advanced.previousUw[n] == 0.0f);
    }
    mbe_fft_plan* plan = mbe_fft_plan_alloc();
    assert(plan != NULL);
    mbe_parms whole = with_model(&last, &model);
    memset(out, 0, sizeof(out));
    mbe_synthesize_subframes(out, &whole, &last, plan, 1.0f, MBE_SYNTHESIS_CONTINUES, rendering);
    mbe_fft_plan_free(plan);
    assert(same_bits(whole.PSIl, advanced.PSIl, 57) && same_bits(whole.PHIl, advanced.PHIl, 57));
    assert(same_bits(whole.noiseOverlap, advanced.noiseOverlap, 96));
    assert(same_bits(&whole.noiseSeed, &advanced.noiseSeed, 1));
    const float no_overlap[256] = {0.0f};
    assert(same_bits(whole.previousUw, no_overlap, MBE_UNVOICED_TAIL_OFFSET));
    assert(
        !same_bits(&whole.previousUw[MBE_UNVOICED_TAIL_OFFSET], &no_overlap[MBE_UNVOICED_TAIL_OFFSET], MBE_SUBFRAME));

    /* Through the core: a frame muted by the error rate leaves the pulse train
     * and the noise generator where a rendered frame leaves them, so the frame
     * after both plays the same voiced part. */
    mbe_parms muted = last, enh_a = last, enh_b = last;
    muted.w0 = model.w0;
    muted.L = model.L;
    memcpy(muted.Vl, model.Vl, sizeof(model.Vl));
    copy_amplitudes(&muted, &model);
    mbe_parms heard = muted;
    muted.errorRate = 1.0f;
    muted.mutingThreshold = 0.0875f;
    heard.errorRate = 0.0f;
    mbe_synthesizeSpeechWithPreEnhRm0f(out, &muted, &enh_a, 0.0f, MBE_MUTE_NOISE_SPEC, rendering,
                                       MBE_AMPLITUDE_LIMIT_NONE);
    mbe_synthesizeSpeechWithPreEnhRm0f(out, &heard, &enh_b, 0.0f, MBE_MUTE_NOISE_SPEC, rendering,
                                       MBE_AMPLITUDE_LIMIT_NONE);
    assert(same_bits(muted.noiseOverlap, heard.noiseOverlap, 96));
    assert(same_bits(muted.PSIl, heard.PSIl, 57));
    assert(same_bits(&muted.noiseSeed, &heard.noiseSeed, 1));
    /* The pulses the pitch step leaves: the mid-frame pitch of each rendering
     * (rate 33's floored parabola, P25's floored parabola with its excess,
     * D-STAR's geometric mean with its excess) moves them apart by 80 samples
     * at the difference of the two. */
    mbe_parms other = last;
    other.w0 = model.w0;
    other.L = model.L;
    memcpy(other.Vl, model.Vl, sizeof(model.Vl));
    copy_amplitudes(&other, &model);
    const enum mbe_voiced_synthesis others = (rendering == MBE_VOICED_SYNTHESIS_DVSI_AMBE2450)
                                                 ? MBE_VOICED_SYNTHESIS_DVSI
                                                 : MBE_VOICED_SYNTHESIS_DVSI_AMBE2450;
    mbe_advance_subframes(&other, &last, MBE_SYNTHESIS_CONTINUES, others);
    const double mine = (double)reference_voiced_mid_pitch(rendering, last.w0, model.w0);
    const double theirs = (double)reference_voiced_mid_pitch(others, last.w0, model.w0);
    const double offset = 80.0 * (mine - theirs) / (2.0 * M_PI);
    assert(fabs(cycles_apart(pulse_phase(&advanced), pulse_phase(&other) + offset)) < 1e-6);
}

/* Advancing a frame unrendered leaves the pulse train, the phases and the
 * noise generator exactly where rendering it does, through the frame marks
 * that shape the mid-frame model: onsets read in columns, before and inside a
 * voiced run, late onsets after unvoiced and voiced frames, and the mid-frame
 * columns of rate 33's rows 13 and 17. */
static void
test_advance_follows_the_marks(enum mbe_voiced_synthesis rendering) {
    static const struct {
        double hz;
        int L, voiced;
        enum mbe_frame_mark mark;
    } frames[] = {
        {90.0, 38, 0, MBE_FRAME_MARK_NONE},
        {127.5, 28, 23, MBE_FRAME_MARK_ONSET_COLUMNS},
        {127.5, 28, 23, MBE_FRAME_MARK_ONSET_COLUMNS},
        {90.0, 38, 0, MBE_FRAME_MARK_NONE},
        {160.0, 25, 3, MBE_FRAME_MARK_ONSET_COLUMNS},
        {160.0, 25, 9, MBE_FRAME_MARK_ONSET_COLUMNS},
        {90.0, 38, 0, MBE_FRAME_MARK_NONE},
        {150.0, 24, 3, MBE_FRAME_MARK_LATE_ONSET},
        {150.0, 24, 20, MBE_FRAME_MARK_NONE},
        {170.0, 22, 8, MBE_FRAME_MARK_NONE},
        {165.0, 23, 0, MBE_FRAME_MARK_MID_COLUMN_0},
        {150.0, 24, 9, MBE_FRAME_MARK_MID_COLUMNS_0_1},
        {140.0, 26, 10, MBE_FRAME_MARK_LATE_ONSET},
        {130.0, 28, 0, MBE_FRAME_MARK_MID_COLUMN_0},
        {125.0, 29, 10, MBE_FRAME_MARK_LATE_ONSET},
    };

    mbe_parms last, model;
    float out[160];
    fresh_stream(&last);
    for (size_t f = 0; f < sizeof(frames) / sizeof(frames[0]); ++f) {
        set_model(&model, frames[f].hz, frames[f].L, frames[f].voiced, 16.0f);
        mbe_set_frame_mark(&model, frames[f].mark);
        mbe_parms advanced = with_model(&last, &model);
        mbe_set_frame_mark(&advanced, frames[f].mark);
        mbe_advance_subframes(&advanced, &last, MBE_SYNTHESIS_CONTINUES, rendering);
        next_frame_as(out, &last, &model, 0, rendering);
        assert(same_bits(last.PSIl, advanced.PSIl, 57));
        assert(same_bits(last.PHIl, advanced.PHIl, 57));
        assert(same_bits(last.noiseOverlap, advanced.noiseOverlap, 96));
        assert(same_bits(&last.noiseSeed, &advanced.noiseSeed, 1));
        assert(all_finite(out, 160));
    }
}

/* Whether a is b: bit for bit, or within an ulp where `tolerant` (the build
 * mode is passed in, not tested around the only use of a value). */
static int
same_or_an_ulp(float a, float b, int tolerant) {
    return all_finite(&a, 1) && all_finite(&b, 1) && (same_bits(&a, &b, 1) || (tolerant && within_an_ulp(a, b)));
}

/* A voiced model at rate-33 pitch code b0, with the pitch and harmonic count
 * the rate-33 decoder stores for it. */
static void
rate33_code_model(mbe_parms* mp, int b0) {
    int b[9] = {b0, 0, 20, 100, 30, 10, 5, 5, 3};
    char ambe_d[49];
    mbe_parms cur, prev, enhanced;
    mbe_initMbeParms(&cur, &prev, &enhanced);
    mbe_ambe2450_pack(b, ambe_d);
    const int rc = mbe_decodeAmbe2450Parms(ambe_d, &cur, &prev);
    assert(rc == MBE_AMBE2450_FRAME_VOICE);
    (void)rc;
    blank_model(mp, 100.0, cur.L, cur.L, 10.0f);
    mp->w0 = cur.w0;
}

/* Whether a pitch the library plays is `want`: bit for bit, or, where
 * `inexact` (the build mode is passed in), within an ulp. */
static int
pitch_is(float pitch, float want, int inexact) {
    /* Both finite by bit pattern first: matching infinities or NaNs are no pitch. */
    return all_finite(&pitch, 1) && all_finite(&want, 1)
           && (same_bits(&pitch, &want, 1) || (inexact && within_an_ulp(pitch, want)));
}

/* Every case of the rate-33 rendering's mid-frame pitch but the pairs of
 * codes (test_ambe2450_mid_pitch_codes()): equal pitches (the pitch itself,
 * no floor applied to it, in every build: it is no computation); one frame
 * without a voiced band (the voiced frame's); an unvoiced frame carrying its
 * pitch into a voiced one and two unvoiced frames (the geometric mean in float,
 * as before); a silence frame (the model before); caller pitches off the
 * grid; and the float classes a caller's state can hold: a subnormal, zero,
 * negative, infinite or not-a-number pitch in either frame gives no pitch and
 * no voiced band (mbe_subframe_mid_model() rejects it before the rule), a
 * product of the two fundamentals past 2^64 gives none (the rule's own bound),
 * and so does one whose floored step count is 0 (a geometric mean under 2^-19
 * cycle); every pitch kept is positive and normal, and every frame renders
 * finite samples. The IMBE renderings keep sqrtf of the product between
 * voiced frames of different pitch here (D-STAR's plays the geometric mean
 * with its excess: test_dstar_mid_pitch()). */
static void
test_ambe2450_mid_pitch(int tolerant, int inexact) {
    const enum mbe_voiced_synthesis r33 = MBE_VOICED_SYNTHESIS_DVSI_AMBE2450;
    struct mbe_subframe_model model;
    mbe_parms prev, cur;
    (void)tolerant;

    /* Equal pitches, at a code and off the grid. */
    for (int k = 0; k < 2; ++k) {
        if (k == 0) {
            rate33_code_model(&cur, 57);
        } else {
            blank_model(&cur, 151.3, 24, 12, 20.0f);
        }
        prev = cur;
        prev.Vl[20] = 0;
        mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, r33, &model);
        assert(same_bits(&model.w0, &cur.w0, 1));
    }
    /* Pitches off the grid, the pitch stepping either way, and the smallest step. */
    for (int order = 0; order < 3; ++order) {
        blank_model(&prev, (order == 1) ? 180.0 : 150.0, 24, 20, 10.0f);
        blank_model(&cur, (order == 1) ? 150.0 : 180.0, 20, 10, 20.0f);
        if (order == 2) {
            cur.w0 = nextafterf(prev.w0, 1.0f);
        }
        mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, r33, &model);
        const double steps = away_from_floor_edge(reference_r33_mid_steps((double)prev.w0, (double)cur.w0));
        assert(pitch_is(model.w0, reference_r33_mid_pitch(prev.w0, cur.w0), inexact));
        /* On the grid: a whole number of steps (within the float's rounding). */
        const double on_grid = (double)model.w0 * 524288.0 / (2.0 * M_PI);
        assert(fabs(on_grid - floor(steps)) < 1.0e-6 * on_grid);
        (void)on_grid;
        mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI_PROVOICE, &model);
        assert(pitch_is(model.w0, sqrtf(prev.w0 * cur.w0), inexact));
        mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI_IMBE, &model);
        assert(pitch_is(model.w0, (float)reference_p25_mid_pitch((double)prev.w0, (double)cur.w0), inexact));
    }
    /* One frame without a voiced band: the voiced frame's pitch. */
    blank_model(&prev, 150.0, 24, 0, 10.0f);
    blank_model(&cur, 180.0, 20, 10, 20.0f);
    mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, r33, &model);
    assert(same_bits(&model.w0, &cur.w0, 1));
    blank_model(&prev, 150.0, 24, 20, 10.0f);
    blank_model(&cur, 180.0, 20, 0, 20.0f);
    mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, r33, &model);
    assert(same_bits(&model.w0, &prev.w0, 1));
    /* An unvoiced frame carrying its pitch, and two unvoiced frames: sqrtf. */
    blank_model(&prev, 150.0, 24, 0, 10.0f);
    mbe_set_frame_mark(&prev, MBE_FRAME_MARK_PITCH_CARRIES);
    blank_model(&cur, 180.0, 20, 10, 20.0f);
    mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, r33, &model);
    assert(pitch_is(model.w0, sqrtf(prev.w0 * cur.w0), inexact));
    /* The mark on a voiced frame before a voiced one changes nothing: the
     * floored parabola applies. */
    {
        mbe_parms voiced_prev, voiced_cur;
        blank_model(&voiced_prev, 150.0, 24, 20, 10.0f);
        blank_model(&voiced_cur, 180.0, 20, 10, 20.0f);
        voiced_prev.w0 = 0.14f;
        voiced_cur.w0 = 0.08f;
        mbe_set_frame_mark(&voiced_prev, MBE_FRAME_MARK_PITCH_CARRIES);
        mbe_subframe_mid_model(&voiced_prev, &voiced_cur, 0, MBE_SYNTHESIS_CONTINUES, r33, &model);
        assert(pitch_is(model.w0, reference_r33_mid_pitch(voiced_prev.w0, voiced_cur.w0), inexact));
        assert(!pitch_is(model.w0, sqrtf(voiced_prev.w0 * voiced_cur.w0), 0));
    }
    blank_model(&cur, 180.0, 20, 0, 20.0f);
    mbe_set_frame_mark(&prev, MBE_FRAME_MARK_NONE);
    mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, r33, &model);
    assert(pitch_is(model.w0, sqrtf(prev.w0 * cur.w0), inexact));
    /* A silence frame holds the model before. */
    blank_model(&prev, 150.0, 24, 20, 10.0f);
    blank_model(&cur, 250.0, 15, 0, 1.6f);
    mbe_set_frame_mark(&cur, MBE_FRAME_MARK_PREVIOUS_HELD);
    mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, r33, &model);
    assert(same_bits(&model.w0, &prev.w0, 1));

    /* Caller pitches of every float class, in either frame (+-0, positive and
     * negative subnormals, a negative normal, +-infinity, quiet and
     * signalling NaNs of either sign); the bound on the product (two
     * fundamentals of about 2^32 cycles, w0 = 2^32 2 pi in float, their
     * product just past 2^64 in either order, or just under, and the pairs of
     * neighbouring floats on either side of it), and a geometric mean under
     * one step. */
    static const uint32_t classes[] = {0x00000000u, 0x80000000u, 0x00000001u, 0x007FFFFFu, 0x80000001u,
                                       0x807FFFFFu, 0xBF800000u, 0x7F800000u, 0xFF800000u, 0x7FC00000u,
                                       0xFFC00000u, 0x7F800001u, 0x7FBFFFFFu, 0xFF800001u};
    int none = 0;
    for (size_t i = 0; i < sizeof(classes) / sizeof(classes[0]); ++i) {
        for (int which = 0; which < 2; ++which) {
            blank_model(&prev, 150.0, 24, 20, 10.0f);
            blank_model(&cur, 180.0, 20, 10, 20.0f);
            memcpy(which ? &cur.w0 : &prev.w0, &classes[i], sizeof(float));
            mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, r33, &model);
            uint32_t bits;
            memcpy(&bits, &model.w0, sizeof(bits));
            assert(bits == 0u && !model.any_voiced);
            none++;
        }
    }
    const float big = (float)(2.0 * M_PI * 4294967296.0);
    static const float scale[][2] = {{1.0000001f, 1.0f}, {1.0f, 1.0000001f}, {0.99999988f, 1.0f}};
    for (size_t i = 0; i < sizeof(scale) / sizeof(scale[0]); ++i) {
        blank_model(&prev, 150.0, 24, 20, 10.0f);
        blank_model(&cur, 180.0, 20, 10, 20.0f);
        prev.w0 = big * scale[i][0];
        cur.w0 = big * scale[i][1];
        mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, r33, &model);
        const float want = reference_r33_mid_pitch(prev.w0, cur.w0);
        uint32_t bits, want_bits;
        memcpy(&bits, &model.w0, sizeof(bits));
        memcpy(&want_bits, &want, sizeof(want_bits));
        const int past = (double)prev.w0 * (double)cur.w0 / (4.0 * M_PI * M_PI) > 18446744073709551616.0;
        assert(past ? (bits == 0u && want_bits == 0u && !model.any_voiced) : bits == want_bits);
        none += past;
    }
    /* The largest pair of neighbouring floats accepted, in either order (the
     * product 2.0e-8 of itself under 2^64), and the next pair up (1.3e-7
     * over): the pitch kept is the float nearest the floored count of steps,
     * about 2^51 steps, where half a float ulp is 8.5e7 steps, so it lies off
     * the floored count by millions of steps (8.48e7 there). */
    static const uint32_t top[][2] = {{UINT32_C(0x50C90FDA), UINT32_C(0x50C90FDB)},
                                      {UINT32_C(0x50C90FDB), UINT32_C(0x50C90FDA)},
                                      {UINT32_C(0x50C90FDB), UINT32_C(0x50C90FDC)},
                                      {UINT32_C(0x50C90FDC), UINT32_C(0x50C90FDB)}};
    for (size_t i = 0; i < sizeof(top) / sizeof(top[0]); ++i) {
        blank_model(&prev, 150.0, 24, 20, 10.0f);
        blank_model(&cur, 180.0, 20, 10, 20.0f);
        memcpy(&prev.w0, &top[i][0], sizeof(prev.w0));
        memcpy(&cur.w0, &top[i][1], sizeof(cur.w0));
        mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, r33, &model);
        const double product = (double)prev.w0 * (double)cur.w0 / (4.0 * M_PI * M_PI);
        if (i < 2) {
            assert(product < 18446744073709551616.0 * (1.0 - 1.0e-8));
            const double steps = floor(reference_r33_mid_steps((double)prev.w0, (double)cur.w0));
            const double off_grid = fabs(((double)model.w0 * 524288.0 / (2.0 * M_PI)) - steps);
            assert(positive_normal_bits(model.w0));
            assert(pitch_is(model.w0, reference_r33_mid_pitch(prev.w0, cur.w0), inexact));
            assert(off_grid > 1.0e6 && off_grid < 8.6e7);
            (void)off_grid;
        } else {
            assert(product > 18446744073709551616.0 * (1.0 + 1.0e-7));
            assert(is_plus_zero(model.w0) && !model.any_voiced);
            none++;
        }
        (void)product;
        float out[160] = {0};
        mbe_synthesize_subframes(out, &cur, &prev, NULL, 1.0f, MBE_SYNTHESIS_CONTINUES, r33);
        assert(all_finite(out, 160));
    }
    blank_model(&prev, 150.0, 24, 20, 10.0f);
    blank_model(&cur, 180.0, 20, 10, 20.0f);
    prev.w0 = 1.0e-6f;
    cur.w0 = 2.0e-6f;
    mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, r33, &model);
    assert(is_plus_zero(model.w0) && !model.any_voiced);
    assert(none == (2 * 14) + 2 + 2);
    (void)none;
    /* Every pitch kept is positive and normal, and the frame renders finite. */
    static const uint32_t ends[][2] = {{UINT32_C(0x00800000), UINT32_C(0x00829CBC)},
                                       {UINT32_C(0x1E3CE508), UINT32_C(0x60AD78EC)},
                                       {UINT32_C(0x7F7FFFFF), UINT32_C(0x7F7FFFFE)},
                                       {UINT32_C(0x00800000), UINT32_C(0x7F7FFFFF)}};
    for (size_t i = 0; i < sizeof(ends) / sizeof(ends[0]); ++i) {
        blank_model(&prev, 150.0, 24, 20, 10.0f);
        blank_model(&cur, 180.0, 20, 10, 20.0f);
        memcpy(&prev.w0, &ends[i][0], sizeof(prev.w0));
        memcpy(&cur.w0, &ends[i][1], sizeof(cur.w0));
        mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, r33, &model);
        uint32_t bits;
        memcpy(&bits, &model.w0, sizeof(bits));
        assert(bits == 0u || (bits >= UINT32_C(0x00800000) && bits <= UINT32_C(0x7F7FFFFF)));
        float out[160] = {0};
        mbe_synthesize_subframes(out, &cur, &prev, NULL, 1.0f, MBE_SYNTHESIS_CONTINUES, r33);
        assert(all_finite(out, 160));
    }
}

/*
 * Every ordered pair of different rate-33 pitch codes, as the decoder stores
 * their pitches: the rate-33 rendering's mid-frame pitch is the floored
 * parabola (reference_r33_mid_pitch(), this test's form) by bit pattern in
 * every build, the unfloored step count lying at least 9.0e-5 of a step from a
 * whole number (9.26e-5 at b0 90 -> 98, 6225.000093 steps: the margin the
 * library's comment states, far past any build's double arithmetic), the
 * harmonic count the one that pitch gives (reference_mid_count()); and a step
 * of 2^-19 cycle either way of it is not what the rendering plays (so a
 * rounded, unfloored or 2^-20 rule fails here; test_r33_train_counts_steps()
 * follows the rule through a pulse train). D-STAR's and the IMBE rendering keep
 * sqrtf of the product here.
 */
static void
test_ambe2450_mid_pitch_codes(int tolerant, int inexact) {
    static mbe_parms code[MBE_AMBE2450_PITCH_CODES];
    for (int b0 = 0; b0 < MBE_AMBE2450_PITCH_CODES; ++b0) {
        rate33_code_model(&code[b0], b0);
    }
    double least = 1.0;
    int least_a = -1, least_b = -1;
    for (int a = 0; a < MBE_AMBE2450_PITCH_CODES; ++a) {
        for (int b = 0; b < MBE_AMBE2450_PITCH_CODES; ++b) {
            if (a == b) {
                continue;
            }
            struct mbe_subframe_model model;
            const mbe_parms* prev = &code[a];
            const mbe_parms* cur = &code[b];
            const int shorter = (prev->L < cur->L) ? prev->L : cur->L;
            const int longer = (prev->L < cur->L) ? cur->L : prev->L;
            mbe_subframe_mid_model(prev, cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450, &model);
            const double steps = reference_r33_mid_steps((double)prev->w0, (double)cur->w0);
            const double apart = fmin(steps - floor(steps), floor(steps) + 1.0 - steps);
            if (apart < least) {
                least = apart;
                least_a = a;
                least_b = b;
            }
            const float want = reference_r33_mid_pitch(prev->w0, cur->w0);
            assert(same_bits(&model.w0, &want, 1));
            assert(model.L == reference_mid_count(want, shorter, longer));
            mbe_subframe_mid_model(prev, cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI_PROVOICE, &model);
            assert(same_or_an_ulp(model.w0, sqrtf(prev->w0 * cur->w0), tolerant));
            /* P25's: its floored parabola with the excess, bit for bit (the
             * floor lies far from these pitches' edges). */
            mbe_subframe_mid_model(prev, cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI_IMBE, &model);
            const float p25 = (float)reference_p25_mid_pitch((double)prev->w0, (double)cur->w0);
            assert(same_bits(&model.w0, &p25, 1));
        }
    }
    assert(least > 9.0e-5 && least < 9.5e-5 && least_a == 90 && least_b == 98);
    (void)least_a;
    (void)least_b;
    (void)inexact;
}

/* The steps of 2^-19 cycle a rate-33 code's model plays: its stored pitch
 * times 2^19 / (2 pi), rounded to the whole number it is within the float's
 * rounding (test_params.c pins each against the table). */
static long long
r33_model_steps(const mbe_parms* mp) {
    return llround((double)mp->w0 * 524288.0 / (2.0 * M_PI));
}

/*
 * The pulse train through frames that alternate between two rate-33 codes a
 * and b, every band voiced (the pitches within 1.3 of each other, so that no
 * octave step applies): over each frame the train advances by 80 samples at
 * the mean of the frame before's fundamental and the mid-frame one, then 80
 * at the mean of the mid-frame one and the frame's own, the means unfloored,
 * so that in steps of 2^-19 cycle the frame adds exactly 40 Na + 80 Nm + 40 Nb
 * (Nm the floored parabola's whole number of steps). The exact total is that
 * sum over 40 frames, in 64-bit integer arithmetic; it is compared, as a
 * fraction of a cycle (modulo 2^19 steps), with the pulse phase the stream
 * stores after the last frame, within 2e-5 cycle: what the stored float
 * pitches' rounding (each within 2^-24 of itself of 2 pi N / 2^19) and the
 * phase's float storage allow over 40 frames, while a mid-frame value one step
 * off in a single frame moves the phase by 80 steps, 1.5e-4 cycle. The pairs
 * are chosen so that the unfloored parabola, the parabola rounded, floored to
 * 2^-20 and the subframes' means floored each give another total here: this
 * test checks that of its pairs, and the train then tells the rule from each.
 */
static void
test_r33_train_counts_steps(void) {
    static const int pairs[][2] = {{60, 61}, {45, 55}, {100, 95}, {9, 10}, {0, 8}, {88, 80}};
    const enum mbe_voiced_synthesis r33 = MBE_VOICED_SYNTHESIS_DVSI_AMBE2450;
    int unfloored_apart = 0, rounded_apart = 0, finer_apart = 0, means_apart = 0;
    for (size_t i = 0; i < sizeof(pairs) / sizeof(pairs[0]); ++i) {
        mbe_parms code[2], last;
        rate33_code_model(&code[0], pairs[i][0]);
        rate33_code_model(&code[1], pairs[i][1]);
        const long long n[2] = {r33_model_steps(&code[0]), r33_model_steps(&code[1])};
        fresh_stream(&last);
        float out[160];
        next_frame_as(out, &last, &code[0], 0, r33);
        next_frame_as(out, &last, &code[1], 0, r33);
        const double start = pulse_phase(&last);
        long long total = 0;
        for (int f = 0; f < 40; ++f) {
            const mbe_parms* before = &code[(f + 1) % 2];
            const mbe_parms* now = &code[f % 2];
            const double steps = away_from_floor_edge(reference_r33_mid_steps((double)before->w0, (double)now->w0));
            const long long mid = (long long)floor(steps);
            total += (40 * n[(f + 1) % 2]) + (80 * mid) + (40 * n[f % 2]);
            unfloored_apart += fabs(steps - (double)mid) > 1.0e-3;
            rounded_apart += (long long)floor(steps + 0.5) != mid;
            finer_apart += (long long)floor(2.0 * steps) != 2 * mid;
            means_apart += ((n[(f + 1) % 2] + mid) % 2 != 0) || ((mid + n[f % 2]) % 2 != 0);
            next_frame_as(out, &last, now, 0, r33);
        }
        const double cycles = (double)(total % 524288) / 524288.0;
        assert(fabs(cycles_apart(pulse_phase(&last), start + cycles)) < 2.0e-5);
    }
    assert(unfloored_apart > 0 && rounded_apart > 0 && finer_apart > 0 && means_apart > 0);
    (void)unfloored_apart;
    (void)rounded_apart;
    (void)finer_apart;
    (void)means_apart;
}

/*
 * D-STAR's mid-frame pitch (docs/dvsi-parity.md, "D-STAR: mid-frame pitch"):
 * the library's constant is this test's 5.0e-5 (by its bits); between two
 * voiced frames of every ordered pair of different D-STAR codes, as the
 * decoder stores their pitches, the geometric mean times 1 + that, formed here
 * in double and rounded to float once (reference_dstar_mid_pitch()), by bit
 * pattern where this test forms it as the library does and within an ulp
 * elsewhere, and the harmonic count that pitch gives; between two frames of
 * one code the code's pitch itself, bit for bit (no excess); an unvoiced frame
 * carrying its pitch into a voiced one keeps the geometric mean in float, as do
 * two unvoiced frames and P25's rendering; a pitch that is not positive and
 * normal in either frame gives no pitch; and two pitches whose excess takes
 * the mean past FLT_MAX give none either.
 */
static void dstar_frame(mbe_parms* mp, int b0, int b1);

static void
test_dstar_mid_pitch(int inexact) {
    const double excess = MBE_DSTAR_MID_PITCH_EXCESS, test_excess = TEST_DSTAR_MID_PITCH_EXCESS;
    uint64_t excess_bits, test_bits;
    memcpy(&excess_bits, &excess, sizeof(excess_bits));
    memcpy(&test_bits, &test_excess, sizeof(test_bits));
    assert(excess_bits == test_bits);
    const enum mbe_voiced_synthesis dstar = MBE_VOICED_SYNTHESIS_DVSI;
    static mbe_parms code[124];
    for (int b0 = 0; b0 < 124; ++b0) {
        dstar_frame(&code[b0], b0, 0xF);
    }
    int pairs = 0;
    for (int a = 0; a < 124; ++a) {
        for (int b = 0; b < 124; ++b) {
            struct mbe_subframe_model model;
            mbe_subframe_mid_model(&code[a], &code[b], 0, MBE_SYNTHESIS_CONTINUES, dstar, &model);
            if (a == b) {
                assert(same_bits(&model.w0, &code[a].w0, 1));
                continue;
            }
            const float want = reference_dstar_mid_pitch(code[a].w0, code[b].w0);
            assert(pitch_is(model.w0, want, inexact));
            const int shorter = (code[a].L < code[b].L) ? code[a].L : code[b].L;
            const int longer = (code[a].L < code[b].L) ? code[b].L : code[a].L;
            assert(count_is(model.L, want, shorter, longer, inexact));
            pairs++;
        }
    }
    assert(pairs == 124 * 123);
    (void)pairs;
    struct mbe_subframe_model model;
    mbe_parms prev, cur;
    /* An unvoiced frame carrying its pitch into a voiced one and two unvoiced
     * frames: the geometric mean in float; ProVoice's rendering too, and P25's
     * its floored parabola with the excess. */
    blank_model(&prev, 150.0, 24, 0, 10.0f);
    mbe_set_frame_mark(&prev, MBE_FRAME_MARK_PITCH_CARRIES);
    blank_model(&cur, 180.0, 20, 10, 20.0f);
    mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, dstar, &model);
    assert(pitch_is(model.w0, sqrtf(prev.w0 * cur.w0), inexact));
    /* The mark on a voiced frame before a voiced one changes nothing: the
     * excess applies (0.14 and 0.08 rad a sample, the caller's mark ignored). */
    blank_model(&prev, 150.0, 24, 20, 10.0f);
    blank_model(&cur, 180.0, 20, 10, 20.0f);
    prev.w0 = 0.14f;
    cur.w0 = 0.08f;
    mbe_set_frame_mark(&prev, MBE_FRAME_MARK_PITCH_CARRIES);
    mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, dstar, &model);
    assert(pitch_is(model.w0, reference_dstar_mid_pitch(prev.w0, cur.w0), inexact));
    assert(!pitch_is(model.w0, sqrtf(prev.w0 * cur.w0), 0));
    blank_model(&prev, 150.0, 24, 0, 10.0f);
    blank_model(&cur, 180.0, 20, 0, 20.0f);
    mbe_set_frame_mark(&prev, MBE_FRAME_MARK_NONE);
    mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, dstar, &model);
    assert(pitch_is(model.w0, sqrtf(prev.w0 * cur.w0), inexact));
    blank_model(&prev, 150.0, 24, 20, 10.0f);
    blank_model(&cur, 180.0, 20, 10, 20.0f);
    mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI_PROVOICE, &model);
    assert(pitch_is(model.w0, sqrtf(prev.w0 * cur.w0), inexact));
    mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI_IMBE, &model);
    assert(pitch_is(model.w0, (float)reference_p25_mid_pitch((double)prev.w0, (double)cur.w0), inexact));
    /* Caller pitches of every float class, and the top of the range. */
    static const uint32_t classes[] = {0x00000000u, 0x80000000u, 0x00000001u, 0x007FFFFFu, 0x80000001u,
                                       0x807FFFFFu, 0xBF800000u, 0x7F800000u, 0xFF800000u, 0x7FC00000u,
                                       0xFFC00000u, 0x7F800001u, 0x7FBFFFFFu, 0xFF800001u};
    for (size_t i = 0; i < sizeof(classes) / sizeof(classes[0]); ++i) {
        for (int which = 0; which < 2; ++which) {
            blank_model(&prev, 150.0, 24, 20, 10.0f);
            blank_model(&cur, 180.0, 20, 10, 20.0f);
            memcpy(which ? &cur.w0 : &prev.w0, &classes[i], sizeof(float));
            mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, dstar, &model);
            uint32_t bits;
            memcpy(&bits, &model.w0, sizeof(bits));
            assert(bits == 0u && !model.any_voiced);
        }
    }
    /* The top of the range: the largest pair of neighbouring floats whose
     * mean with the excess stays at or under FLT_MAX (4.0e-8 of it under), in
     * either order, keeps that pitch; the next pair up (1.9e-8 over) and the
     * two largest floats give none. */
    static const uint32_t top[][2] = {
        {UINT32_C(0x7F7FFCB7), UINT32_C(0x7F7FFCB8)}, {UINT32_C(0x7F7FFCB8), UINT32_C(0x7F7FFCB7)},
        {UINT32_C(0x7F7FFCB8), UINT32_C(0x7F7FFCB9)}, {UINT32_C(0x7F7FFCB9), UINT32_C(0x7F7FFCB8)},
        {UINT32_C(0x7F7FFFFF), UINT32_C(0x7F7FFFFE)}, {UINT32_C(0x7F7FFFFE), UINT32_C(0x7F7FFFFF)}};
    for (size_t i = 0; i < sizeof(top) / sizeof(top[0]); ++i) {
        blank_model(&prev, 150.0, 24, 20, 10.0f);
        blank_model(&cur, 180.0, 20, 10, 20.0f);
        memcpy(&prev.w0, &top[i][0], sizeof(prev.w0));
        memcpy(&cur.w0, &top[i][1], sizeof(cur.w0));
        mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, dstar, &model);
        const double mean = sqrt((double)prev.w0 * (double)cur.w0) * (1.0 + TEST_DSTAR_MID_PITCH_EXCESS);
        if (i < 2) {
            assert(mean < (double)FLT_MAX * (1.0 - 3.0e-8));
            assert(positive_normal_bits(model.w0));
            assert(pitch_is(model.w0, reference_dstar_mid_pitch(prev.w0, cur.w0), inexact));
        } else {
            assert(mean > (double)FLT_MAX * (1.0 + 1.0e-8));
            assert(is_plus_zero(model.w0) && !model.any_voiced);
        }
        (void)mean;
        float out[160] = {0};
        mbe_synthesize_subframes(out, &cur, &prev, NULL, 1.0f, MBE_SYNTHESIS_CONTINUES, dstar);
        assert(all_finite(out, 160));
    }
}

/* ---- the reading by position at whole positions (finding of the review: a float quotient) ---- */

/* A model at pitch w0 with L harmonics, every band voiced (Vl 1 through
 * harmonic 56, so that no rendering finds an unvoiced band past L), its
 * magnitudes 2^(2 (l mod 5)) where `shaped`, else 1: log2 of each is a whole
 * number, so that the mean of a reading in this frame and 0 in the other is
 * the harmonic's l mod 5 exactly, and the mid-frame magnitude 2^(l mod 5). */
static void
whole_position_model(mbe_parms* mp, float w0, int L, int shaped) {
    blank_model(mp, 100.0, L, L, 1.0f);
    mp->w0 = w0;
    for (int l = 1; l <= 56; ++l) {
        mp->Vl[l] = 1;
        mp->Ml[l] = (shaped && l <= L) ? ldexpf(1.0f, 2 * (l % 5)) : 1.0f;
        mp->log2Ml[l] = (shaped && l <= L) ? (float)(2 * (l % 5)) : 0.0f;
    }
}

/* Every ordered pair of codes of one codec (pitches w0s[], counts Ls[]) of
 * different pitch, each frame in turn the shaped one: at every mid-frame
 * harmonic whose position l L_frame / L_mid in the shaped frame is a whole
 * number p (clamped to 1..L_frame), the mid-frame magnitude is 2^(p mod 5) by
 * its bits, in every build. Returns the positions checked; *watched is set
 * where the pair watch[0] -> watch[1] was read with the frame before shaped at
 * position 2 (`clean` frames 2089 -> 2090). */
static long
check_whole_positions(const float* w0s, const int* Ls, int codes, enum mbe_voiced_synthesis rendering,
                      const int watch[2], int* watched) {
    long checked = 0;
    for (int a = 0; a < codes; ++a) {
        for (int b = 0; b < codes; ++b) {
            if (same_bits(&w0s[a], &w0s[b], 1)) {
                continue;
            }
            for (int shaped = 0; shaped < 2; ++shaped) {
                mbe_parms prev, cur;
                struct mbe_subframe_model model;
                whole_position_model(&prev, w0s[a], Ls[a], shaped == 0);
                whole_position_model(&cur, w0s[b], Ls[b], shaped == 1);
                mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, rendering, &model);
                const int frame_L = shaped ? Ls[b] : Ls[a];
                for (int l = 1; l <= model.L; ++l) {
                    if (((l * frame_L) % model.L) != 0) {
                        continue;
                    }
                    int p = (l * frame_L) / model.L;
                    p = (p < 1) ? 1 : ((p > frame_L) ? frame_L : p);
                    const float want = ldexpf(1.0f, p % 5);
                    assert(model.voiced[l] == 1 && same_bits(&model.magnitude[l], &want, 1));
                    checked++;
                    *watched |= a == watch[0] && b == watch[1] && shaped == 0 && p == 2;
                }
            }
        }
    }
    return checked;
}

/*
 * The AMBE renderings' reading by position at whole positions, exactly in every
 * build: the harmonic below is decided in integers (log2_magnitude_by_position()),
 * so that a whole position reads that harmonic's own value. The review's two
 * pairs, D-STAR 81 -> 123 and rate 33 77 -> 118 (30 and 56 harmonics, 41 at
 * mid-frame), at mid-frame harmonic 41, whose position in the frame before is
 * 30: every magnitude 1 but that frame's harmonic 29 at 0, the mid-frame
 * magnitude exactly 1 (a float quotient reaches 29.999998 in the fast-math
 * builds and blends harmonic 29 in); every ordered pair of different pitch of
 * both codecs at every whole position; and `clean`'s frames 2089 -> 2090
 * (D-STAR 102 -> 103, rate 33 98 -> 99), the frame before read at 2.
 */
static void
test_mid_whole_positions(void) {
    static float dstar_w0[124], r33_w0[120];
    static int dstar_L[124], r33_L[120];
    for (int b0 = 0; b0 < 124; ++b0) {
        mbe_parms mp;
        dstar_frame(&mp, b0, 0xF);
        dstar_w0[b0] = mp.w0;
        dstar_L[b0] = mp.L;
    }
    for (int b0 = 0; b0 < 120; ++b0) {
        r33_w0[b0] = r33_code_pitch(b0, &r33_L[b0]);
    }

    static const struct {
        int b0[2];
        enum mbe_voiced_synthesis rendering;
    } review[] = {{{81, 123}, MBE_VOICED_SYNTHESIS_DVSI}, {{77, 118}, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450}};

    for (size_t i = 0; i < sizeof(review) / sizeof(review[0]); ++i) {
        const int dstar = review[i].rendering == MBE_VOICED_SYNTHESIS_DVSI;
        const float* w0s = dstar ? dstar_w0 : r33_w0;
        const int* Ls = dstar ? dstar_L : r33_L;
        mbe_parms prev, cur;
        struct mbe_subframe_model model;
        whole_position_model(&prev, w0s[review[i].b0[0]], Ls[review[i].b0[0]], 0);
        whole_position_model(&cur, w0s[review[i].b0[1]], Ls[review[i].b0[1]], 0);
        prev.Ml[29] = 0.0f;
        assert(prev.L == 30 && cur.L == 56);
        mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, review[i].rendering, &model);
        assert(model.L == 41);
        const float one = 1.0f;
        assert(same_bits(&model.magnitude[41], &one, 1));
    }
    static const int dstar_watch[2] = {102, 103}, r33_watch[2] = {98, 99};
    int dstar_seen = 0, r33_seen = 0;
    const long dstar_checked =
        check_whole_positions(dstar_w0, dstar_L, 124, MBE_VOICED_SYNTHESIS_DVSI, dstar_watch, &dstar_seen);
    const long r33_checked =
        check_whole_positions(r33_w0, r33_L, 120, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450, r33_watch, &r33_seen);
    assert(dstar_seen && r33_seen && dstar_checked > 0 && r33_checked > 0);
    (void)dstar_checked;
    (void)r33_checked;
}

/*
 * The floor on the mid-frame log mean is tested before an unvoiced band's
 * factor 0.2046 / sqrt(w0) is added back: the rule (mbe_subframe.c,
 * read_mid_bands_by_position()). With both pitches FLT_MIN, 2 and 3
 * harmonics, harmonic 1 voiced and 2 unvoiced in both frames, the frame
 * before's Ml[1] 2^-46 and Ml[2] 0 and this frame's Ml[2] 2^15, D-STAR's
 * mid-frame harmonic 2 has a mean under -200 that its factor (about 2^60.7)
 * would lift above it: its magnitude is 0. A floor lowered past the mean, or
 * tested after the factor, gives 2^-144.4 there (subnormal; a build that
 * flushes subnormals to zero shows 0 either way).
 */
static void
test_mid_floor_before_factor(void) {
    mbe_parms prev, cur;
    blank_model(&prev, 100.0, 2, 1, 1.0f);
    blank_model(&cur, 100.0, 3, 1, 1.0f);
    prev.w0 = cur.w0 = FLT_MIN;
    prev.Vl[1] = cur.Vl[1] = 1;
    prev.Vl[2] = cur.Vl[2] = 0;
    prev.Ml[1] = ldexpf(1.0f, -46);
    prev.Ml[2] = 0.0f;
    cur.Ml[2] = ldexpf(1.0f, 15);
    struct mbe_subframe_model model;
    mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI, &model);
    assert(model.L == 3 && model.voiced[2] == 0);
    assert(is_plus_zero(model.magnitude[2]));
    /* The order matters here: the mean (in the test's reading) lies under the
     * floor, and with the factor it would not. */
    double a[57], b[57];
    reference_common_log2(&prev, a);
    reference_common_log2(&cur, b);
    const double mean = 0.5 * (reference_value_by_position(a, 2, 2, 3) + reference_value_by_position(b, 3, 2, 3));
    const double factor = log2((double)MBE_UNVOICED_MAGNITUDE_FACTOR / sqrt((double)FLT_MIN));
    assert(mean < -200.0 && mean + factor > -200.0);
    (void)mean;
    (void)factor;
}

/*
 * The samples of a rate-33 stream that holds one code and then alternates
 * between two (four frames of a, then 40 alternating b, a, ...; every band
 * voiced; the pairs of test_r33_train_counts_steps()) against the waveform
 * test's independent rendering (run_waveform(), each frame at its code's
 * stored pitch): the floored parabola and the unfloored subframe means show in
 * the samples, not only in the accumulated phase.
 */
static void
test_r33_alternating_waveform(int inexact) {
    static const int pairs[][2] = {{60, 61}, {45, 55}, {100, 95}, {9, 10}, {0, 8}, {88, 80}};
    for (size_t i = 0; i < sizeof(pairs) / sizeof(pairs[0]); ++i) {
        struct wave_frame frames[44];
        int L[2];
        (void)r33_code_pitch(pairs[i][0], &L[0]);
        (void)r33_code_pitch(pairs[i][1], &L[1]);
        for (int f = 0; f < 44; ++f) {
            const int k = (f < 4) ? 0 : ((f - 3) % 2);
            frames[f].hz = 100.0;
            frames[f].L = L[k];
            frames[f].voiced = L[k];
            frames[f].amplitude =
                4.0f; /* the comparison's bound is absolute in part: a level like the other streams' */
            frames[f].mark = MBE_FRAME_MARK_NONE;
            frames[f].from_silence = 0;
            frames[f].reserved = TEST_R33_CODE_BASE + pairs[i][k];
        }
        const struct waveform_levels levels = run_waveform(MBE_VOICED_SYNTHESIS_DVSI_AMBE2450, inexact, frames, 44);
        assert(levels.rms > 1.0);
        (void)levels;
    }
}

/* The frame a parameter set holds, given a model and mark. */
static void
take_model(mbe_parms* mp, const mbe_parms* model, enum mbe_frame_mark mark) {
    mp->w0 = model->w0;
    mp->L = model->L;
    memcpy(mp->Vl, model->Vl, sizeof(mp->Vl));
    copy_amplitudes(mp, model);
    mbe_set_frame_mark(mp, mark);
}

static float
peak_of(const float* x) {
    float m = 0.0f;
    for (int n = 0; n < 160; ++n) {
        m = running_maxf(m, fabsf(x[n]));
    }
    return m;
}

static void
held_from_silence(const mbe_parms* loud, double loud_peak) {
    mbe_fft_plan* plan = mbe_fft_plan_alloc();
    float held_out[160], plain_out[160], steady_out[160], continued_out[160];
    mbe_parms silence, own, held, plain, steady, continued;
    assert(plan != NULL);
    /* Quiet, as a silence frame is against speech. */
    set_model(&silence, 250.0, 15, 0, 0.2f);

    /* The silence frame from silence after the loud model, marked. */
    held = *loud;
    held.noiseSeed = 4321.0f;
    take_model(&held, &silence, MBE_FRAME_MARK_PREVIOUS_HELD);
    memset(held_out, 0, sizeof(held_out));
    mbe_synthesize_subframes(held_out, &held, loud, plan, 1.0f, MBE_SYNTHESIS_FROM_SILENCE, MBE_VOICED_SYNTHESIS_DVSI);

    /* The same frame unmarked, from silence, after its own model. */
    own = *loud;
    take_model(&own, &silence, MBE_FRAME_MARK_NONE);
    plain = *loud;
    plain.noiseSeed = 4321.0f;
    take_model(&plain, &silence, MBE_FRAME_MARK_NONE);
    memset(plain_out, 0, sizeof(plain_out));
    mbe_synthesize_subframes(plain_out, &plain, &own, plan, 1.0f, MBE_SYNTHESIS_FROM_SILENCE,
                             MBE_VOICED_SYNTHESIS_DVSI);

    /* A steady silence frame: after its own model, continuing. */
    steady = plain;
    steady.noiseSeed = 4321.0f;
    memset(steady_out, 0, sizeof(steady_out));
    mbe_synthesize_subframes(steady_out, &steady, &plain, plan, 1.0f, MBE_SYNTHESIS_CONTINUES,
                             MBE_VOICED_SYNTHESIS_DVSI);

    /* Continuing (no option) the mark holds the loud model to mid-frame. */
    continued = *loud;
    continued.noiseSeed = 4321.0f;
    take_model(&continued, &silence, MBE_FRAME_MARK_PREVIOUS_HELD);
    memset(continued_out, 0, sizeof(continued_out));
    mbe_synthesize_subframes(continued_out, &continued, loud, plan, 1.0f, MBE_SYNTHESIS_CONTINUES,
                             MBE_VOICED_SYNTHESIS_DVSI);
    mbe_fft_plan_free(plan);

    const double silence_peak = (double)peak_of(steady_out);
    assert(silence_peak > 0.1 && silence_peak * 20.0 < loud_peak);
    for (int n = 0; n < 160; ++n) {
        assert(fabs((double)held_out[n] - (double)plain_out[n]) < 1e-4 * (1.0 + silence_peak));
    }
    assert(peak_of(held_out) > 0.0f);
    assert((double)peak_of(held_out) < 3.0 * silence_peak);
    assert((double)peak_of(continued_out) > 20.0 * silence_peak);
    assert(same_bits(held.noiseOverlap, plain.noiseOverlap, 96));
    assert(same_bits(&held.noiseSeed, &plain.noiseSeed, 1));
}

/*
 * Starting from silence (the first frame heard after a rate-33 mute or tone):
 *  - a steady all-voiced pair renders, over the first subframe, the ordinary
 *    rendering of the same pair started with an empty pulse train times
 *    n / 80 (the previous model's falling half is gone), and the same after it;
 *  - pulses and a phase the previous state carries neither sound nor move the
 *    new train, and no unvoiced overlap comes from it, whatever it holds;
 *  - a frame marked MBE_FRAME_MARK_PREVIOUS_HELD (a rate-33 silence frame)
 *    does not hold a previous model that was not heard: from silence it
 *    rises to its own model and plays it, as the same frame unmarked does
 *    from silence after its own model, and stays within a small multiple of
 *    its steady level after loud voiced speech; continuing, the mark still
 *    holds the previous model;
 *  - advancing (a frame the core mutes) leaves the pulse train and the noise
 *    generator where rendering leaves them, through the core as well (not
 *    the unvoiced overlap, which an advanced frame does not leave).
 */
static void
test_from_silence(void) {
    float steady[160], rising[160], other[160], out_scratch[160];
    mbe_parms last, model;
    fresh_stream(&last);
    set_model(&model, 187.5, 18, 18, 16.0f);
    for (int f = 0; f < 3; ++f) {
        next_frame(steady, &last, &model);
    }
    /* The pulses and phase the stream carries now, and the same state without them. */
    assert(last.noiseOverlap[0] >= 1.0f && pulse_phase(&last) > 0.0);
    mbe_parms reset = last, carried = last, emptied = last;
    memset(reset.noiseOverlap, 0, sizeof(reset.noiseOverlap));
    memset(emptied.noiseOverlap, 0, sizeof(emptied.noiseOverlap));
    mbe_subframe_state_mark(&emptied);
    const mbe_parms no_train = emptied;
    next_frame_from(steady, &reset, &model, 0);
    next_frame_from(rising, &carried, &model, 1);
    next_frame_from(other, &emptied, &model, 1);
    double peak = 0.0;
    for (int n = 0; n < 160; ++n) {
        peak = running_max(peak, fabs((double)steady[n]));
    }
    assert(peak > 1.0);
    for (int n = 0; n < 160; ++n) {
        const double gain = (n < 80) ? (double)n / 80.0 : 1.0;
        assert(fabs((double)rising[n] - gain * (double)steady[n]) < 1e-4 * peak);
    }
    assert(fabsf(rising[0]) < 1e-6f);
    assert(same_bits(rising, other, 160));
    /* The train is dropped from silence; the low cut's tracker, no part of it,
     * goes on from the state's (its corner under the fundamental in both, so
     * the samples are the same). */
    mbe_parms carried_train = carried, emptied_train = emptied;
    for (int i = MBE_LOW_CUT_TRACK_SLOT; i <= MBE_LOW_CUT_CORNER_SLOT; ++i) {
        carried_train.noiseOverlap[i] = 0.0f;
        emptied_train.noiseOverlap[i] = 0.0f;
    }
    assert(same_bits(carried_train.noiseOverlap, emptied_train.noiseOverlap, 96));
    assert(last.noiseOverlap[MBE_LOW_CUT_TRACK_SLOT] > 110.5f);
    assert(carried.noiseOverlap[MBE_LOW_CUT_TRACK_SLOT] > last.noiseOverlap[MBE_LOW_CUT_TRACK_SLOT]);
    assert(emptied.noiseOverlap[MBE_LOW_CUT_TRACK_SLOT] < last.noiseOverlap[MBE_LOW_CUT_TRACK_SLOT]);
    assert(same_bits(carried.PSIl, emptied.PSIl, 57));
    assert(fabs(cycles_apart(pulse_phase(&carried), cycles_of(187.5, 160.0))) < 1e-5);

    /* The unvoiced part: an overlap left in the previous state does not play. */
    mbe_fft_plan* plan = mbe_fft_plan_alloc();
    assert(plan != NULL);
    mbe_parms unvoiced, with_overlap, without_overlap;
    fresh_stream(&unvoiced);
    set_model(&unvoiced, 150.0, 24, 6, 12.0f);
    unvoiced.noiseSeed = 1234.0f;
    with_overlap = unvoiced;
    without_overlap = unvoiced;
    for (int n = 0; n < 256; ++n) {
        with_overlap.previousUw[n] = 500.0f * (float)((n % 7) - 3);
    }
    mbe_subframe_state_mark(&with_overlap);
    mbe_subframe_state_mark(&without_overlap);
    mbe_parms a = unvoiced, b = unvoiced;
    memset(rising, 0, sizeof(rising));
    memset(other, 0, sizeof(other));
    mbe_synthesize_subframes(rising, &a, &with_overlap, plan, 1.0f, MBE_SYNTHESIS_FROM_SILENCE,
                             MBE_VOICED_SYNTHESIS_DVSI);
    mbe_synthesize_subframes(other, &b, &without_overlap, plan, 1.0f, MBE_SYNTHESIS_FROM_SILENCE,
                             MBE_VOICED_SYNTHESIS_DVSI);
    assert(same_bits(rising, other, 160));
    assert(same_bits(&a.noiseSeed, &b.noiseSeed, 1) && !same_bits(&a.noiseSeed, &unvoiced.noiseSeed, 1));
    assert(same_bits(a.previousUw, b.previousUw, 256));
    /* Continuing, the same overlap plays. */
    a = unvoiced;
    memset(other, 0, sizeof(other));
    mbe_synthesize_subframes(other, &a, &with_overlap, plan, 1.0f, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI);
    assert(!same_bits(rising, other, 160));
    mbe_fft_plan_free(plan);

    /* A silence frame after loud voiced speech (no_train): from silence it
     * rises to its own model, exactly as the unmarked frame does from silence
     * after its own model (whose ordinary mid-frame model is its own), from the
     * same noise state; its level stays that of a steady silence frame. */
    held_from_silence(&no_train, peak);

    /* Advancing and rendering leave the pulse train and the noise generator in
     * the same place, from silence too (not the unvoiced overlap: a rendered
     * frame leaves its own subframe's second half, an advanced one none;
     * here, with no transform plan, the voiced part alone). */
    mbe_parms rendered = carried, advanced = carried;
    set_model(&model, 210.0, 17, 9, 16.0f);
    rendered.w0 = advanced.w0 = model.w0;
    rendered.L = advanced.L = model.L;
    memcpy(rendered.Vl, model.Vl, sizeof(model.Vl));
    memcpy(advanced.Vl, model.Vl, sizeof(model.Vl));
    copy_amplitudes(&rendered, &model);
    copy_amplitudes(&advanced, &model);
    mbe_parms continued = advanced;
    memset(out_scratch, 0, sizeof(out_scratch));
    mbe_synthesize_subframes(out_scratch, &rendered, &carried, NULL, 1.0f, MBE_SYNTHESIS_FROM_SILENCE,
                             MBE_VOICED_SYNTHESIS_DVSI);
    mbe_advance_subframes(&advanced, &carried, MBE_SYNTHESIS_FROM_SILENCE, MBE_VOICED_SYNTHESIS_DVSI);
    mbe_advance_subframes(&continued, &carried, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI);
    assert(same_bits(rendered.PSIl, advanced.PSIl, 57));
    assert(same_bits(rendered.PHIl, advanced.PHIl, 57));
    assert(same_bits(rendered.noiseOverlap, advanced.noiseOverlap, 96));
    assert(same_bits(&rendered.noiseSeed, &advanced.noiseSeed, 1));
    assert(!same_bits(continued.noiseOverlap, advanced.noiseOverlap, 96));

    /* Through the core: a frame it mutes moves the pulse train and the noise
     * generator on as the rendered frame does. */
    mbe_parms muted = carried, heard = carried, enh_a = carried, enh_b = carried;
    muted.w0 = heard.w0 = model.w0;
    muted.L = heard.L = model.L;
    memcpy(muted.Vl, model.Vl, sizeof(model.Vl));
    memcpy(heard.Vl, model.Vl, sizeof(model.Vl));
    copy_amplitudes(&muted, &model);
    copy_amplitudes(&heard, &model);
    muted.errorRate = 1.0f;
    muted.mutingThreshold = 0.0875f;
    heard.errorRate = 0.0f;
    mbe_synthesizeSpeechWithPreEnhRm0Startf(out_scratch, &muted, &enh_a, 0.0f, MBE_MUTE_NOISE_SPEC,
                                            MBE_VOICED_SYNTHESIS_DVSI, MBE_AMPLITUDE_LIMIT_NONE,
                                            MBE_SYNTHESIS_FROM_SILENCE, MBE_OUTPUT_LIMITED);
    mbe_synthesizeSpeechWithPreEnhRm0Startf(out_scratch, &heard, &enh_b, 0.0f, MBE_MUTE_NOISE_SPEC,
                                            MBE_VOICED_SYNTHESIS_DVSI, MBE_AMPLITUDE_LIMIT_NONE,
                                            MBE_SYNTHESIS_FROM_SILENCE, MBE_OUTPUT_LIMITED);
    assert(same_bits(muted.noiseOverlap, heard.noiseOverlap, 96));
    assert(same_bits(muted.PSIl, heard.PSIl, 57));
    assert(same_bits(&muted.noiseSeed, &heard.noiseSeed, 1));
}

/* Whether the library is built with fast-math (CMake defines
 * MBELIB_TEST_LIBRARY_FAST_MATH): the compiler may then compile the core once
 * per output mode and round the two copies' samples apart by a few units in
 * the last place, so the comparison below allows 1e-5 of the frame's largest
 * magnitude there; in an IEEE build it is bit for bit. */
#if defined(MBELIB_TEST_LIBRARY_FAST_MATH) || defined(__FAST_MATH__) || defined(_M_FP_FAST)
#define LIBRARY_FAST_MATH 1
#else
#define LIBRARY_FAST_MATH 0
#endif

/* Whether two floats agree: bit for bit, or, where `tolerant`, within
 * `bound`. The build mode is passed in rather than tested where the bound is
 * computed, so that the bound is computed in both modes. */
static int
agree(const float* a, const float* b, double bound, int tolerant) {
    return same_bits(a, b, 1) || (tolerant && fabs((double)*a - (double)*b) <= bound);
}

static int
same_or_close(const float* a, const float* b, int n) {
    double peak = 0.0;
    for (int i = 0; i < n; ++i) {
        peak = running_max(peak, fabs((double)b[i]));
    }
    const double bound = 1e-5 * (1.0 + peak);
    for (int i = 0; i < n; ++i) {
        if (!agree(&a[i], &b[i], bound, LIBRARY_FAST_MATH)) {
            return 0;
        }
    }
    return 1;
}

/* The pulse state in noiseOverlap: the pulse count (element 0) and the tag
 * saying which rendering wrote the state (MBE_SUBFRAME_STATE_SLOT) are
 * discrete values stored as floats, compared bit for bit in every build; the
 * pulse times and the pulse phase (elements 1 to PHASE_SLOT) as
 * same_or_close() compares them; the elements between are zero, bit for bit. */
static int
pulse_state_same_or_close(const float* a, const float* b) {
    return same_bits(&a[0], &b[0], 1) && same_bits(&a[MBE_SUBFRAME_STATE_SLOT], &b[MBE_SUBFRAME_STATE_SLOT], 1)
           && same_or_close(&a[1], &b[1], PHASE_SLOT)
           && same_bits(&a[PHASE_SLOT + 1], &b[PHASE_SLOT + 1], MBE_SUBFRAME_STATE_SLOT - PHASE_SLOT - 1);
}

/*
 * The output-limit option of the synthesis core: a frame left unlimited is
 * the limited frame before its limit, sample for sample (limiting it gives the
 * limited frame's bits), for a voiced, an unvoiced and a from-silence frame,
 * loud enough to pass the limit; and the state the two leave is the same
 * (see same_or_close()).
 */
static void
test_output_limit_option(void) {
    static const struct {
        int voiced;
        enum mbe_synthesis_start start;
    } cases[] = {
        {18, MBE_SYNTHESIS_CONTINUES},
        {0, MBE_SYNTHESIS_CONTINUES},
        {18, MBE_SYNTHESIS_FROM_SILENCE},
    };

    for (size_t k = 0; k < sizeof(cases) / sizeof(cases[0]); ++k) {
        float out[160], limited[160], unlimited[160];
        mbe_parms last, model;
        fresh_stream(&last);
        set_model(&model, 187.5, 18, cases[k].voiced, 3000.0f);
        next_frame(out, &last, &model);
        last.noiseSeed = 777.0f;
        mbe_parms a = last, b = last, prev_a = last, prev_b = last;
        mbe_synthesizeSpeechWithPreEnhRm0Startf(limited, &a, &prev_a, 0.0f, MBE_MUTE_NOISE_SPEC,
                                                MBE_VOICED_SYNTHESIS_DVSI, MBE_AMPLITUDE_LIMIT_NONE, cases[k].start,
                                                MBE_OUTPUT_LIMITED);
        mbe_synthesizeSpeechWithPreEnhRm0Startf(unlimited, &b, &prev_b, 0.0f, MBE_MUTE_NOISE_SPEC,
                                                MBE_VOICED_SYNTHESIS_DVSI, MBE_AMPLITUDE_LIMIT_NONE, cases[k].start,
                                                MBE_OUTPUT_UNLIMITED);
        /* The library's limit as the float it is (0x458af79a), not the
         * expression, which a build that evaluates float constants wider
         * stores one float lower. */
        const float limit = 4446.9501953125f;
        int past = 0;
        for (int n = 0; n < 160; ++n) {
            past |= fabsf(unlimited[n]) > limit;
        }
        assert(past);
        assert(!same_bits(limited, unlimited, 160));
        mbe_clipFloatBuffer(unlimited, 160, MBE_OUTPUT_LIMITED);
        assert(same_or_close(limited, unlimited, 160));
        assert(same_or_close(a.Ml, b.Ml, 57) && same_or_close(a.PSIl, b.PSIl, 57) && same_or_close(a.PHIl, b.PHIl, 57));
        assert(pulse_state_same_or_close(a.noiseOverlap, b.noiseOverlap)
               && same_or_close(a.previousUw, b.previousUw, 256));
        assert(same_bits(&a.noiseSeed, &b.noiseSeed, 1) && same_or_close(&a.localEnergy, &b.localEnergy, 1));
        assert(memcmp(a.Vl, b.Vl, sizeof(a.Vl)) == 0 && a.amplitudeThreshold == b.amplitudeThreshold);
    }
}

/* The next frame of a stream rendered whole (voiced and unvoiced, with `plan`),
 * at unit gain, from `last`, which receives the new state. */
static void
next_whole_frame(float out[160], mbe_parms* last, const mbe_parms* model, mbe_fft_plan* plan) {
    mbe_parms cur = with_model(last, model);
    memset(out, 0, 160 * sizeof(float));
    mbe_synthesize_subframes(out, &cur, last, plan, 1.0f, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI);
    *last = cur;
}

/* Every 7th of `n` overlap samples from `start`: `value` in one copy of a
 * state, 0 in the other. */
static void
corrupt_overlap(float* bad, float* clean, int start, int n, uint32_t value) {
    for (int k = start; k < start + n; k += 7) {
        memcpy(&bad[k], &value, sizeof(value));
        clean[k] = 0.0f;
    }
}

/* Where a huge finite sample of previousUw plays as stored: at every 7th
 * output sample from `first` up to `last`, the output of the state that holds
 * it there is `want`, and that of the state with 0 there is not, at one of
 * those samples at least (a loud frame reaches the limit at some anyway). */
static void
assert_plays_huge_overlap(const float bad[160], const float clean[160], int first, int last, float want) {
    int apart = 0;
    for (int n = first; n <= last; n += 7) {
        assert(same_bits(&bad[n], &want, 1));
        apart += !same_bits(&clean[n], &want, 1);
    }
    assert(apart > 0);
}

/* The output limit `output` (the P25 path's full scale, mbe_synthesizeSpeechf()'s
 * headroom), with the sign of `bits`. */
static float
limit_with_sign_of(uint32_t bits, enum mbe_output_limit output) {
    float limit = ((bits >> 31) != 0u) ? -FLT_MAX : FLT_MAX;
    mbe_clipFloatBuffer(&limit, 1, output);
    return limit;
}

/* The TIA-102.BABA rendering (mbe_synthesizeSpeechf()) of a third frame of
 * `model`, from the state two frames leave (so that the noise overlap is drawn
 * noise) with `value` in every 7th sample of its previousUw (from 128) or of
 * its noise overlap, and from the same state with 0 there. */
static void
spec_frame_after(float out[2][160], const mbe_parms* model, int noise_overlap, uint32_t value) {
    mbe_parms spec, unused, spec_prev;
    mbe_initMbeParms(&spec, &spec_prev, &unused);
    for (int f = 0; f < 2; ++f) {
        mbe_parms next = with_model(&spec, model);
        mbe_synthesizeSpeechf(out[0], &next, &spec);
        spec = next;
    }
    mbe_parms spec_bad = spec, spec_clean = spec;
    if (noise_overlap) {
        corrupt_overlap(spec_bad.noiseOverlap, spec_clean.noiseOverlap, 0, 96, value);
    } else {
        corrupt_overlap(spec_bad.previousUw, spec_clean.previousUw, 128, 128, value);
    }
    for (int k = 0; k < 2; ++k) {
        mbe_parms* state = (k == 0) ? &spec_bad : &spec_clean;
        mbe_parms next = with_model(state, model);
        mbe_synthesizeSpeechf(out[k], &next, state);
    }
}

/*
 * The unvoiced overlap a frame plays from the state before it is a caller's
 * state too. The subframe rendering's overlap (previousUw from
 * MBE_UNVOICED_TAIL_OFFSET) directly and through the P25 data path, and the
 * TIA-102.BABA rendering's (mbe_synthesizeSpeechf(): previousUw and the noise
 * overlap), each with not a number of either sign, plus and minus infinity,
 * plus and minus FLT_MAX and 2^127 in it:
 *  - the frame is finite;
 *  - a sample of previousUw that is not a finite number plays as 0, and a huge
 *    finite one plays as stored: the subframe rendering alone, before any
 *    limit, gives the stored value at that sample (it drowns everything else
 *    there), and the limited paths (the P25 data path, mbe_synthesizeSpeechf())
 *    give the output limit of its sign there, where the state with 0 in its
 *    place does not (at some of those samples: the P25 frame is loud);
 *  - a sample of the noise overlap that the TIA-102.BABA generator cannot
 *    have written (it writes 0 to 53124) plays as 0: a huge one would
 *    otherwise overflow the transform of the noise buffer into NaN.
 */
static void
test_untrusted_unvoiced_overlap(void) {
    static const struct {
        uint32_t bits;
        int finite;
    } values[] = {
        {0x7FC00000u, 0}, {0xFFC00000u, 0}, {0x7F800000u, 0}, {0xFF800000u, 0}, {0x7F7FFFFFu, 1}, /* FLT_MAX */
        {0xFF7FFFFFu, 1},                                                                         /* -FLT_MAX */
        {0x7F000000u, 1},                                                                         /* 2^127 */
    };

    mbe_fft_plan* plan = mbe_fft_plan_alloc();
    assert(plan != NULL);
    mbe_parms mixed, unused[2];
    mbe_initMbeParms(&mixed, &unused[0], &unused[1]);
    set_model(&mixed, 200.0, 18, 6, 16.0f); /* 12 unvoiced bands */
    for (size_t i = 0; i < sizeof(values) / sizeof(values[0]); ++i) {
        const uint32_t bits = values[i].bits;
        const int zeroed = !values[i].finite;
        float out[2][160];

        mbe_parms last;
        fresh_stream(&last);
        next_whole_frame(out[0], &last, &mixed, plan);
        assert(mbe_subframe_state_is_marked(&last));
        mbe_parms bad = last, clean = last;
        corrupt_overlap(bad.previousUw, clean.previousUw, MBE_UNVOICED_TAIL_OFFSET, MBE_SUBFRAME, bits);
        next_whole_frame(out[0], &bad, &mixed, plan);
        next_whole_frame(out[1], &clean, &mixed, plan);
        assert(all_finite(out[0], 160));
        assert(!zeroed || same_or_close(out[0], out[1], 160));
        float stored;
        memcpy(&stored, &bits, sizeof(stored));
        if (!zeroed) {
            /* Rendered as stored: at a sample this large nothing else counts. */
            assert_plays_huge_overlap(out[0], out[1], 0, MBE_SUBFRAME - 1, stored);
        }

        mbe_parms cur[2], prev[2], enhanced[2];
        char imbe_d[88];
        memset(imbe_d, 1, sizeof(imbe_d));
        set_imbe_b0(imbe_d, 100);
        mbe_initMbeParms(&cur[0], &prev[0], &enhanced[0]);
        int rc = mbe_processImbe4400Dataf(out[0], NULL, imbe_d, &cur[0], &prev[0], &enhanced[0]);
        assert(rc >= 0);
        assert(mbe_subframe_state_is_marked(&enhanced[0]));
        cur[1] = cur[0];
        prev[1] = prev[0];
        enhanced[1] = enhanced[0];
        corrupt_overlap(enhanced[0].previousUw, enhanced[1].previousUw, MBE_UNVOICED_TAIL_OFFSET, MBE_SUBFRAME, bits);
        for (int k = 0; k < 2; ++k) {
            rc = mbe_processImbe4400Dataf(out[k], NULL, imbe_d, &cur[k], &prev[k], &enhanced[k]);
            assert(rc >= 0);
        }
        (void)rc;
        assert(all_finite(out[0], 160));
        assert(!zeroed || same_or_close(out[0], out[1], 160));
        if (!zeroed) {
            assert_plays_huge_overlap(out[0], out[1], 0, MBE_SUBFRAME - 1,
                                      limit_with_sign_of(bits, MBE_OUTPUT_LIMITED_FULL_SCALE));
        }

        /* The TIA-102.BABA rendering: previousUw, then the noise overlap,
         * where every one of these values is outside what the generator writes. */
        spec_frame_after(out, &mixed, 0, bits);
        assert(all_finite(out[0], 160));
        assert(!zeroed || same_or_close(out[0], out[1], 160));
        if (!zeroed) {
            /* Where its overlap window is whole (WOLA, mbe_synthesisWindow()). */
            assert_plays_huge_overlap(out[0], out[1], 0, 55, limit_with_sign_of(bits, MBE_OUTPUT_LIMITED));
        }
        spec_frame_after(out, &mixed, 1, bits);
        assert(all_finite(out[0], 160));
        assert(same_or_close(out[0], out[1], 160));
    }
    /* The bound: 53124, the largest sample the generator writes, plays as
     * stored; 53125 plays as 0. */
    float out[2][160];
    spec_frame_after(out, &mixed, 1, 0x474F8400u);
    assert(!same_bits(out[0], out[1], 160));
    spec_frame_after(out, &mixed, 1, 0x474F8500u);
    assert(same_or_close(out[0], out[1], 160));
    mbe_fft_plan_free(plan);
}

/*
 * mbe_generate_noise_with_overlap() directly: the head of the buffer is the
 * overlap, sample for sample, where a sample lies in the range the generator
 * writes (+0 to 53124, by its bit pattern; any value there, not only the
 * generator's integers), and +0 where it does not (the next float above 53124,
 * 53125, a negative value, -0, a NaN of either sign, either infinity, plus or
 * minus FLT_MAX). The last overlap slot holds 7 (-1 there is the subframe
 * rendering's mark, which clears the overlap). The head is copied as
 * memmove() copies, so a buffer that overlaps the overlap plays what the
 * copy gave before the guard. With the overlap at s and the buffer at s + 1,
 * the new overlap, written last, replaces buffer[0..94]; what survives of
 * the buffer (buffer[95] on), the new overlap and the seed are those of the
 * same call on separate buffers.
 */
static void
test_noise_overlap_guard(void) {
    static const struct {
        uint32_t bits;
        int kept;
    } values[] = {
        {0x00000000u, 1}, /* 0 */
        {0x00000001u, 1}, /* the smallest subnormal */
        {0x3F000000u, 1}, /* 0.5 */
        {0x3F800000u, 1}, /* 1 */
        {0x474F8400u, 1}, /* 53124 */
        {0x474F8401u, 0}, /* the next float above 53124 */
        {0x474F8500u, 0}, /* 53125 */
        {0xBF800000u, 0}, /* -1 */
        {0x80000000u, 0}, /* -0 */
        {0x7FC00000u, 0}, {0xFFC00000u, 0}, {0x7F800000u, 0}, {0xFF800000u, 0}, {0x7F7FFFFFu, 0}, /* FLT_MAX */
        {0xFF7FFFFFu, 0},                                                                         /* -FLT_MAX */
    };

    const float last_slot = 7.0f;
    for (size_t i = 0; i < sizeof(values) / sizeof(values[0]); ++i) {
        float overlap[MBE_NOISE_OVERLAP], buffer[MBE_FFT_SIZE];
        for (int k = 0; k < MBE_SUBFRAME_STATE_SLOT; ++k) {
            memcpy(&overlap[k], &values[i].bits, sizeof(values[i].bits));
        }
        overlap[MBE_SUBFRAME_STATE_SLOT] = last_slot;
        float seed = 1.0f;
        mbe_generate_noise_with_overlap(buffer, &seed, overlap);
        const uint32_t want = values[i].kept ? values[i].bits : 0u;
        for (int k = 0; k < MBE_SUBFRAME_STATE_SLOT; ++k) {
            uint32_t got;
            memcpy(&got, &buffer[k], sizeof(got));
            assert(got == want);
        }
        assert(same_bits(&buffer[MBE_SUBFRAME_STATE_SLOT], &last_slot, 1));
    }

    /* Overlapping buffers: overlap at s, buffer at s + 1. */
    float s[MBE_FFT_SIZE + 1], apart_overlap[MBE_NOISE_OVERLAP], apart_buffer[MBE_FFT_SIZE];
    for (int k = 0; k < MBE_NOISE_OVERLAP; ++k) {
        s[k] = (float)(k + 1);
        apart_overlap[k] = (float)(k + 1);
    }
    float seed = 1.0f, apart_seed = 1.0f;
    mbe_generate_noise_with_overlap(s + 1, &seed, s);
    mbe_generate_noise_with_overlap(apart_buffer, &apart_seed, apart_overlap);
    /* The buffer past the overlap's new contents (the overlap is written last). */
    assert(
        same_bits(&s[MBE_NOISE_OVERLAP], &apart_buffer[MBE_NOISE_OVERLAP - 1], MBE_FFT_SIZE - MBE_NOISE_OVERLAP + 1));
    assert(same_bits(s, apart_overlap, MBE_NOISE_OVERLAP));
    assert(same_bits(&seed, &apart_seed, 1));
    assert(s[MBE_NOISE_OVERLAP] > 95.5f && s[MBE_NOISE_OVERLAP] < 96.5f); /* buffer[95]: overlap[95] */
}

/* Pulse state that no frame stores is dropped, and never read as an index or
 * a count: a stream handed such a state plays as one starting afresh. */
static void
test_pulse_state_is_validated(void) {
    static const uint32_t counts[] = {0x42040000u /* 33 */, 0x7FC00000u,           0x7F800000u, 0xFF800000u,
                                      0xBF800000u /* -1 */, 0x4E6E6B28u /* 1e9 */, 0x80000000u, 0x7F7FFFFFu};
    static const uint32_t values[] = {
        0x7FC00000u, 0x7F800000u, 0xFF800000u, 0x3F800000u /* 1 */, 0xC3210000u /* -161 */,
        0x7F7FFFFFu, 0xFF7FFFFFu, 0x40A00000u /* 5 */};
    float reference[160], out[160];
    mbe_parms base, model, last;
    fresh_stream(&base);
    set_model(&base, 200.0, 18, 18, 16.0f);
    set_model(&model, 200.0, 18, 18, 16.0f);
    last = base;
    next_frame(reference, &last, &model);
    const mbe_parms fresh = last;

    for (size_t i = 0; i < sizeof(counts) / sizeof(counts[0]); ++i) {
        last = base;
        memcpy(&last.noiseOverlap[0], &counts[i], sizeof(counts[i]));
        for (int k = 1; k < 96; ++k) {
            last.noiseOverlap[k] = -20.0f * (float)k;
        }
        last.noiseOverlap[PHASE_SLOT] = 0.5f;
        mbe_subframe_state_mark(&last);
        next_frame(out, &last, &model);
        assert(all_finite(out, 160));
        assert(same_bits(out, reference, 160));
        assert(same_bits(last.noiseOverlap, fresh.noiseOverlap, 96));
    }
    for (size_t i = 0; i < sizeof(values) / sizeof(values[0]); ++i) {
        last = base;
        last.noiseOverlap[0] = 32.0f;
        for (int k = 1; k < 96; ++k) {
            memcpy(&last.noiseOverlap[k], &values[i], sizeof(values[i]));
        }
        mbe_subframe_state_mark(&last);
        next_frame(out, &last, &model);
        assert(all_finite(out, 160));
        assert(same_bits(out, reference, 160));
    }
    /* A valid state is used: a phase of half a cycle moves the pulses. */
    last = base;
    last.noiseOverlap[PHASE_SLOT] = 0.5f;
    mbe_subframe_state_mark(&last);
    next_frame(out, &last, &model);
    assert(!same_bits(out, reference, 160));
    assert(fabs(cycles_apart(pulse_phase(&last), 0.5 + cycles_of(200.0, 160.0))) < 1e-5);
    /* Without this rendering's mark the same values are the other rendering's noise: not a pulse train. */
    last = base;
    last.noiseOverlap[PHASE_SLOT] = 0.5f;
    next_frame(out, &last, &model);
    assert(same_bits(out, reference, 160));
    assert(mbe_subframe_state_is_marked(&last));
}

/* Models no decoder produces render finite samples within the frame, and
 * leave a state the next frame can use. */
static void
test_invalid_models(void) {
    static const uint32_t w0_bits[] = {0x7FC00000u,          0x7F800000u, 0xFF800000u, 0x00000000u,
                                       0x80000000u,          0xBF000000u, 0x00000001u, 0x7F7FFFFFu,
                                       0x40490FDBu /* pi */, 0x40400000u /* 3 */};
    static const uint32_t ml_bits[] = {0x7FC00000u, 0x7F800000u, 0xFF800000u, 0xC1200000u, 0x00000001u, 0x7F7FFFFFu};
    mbe_parms good, last;
    float guarded[160 + 32];

    set_model(&good, 200.0, 18, 18, 16.0f);
    for (size_t i = 0; i < sizeof(w0_bits) / sizeof(w0_bits[0]); ++i) {
        for (int which = 0; which < 3; ++which) {
            mbe_parms model = good, bad = good;
            memcpy(&bad.w0, &w0_bits[i], sizeof(bad.w0));
            fresh_stream(&last);
            next_frame(guarded + 16, &last, (which == 1) ? &bad : &good);
            if (which == 2) {
                memcpy(&last.w0, &w0_bits[i], sizeof(last.w0));
            }
            for (int n = 0; n < 16; ++n) {
                guarded[n] = 1234.5f;
                guarded[176 + n] = -1234.5f;
            }
            mbe_parms cur = last;
            const mbe_parms* next = (which == 0) ? &bad : &model;
            cur.w0 = next->w0;
            cur.L = next->L;
            memcpy(cur.Vl, next->Vl, sizeof(cur.Vl));
            copy_amplitudes(&cur, next);
            memset(guarded + 16, 0, 160 * sizeof(float));
            mbe_synthesize_subframes(guarded + 16, &cur, &last, NULL, 1.0f, MBE_SYNTHESIS_CONTINUES,
                                     MBE_VOICED_SYNTHESIS_DVSI);
            for (int n = 0; n < 16; ++n) {
                assert(guarded[n] == 1234.5f && guarded[176 + n] == -1234.5f);
            }
            assert(all_finite(guarded + 16, 160));
            assert(all_finite(cur.noiseOverlap, 96));
            /* The phases the frame leaves stay finite too, for the other rendering to read. */
            assert(all_finite(&cur.PSIl[1], 56) && all_finite(&cur.PHIl[1], 56));
            last = cur;
            next_frame(guarded + 16, &last, &good);
            assert(all_finite(last.noiseOverlap, 96));
        }
    }
    for (size_t i = 0; i < sizeof(ml_bits) / sizeof(ml_bits[0]); ++i) {
        mbe_parms bad = good;
        for (int l = 1; l <= 56; l += 2) {
            memcpy(&bad.Ml[l], &ml_bits[i], sizeof(bad.Ml[l]));
        }
        fresh_stream(&last);
        next_frame(guarded + 16, &last, &good);
        next_frame(guarded + 16, &last, &bad);
        assert(all_finite(guarded + 16, 160));
        next_frame(guarded + 16, &last, &good);
        assert(all_finite(last.noiseOverlap, 96));
    }
    /* Magnitudes that meet past what a float holds: a voiced band at the
     * largest float beside an unvoiced one, at a pitch whose unvoiced factor is
     * huge. The mid-frame model's stay finite and within the model's limit. */
    {
        static const uint32_t tiny_pitch = 0x00800000u; /* FLT_MIN */
        static const uint32_t huge = 0x7F7FFFFFu;       /* FLT_MAX */
        struct mbe_subframe_model model;
        mbe_parms before = good, after = good;
        memcpy(&before.w0, &tiny_pitch, sizeof(before.w0));
        for (int l = 1; l <= 56; ++l) {
            memcpy(&before.Ml[l], &huge, sizeof(before.Ml[l]));
            after.Vl[l] = 0;
            after.Ml[l] = 1000.0f;
        }
        after.w0 = 0.2f;
        for (int order = 0; order < 2; ++order) {
#if MID_MODEL_OVERFLOW_IS_VISIBLE
            /* Limited before it narrows to float, not after: no conversion overflows on the way. */
            feclearexcept(FE_ALL_EXCEPT);
            mbe_subframe_mid_model(order ? &after : &before, order ? &before : &after, 0, MBE_SYNTHESIS_CONTINUES,
                                   MBE_VOICED_SYNTHESIS_DVSI, &model);
            assert(fetestexcept(FE_OVERFLOW) == 0);
#endif
            mbe_subframe_mid_model(order ? &after : &before, order ? &before : &after, 0, MBE_SYNTHESIS_CONTINUES,
                                   MBE_VOICED_SYNTHESIS_DVSI, &model);
            assert(all_finite(&model.magnitude[1], 56));
            /* The limit as a stored float: the constant 1.0e30f is 1e30 itself
             * where float constants are evaluated wider, below the float. */
            const float magnitude_limit = 1.0e30f;
            for (int l = 1; l <= model.L; ++l) {
                assert(model.magnitude[l] >= 0.0f && model.magnitude[l] <= magnitude_limit);
            }
            fresh_stream(&last);
            next_frame(guarded + 16, &last, order ? &after : &before);
            next_frame(guarded + 16, &last, order ? &before : &after);
            assert(all_finite(guarded + 16, 160));
        }
    }
    /* A harmonic count outside 1..56, in either frame: nothing is rendered,
     * the state stays as it is, byte for byte (in P25's rendering too, which
     * marks the model it renders only on a frame it accepts), and the models
     * have no band. */
    static const int counts[] = {0, -1, 57, 1000, INT_MAX, INT_MIN};

    static const enum mbe_voiced_synthesis renderings[] = {
        MBE_VOICED_SYNTHESIS_DVSI, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450, MBE_VOICED_SYNTHESIS_DVSI_IMBE};

    set_model(&good, 200.0, 18, 18, 16.0f);
    for (size_t k = 0; k < sizeof(counts) / sizeof(counts[0]) * 3; ++k) {
        const size_t i = k / 3;
        const enum mbe_voiced_synthesis rendering = renderings[k % 3];
        for (int which = 0; which < 2; ++which) {
            struct mbe_subframe_model model;
            fresh_stream(&last);
            next_frame(guarded + 16, &last, &good);
            mbe_parms cur = last, prev = last;
            (which ? &prev : &cur)->L = counts[i];
            unsigned char before[sizeof(mbe_parms)], after[sizeof(mbe_parms)];
            memcpy(before, &cur, sizeof(before));
            for (int n = 0; n < 192; ++n) {
                guarded[n] = 7.0f;
            }
            mbe_synthesize_subframes(guarded + 16, &cur, &prev, NULL, 1.0f, MBE_SYNTHESIS_CONTINUES, rendering);
            for (int n = 0; n < 192; ++n) {
                assert(guarded[n] == 7.0f);
            }
            memcpy(after, &cur, sizeof(after));
            assert(memcmp(after, before, sizeof(after)) == 0);
            mbe_advance_subframes(&cur, &prev, MBE_SYNTHESIS_CONTINUES, rendering);
            memcpy(after, &cur, sizeof(after));
            assert(memcmp(after, before, sizeof(after)) == 0);
            mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, rendering, &model);
            assert(model.L == 0 && !model.any_voiced);
            mbe_subframe_own_model(which ? &prev : &cur, &model);
            assert(model.L == 0 && !model.any_voiced);
        }
    }

    /* A period of a few samples: an interval's pulses are capped. */
    fresh_stream(&last);
    set_model(&good, 3900.0, 9, 9, 1.0f);
    for (int f = 0; f < 3; ++f) {
        next_frame(guarded + 16, &last, &good);
        assert(all_finite(guarded + 16, 160));
        assert(last.noiseOverlap[0] <= (float)MBE_PULSE_HISTORY);
    }
}

static void
set_ambe2400(char ambe_d[49], int b0, int b1) {
    memset(ambe_d, 0, 49);
    for (int i = 0; i < 6; ++i) {
        ambe_d[i] = (char)((b0 >> (6 - i)) & 1);
    }
    ambe_d[48] = (char)(b0 & 1);
    for (int i = 0; i < 4; ++i) {
        ambe_d[38 + i] = (char)((b1 >> (3 - i)) & 1);
    }
}

/* A pitch too small to divide by is no pitch. With denormals flushed, a
 * subnormal w0 is zero to the arithmetic, and a position among the harmonics
 * computed from it is not a number: an optimized build would carry that into
 * an index. Such a model has no band, whatever the environment. */
static void
test_subnormal_pitch_is_no_pitch(void) {
    static const uint32_t w0_bits[] = {0x00000001u, 0x00000100u, 0x007FFFFFu};
    for (size_t i = 0; i < sizeof(w0_bits) / sizeof(w0_bits[0]); ++i) {
        mbe_parms voiced, unvoiced, start;
        struct mbe_subframe_model model;
        float guarded[160 + 32];

        set_model(&voiced, 200.0, 18, 18, 16.0f);
        set_model(&unvoiced, 200.0, 18, 0, 16.0f);
        memcpy(&voiced.w0, &w0_bits[i], sizeof(voiced.w0));
        mbe_subframe_own_model(&voiced, &model);
        assert(model.L == 18 && !model.any_voiced);
        for (int l = 1; l <= model.L; ++l) {
            assert(model.voiced[l] == 2 && model.magnitude[l] == 0.0f);
        }
        /* The same pitch, a magnitude as small: silence. */
        set_model(&start, 200.0, 18, 18, 16.0f);
        memcpy(&start.Ml[3], &w0_bits[i], sizeof(start.Ml[3]));
        mbe_subframe_own_model(&start, &model);
        assert(model.any_voiced && model.magnitude[3] == 0.0f && model.magnitude[4] == 16.0f);

        /* Next to a frame with no voiced band the mid-frame pitch would be
         * this frame's alone: no band there either, in both orders, and the
         * frame renders nothing outside its 160 samples. */
        for (int order = 0; order < 2; ++order) {
            const mbe_parms* before = order ? &unvoiced : &voiced;
            const mbe_parms* after = order ? &voiced : &unvoiced;
            for (int flushed = 0; flushed < 2; ++flushed) {
                const unsigned saved = flushed ? flush_denormals() : 0u;
                mbe_subframe_mid_model(before, after, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI, &model);
                assert(!model.any_voiced && model.w0 == 0.0f);
                for (int l = 1; l <= model.L; ++l) {
                    assert(model.voiced[l] == 2 && model.magnitude[l] == 0.0f);
                }
                fresh_stream(&start);
                next_frame(guarded + 16, &start, before);
                for (int n = 0; n < 192; ++n) {
                    guarded[n] = (n < 16 || n >= 176) ? 7.0f : 0.0f;
                }
                next_frame(guarded + 16, &start, after);
                for (int n = 0; n < 16; ++n) {
                    assert(guarded[n] == 7.0f && guarded[176 + n] == 7.0f);
                }
                assert(all_finite(guarded + 16, 160));
                if (flushed) {
                    restore_denormals(saved);
                }
            }
        }

        /* Through the P25 data path, as a caller's state can hold it: the last
         * synthesized frame voiced at such a pitch, then a frame with no voiced
         * band. */
        for (int flushed = 0; flushed < 2; ++flushed) {
            mbe_parms cur, prev, enhanced;
            char imbe_d[88] = {0};
            float out[160];
            const unsigned saved = flushed ? flush_denormals() : 0u;
            mbe_initMbeParms(&cur, &prev, &enhanced);
            enhanced.L = 18;
            memcpy(&enhanced.w0, &w0_bits[i], sizeof(enhanced.w0));
            for (int l = 1; l <= 56; ++l) {
                enhanced.Vl[l] = 1;
                enhanced.Ml[l] = 16.0f;
            }
            set_imbe_b0(imbe_d, 150);
            const int rc = mbe_processImbe4400Dataf(out, NULL, imbe_d, &cur, &prev, &enhanced);
            assert(rc >= 0);
            (void)rc;
            assert(all_finite(out, 160));
            if (flushed) {
                restore_denormals(saved);
            }
        }
    }
}

/* The parameter bit that voices band `band` of a P25 frame of pitch code b0
 * (harmonics 3 band - 2 .. 3 band, the last band the rest) and nothing else;
 * -1 if there is none. */
static int
imbe_band_bit(int b0, int band) {
    for (int bit = 6; bit < 85; ++bit) {
        mbe_parms cur, prev, enhanced;
        char imbe_d[88] = {0};
        set_imbe_b0(imbe_d, b0);
        imbe_d[bit] = 1;
        mbe_initMbeParms(&cur, &prev, &enhanced);
        if (mbe_decodeImbe4400Parms(imbe_d, &cur, &prev) != 0) {
            continue;
        }
        int match = 1;
        for (int l = 1; l <= cur.L; ++l) {
            const int in_band = (l > 3 * (band - 1)) && ((l <= 3 * band) || (band == cur.K));
            match &= cur.Vl[l] == in_band;
        }
        if (match) {
            return bit;
        }
    }
    return -1;
}

/* P25 parameter bits of pitch code b0 whose voicing word is `word` (band 1
 * first, one character per band, '1' voiced); the other fields 0. */
static void
set_imbe_voicing(char imbe_d[88], int b0, const char* word) {
    memset(imbe_d, 0, 88);
    set_imbe_b0(imbe_d, b0);
    for (int band = 1; word[band - 1] != '\0'; ++band) {
        if (word[band - 1] == '1') {
            const int bit = imbe_band_bit(b0, band);
            assert(bit >= 0);
            imbe_d[bit] = 1;
        }
    }
}

/* The P25 onset rule for harmonic l of a frame at its own pitch (any l: one
 * past L is voiced as harmonic L is): a harmonic its own model voices that
 * lies in a covered column or within 250 Hz below one. P25's own model voices
 * by the columns (`own`: reference_own_state_at(), at the frame's own
 * harmonic), ProVoice's as decoded. */
static int
onset_harmonic_sounds(const mbe_parms* mp, int l, int own) {
    const int nearest = (l > mp->L) ? mp->L : l;
    const double w = (double)nearest * (double)mp->w0;
    return reference_own_state_at(mp, w, own) == 1
           && reference_onset_sounds(mp, (double)l * (double)mp->w0 * 8000.0 / (2.0 * M_PI));
}

/* A frame decoded from `imbe_d` after a P25 frame with no voiced band (b0 150,
 * a code DVSI's encoder keeps for such frames): its mid-frame model in P25's
 * rendering voices exactly the harmonics `sounds` lists (0-terminated), which
 * are the rule's; the frame is marked for it. Returns whether any sounds, and
 * in *provoice whether any sounds in ProVoice's rendering, whose own model
 * keeps the decoded voicing. */
static int
check_p25_onset(const char imbe_d[88], const int* sounds, int* provoice) {
    mbe_parms cur, prev, enhanced, unvoiced;
    char before[88] = {0};
    struct mbe_subframe_model mid;
    set_imbe_b0(before, 150);
    mbe_initMbeParms(&unvoiced, &prev, &enhanced);
    const int kind = mbe_decodeImbe4400Parms(before, &unvoiced, &prev);
    mbe_initMbeParms(&cur, &prev, &enhanced);
    const int kind2 = mbe_decodeImbe4400Parms(imbe_d, &cur, &prev);
    assert(kind == 0 && kind2 == 0);
    (void)kind;
    (void)kind2;
    assert(mbe_frame_mark(&cur) == MBE_FRAME_MARK_ONSET_COLUMNS);
    mbe_subframe_mid_model(&unvoiced, &cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI_IMBE, &mid);
    assert(same_bits(&mid.w0, &cur.w0, 1));
    int listed = 0, any = 0;
    struct mbe_subframe_model pv;
    mbe_subframe_mid_model(&unvoiced, &cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI_PROVOICE, &pv);
    *provoice = 0;
    for (int l = 1; l <= mid.L; ++l) {
        const int want = sounds[listed] == l;
        listed += want;
        assert(mid.voiced[l] == (want ? 1 : 0));
        assert(onset_harmonic_sounds(&cur, l, 1) == want);
        assert(pv.voiced[l] == onset_harmonic_sounds(&cur, l, 0));
        any |= want;
        *provoice |= pv.voiced[l] == 1;
    }
    assert(sounds[listed] == 0);
    return any;
}

/* Through the P25 data path, after two frames with no voiced band: the frame's
 * pulse train starts with the frame when a harmonic sounds at mid-frame and
 * at mid-frame when none does; ProVoice, which shares the path, alike. */
static void
check_p25_onset_train(const char imbe_d[88], int early, int provoice) {
    mbe_parms cur, prev, enhanced;
    char unvoiced[88] = {0};
    float out[160];
    set_imbe_b0(unvoiced, 150);
    mbe_initMbeParms(&cur, &prev, &enhanced);
    for (int f = 0; f < 3; ++f) {
        mbe_process_result result;
        mbe_initProcessResult(&result);
        result.flags |= provoice ? MBE_PROCESS_FLAG_PROVOICE : 0u;
        const int rc = mbe_processImbe4400Dataf(out, &result, (f < 2) ? unvoiced : imbe_d, &cur, &prev, &enhanced);
        assert(rc >= 0);
        (void)rc;
    }
    assert(mbe_frame_mark(&enhanced) == MBE_FRAME_MARK_ONSET_COLUMNS);
    const double hz = (double)enhanced.w0 * 8000.0 / (2.0 * M_PI);
    assert(fabs(cycles_apart(pulse_phase(&enhanced), cycles_of(hz, early ? 160.0 : 80.0))) < 1e-4);
    assert(all_finite(out, 160));
}

/* The bands a P25 frame after one with no voiced band starts with, as DVSI's
 * decoder plays them (MBE_FRAME_MARK_ONSET_COLUMNS): a frame voiced in its
 * first band only starts late at pitch code 56 (three harmonics up to 502.8
 * Hz at the pitch played) and early at 55 (508.1 Hz, the first column
 * covered: harmonics 1 and 2
 * sound, the third, in column 1, does not); the word 1000001100 early at 86
 * (127.5 Hz: column 5 covered, so harmonics 18 and 19, within 250 Hz below
 * it, to 23 sound, and neither band 1 nor harmonic 24, in column 6, does;
 * harmonic 18, which the word leaves unvoiced, sounds in P25's rendering,
 * whose own model voices it by the columns, and not in ProVoice's, which
 * reads the decoded voicing) and late at 92 (121.7 Hz); 1011 then unvoiced
 * bands early at 79 (column 2: harmonics 6, in P25's rendering only, to 11)
 * and late at 92, 99 and 102; and nothing above 3505 Hz (a frame voiced
 * throughout at code 0, whose 9th harmonic lies at 3.65 kHz). */
static void
test_p25_onset_columns(void) {
    static const struct {
        int b0;
        const char* word;
        int sounds[10];
    } cases[] = {
        {56, "10000000", {0}},
        {55, "1000000", {1, 2, 0}},
        {86, "1000001100", {18, 19, 20, 21, 22, 23, 0}},
        {92, "1000001100", {0}},
        {79, "101100000", {6, 7, 8, 9, 10, 11, 0}},
        {92, "1011000000", {0}},
        {99, "10110000000", {0}},
        {102, "10110000000", {0}},
        {0, "111", {1, 2, 3, 4, 5, 6, 7, 8, 0}},
    };

    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i) {
        char imbe_d[88];
        set_imbe_voicing(imbe_d, cases[i].b0, cases[i].word);
        int provoice_early;
        const int early = check_p25_onset(imbe_d, cases[i].sounds, &provoice_early);
        check_p25_onset_train(imbe_d, early, 0);
        check_p25_onset_train(imbe_d, provoice_early, 1);
    }
}

/* The onset-columns mark changes nothing after a voiced frame (the mid-frame
 * model is that of an unmarked frame: the columns read every voiced model of
 * P25's rendering, and here every band the frame voices is voiced in the frame
 * before too and sounds), and a frame played as a P25 tone model keeps its own
 * model at mid-frame. */
static void
test_p25_onset_columns_only_at_onsets(void) {
    mbe_parms cur, prev, enhanced, voiced, unvoiced;
    char imbe_d[88], before[88] = {0};
    struct mbe_subframe_model marked, plain, own;
    set_imbe_voicing(imbe_d, 86, "1000001100");
    mbe_initMbeParms(&cur, &prev, &enhanced);
    const int kind = mbe_decodeImbe4400Parms(imbe_d, &cur, &prev);
    assert(kind == 0);
    (void)kind;
    memset(before, 1, sizeof(before));
    set_imbe_b0(before, 80);
    mbe_initMbeParms(&voiced, &prev, &enhanced);
    const int kind2 = mbe_decodeImbe4400Parms(before, &voiced, &prev);
    assert(kind2 == 0);
    (void)kind2;
    mbe_parms unmarked = cur;
    mbe_set_frame_mark(&unmarked, MBE_FRAME_MARK_NONE);
    mbe_subframe_mid_model(&voiced, &cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI_IMBE, &marked);
    mbe_subframe_mid_model(&voiced, &unmarked, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI_IMBE, &plain);
    assert(same_model(&marked, &plain));
    /* Band 1, which no covered column holds, sounds at mid-frame. */
    assert(marked.voiced[1] == 1);

    /* The same frame as a tone model after a frame with no voiced band. */
    memset(before, 0, sizeof(before));
    set_imbe_b0(before, 150);
    mbe_initMbeParms(&unvoiced, &prev, &enhanced);
    const int kind3 = mbe_decodeImbe4400Parms(before, &unvoiced, &prev);
    assert(kind3 == 0);
    (void)kind3;
    mbe_set_frame_mark(&cur, MBE_FRAME_MARK_TONE);
    mbe_subframe_mid_model(&unvoiced, &cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI_IMBE, &marked);
    mbe_subframe_rendered_own_model(&cur, MBE_VOICED_SYNTHESIS_DVSI_IMBE, &own);
    assert(same_model(&marked, &own));
}

/* The quantities the onset rule rounds up to a harmonic number, the column
 * edges 505 + 500 k Hz and the same edges 250 Hz lower over the frame's
 * fundamental, lie far from a whole number at every pitch code: at least
 * 5.5e-5 of a harmonic at the pitch the P25 decoder plays, eq 46 on the 2^-19
 * grid (5.97e-5 is the least, code 152 at 2005 Hz), and 1.5e-4 at ProVoice's
 * nominal one (1.55e-4, code 36 at 2755 Hz), so that no build's arithmetic
 * moves a harmonic across an edge. The pitches are the decoder's, through its
 * own paths. */
static void
test_p25_onset_edges(void) {
    double least[2] = {1.0, 1.0};
    for (int provoice = 0; provoice < 2; ++provoice) {
        for (int b0 = 0; b0 <= 207; ++b0) {
            mbe_parms cur, prev, enhanced;
            mbe_process_result result;
            char imbe_d[88] = {0};
            float out[160];
            set_imbe_b0(imbe_d, b0);
            mbe_initMbeParms(&cur, &prev, &enhanced);
            mbe_initProcessResult(&result);
            result.flags |= provoice ? MBE_PROCESS_FLAG_PROVOICE : 0u;
            const int rc = mbe_processImbe4400Dataf(out, &result, imbe_d, &cur, &prev, &enhanced);
            assert(rc >= 0);
            (void)rc;
            for (int k = 0; k < 14; ++k) {
                const double hz = 505.0 + (500.0 * (k % 7)) - ((k < 7) ? 0.0 : 250.0);
                const double position = hz * M_PI / (4000.0 * (double)enhanced.w0);
                const double margin = fabs(position - floor(position + 0.5));
                least[provoice] = running_min(least[provoice], margin);
            }
        }
    }
    assert(least[0] > 5.5e-5 && least[0] < 6.5e-5);
    assert(least[1] > 1.5e-4 && least[1] < 2.0e-4);
}

/* The pulsed state's code tests over all 208 P25 codes at the grid pitch: each
 * decoded pitch is its own code's (mbe_imbe4400_pitch_code()), and a reserved
 * code's (b0 128..183) for mbe_imbe4400_pulsed_code(), no other's; the floats
 * next to it on either side are no code's; and neither is eq 46's nominal
 * pitch of any code (ProVoice's, and the repeat limit's reset model and the
 * initial state at b0 134's), which the counter must leave. */
static void
test_p25_code_tests_on_the_grid(void) {
    for (int b0 = 0; b0 <= 207; ++b0) {
        const float w0 = decoded_pitch(0, b0);
        const int code = mbe_imbe4400_pitch_code(w0), pulsed = mbe_imbe4400_pulsed_code(w0);
        assert(code == b0);
        assert(pulsed == ((b0 >= 128 && b0 <= 183) ? b0 - 128 : -1));
        const float below = nextafterf(w0, 0.0f), above = nextafterf(w0, 1.0f);
        const int codes_beside[4] = {mbe_imbe4400_pitch_code(below), mbe_imbe4400_pitch_code(above),
                                     mbe_imbe4400_pulsed_code(below), mbe_imbe4400_pulsed_code(above)};
        for (int i = 0; i < 4; ++i) {
            assert(codes_beside[i] == -1);
        }
        const float nominal = mbe_round_to_float((float)(4 * M_PI) / (float)((float)b0 + 39.5));
        const int nominal_code = mbe_imbe4400_pitch_code(nominal), nominal_pulsed = mbe_imbe4400_pulsed_code(nominal);
        assert(nominal_code == -1 && nominal_pulsed == -1);
    }
    mbe_parms cur, prev, enhanced;
    mbe_initMbeParms(&cur, &prev, &enhanced);
    const int initial_code = mbe_imbe4400_pitch_code(cur.w0);
    assert(initial_code == -1);
}

/* ---- D-STAR's and P25's mid-frame voicing by 500 Hz columns ---- */

/* M(k) of the mid-frame rule from two frames' column samples s[0..8]. */
static int
rule_column(const int p[9], const int c[9], int k) {
    return (p[k] && c[k]) || ((p[k] != c[k]) && (p[k + 1] != c[k + 1]));
}

/* Bit `band` (0 for 0-1 kHz) of a D-STAR voicing word b1. */
static int
dstar_bit(int b1, int band) {
    return (b1 >> (3 - band)) & 1;
}

/* A D-STAR frame's voicing at its harmonic nearest angular frequency w, from
 * its word as the decoder voices a harmonic: its 1 kHz band's bit or that of
 * the band 250 Hz above it. */
static int
dstar_word_state(const mbe_parms* mp, int b1, double w) {
    const int n = (int)fmin(fmax(floor(w / (double)mp->w0 + 0.5), 1.0), (double)mp->L);
    const double hz = (double)n * (double)mp->w0 * 8000.0 / (2.0 * M_PI);
    const int own = (int)fmin(floor(away_from_whole(hz / 1000.0)), 3.0);
    const int above = (int)fmin(floor(away_from_whole((hz + 250.0) / 1000.0)), 3.0);
    return dstar_bit(b1, own) | dstar_bit(b1, above);
}

/* The mid-frame state of harmonic l of the mid-frame model of pitch w0
 * between a D-STAR frame of word `before` and one of word `now`, from the
 * rule's statement on the words: both columns of each 1 kHz band take its
 * bit; a frame with no voiced band after a voiced one holds by the columns
 * only when it lacks a pitch (`pitch_absent`), else is unvoiced; a band in the
 * same state in both frames keeps it; one that changes is voiced if and only
 * if M(k) or M(k'), k and k' the columns of its frequency and of 250 Hz more. */
static int
dstar_rule_state(const mbe_parms* prev, int before, const mbe_parms* cur, int now, int pitch_absent, double w0, int l) {
    const double w = w0 * l;
    const int a = dstar_word_state(prev, before, w), b = dstar_word_state(cur, now, w);
    if ((now == 0 && !pitch_absent) || a == b) {
        return b;
    }
    int p[9] = {0}, c[9] = {0};
    for (int k = 0; k < 8; ++k) {
        p[k] = dstar_bit(before, k / 2);
        c[k] = dstar_bit(now, k / 2);
    }
    const double hz = w * 8000.0 / (2.0 * M_PI);
    const int k = (int)fmin(floor(away_from_whole(hz / 500.0)), 7.0);
    const int k2 = (int)fmin(floor(away_from_whole((hz + 250.0) / 500.0)), 7.0);
    return rule_column(p, c, k) || rule_column(p, c, k2);
}

/* A D-STAR frame of pitch code b0 and word b1 as the decoder gives it. */
static void
dstar_frame(mbe_parms* mp, int b0, int b1) {
    mbe_parms prev, enhanced;
    char ambe_d[49];
    set_ambe2400(ambe_d, b0, b1);
    mbe_initMbeParms(mp, &prev, &enhanced);
    const int kind = mbe_decodeAmbe2400Parms(ambe_d, mp, &prev);
    assert(kind == 0);
    (void)kind;
}

/* The pitch codes of the D-STAR pairs: the same code (the highest pitch, 418
 * Hz at b0 0, where a band holds two or three harmonics, and lower ones), and
 * steps of pitch between the two frames. The second frame of each pair at a
 * code outside 64..119, where a frame with no voiced band lacks a pitch. */
static const int k_dstar_pairs[][2] = {{0, 0}, {1, 1},   {12, 12}, {40, 40}, {60, 60},  {123, 123},
                                       {0, 9}, {20, 34}, {50, 30}, {35, 60}, {123, 34}, {90, 120}};

/* Every pair of D-STAR words at each pair of pitch codes: the mid-frame
 * model's voicing is the rule's on the words (dstar_rule_state()), in D-STAR's
 * rendering; in the rate-33 rendering it is this frame's voicing, held from the
 * frame before through a frame lacking a pitch when that frame is voiced at its
 * harmonic at or next above 505 Hz, as before the columns. The words' pairs
 * include every one of the table in docs/dvsi-parity.md, an onset of each of
 * the fifteen voiced words, and each followed by a frame with no voiced band. */
static void
test_dstar_mid_columns_by_words(void) {
    for (size_t i = 0; i < sizeof(k_dstar_pairs) / sizeof(k_dstar_pairs[0]); ++i) {
        for (int before = 0; before < 16; ++before) {
            for (int now = 0; now < 16; ++now) {
                mbe_parms prev, cur;
                struct mbe_subframe_model mid, r33;
                dstar_frame(&prev, k_dstar_pairs[i][0], before);
                dstar_frame(&cur, k_dstar_pairs[i][1], now);
                const int pitch_absent = now == 0;
                assert((mbe_frame_mark(&cur) == MBE_FRAME_MARK_PITCH_ABSENT) == pitch_absent);
                mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI, &mid);
                mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450,
                                       &r33);
                for (int l = 1; l <= mid.L; ++l) {
                    assert(mid.voiced[l] == dstar_rule_state(&prev, before, &cur, now, 1, (double)mid.w0, l));
                }
                const int held = pitch_absent && reference_holds_505(&prev);
                for (int l = 1; l <= r33.L; ++l) {
                    const double w = (double)r33.w0 * l;
                    assert(r33.voiced[l]
                           == (held ? dstar_word_state(&prev, before, w) : dstar_word_state(&cur, now, w)));
                }
            }
        }
    }
}

/* Whether every harmonic of the mid-frame model between [lo, hi) Hz has the
 * state `voiced`, and one at least lies there. */
static int
mid_voiced_in(const struct mbe_subframe_model* mid, double lo, double hi, int voiced) {
    int seen = 0, all = 1;
    for (int l = 1; l <= mid->L; ++l) {
        const double hz = (double)mid->w0 * l * 8000.0 / (2.0 * M_PI);
        if (hz >= lo && hz < hi) {
            seen = 1;
            all &= mid->voiced[l] == voiced;
        }
    }
    return seen && all;
}

/* D-STAR's mid-frame model between two words at pitch code b0. */
static void
dstar_mid(struct mbe_subframe_model* mid, int b0, int before, int now) {
    mbe_parms prev, cur;
    dstar_frame(&prev, b0, before);
    dstar_frame(&cur, b0, now);
    mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI, mid);
}

/* The cases of the table that the rule turns on, at b0 45 (212 Hz), each
 * frame's voicing reaching 250 Hz below its voiced bands as the decoder's
 * does: a column that changes under one that changes too is voiced at
 * mid-frame, and the top column of the run of changing columns is not,
 * whatever stands above it (1101 -> 1111 and 1111 -> 1101: column 5, under
 * column 6 voiced in both frames, starts late, or is let go, from 2500 to 2750
 * Hz, while column 4 below it starts early, or is held); a column whose upper
 * neighbour changes the other way is voiced (1000 -> 0100: column 1, where the
 * frame's own voicing ends, held to 750 Hz; columns 2 and 3 of the band
 * turning on start early and late). An onset starts the top column of each
 * voiced region late (0000 -> 1110: column 5); a frame lacking a pitch holds
 * the columns before it but the top one (1100 -> 0000: column 3 let go). */
static void
test_dstar_mid_columns_table(void) {
    struct mbe_subframe_model mid;
    dstar_mid(&mid, 45, 0xD, 0xF);
    assert(mid_voiced_in(&mid, 2000.0, 2500.0, 1) && mid_voiced_in(&mid, 2500.0, 2750.0, 0));
    assert(mid_voiced_in(&mid, 2750.0, 3700.0, 1));
    dstar_mid(&mid, 45, 0xF, 0xD);
    assert(mid_voiced_in(&mid, 2000.0, 2500.0, 1) && mid_voiced_in(&mid, 2500.0, 2750.0, 0));
    dstar_mid(&mid, 45, 0x8, 0x4);
    assert(mid_voiced_in(&mid, 0.0, 1500.0, 1) && mid_voiced_in(&mid, 1500.0, 2000.0, 0));
    dstar_mid(&mid, 45, 0x0, 0xE);
    assert(mid_voiced_in(&mid, 0.0, 2500.0, 1) && mid_voiced_in(&mid, 2500.0, 3000.0, 0));
    dstar_mid(&mid, 45, 0xC, 0x0);
    assert(mid_voiced_in(&mid, 0.0, 1500.0, 1) && mid_voiced_in(&mid, 1500.0, 2000.0, 0));
    /* A frame with no voiced band at a code DVSI's encoder keeps for such
     * frames (b0 100) holds nothing. */
    mbe_parms prev, cur;
    dstar_frame(&prev, 45, 0xF);
    dstar_frame(&cur, 100, 0x0);
    mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI, &mid);
    assert(!mid.any_voiced && mid.L >= 1);
}

/* The band (1..K) of a P25 frame's harmonic n: three harmonics each, the last
 * band the rest. */
static int
p25_band(const mbe_parms* mp, int n) {
    const int band = (n + 2) / 3;
    return (band > mp->K) ? mp->K : band;
}

/* A P25 frame's voicing at harmonic n by its word (band 1 first; an empty
 * word for none), unvoiced past L. */
static int
p25_word_voiced(const mbe_parms* mp, const char* word, int n) {
    if (n < 1 || n > mp->L) {
        return 0;
    }
    const int band = p25_band(mp, n);
    return band >= 1 && (size_t)band <= strlen(word) && word[band - 1] == '1';
}

/* A P25 frame's column samples from its word: harmonic 1, then the harmonic
 * at or next above 505 + 500 (k - 1) Hz, unvoiced past L; in a frame of more
 * than 36 harmonics whose last band is voiced and band 11 is not, the last
 * band read as unvoiced. */
static void
p25_word_samples(const mbe_parms* mp, const char* word, int s[9]) {
    const double f0 = (double)mp->w0 * 8000.0 / (2.0 * M_PI);
    const int excepted = mp->L > 36 && strlen(word) == 12 && word[11] == '1' && word[10] != '1';
    memset(s, 0, 9 * sizeof(int));
    s[0] = p25_word_voiced(mp, word, 1);
    for (int k = 1; k < 8; ++k) {
        const int n = (int)ceil(away_from_whole((505.0 + 500.0 * (k - 1)) / f0));
        s[k] = p25_word_voiced(mp, word, n) && !(excepted && p25_band(mp, n) == 12);
    }
}

/* Column k of P25's columns (0..7) holding `hz`. */
static int
p25_word_column(double hz) {
    int k = 0;
    for (int i = 0; i < 7; ++i) {
        k += hz >= 505.0 + 500.0 * i;
    }
    return k;
}

/* A P25 frame's state at its harmonic n as its own model plays it: in P25's
 * rendering (`own`), a frame whose word voices a band by the columns of the
 * word's samples (the column of the harmonic's frequency or of 250 Hz more);
 * else, and in ProVoice's rendering, the word's. */
static int
p25_word_own(const mbe_parms* mp, const char* word, int n, const int s[9], int own) {
    if (!own || strchr(word, '1') == NULL) {
        return p25_word_voiced(mp, word, n);
    }
    const double hz = (double)n * (double)mp->w0 * 8000.0 / (2.0 * M_PI);
    return s[p25_word_column(hz)] || s[p25_word_column(hz + 250.0)];
}

/* The mid-frame states of P25's rule on the words of two frames (an empty
 * word for a frame with no voiced band), the mid-frame model of pitch w0 and
 * L harmonics, into want[1..L]: in P25's rendering (`own`) each frame's state
 * as its own model plays it, by the columns (p25_word_own()), in ProVoice's
 * as the word gives it. */
static void
p25_rule_states(const mbe_parms* prev, const char* before, const mbe_parms* cur, const char* now, double w0, int L,
                int own, int want[57]) {
    int p[9], c[9];
    p25_word_samples(prev, before, p);
    p25_word_samples(cur, now, c);
    for (int l = 1; l <= L; ++l) {
        const double w = w0 * l;
        const int na = (int)fmin(fmax(floor(w / (double)prev->w0 + 0.5), 1.0), (double)prev->L);
        const int nb = (int)fmin(fmax(floor(w / (double)cur->w0 + 0.5), 1.0), (double)cur->L);
        const int a = p25_word_own(prev, before, na, p, own), b = p25_word_own(cur, now, nb, c, own);
        const double hz = w * 8000.0 / (2.0 * M_PI);
        int k = 0, k2 = 0;
        for (int i = 0; i < 7; ++i) {
            k += hz >= 505.0 + 500.0 * i;
            k2 += hz + 250.0 >= 505.0 + 500.0 * i;
        }
        want[l] = (a == b) ? b : (rule_column(p, c, k) || rule_column(p, c, k2));
    }
}

/* A P25 frame of pitch code b0 and voicing word `word` ("" or all '0': none). */
static void
p25_frame(mbe_parms* mp, int b0, const char* word) {
    mbe_parms prev, enhanced;
    char imbe_d[88] = {0};
    if (strchr(word, '1') != NULL) {
        set_imbe_voicing(imbe_d, b0, word);
    } else {
        set_imbe_b0(imbe_d, b0);
    }
    mbe_initMbeParms(mp, &prev, &enhanced);
    const int kind = mbe_decodeImbe4400Parms(imbe_d, mp, &prev);
    assert(kind == 0);
    (void)kind;
}

/* Two P25 frames: pitch codes and words (an empty word: no voiced band), and
 * whether the mid-frame model has a voiced band. */
static const struct {
    int b0[2];
    const char* word[2];
    int any;
} k_p25_pairs[] = {
    /* Onsets: column 5 covered, its harmonics and those 250 Hz below it
     * sound; a frame voiced to 502.8 Hz covers nothing; the isolated last band
     * of a short frame (L 9, word 001, a single tone's at b0 2) covers column 5. */
    {{150, 86}, {"", "1000001100"}, 1},
    {{150, 56}, {"", "10000000"}, 0},
    {{150, 2}, {"", "001"}, 1},
    /* P25's exception: an isolated voiced last band in a frame of 37
     * harmonics (b0 120) reads unvoiced in the columns, so that column 6 is not
     * covered; not with band 11 voiced too, nor in a frame of 36 (b0 116). */
    {{150, 120}, {"", "111111111101"}, 1},
    {{150, 120}, {"", "111111111111"}, 1},
    {{150, 116}, {"", "111111111101"}, 1},
    {{120, 120}, {"100000000000", "100000000001"}, 1},
    {{116, 116}, {"100000000000", "100000000001"}, 1},
    /* Frames lacking a pitch (b0 25): a frame voiced from column 2 (its 505 Hz
     * harmonic unvoiced) holds its covered columns; one voiced in isolated
     * bands only covers none and holds nothing. */
    {{86, 25}, {"0011110000", ""}, 1},
    {{97, 25}, {"10000000000", ""}, 0},
    {{76, 25}, {"100010000", ""}, 0},
    {{120, 25}, {"111111111101", ""}, 1},
    /* Inside voiced runs, both ways, with pitch steps. */
    {{86, 86}, {"1111110000", "1111111100"}, 1},
    {{86, 86}, {"1111111100", "1111110000"}, 1},
    {{60, 80}, {"11111100", "111011110"}, 1},
    {{100, 40}, {"10101010101", "011101"}, 1},
};

/* P25's mid-frame voicing by columns, against the rule's statement on the
 * voicing words (p25_rule_states()); in the rate-33 rendering this frame's
 * voicing, held from the frame before through a frame lacking a pitch when
 * that frame is voiced at its harmonic at or next above 505 Hz, as before
 * the columns. */
static void
test_p25_mid_columns_by_words(void) {
    for (size_t i = 0; i < sizeof(k_p25_pairs) / sizeof(k_p25_pairs[0]); ++i) {
        mbe_parms prev, cur;
        struct mbe_subframe_model mid, r33;
        int want[57];
        p25_frame(&prev, k_p25_pairs[i].b0[0], k_p25_pairs[i].word[0]);
        p25_frame(&cur, k_p25_pairs[i].b0[1], k_p25_pairs[i].word[1]);
        mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI_IMBE, &mid);
        p25_rule_states(&prev, k_p25_pairs[i].word[0], &cur, k_p25_pairs[i].word[1], (double)mid.w0, mid.L, 1, want);
        for (int l = 1; l <= mid.L; ++l) {
            assert(mid.voiced[l] == want[l]);
        }
        assert(mid.any_voiced == k_p25_pairs[i].any);
        mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450, &r33);
        const int held = !reference_voiced(&cur) && mbe_frame_mark(&cur) == MBE_FRAME_MARK_PITCH_ABSENT
                         && reference_holds_505(&prev);
        const mbe_parms* source = held ? &prev : &cur;
        const char* word = held ? k_p25_pairs[i].word[0] : k_p25_pairs[i].word[1];
        for (int l = 1; l <= r33.L; ++l) {
            const int m = (int)fmin(fmax(floor((double)r33.w0 * l / (double)source->w0 + 0.5), 1.0), (double)source->L);
            assert(r33.voiced[l] == p25_word_voiced(source, word, m));
        }
    }
}

/* The exception's harmonics, and where the rule does not apply in P25's
 * rendering. At an onset of word 111111111101 (band 11 unvoiced) a frame of 37
 * harmonics (b0 120, 100.3 Hz) reads its last band as unvoiced: column 6 is not
 * covered, so harmonic 29 (2909 Hz, column 5) sounds at mid-frame and 30 to
 * 34 (from 3009 Hz) do not; with band 11 voiced too it reads its last band,
 * column 6 is covered, and harmonics 30 to 34 sound; a frame of 36 (b0 116,
 * 103.1 Hz) reads it, and harmonic 30 (3093 Hz) sounds. A frame after a speech
 * model marked MBE_FRAME_MARK_TONE, which the decoder's own test refuses,
 * takes the rule as after the same model unmarked (the mark of the model
 * before is caller state, and the columns' rule reads no mark of that model;
 * after a model the test accepts, P25's rendering takes the frame's own model
 * at mid-frame instead, test_p25_tone_model_forgeries), and a frame
 * with no voiced band that does not lack a pitch holds nothing. */
static void
test_p25_mid_columns_cases(void) {
    mbe_parms prev, cur, tone;
    struct mbe_subframe_model mid, own;
    p25_frame(&prev, 150, "");
    p25_frame(&cur, 120, "111111111101");
    mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI_IMBE, &mid);
    assert(cur.L == 37 && mid.voiced[29] == 1 && mid.voiced[30] == 0 && mid.voiced[34] == 0);
    p25_frame(&cur, 120, "111111111111");
    mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI_IMBE, &mid);
    assert(mid.voiced[30] == 1 && mid.voiced[34] == 1);
    p25_frame(&cur, 116, "111111111101");
    mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI_IMBE, &mid);
    assert(cur.L == 36 && mid.voiced[30] == 1);

    /* The frame before marked as a tone model is read in the columns as any
     * model: a voiced frame after it, and a frame lacking a pitch (held by the
     * columns the model covers), take the mid-frame model of the same pair
     * with the mark not there, and the rule's voicing. */
    p25_frame(&tone, 86, "1111110000");
    mbe_parms plain = tone;
    mbe_set_frame_mark(&tone, MBE_FRAME_MARK_TONE);

    static const struct {
        int b0;
        const char* word;
    } after[3] = {{86, "1111111100"}, {25, ""}, {150, ""}};

    for (int i = 0; i < 3; ++i) {
        int want[57];
        p25_frame(&cur, after[i].b0, after[i].word);
        mbe_subframe_mid_model(&tone, &cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI_IMBE, &mid);
        mbe_subframe_mid_model(&plain, &cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI_IMBE, &own);
        assert(same_model(&mid, &own));
        p25_rule_states(&plain, "1111110000", &cur, after[i].word, (double)mid.w0, mid.L, 1, want);
        const int by_columns = i < 2; /* b0 150 is a code kept for frames with no voiced band */
        for (int l = 1; l <= mid.L; ++l) {
            assert(!by_columns || mid.voiced[l] == want[l]);
        }
        assert(mid.any_voiced == by_columns);
    }
}

/* The positions D-STAR's columns are read at, l 16 f0 with f0 the stored
 * pitch over 2 pi in float (as the synthesis forms it), lie far from a whole
 * number and from a half at every D-STAR pitch code the decoder plays voiced
 * (b0 0..123; b0 124's silence model has no voiced band, and the columns are
 * not read at its pitch: next to a voiced frame the mid-frame pitch is that
 * frame's), at least 1.1e-4 of a column from a whole number (1.22e-4, b0 80,
 * harmonic 4) and 1.5e-5 from a half (b0 122, harmonic 49, a code that plays
 * the law's pitch: 2.00e-5 in IEEE builds, 1.81e-5 where the decoder's
 * stored pitch rounds an ulp otherwise, with fast-math and in 32-bit x87
 * builds); so no build's arithmetic moves a harmonic to another column. The
 * stored pitch is the one the code plays (mbe_ambe2400_code_pitch()), while the
 * decoder voiced the frame at the code's nominal pitch (mbe_ambe2400_f0()):
 * the two give every harmonic the same own column, and the same column of 250
 * Hz above it but at b0 23, harmonic 11 (6.49970 + 0.5 at the played pitch,
 * 6.50003 + 0.5 at the nominal one: columns 6 and 7, both in the 1 kHz band
 * 3, so the decoded voicing and the band the synthesis samples are the same,
 * and the columns' rule voices that harmonic by its own column 6, M(6) being
 * voiced wherever band 3 changes). The pitches are the decoder's, through its
 * own path. */
static void
test_dstar_column_edges(void) {
    double least_whole = 1.0, least_half = 1.0;
    int reach_apart = 0;
    for (int b0 = 0; b0 <= 123; ++b0) {
        mbe_parms mp;
        dstar_frame(&mp, b0, 0xF);
        const volatile float f0 = mp.w0 / (2.0f * (float)M_PI);
        const float decoder_f0 = mbe_ambe2400_f0(b0);
        for (int l = 1; l <= mp.L; ++l) {
            const volatile float position = (float)l * 16.0f * f0;
            const volatile float decoder_position = (float)l * 16.0f * decoder_f0;
            const volatile float above = position + 0.5f;
            const volatile float decoder_above = decoder_position + 0.5f;
            const int own = (int)position, decoder_own = (int)decoder_position;
            const int reach = (int)above, decoder_reach = (int)decoder_above;
            assert(own == decoder_own);
            if (reach != decoder_reach) {
                assert(b0 == 23 && l == 11 && reach == 6 && decoder_reach == 7);
                reach_apart++;
            }
            const double x = (double)position;
            least_whole = running_min(least_whole, fabs(x - floor(x + 0.5)));
            least_half = running_min(least_half, fabs(x + 0.5 - floor(x + 1.0)));
        }
    }
    assert(reach_apart == 1);
    (void)reach_apart;
    assert(least_whole > 1.1e-4 && least_whole < 1.3e-4);
    assert(least_half > 1.5e-5 && least_half < 2.2e-5);
}

/* A stream of decoded models, each rendered (the voiced part, at unit gain)
 * and, from the same state, advanced unrendered: the two leave the same pulse
 * train and mark after every frame. The pulse phase after each frame goes to
 * phase[]. */
static void
render_and_advance(const mbe_parms* frames, int count, enum mbe_voiced_synthesis rendering, double phase[]) {
    mbe_parms rendered, advanced;
    float out[160];
    fresh_stream(&rendered);
    advanced = rendered;
    for (int f = 0; f < count; ++f) {
        mbe_parms next = with_model(&advanced, &frames[f]);
        mbe_set_frame_mark(&next, mbe_frame_mark(&frames[f]));
        mbe_advance_subframes(&next, &advanced, MBE_SYNTHESIS_CONTINUES, rendering);
        advanced = next;
        next_frame_as(out, &rendered, &frames[f], 0, rendering);
        assert(all_finite(out, 160));
        assert(same_bits(rendered.noiseOverlap, advanced.noiseOverlap, 96));
        assert(same_bits(&rendered.PHIl[0], &advanced.PHIl[0], 1));
        phase[f] = pulse_phase(&rendered);
    }
}

static double
hz_of(const mbe_parms* mp) {
    return (double)mp->w0 * 8000.0 / (2.0 * M_PI);
}

/* A frame voiced only above its first band, then a frame with no voiced band
 * lacking a pitch, then a voiced frame (D-STAR: b1 0100 at b0 123, b0 34 with
 * b1 0000, b1 0111 at b0 115, as DVSI's vectors hold them before the onsets
 * that showed the hold): the voiced frame's column 2 holds through the first
 * half of the frame lacking a pitch, so the pulse train runs on through it at
 * the voiced frame's pitch and the frame after continues it. With the frame
 * between at a code DVSI's encoder keeps for frames with no voiced band
 * (b0 80), nothing holds and the train starts afresh. P25 alike: a frame
 * voiced from 1005 Hz (word 0011110000 at b0 86) holds its covered columns
 * through a frame lacking a pitch (b0 25); one voiced in isolated bands only
 * (word 10000000000 at b0 97) covers none, and the train starts afresh, as
 * DVSI's P25 decoder starts it after such frames. Rendering and advancing
 * leave the same train throughout. */
static void
test_train_through_held_columns(void) {
    double phase[4];
    mbe_parms frames[4];
    for (int cut = 0; cut < 2; ++cut) {
        dstar_frame(&frames[0], 123, 0x4);
        frames[1] = frames[0];
        dstar_frame(&frames[2], cut ? 80 : 34, 0x0);
        dstar_frame(&frames[3], 115, 0x7);
        render_and_advance(frames, 4, MBE_VOICED_SYNTHESIS_DVSI, phase);
        const double through = cut ? 0.0 : phase[1] + cycles_of(hz_of(&frames[1]), 160.0);
        assert(fabs(cycles_apart(phase[2], through)) < 1e-4);
        assert(fabs(cycles_apart(phase[3], through + cycles_of(hz_of(&frames[3]), 160.0))) < 1e-4);
        assert(cut || fabs(cycles_apart(phase[2], 0.0)) > 0.01);
    }

    static const struct {
        int b0;
        const char* word;
        int held;
    } p25[2] = {{86, "0011110000", 1}, {97, "10000000000", 0}};

    for (int i = 0; i < 2; ++i) {
        p25_frame(&frames[0], p25[i].b0, p25[i].word);
        frames[1] = frames[0];
        p25_frame(&frames[2], 25, "");
        p25_frame(&frames[3], 86, "1111111100");
        render_and_advance(frames, 4, MBE_VOICED_SYNTHESIS_DVSI_IMBE, phase);
        const double through = p25[i].held ? phase[1] + cycles_of(hz_of(&frames[1]), 160.0) : 0.0;
        assert(fabs(cycles_apart(phase[2], through)) < 1e-4);
        assert(fabs(cycles_apart(phase[3], through + cycles_of(hz_of(&frames[3]), 160.0))) < 1e-4);
        assert(!p25[i].held || fabs(cycles_apart(phase[2], 0.0)) > 0.01);
    }
}

/* The mid-frame model's band nearest harmonic l of a 151 Hz frame, between
 * `prev` and `cur` (both at 151 Hz), the way `rendering` says. */
static int
mid_band(const mbe_parms* prev, const mbe_parms* cur, enum mbe_voiced_synthesis rendering, int l) {
    struct mbe_subframe_model mid;
    mbe_subframe_mid_model(prev, cur, 0, MBE_SYNTHESIS_CONTINUES, rendering, &mid);
    assert(mid.L == cur->L);
    return mid.voiced[l];
}

/* A band that plays nothing (BAND_NONE: a caller's voicing that is neither 0
 * nor 1) in either frame plays nothing at mid-frame where the columns decide
 * (the rule has no state to compare), so that wherever the frame whose voicing
 * stood at mid-frame before had such a band, it still plays nothing: inside a
 * voiced run, at an onset (the frame before, with no voiced band, holding one)
 * and through a frame lacking a pitch. In the rate-33 rendering this frame's
 * band stands, as before. Pitches that are not positive and normal, and
 * harmonic counts outside 1..56, give a mid-frame model with no voiced band. */
static void
test_mid_columns_bands_with_no_state(void) {
    static const enum mbe_voiced_synthesis renderings[2] = {MBE_VOICED_SYNTHESIS_DVSI, MBE_VOICED_SYNTHESIS_DVSI_IMBE};

    for (int r = 0; r < 2; ++r) {
        for (int which = 0; which < 3; ++which) {
            mbe_parms prev, cur;
            set_model(&prev, 151.0, 24, 24, 16.0f);
            set_model(&cur, 151.0, 24, 12, 16.0f);
            prev.Vl[18] = (which != 1) ? 7 : 1;
            cur.Vl[18] = (which != 0) ? -1 : 0;
            assert(mid_band(&prev, &cur, renderings[r], 18) == 2);
            assert(mid_band(&prev, &cur, renderings[r], 17) != 2);
            assert(mid_band(&prev, &cur, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450, 18) == ((which != 0) ? 2 : 0));
        }
        mbe_parms prev, cur;
        set_model(&prev, 151.0, 24, 0, 16.0f);
        prev.Vl[5] = 1000000;
        set_model(&cur, 151.0, 24, 24, 16.0f);
        assert(mid_band(&prev, &cur, renderings[r], 5) == 2 && mid_band(&prev, &cur, renderings[r], 4) == 1);
        set_model(&prev, 151.0, 24, 24, 16.0f);
        set_model(&cur, 151.0, 24, 0, 16.0f);
        cur.Vl[3] = 2;
        mbe_set_frame_mark(&cur, MBE_FRAME_MARK_PITCH_ABSENT);
        assert(mid_band(&prev, &cur, renderings[r], 3) == 2 && mid_band(&prev, &cur, renderings[r], 2) == 1);
    }
    static const uint32_t w0_bits[] = {0x7FC00000u, 0x7F800000u, 0x00000000u, 0x00000001u, 0x007FFFFFu, 0xBF000000u};
    static const int counts[] = {0, -1, 57, 1000};
    for (int r = 0; r < 3; ++r) {
        static const enum mbe_voiced_synthesis all[3] = {MBE_VOICED_SYNTHESIS_DVSI, MBE_VOICED_SYNTHESIS_DVSI_IMBE,
                                                         MBE_VOICED_SYNTHESIS_DVSI_AMBE2450};

        for (int which = 0; which < 2; ++which) {
            for (size_t i = 0; i < sizeof(w0_bits) / sizeof(w0_bits[0]); ++i) {
                mbe_parms frames[2];
                struct mbe_subframe_model mid;
                set_model(&frames[0], 151.0, 24, 24, 16.0f);
                set_model(&frames[1], 183.0, 20, 6, 16.0f);
                memcpy(&frames[which].w0, &w0_bits[i], sizeof(float));
                mbe_subframe_mid_model(&frames[0], &frames[1], 0, MBE_SYNTHESIS_CONTINUES, all[r], &mid);
                assert(!mid.any_voiced);
            }
            for (size_t i = 0; i < sizeof(counts) / sizeof(counts[0]); ++i) {
                mbe_parms frames[2];
                struct mbe_subframe_model mid;
                set_model(&frames[0], 151.0, 24, 24, 16.0f);
                set_model(&frames[1], 183.0, 20, 6, 16.0f);
                frames[which].L = counts[i];
                mbe_subframe_mid_model(&frames[0], &frames[1], 0, MBE_SYNTHESIS_CONTINUES, all[r], &mid);
                assert(!mid.any_voiced && mid.L == 0);
            }
        }
    }
}

/* Every mark (and a stored value that is none) in the frame before, in this
 * frame or in both, in each subframe rendering, over pairs of frames the
 * columns read (a voiced run with bands turning on and off and a pitch step;
 * an onset; a frame with no voiced band after a voiced one; a P25-like frame of
 * 37 harmonics with an isolated last band), at pitches from 101.3 to 183 Hz
 * (pitches at the edges of what a float holds are test_untrusted_mid_voicing_marks'
 * and test_mid_columns_bands_with_no_state's): the mid-frame voicing is the reference's
 * (reference_mid_voicing(); a frame marked as a tone model or as holding the
 * previous model takes a frame's own model), and the frame renders finite
 * samples and state, rendered and advanced alike (the sanitizer build runs
 * this). */
static void
test_marks_with_columns(void) {
    static const float marks[] = {0.0f, 1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f, 7.0f, 80.0f, 5.5f};

    static const struct {
        double hz[2];
        int L[2], voiced[2];
    } pairs[] = {{{151.0, 183.0}, {24, 20}, {20, 9}},
                 {{183.0, 151.0}, {20, 24}, {9, 20}},
                 {{151.0, 151.0}, {24, 24}, {0, 17}},
                 {{151.0, 151.0}, {24, 24}, {13, 0}},
                 {{101.3, 101.3}, {37, 37}, {6, 37}}};

    static const enum mbe_voiced_synthesis renderings[3] = {MBE_VOICED_SYNTHESIS_DVSI, MBE_VOICED_SYNTHESIS_DVSI_IMBE,
                                                            MBE_VOICED_SYNTHESIS_DVSI_AMBE2450};

    for (size_t p = 0; p < sizeof(pairs) / sizeof(pairs[0]); ++p) {
        for (size_t m = 0; m < sizeof(marks) / sizeof(marks[0]); ++m) {
            for (int where = 0; where < 3; ++where) {
                for (int r = 0; r < 3; ++r) {
                    mbe_parms last, model;
                    float out[160];
                    fresh_stream(&last);
                    set_model(&model, pairs[p].hz[0], pairs[p].L[0], pairs[p].voiced[0], 16.0f);
                    next_frame_as(out, &last, &model, 0, renderings[r]);
                    set_model(&model, pairs[p].hz[1], pairs[p].L[1], pairs[p].voiced[1], 16.0f);
                    if (p == 4) {
                        model.Vl[33] = 0;
                    }
                    if (where != 1) {
                        memcpy(&last.PHIl[0], &marks[m], sizeof(float));
                    }
                    if (where != 0) {
                        memcpy(&model.PHIl[0], &marks[m], sizeof(float));
                    }
                    mbe_parms cur = with_model(&last, &model);
                    memcpy(&cur.PHIl[0], &model.PHIl[0], sizeof(float));
                    struct mbe_subframe_model mid, own;
                    const enum mbe_frame_mark mark = mbe_frame_mark(&cur);
                    /* A late onset as the synthesis passes it: in the rate-33
                     * rendering whatever the frame before, in the others after a
                     * frame with no voiced band. */
                    const int late =
                        mark == MBE_FRAME_MARK_LATE_ONSET
                        && (renderings[r] == MBE_VOICED_SYNTHESIS_DVSI_AMBE2450 || !reference_voiced(&last));
                    mbe_subframe_mid_model(&last, &cur, late, MBE_SYNTHESIS_CONTINUES, renderings[r], &mid);
                    if (mark == MBE_FRAME_MARK_TONE || mark == MBE_FRAME_MARK_PREVIOUS_HELD) {
                        mbe_subframe_rendered_own_model((mark == MBE_FRAME_MARK_TONE) ? &cur : &last, renderings[r],
                                                        &own);
                        assert(same_model(&mid, &own));
                    } else {
                        unsigned char want[57] = {0};
                        reference_mid_voicing(&last, &cur, (double)mid.w0, mid.L, renderings[r], want);
                        for (int l = 1; l <= mid.L; ++l) {
                            assert(mid.voiced[l] == want[l]);
                        }
                    }
                    mbe_parms advanced = cur;
                    mbe_advance_subframes(&advanced, &last, MBE_SYNTHESIS_CONTINUES, renderings[r]);
                    mbe_parms rendered = cur;
                    memset(out, 0, sizeof(out));
                    mbe_synthesize_subframes(out, &rendered, &last, NULL, 1.0f, MBE_SYNTHESIS_CONTINUES, renderings[r]);
                    assert(all_finite(out, 160) && all_finite(rendered.noiseOverlap, 96));
                    assert(same_bits(rendered.noiseOverlap, advanced.noiseOverlap, 96));
                    assert(same_bits(&rendered.PHIl[0], &advanced.PHIl[0], 1));
                }
            }
        }
    }
}

/* One frame of a codec's data path: 0 D-STAR, 1 P25, 2 rate 33. */
static void
codec_frame(int codec, const char* bits, float out[160], mbe_parms* cur, mbe_parms* prev, mbe_parms* enhanced) {
    mbe_process_result result;
    mbe_initProcessResult(&result);
    int rc;
    if (codec == 0) {
        rc = mbe_processAmbe2400Dataf(out, &result, bits, cur, prev, enhanced);
    } else if (codec == 1) {
        rc = mbe_processImbe4400Dataf(out, &result, bits, cur, prev, enhanced);
    } else {
        rc = mbe_processAmbe2450Dataf(out, &result, bits, cur, prev, enhanced);
    }
    assert(rc >= 0);
    (void)rc;
    assert(all_finite(out, 160));
}

/* A rate-33 voice frame of pitch code b0 and V/UV row `row`. */
static void
set_ambe2450(char ambe_d[49], int b0, int row) {
    int b[9] = {b0, row, 20, 100, 30, 10, 5, 5, 3};
    mbe_ambe2450_pack(b, ambe_d);
}

/* Every mark (and a stored value that is none) in each of a stream's three
 * states (cur_mp, prev_mp, prev_mp_enhanced), through each codec's data path:
 * after voiced frames, a frame with no voiced band lacking a pitch (D-STAR and
 * P25) or of V/UV row 16 (rate 33), then a voiced frame, play finite samples,
 * and play exactly as the stream with no mark there, in every slot. Here no
 * mark can act: the decoder replaces cur_mp's mark, prev_mp's is read only by a
 * repeat, and the last frame played is voiced, so its mark of an unvoiced frame
 * (PITCH_ABSENT, PITCH_CARRIES, PREVIOUS_HELD) does not change how the train
 * loads or the mid-frame pitch (mid_pitch() reads a previous PITCH_CARRIES,
 * the train's loading a previous PITCH_ABSENT or PREVIOUS_HELD, and in rate
 * 33's rendering MID_COLUMN_0, all only after a frame with no voiced band;
 * test_row17_mark_in_codec_states() forges 6 after one), and the columns' rule reads no mark of
 * the model before (a forged MBE_FRAME_MARK_TONE there changed P25's columns
 * before the rule was applied after a tone model). */
static void
test_marks_in_codec_states(void) {
    static const float marks[] = {0.0f, 1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f, 7.0f, 80.0f, 5.5f};
    char voiced[3][88], unvoiced[3][88], after[3][88];
    set_ambe2400(voiced[0], 45, 0xC);
    set_ambe2400(unvoiced[0], 34, 0x0);
    set_ambe2400(after[0], 50, 0xF);
    set_imbe_voicing(voiced[1], 86, "0011110000");
    memset(unvoiced[1], 0, 88);
    set_imbe_b0(unvoiced[1], 25);
    set_imbe_voicing(after[1], 86, "1111111100");
    set_ambe2450(voiced[2], 40, 8);
    set_ambe2450(unvoiced[2], 40, 16);
    set_ambe2450(after[2], 45, 0);
    for (int codec = 0; codec < 3; ++codec) {
        for (size_t m = 0; m < sizeof(marks) / sizeof(marks[0]); ++m) {
            for (int state = 0; state < 3; ++state) {
                mbe_parms s[2][3];
                float out[2][320];
                mbe_initMbeParms(&s[0][0], &s[0][1], &s[0][2]);
                for (int f = 0; f < 3; ++f) {
                    codec_frame(codec, voiced[codec], out[0], &s[0][0], &s[0][1], &s[0][2]);
                }
                memcpy(s[1], s[0], sizeof(s[1]));
                memcpy(&s[1][state].PHIl[0], &marks[m], sizeof(float));
                for (int k = 0; k < 2; ++k) {
                    codec_frame(codec, unvoiced[codec], out[k], &s[k][0], &s[k][1], &s[k][2]);
                    codec_frame(codec, after[codec], out[k] + 160, &s[k][0], &s[k][1], &s[k][2]);
                }
                assert(same_bits(out[0], out[1], 320));
            }
        }
    }
}

/* Sets a model's pitch to the float of bit pattern `bits`. */
static void
set_pitch_bits(mbe_parms* mp, uint32_t bits) {
    memcpy(&mp->w0, &bits, sizeof(mp->w0));
}

/* A P25 pitch step whose mid-frame harmonic lies just under halfway between
 * two harmonics of a frame. At P25's grid pitches with its floored parabola:
 * b0 109 then b0 163, both with band 1 alone voiced (harmonics 1 to 3), the
 * mid-frame model's harmonic 3 lies at 3.49999997 of the second frame's
 * harmonics (nearest 3, voiced; harmonic 4 is not), so voiced in both frames,
 * it stays voiced. A float quotient rounds the position to 3.5 and takes
 * harmonic 4, unvoiced, and the columns would decide the band. Over the
 * ordered pairs of different codes, the float and the double quotient take
 * different nearest harmonics in 50 observations (a mid-frame harmonic read
 * in one of the two frames) on 36 ordered pairs, none at an exact half
 * (without the mid-frame quadratic's excess, 54 on 38, two of them at an
 * exact half, b0 22 and 206 in either order). Then, in ProVoice's rendering (the geometric
 * mean), the case the rule was found on: b0 134, word 000000000010, then b0
 * 161, word 111111111101, at the pitches P25's decoder played for them before
 * the grid (0x3D9441C4 and 0x3D806171, now a caller's pitches), where harmonic
 * 36 lies at 33.4999986 of the first frame's harmonics (nearest 33, voiced)
 * and 38.69 of the second's (39, voiced). */
static void
test_p25_nearest_harmonic_across_a_step(void) {
    mbe_parms prev, cur;
    struct mbe_subframe_model mid;
    int want[57];
    p25_frame(&prev, 109, "100000000000");
    p25_frame(&cur, 163, "100000000000");
    mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI_IMBE, &mid);
    const double grid_position = (double)mid.w0 * 3.0 / (double)cur.w0;
    assert(grid_position > 3.4999 && grid_position < 3.5);
    assert(cur.Vl[3] == 1 && cur.Vl[4] == 0);
    assert(mid.voiced[3] == 1);
    p25_rule_states(&prev, "100000000000", &cur, "100000000000", (double)mid.w0, mid.L, 1, want);
    for (int l = 1; l <= mid.L; ++l) {
        assert(mid.voiced[l] == want[l]);
    }

    const enum mbe_voiced_synthesis provoice = MBE_VOICED_SYNTHESIS_DVSI_PROVOICE;
    p25_frame(&prev, 134, "000000000010");
    p25_frame(&cur, 161, "111111111101");
    set_pitch_bits(&prev, UINT32_C(0x3D9441C4));
    set_pitch_bits(&cur, UINT32_C(0x3D806171));
    mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, provoice, &mid);
    const double position = (double)mid.w0 * 36.0 / (double)prev.w0;
    assert(position > 33.4999 && position < 33.5);
    assert(prev.Vl[33] == 1 && prev.Vl[34] == 0 && cur.Vl[39] == 1);
    assert(mid.voiced[36] == 1);
    p25_rule_states(&prev, "000000000010", &cur, "111111111101", (double)mid.w0, mid.L, 0, want);
    for (int l = 1; l <= mid.L; ++l) {
        assert(mid.voiced[l] == want[l]);
    }
}

/* A voiced P25 model at the pitch the decoder gives code b0 (every band
 * voiced). */
static void
p25_voiced_code(mbe_parms* mp, int b0) {
    p25_frame(mp, b0, "111111111111");
}

/* The mid-frame pitch of `rendering` between two models. */
static float
mid_pitch_of(const mbe_parms* prev, const mbe_parms* cur, enum mbe_voiced_synthesis rendering) {
    struct mbe_subframe_model mid;
    mbe_subframe_mid_model(prev, cur, 0, MBE_SYNTHESIS_CONTINUES, rendering, &mid);
    return mid.w0;
}

/* Whether P25's mid-frame model between two voiced models has a pitch and a
 * voiced band: with `want` (positive) the pitch as a float rounded once from
 * it, within an ulp where the build's arithmetic may differ (the result is
 * checked to the ulp, not by its bits, at these caller pitches); with none, a
 * pitch of 0 by its bits and no voiced band. */
static int
mid_pitch_gives(const mbe_parms* prev, const mbe_parms* cur, double want) {
    struct mbe_subframe_model mid;
    mbe_subframe_mid_model(prev, cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI_IMBE, &mid);
    assert(mid.L >= 1 && mid.L <= 56);
    const float none = 0.0f;
    if (same_bits(&mid.w0, &none, 1)) {
        assert(!mid.any_voiced);
        return 0;
    }
    assert(mid.any_voiced && want > 0.0 && within_an_ulp_of(mid.w0, want));
    return 1;
}

/*
 * P25's mid-frame pitch between two voiced models, against the floored
 * parabola with the fitted excess formed here from its statement (reference_p25_mid_pitch(): the
 * mantissa found by halving and doubling, sqrt(fa fb) as q(y) times the root
 * of the power of two), bit for bit in every build, over every ordered pair of
 * the 208 codes, each code against itself included: the unfloored value lies
 * at least 4.93e-5 of a grid step from a whole number at every pair (b0 17 and
 * 192) and no product of two codes' fundamentals is an exact power of two, so
 * no build's double arithmetic floors it otherwise. At equal pitches the
 * parabola's deviation is there (it moves most codes off their own pitch).
 * D-STAR's, ProVoice's and rate 33's renderings keep their own rules on the
 * same pairs, every pair checked (the geometric mean in float; rate 33's wave
 * between different pitches, against its reference rounded once, and the
 * geometric mean at equal ones). At an onset and an offset the voiced
 * model's own pitch stands. A caller's pitch that is no positive normal float
 * gives no pitch and no voiced band (zero, -0, subnormals, infinities, NaNs,
 * negative pitches, in either model); so do two pitches whose fundamentals'
 * product passes 2^64 (the largest float pair at or under it gives the
 * parabola's pitch, the next none; the review's pair at w0 2^70 none) and two
 * whose parabola floors to zero steps (a product under about 2^-38).
 */
static void
test_p25_mid_pitch_pairs(int tolerant, int inexact) {
    static mbe_parms codes[208];
    for (int b0 = 0; b0 < 208; ++b0) {
        p25_voiced_code(&codes[b0], b0);
    }
    int own = 0;
    for (int a = 0; a < 208; ++a) {
        for (int b = 0; b < 208; ++b) {
            const mbe_parms* prev = &codes[a];
            const mbe_parms* cur = &codes[b];
            const float want = (float)reference_p25_mid_pitch((double)prev->w0, (double)cur->w0);
            const float got = mid_pitch_of(prev, cur, MBE_VOICED_SYNTHESIS_DVSI_IMBE);
            assert(same_bits(&got, &want, 1));
            /* On the grid: 2 pi times a whole number of steps of 2^-19, to the
             * float's rounding (an ulp is up to 1.6e-3 of a step here). */
            const double steps = (double)got * 524288.0 / (2.0 * M_PI);
            assert(fabs(steps - floor(steps + 0.5)) < 4.0e-3);
            own += (a == b) && same_bits(&got, &cur->w0, 1);
            /* The other renderings on every pair: ProVoice's the geometric mean
             * in float; D-STAR's and rate 33's their own between different
             * pitches (the geometric mean with the excess, the floored
             * parabola: reference_voiced_mid_pitch(), by its bits where the
             * build's double arithmetic is this test's, else within an ulp)
             * and the pitch itself at equal ones. */
            const float common = sqrtf(prev->w0 * cur->w0);
            const float provoice = mid_pitch_of(prev, cur, MBE_VOICED_SYNTHESIS_DVSI_PROVOICE);
            assert(same_or_an_ulp(provoice, common, tolerant));
            for (int r = 0; r < 2; ++r) {
                const enum mbe_voiced_synthesis rendering =
                    r ? MBE_VOICED_SYNTHESIS_DVSI_AMBE2450 : MBE_VOICED_SYNTHESIS_DVSI;
                const float other = mid_pitch_of(prev, cur, rendering);
                const float expected = (a == b) ? cur->w0 : reference_voiced_mid_pitch(rendering, prev->w0, cur->w0);
                assert(pitch_is(other, expected, inexact));
            }
        }
    }
    /* At equal pitches the parabola keeps the code's own pitch at a few codes
     * only (the mantissa of its square near 1, 1.5 or 2). */
    assert(own < 20);

    /* An onset and an offset: the voiced model's own pitch. */
    mbe_parms unvoiced;
    p25_frame(&unvoiced, 25, "");
    float w = mid_pitch_of(&unvoiced, &codes[80], MBE_VOICED_SYNTHESIS_DVSI_IMBE);
    assert(same_bits(&w, &codes[80].w0, 1));
    w = mid_pitch_of(&codes[80], &unvoiced, MBE_VOICED_SYNTHESIS_DVSI_IMBE);
    assert(same_bits(&w, &codes[80].w0, 1));

    /* Pitches that are no positive normal float (zero, -0, subnormals,
     * infinities, NaNs, negative), in either model: no pitch, no voiced
     * band. */
    static const uint32_t bad[] = {0x00000000u, 0x80000000u, 0x00000001u, 0x007FFFFFu, 0x7F800000u,
                                   0xFF800000u, 0x7FC00000u, 0xFFC00000u, 0xBF800000u, 0x80800000u};
    for (size_t i = 0; i < 2 * (sizeof(bad) / sizeof(bad[0])); ++i) {
        mbe_parms prev = codes[60], cur = codes[90];
        set_pitch_bits(((i % 2) == 0) ? &prev : &cur, bad[i / 2]);
        const int gives = mid_pitch_gives(&prev, &cur, 0.0);
        assert(!gives);
    }
    /* The accepted range of the fundamentals' product, P = a b / (2 pi)^2 in
     * double from the stored floats: up to 2^64. At equal pitches a, the
     * largest float with P <= 2^64 (about 2^32 2 pi) gives the parabola's
     * pitch and a voiced band, the next float none; the review's pair
     * (w0 2^70, P about 3.5e40) none, and pairs at FLT_MAX none. */
    float top = (float)(4294967296.0 * 2.0 * M_PI);
    while ((((double)top * (double)top) / ((2.0 * M_PI) * (2.0 * M_PI))) > 18446744073709551616.0) {
        top = nextafterf(top, 0.0f);
    }
    while ((((double)nextafterf(top, INFINITY) * (double)nextafterf(top, INFINITY)) / ((2.0 * M_PI) * (2.0 * M_PI)))
           <= 18446744073709551616.0) {
        top = nextafterf(top, INFINITY);
    }
    const float above = nextafterf(top, INFINITY);
    const float huge = 1180591620717411303424.0f; /* 2^70 */

    const struct {
        float a, b;
        int accepted;
    } edges[] = {
        {top, top, 1},         {above, above, 0},  {huge, huge, 0},
        {FLT_MAX, FLT_MAX, 0}, {FLT_MAX, 1.0f, 0}, {huge, 1.0f / huge, 1},
    };

    for (size_t i = 0; i < sizeof(edges) / sizeof(edges[0]); ++i) {
        mbe_parms prev = codes[60], cur = codes[90];
        prev.w0 = edges[i].a;
        cur.w0 = edges[i].b;
        const double want = edges[i].accepted ? reference_p25_mid_pitch((double)prev.w0, (double)cur.w0) : 0.0;
        assert(!edges[i].accepted || want > 0.0);
        const int gives = mid_pitch_gives(&prev, &cur, want);
        assert(gives == edges[i].accepted);
    }
    /* At the low end: a product of 2^-37 (a mean of 2^-18.5 cycle) gives at
     * least a step, one of 2^-40 none, and pairs at FLT_MIN none. */
    const float low = (float)(2.0 * M_PI * 0.00000276213586400995);   /* 2^-18.5 cycle */
    const float lower = (float)(2.0 * M_PI * 0.00000095367431640625); /* 2^-20 cycle */

    const struct {
        float a, b;
        int accepted;
    } lows[] = {{low, low, 1}, {lower, lower, 0}, {FLT_MIN, FLT_MIN, 0}, {FLT_MIN, 1.0f, 0}};

    for (size_t i = 0; i < sizeof(lows) / sizeof(lows[0]); ++i) {
        mbe_parms prev = codes[60], cur = codes[90];
        prev.w0 = lows[i].a;
        cur.w0 = lows[i].b;
        const double want = lows[i].accepted ? reference_p25_mid_pitch((double)prev.w0, (double)cur.w0) : 0.0;
        assert(!lows[i].accepted || want > 0.0);
        const int gives = mid_pitch_gives(&prev, &cur, want);
        assert(gives == lows[i].accepted);
    }
}

/* The grid steps of P25 code b0's pitch, floor(2^21 / (2 b0 + 79)), and of
 * the mid-frame pitch between two models of codes a and b (the reference's
 * floored parabola with the excess). */
static long
code_steps(int b0) {
    return 2097152L / (long)((2 * b0) + 79);
}

static long
mid_steps(int a, int b) {
    const double turn = 2.0 * M_PI;
    const double w =
        reference_p25_mid_pitch(turn * (double)code_steps(a) / 524288.0, turn * (double)code_steps(b) / 524288.0);
    return lround(w * 524288.0 / turn);
}

/* The train's advance over the frame from a model of code a to one of code b
 * in P25's rendering, in steps: each subframe its two ends' mean, floored. */
static long
frame_advance(int a, int b) {
    const long na = code_steps(a), nb = code_steps(b), m = mid_steps(a, b);
    return 80L * (((na + m) / 2) + ((m + nb) / 2));
}

/* Renders (or, `advance`, advances unrendered) a frame of model `model` after
 * `last` in `rendering`. */
static void
train_frame(mbe_parms* last, const mbe_parms* model, enum mbe_voiced_synthesis rendering, int advance) {
    if (!advance) {
        float out[160];
        next_frame_as(out, last, model, 0, rendering);
        return;
    }
    mbe_parms cur = *last;
    cur.w0 = model->w0;
    cur.L = model->L;
    memcpy(cur.Vl, model->Vl, sizeof(cur.Vl));
    copy_amplitudes(&cur, model);
    mbe_set_frame_mark(&cur, mbe_frame_mark(model));
    mbe_advance_subframes(&cur, last, MBE_SYNTHESIS_CONTINUES, rendering);
    *last = cur;
}

/* A stream at P25 code `first`, one frame played, its stored pulse phase then
 * set to exactly 0, so that every later advance is a whole number of steps. */
static void
train_at_zero(mbe_parms* last, const mbe_parms* model, enum mbe_voiced_synthesis rendering) {
    float out[160];
    fresh_stream(last);
    next_frame_as(out, last, model, 1, rendering);
    last->noiseOverlap[PHASE_SLOT] = 0.0f;
}

/* Whether two doubles have the same bits. */
static int
same_double_bits(double a, double b) {
    uint64_t x, y;
    memcpy(&x, &a, sizeof(x));
    memcpy(&y, &b, sizeof(y));
    return x == y;
}

/* The stored pulse phase in steps of 2^-19 cycle, which must be a whole
 * number: returns it, or -1 where it is not. */
static long
phase_steps(const mbe_parms* mp) {
    const double steps = pulse_phase(mp) * 524288.0;
    const double whole = floor(steps);
    return same_double_bits(steps, whole) ? (long)whole : -1;
}

/* A voiced P25 model at the grid pitch of n steps (the canonical float of
 * 2 pi n / 2^19), harmonic 1 alone, voiced. */
static void
grid_model(mbe_parms* mp, long n) {
    p25_voiced_code(mp, 53);
    mp->w0 = (float)(2.0 * M_PI * (double)n / 524288.0);
    mp->L = 1;
    mbe_set_frame_mark(mp, MBE_FRAME_MARK_NONE);
}

/* The test's own count of the pulses one floored interval launches: the whole
 * numbers c, from 1 (from 0 when the phase is 0), with c 2^19 below the phase
 * reached, S + total steps, strictly (S = s + f steps, s whole, f in [0, 1)),
 * counted one by one; and the whole steps left, s, after the interval (the
 * fraction f stays as it was). */
static long
count_crossings(long* s, const double* f, long total) {
    long count = 0;
    const long reach = *s + total;
    for (long c = (*s == 0 && !(*f > 0.0)) ? 0 : 1;; ++c) {
        const long at = c * 524288L;
        if (at < reach || (at == reach && *f > 0.0)) {
            ++count;
        } else {
            break;
        }
    }
    *s = reach % 524288L;
    return count;
}

/* The stored times of a state's train (noiseOverlap[1..count]), sorted. */
static int
stored_times(const mbe_parms* mp, float times[MBE_PULSE_HISTORY]) {
    const int count = (int)mp->noiseOverlap[0];
    assert(count >= 0 && count <= MBE_PULSE_HISTORY);
    for (int i = 0; i < count; ++i) {
        times[i] = mp->noiseOverlap[1 + i];
    }
    for (int i = 1; i < count; ++i) {
        for (int j = i; j > 0 && times[j - 1] > times[j]; --j) {
            const float t = times[j];
            times[j] = times[j - 1];
            times[j - 1] = t;
        }
    }
    return count;
}

/* Whether no two stored times of a train lie nearer than `gap` samples (so
 * none twice). */
static int
times_apart(const mbe_parms* mp, double gap) {
    float times[MBE_PULSE_HISTORY];
    const int count = stored_times(mp, times);
    for (int i = 1; i < count; ++i) {
        if (!((double)times[i] - (double)times[i - 1] >= gap)) {
            return 0;
        }
    }
    return 1;
}

/* Whether two states hold the same train: count, times and phase by bits. */
static int
same_train(const mbe_parms* a, const mbe_parms* b) {
    return same_bits(a->noiseOverlap, b->noiseOverlap, 1 + MBE_PULSE_HISTORY + 1);
}

/* One frame of P25's rendering after `last` (rendered, and advanced in a
 * copy): the pulses it stores counted against the test's own count of the
 * crossings of its two floored intervals, carried in `s` and `f` (whole steps
 * and a fraction of a step) from the phase the state stored, no two stored
 * times nearer than half the shortest period in play, and rendering and
 * advancing ending alike. Returns 0 where an end is off the grid or an octave
 * apart (no exact count). */
static int
check_floored_frame(mbe_parms* last, const mbe_parms* model) {
    const enum mbe_voiced_synthesis p25 = MBE_VOICED_SYNTHESIS_DVSI_IMBE;
    struct mbe_subframe_model mid;
    mbe_subframe_mid_model(last, model, 0, MBE_SYNTHESIS_CONTINUES, p25, &mid);
    long ends[3];
    const float pitches[3] = {last->w0, mid.w0, model->w0};
    for (int i = 0; i < 3; ++i) {
        if (!reference_grid_steps(pitches[i], &ends[i])) {
            return 0;
        }
    }
    for (int i = 0; i < 2; ++i) {
        const long na = ends[i], nb = ends[i + 1];
        if ((5 * na > 8 * nb && 5 * na < 12 * nb) || (5 * na > 2 * nb && 5 * na < 3 * nb)) {
            return 0;
        }
    }
    const double steps = pulse_phase(last) * 524288.0;
    long s = (long)floor(steps);
    double f = steps - floor(steps);
    long want = 0;
    for (int i = 0; i < 2; ++i) {
        want += count_crossings(&s, &f, 80L * ((ends[i] + ends[i + 1]) / 2));
    }
    mbe_parms advanced = *last;
    train_frame(last, model, p25, 0);
    train_frame(&advanced, model, p25, 1);
    assert(same_train(last, &advanced));
    const long shortest =
        (ends[0] > ends[1]) ? ((ends[0] > ends[2]) ? ends[0] : ends[2]) : ((ends[1] > ends[2]) ? ends[1] : ends[2]);
    const double gap = 0.5 * 524288.0 / (double)shortest;
    const int stored = (int)last->noiseOverlap[0];
    const int apart = times_apart(last, gap);
    if (want <= MBE_PULSE_HISTORY) {
        assert(stored == (int)want);
    }
    assert(apart);
    return 1;
}

/*
 * P25's floored intervals launch each pulse once: the whole numbers the exact
 * phase crosses, decided in integers before any time is solved for, a pulse
 * exactly at a subframe's end left to the next subframe (it starts at phase 0
 * and launches cycle 0). The review's stream: a fresh state, codes 172, 65 and 203
 * with every band voiced, through mbe_processImbe4400Dataf(): the third
 * frame's stored times hold no value twice (at f24ed64 -80, -80, -145.573 in
 * the tools and both Debug builds). Its second reproduction: code 7, the
 * stored phase 0x1.afp-5f, then code 52. Chains of floored frames over
 * neighbouring codes from nine stored phases (0; 0.25 and 2^-18, on the grid;
 * 2^-19 + 2^-30, 2^-11 of a step past a grid point; the smallest subnormal;
 * 2^-100; 1 - 2^-24, 31/32 of a step past one; 0x3ED5D3A1, 218958.516 steps;
 * 0x3605F5E1, 1.047 steps), the test's reference restarting each frame from
 * the phase the library stored (so it checks each interval's ownership for
 * the phase presented to it, not a chain's exact count): per frame, the
 * pulses stored equal the test's own
 * count of the crossings (count_crossings(), one by one in integers), no two
 * stored times nearer than half the shortest period, and rendering and
 * mbe_advance_subframes() ending alike (count, times and phase by bits). The
 * grid's last point: 262143 then 262144 steps (a tone model's own model at
 * mid-frame, so that one interval spans the step) from phase 0 leaves 524208
 * steps (80 x 262143 modulo 2^19). The octave brackets, decided on the whole
 * numbers: 8736 then 5460 (exactly 8/5) from phase 0.25 is floored, (2^17 +
 * 567840 + 436800) modulo 2^19 steps, and the nearest pairs on both sides of
 * all four edges (5 n_a = 8, 12, 2 or 3 n_b, off by one either way) floored
 * outside a bracket and taken an octave inside, against the reference's sweep;
 * and each edge exactly at 40 pairs, floored, some of them pairs whose two
 * floats' ratio a float test would put inside the bracket (an exact 3/5 or
 * 2/5 with an even sum floors to the same total as the sweep, so only such a
 * pair tells a decision on the floats from one on the whole numbers).
 */
static void
test_p25_train_ownership(void) {
    const enum mbe_voiced_synthesis p25 = MBE_VOICED_SYNTHESIS_DVSI_IMBE;
    /* The review's stream through the public data path. */
    {
        static const int codes[] = {172, 65, 203};
        mbe_parms s[3];
        float out[160];
        mbe_initMbeParms(&s[0], &s[1], &s[2]);
        for (size_t i = 0; i < sizeof(codes) / sizeof(codes[0]); ++i) {
            char bits[88];
            mbe_process_result result;
            set_imbe_voicing(bits, codes[i], "111111111111");
            mbe_initProcessResult(&result);
            const int rc = mbe_processImbe4400Dataf(out, &result, bits, &s[0], &s[1], &s[2]);
            assert(rc >= 0);
            (void)rc;
        }
        const double gap = 0.5 * 524288.0 / (double)code_steps(65);
        const int apart = times_apart(&s[2], gap);
        assert(apart);
    }
    /* The second reproduction. */
    {
        mbe_parms start, next, last;
        p25_voiced_code(&start, 7);
        p25_voiced_code(&next, 52);
        train_at_zero(&last, &start, p25);
        last.noiseOverlap[PHASE_SLOT] = 0x1.afp-5f;
        const int exact = check_floored_frame(&last, &next);
        assert(exact);
    }
    /* Chains from every kind of incoming phase. */
    static const uint32_t phases[] = {
        0x00000000u, 0x3E800000u /* 0.25 */,   0x36800000u /* 2^-18 */,     0x36001000u /* a fraction of a step off */,
        0x00000001u, 0x0D800000u /* 2^-100 */, 0x3F7FFFFFu /* 1 - 2^-24 */, 0x3ED5D3A1u,
        0x3605F5E1u};
    long frames = 0;
    for (size_t p = 0; p < sizeof(phases) / sizeof(phases[0]); ++p) {
        mbe_parms last, model;
        int code = 40 + (int)(7 * p);
        p25_voiced_code(&model, code);
        train_at_zero(&last, &model, p25);
        memcpy(&last.noiseOverlap[PHASE_SLOT], &phases[p], sizeof(float));
        for (int f = 0; f < 60; ++f) {
            code += ((f * 7 + (int)p) % 5) - 2;
            code = (code < 1) ? 1 : ((code > 206) ? 206 : code);
            p25_voiced_code(&model, code);
            frames += check_floored_frame(&last, &model);
        }
    }
    assert(frames > 400);
    /* The grid's last point. */
    {
        mbe_parms last, below, top;
        grid_model(&below, 262143);
        grid_model(&top, 262144);
        mbe_set_frame_mark(&top, MBE_FRAME_MARK_TONE);
        train_at_zero(&last, &below, p25);
        last.w0 = below.w0;
        train_frame(&last, &top, p25, 0);
        assert(phase_steps(&last) == 524208L);
    }
    /* The octave brackets on the whole numbers. */
    {
        mbe_parms last, a, b;
        grid_model(&a, 8736);
        grid_model(&b, 5460);
        mbe_set_frame_mark(&b, MBE_FRAME_MARK_TONE);
        train_at_zero(&last, &a, p25);
        last.noiseOverlap[PHASE_SLOT] = 0.25f;
        train_frame(&last, &b, p25, 0);
        assert(phase_steps(&last) == (131072L + 567840L + 436800L) % 524288L);
        static const int edges[] = {8, 12, 2, 3};
        for (size_t e = 0; e < sizeof(edges) / sizeof(edges[0]); ++e) {
            int float_inside = 0; /* exact edges a float ratio test would put inside */
            for (int t = 0; t < 42; ++t) {
                /* t 0 and 1: 5 n_a = edges[e] n_b -+ 1, the nearest pair near
                 * n_b 5000; t 2..41: the edge exactly, n_b = 5 k, k = 1000..1039
                 * (on some of them the two floats' ratio falls inside the
                 * bracket, so that only the decision on the whole numbers
                 * keeps them floored) */
                const int d = (t == 0) ? -1 : ((t == 1) ? 1 : 0);
                long nb = (t < 2) ? 5000 : 5L * (1000 + (t - 2)), na = 0;
                while (((long)edges[e] * nb + d) % 5 != 0) {
                    ++nb;
                }
                na = ((long)edges[e] * nb + d) / 5;
                const int octave = (8 * nb < 5 * na && 5 * na < 12 * nb) || (2 * nb < 5 * na && 5 * na < 3 * nb);
                if (d == 0) {
                    /* the stored floats (volatile: rounded to float under x87 too) */
                    volatile float wa = (float)(2.0 * M_PI * (double)na / 524288.0);
                    volatile float wb = (float)(2.0 * M_PI * (double)nb / 524288.0);
                    const double r = (double)wa / (double)wb;
                    float_inside += (r > 1.6 && r < 2.4) || (r > 0.4 && r < 0.6);
                }
                grid_model(&a, na);
                grid_model(&b, nb);
                mbe_set_frame_mark(&b, MBE_FRAME_MARK_TONE);
                train_at_zero(&last, &a, p25);
                last.noiseOverlap[PHASE_SLOT] = 0.25f;
                struct mbe_subframe_model ends[3];
                mbe_subframe_own_model(&last, &ends[0]);
                mbe_subframe_mid_model(&last, &b, 0, MBE_SYNTHESIS_CONTINUES, p25, &ends[1]);
                mbe_subframe_own_model(&b, &ends[2]);
                struct reference_train train;
                memset(&train, 0, sizeof(train));
                train.phase = 0.25;
                reference_advance(&train, 0.0, &ends[0], &ends[1], p25);
                reference_advance(&train, 80.0, &ends[1], &ends[2], p25);
                train_frame(&last, &b, p25, 0);
                const long floored = (131072L + 80L * ((na + nb) / 2) + 80L * nb) % 524288L;
                if (octave) {
                    assert(fabs(cycles_apart(pulse_phase(&last), train.phase)) < 1.0e-7);
                    assert(phase_steps(&last) != floored);
                } else {
                    assert(phase_steps(&last) == floored);
                }
                /* the inside of each bracket is d = +1 for the lower edges, -1 for the upper */
                assert(octave
                       == (((edges[e] == 8 || edges[e] == 2) && d == 1)
                           || ((edges[e] == 12 || edges[e] == 3) && d == -1)));
            }
            assert(float_inside > 0);
        }
    }
}

/*
 * P25's pulse train advances each subframe by its two ends' mean fundamental
 * floored to the 2^-19 grid, 80 floor((n_a + n_b) / 2) steps, with the
 * mid-frame value the floored parabola plus the fitted excess. On the 37
 * codes that DVSI's pulse-train vectors hold long enough to read (the
 * addendum's table, re-derived on the library): from a stored phase of
 * exactly 0, the phase after 12 frames at the code is exactly 12 x 160
 * floor((n + M) / 2) steps modulo a cycle (an integer count, in every
 * build), and floor((n + M) / 2) - n is the value DVSI's decodes give (in
 * units of 160 steps a frame): the codes where the excess raises M by a step
 * (b0 51, 53, 75, 80, 94, 95, 164) and those where the floor of an odd sum
 * matters fail without them. Steps between codes, odd and even sums: code 80
 * and 81 alternating, 53 and 54, 21 and 22, by the same count, rendered and
 * advanced unrendered alike. Not on the grid (the pitch one ulp off code 21's,
 * whose own M - n is odd) and across an octave (codes 21 and 81, a period
 * ratio near 2), the interval keeps the linear sweep from the two ends' rates
 * as before (the reference's reference_advance(), within 1e-7 cycle, the
 * stored phase being a float), and
 * there the floored count is not what it gives (an octave lies across an
 * interval of two voiced P25 models only where a tone model stands at
 * mid-frame: the second frame here is marked so). D-STAR's, rate 33's and
 * ProVoice's renderings at the same pitches (80 then 81, and 80 then 81
 * marked as a tone model, so that every end lies on the grid and the first
 * interval's sum is odd) keep the linear sweep from the stored pitches, with
 * their own mid-frame pitch, within 1e-7 cycle (the stored phase is a float;
 * a floor would move it by 7.6e-5).
 */
static void
test_p25_train_by_steps(void) {
    static const int table[][2] = {
        {7, 6},    {21, -10}, {30, 5},   {40, -7},  {42, -8}, {46, -7}, {49, -4}, {50, -2}, {51, 0},  {53, 3},
        {54, 3},   {59, 3},   {61, 2},   {62, 2},   {63, 1},  {64, 0},  {69, -3}, {71, -4}, {74, -5}, {75, -5},
        {79, -6},  {80, -5},  {88, -1},  {89, 0},   {90, 1},  {94, 3},  {95, 3},  {100, 2}, {106, 0}, {107, 0},
        {114, -2}, {124, -4}, {130, -4}, {131, -4}, {158, 1}, {164, 1}, {165, 0},
    };
    const enum mbe_voiced_synthesis p25 = MBE_VOICED_SYNTHESIS_DVSI_IMBE;
    int off = 0;
    for (size_t i = 0; i < sizeof(table) / sizeof(table[0]); ++i) {
        const int b0 = table[i][0];
        const long n = code_steps(b0), m = mid_steps(b0, b0);
        assert(((n + m) / 2) - n == table[i][1]);
        mbe_parms model, last;
        p25_voiced_code(&model, b0);
        assert(lround((double)model.w0 * 524288.0 / (2.0 * M_PI)) == n);
        int ok = 1;
        for (int advance = 0; advance < 2; ++advance) {
            train_at_zero(&last, &model, p25);
            for (int f = 0; f < 12; ++f) {
                train_frame(&last, &model, p25, advance);
            }
            ok &= phase_steps(&last) == (12L * frame_advance(b0, b0)) % 524288L;
        }
        if (!ok) {
            /* Named, so that a mutation's failure says at which codes. */
            fprintf(stderr, "p25 train: b0 %d advances otherwise than DVSI's decoder\n", b0);
            ++off;
        }
    }
    assert(off == 0);

    /* Steps between neighbouring codes: odd and even sums. */
    static const int pairs[][2] = {{80, 81}, {53, 54}, {21, 22}};
    int odd = 0, even = 0;
    for (size_t i = 0; i < sizeof(pairs) / sizeof(pairs[0]); ++i) {
        mbe_parms models[2], last;
        p25_voiced_code(&models[0], pairs[i][0]);
        p25_voiced_code(&models[1], pairs[i][1]);
        for (int advance = 0; advance < 2; ++advance) {
            train_at_zero(&last, &models[1], p25);
            long want = 0;
            for (int f = 0; f < 12; ++f) {
                const int from = (f == 0) ? 1 : ((f - 1) % 2), to = f % 2;
                train_frame(&last, &models[to], p25, advance);
                want += frame_advance(pairs[i][from], pairs[i][to]);
                const long na = code_steps(pairs[i][from]), m = mid_steps(pairs[i][from], pairs[i][to]);
                odd += ((na + m) % 2) != 0;
                even += ((na + m) % 2) == 0;
            }
            assert(phase_steps(&last) == want % 524288L);
        }
    }
    assert(odd > 0 && even > 0);

    /* Off the grid and across an octave: the linear sweep, as the reference
     * has it, and not the floored count. */
    mbe_parms on21, off21, oct;
    p25_voiced_code(&on21, 21);
    off21 = on21;
    off21.w0 = nextafterf(on21.w0, INFINITY);
    p25_voiced_code(&oct, 81);
    const double ratio = (double)on21.w0 / (double)oct.w0;
    assert(ratio > 1.6 && ratio < 2.4);
    /* Between two voiced P25 models the mid-frame pitch lies between them, so
     * an octave lies across one interval only where a mark puts a frame's own
     * model at mid-frame: a tone model's (MBE_FRAME_MARK_TONE). */
    mbe_set_frame_mark(&oct, MBE_FRAME_MARK_TONE);
    const mbe_parms* sequences[][2] = {{&off21, &off21}, {&on21, &oct}};
    for (size_t i = 0; i < 2; ++i) {
        mbe_parms last;
        train_at_zero(&last, sequences[i][0], p25);
        struct mbe_subframe_model models[3];
        mbe_subframe_own_model(&last, &models[0]);
        mbe_subframe_mid_model(&last, sequences[i][1], 0, MBE_SYNTHESIS_CONTINUES, p25, &models[1]);
        mbe_subframe_own_model(sequences[i][1], &models[2]);
        struct reference_train train;
        memset(&train, 0, sizeof(train));
        reference_advance(&train, 0.0, &models[0], &models[1], p25);
        reference_advance(&train, 80.0, &models[1], &models[2], p25);
        train_frame(&last, sequences[i][1], p25, 0);
        /* the stored phase is a float: within an ulp of it */
        assert(fabs(cycles_apart(pulse_phase(&last), train.phase)) < 1.0e-7);
        if (i == 0) {
            /* code 21's own frame advance would be the floored count */
            assert(fabs(cycles_apart(pulse_phase(&last), (double)(frame_advance(21, 21) % 524288L) / 524288.0))
                   > 1.0e-5);
        }
    }

    /* The other renderings at P25's grid pitches: the linear sweep with their
     * own mid-frame pitch. */
    static const enum mbe_voiced_synthesis others[] = {MBE_VOICED_SYNTHESIS_DVSI, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450,
                                                       MBE_VOICED_SYNTHESIS_DVSI_PROVOICE};

    for (size_t r = 0; r < sizeof(others) / sizeof(others[0]); ++r) {
        for (int step = 0; step < 2; ++step) {
            /* 80 then 81, and 80 then 81 marked as a tone model, whose own
             * model stands at mid-frame: every end on the grid, the first
             * interval's sum odd (8774 + 8701 steps), where a floor would
             * move the phase by 40 steps (7.6e-5 cycle). */
            mbe_parms models[2], last;
            p25_voiced_code(&models[0], 80);
            p25_voiced_code(&models[1], 81);
            if (step) {
                mbe_set_frame_mark(&models[1], MBE_FRAME_MARK_TONE);
            }
            train_at_zero(&last, &models[0], others[r]);
            struct mbe_subframe_model ends[3];
            mbe_subframe_own_model(&last, &ends[0]);
            mbe_subframe_mid_model(&last, &models[1], 0, MBE_SYNTHESIS_CONTINUES, others[r], &ends[1]);
            mbe_subframe_own_model(&models[1], &ends[2]);
            const double fa = (double)ends[0].w0 / (2.0 * M_PI), fm = (double)ends[1].w0 / (2.0 * M_PI),
                         fb = (double)ends[2].w0 / (2.0 * M_PI);
            /* The rates from the stored pitches over 2 pi: within 1e-7 cycle
             * (the stored phase is a float). */
            assert(!step || same_bits(&ends[1].w0, &ends[2].w0, 1));
            const double want = (40.0 * (fa + fm)) + (40.0 * (fm + fb));
            train_frame(&last, &models[1], others[r], 0);
            assert(fabs(cycles_apart(pulse_phase(&last), want - floor(want))) < 1.0e-7);
        }
    }
}

/* The step P25's phase kernel adds to a band the model holds as unvoiced:
 * -log2(MBE_UNVOICED_MAGNITUDE_FACTOR / sqrt(w0)), formed here in double. */
static double
p25_phase_step(float w0) {
    return -log2((double)MBE_UNVOICED_MAGNITUDE_FACTOR / sqrt((double)w0));
}

/* The kernel (the library's, mbe_regenerate_phases_log2(), with its floor,
 * tail and mirror) run here on a frame's log2Ml, its unvoiced bands shifted by
 * p25_phase_step() where `shifted`. */
static void
kernel_phases(const mbe_parms* mp, int shifted, float phase[57]) {
    float envelope[57] = {0.0f};
    const double step = p25_phase_step(mp->w0);
    for (int l = 1; l <= mp->L; ++l) {
        uint32_t bits;
        memcpy(&bits, &mp->log2Ml[l], sizeof(bits));
        if ((bits & 0x7FFFFFFFu) >= 0x7F800000u) {
            /* Not finite: the kernel's floor exactly, no step. */
            envelope[l] = MBE_PHASE_LOG2_FLOOR;
        } else {
            envelope[l] = (float)((double)mp->log2Ml[l] + ((shifted && mp->Vl[l] == 0) ? step : 0.0));
        }
    }
    mbe_regenerate_phases_log2(envelope, mp->L, phase);
}

/* The shifted phase input of band l as the kernel takes it (before the
 * kernel's floor), in double: the decoded log2Ml plus the step where the band
 * is unvoiced and its log2Ml finite; the floor where its log2Ml is not
 * finite. */
static double
shifted_input(const mbe_parms* mp, int l) {
    uint32_t bits;
    memcpy(&bits, &mp->log2Ml[l], sizeof(bits));
    if ((bits & 0x7FFFFFFFu) >= 0x7F800000u) {
        return (double)MBE_PHASE_LOG2_FLOOR;
    }
    return (double)mp->log2Ml[l] + ((mp->Vl[l] == 0) ? p25_phase_step(mp->w0) : 0.0);
}

/* Whether two phase arrays agree: bit for bit, or within 1e-6 rad where the
 * library is built with fast-math (`tolerant`). */
static int
phases_agree(const float* a, const float* b, int L, int tolerant) {
    for (int l = 1; l <= L; ++l) {
        if (!same_bits(&a[l], &b[l], 1) && !(tolerant && fabs((double)a[l] - (double)b[l]) < 1.0e-6)) {
            return 0;
        }
    }
    return 1;
}

/*
 * P25's phase source: its kernel reads each band the model holds as unvoiced
 * (Vl 0) with the unvoiced factor taken out, log2Ml + p25_phase_step(w0)
 * (2.289 + 0.5 log2(w0) more), a voiced band and a band with no state as
 * decoded, on a frame's own model, against the kernel run here on that input:
 * by bits where the library is built without fast-math (the Debug builds,
 * both 32-bit builds), within 1e-6 rad where it is built with it
 * (dev-release, the two Clang LTO builds; there the tolerance would not
 * catch a step formed in float instead of double); the order of step and
 * floor (an unvoiced band at -20.1 the step lifts across the floor, against
 * the same band floored first, one at -40 that stays under it, and a log2Ml
 * that is not finite entering at the floor exactly, the step not added) and
 * the tail past L following band L, unvoiced and shifted. The
 * other renderings (D-STAR's, rate 33's, ProVoice's) read every band as
 * decoded, as mbe_subframe_own_model() does. On a frame voiced in harmonics 1
 * to 20 of 40 with a flat log2Ml, P25's phases differ from the plain kernel's
 * at voiced harmonic l by 0.44 s S(d), s the step and S(d) the sum of 1 / m
 * over odd m from d (rounded up to odd) to 19, d = 21 - l its distance to the
 * first unvoiced band: S = 2.1333 at d 1, 1.1333 at 2 and 3, 0.7999 at 4 and
 * 5, 0.5999 at 6 and 7, 0.4571 at 8 and 9, 0.3460, 0.2550, 0.1781, 0.1115 at
 * the next pairs, 0.0526 at 18 and 19, 0 from 20. The
 * mid-frame envelope takes each frame's shifted inputs (against the
 * reference's, in double, within 2e-5 rad; and not the plain one's). A tone
 * model as the decoder plays one (marked, its word in Vl[0], only its two
 * harmonics voiced, the others of no magnitude) is read as decoded; the mark
 * without that structure is not one.
 */
static void
test_p25_phase_source(int tolerant) {
    static const enum mbe_voiced_synthesis others[] = {MBE_VOICED_SYNTHESIS_DVSI, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450,
                                                       MBE_VOICED_SYNTHESIS_DVSI_PROVOICE};
    const enum mbe_voiced_synthesis p25 = MBE_VOICED_SYNTHESIS_DVSI_IMBE;
    mbe_parms frame;
    struct mbe_subframe_model own, plain;
    float want[57];

    p25_frame(&frame, 140, "110100110011");
    assert(frame.L >= 40);
    for (int l = 1; l <= frame.L; ++l) {
        frame.log2Ml[l] = (float)(3.0 + (1.5 * sin(0.7 * l)));
    }
    frame.Vl[9] = 2;          /* no state */
    frame.log2Ml[7] = -20.1f; /* under the floor, unvoiced: the step lifts it across */
    frame.log2Ml[8] = -40.0f; /* far under it: stays under */
    assert(frame.Vl[7] == 0 && frame.Vl[8] == 0 && frame.Vl[frame.L] == 1);
    assert(shifted_input(&frame, 7) > (double)MBE_PHASE_LOG2_FLOOR + 0.1);
    assert(shifted_input(&frame, 8) < (double)MBE_PHASE_LOG2_FLOOR - 19.0);
    frame.Vl[frame.L] = 0; /* the tail follows an unvoiced band L */
    mbe_subframe_rendered_own_model(&frame, p25, &own);
    kernel_phases(&frame, 1, want);
    assert(phases_agree(own.phase, want, frame.L, tolerant));
    /* The crossing value matters: floored before the step, band 7 would enter
     * at the floor plus the step, and the phases would differ. */
    {
        mbe_parms early = frame;
        early.log2Ml[7] = MBE_PHASE_LOG2_FLOOR;
        float floored_first[57];
        kernel_phases(&early, 1, floored_first);
        assert(!phases_agree(own.phase, floored_first, frame.L, 1));
    }
    /* A log2Ml that is not finite enters at the floor exactly, in an unvoiced
     * band as in a voiced one: NaN, both infinities. */
    {
        static const uint32_t not_finite[] = {0x7FC00000u, 0xFFC00000u, 0x7F800000u, 0xFF800000u};
        for (size_t i = 0; i < sizeof(not_finite) / sizeof(not_finite[0]); ++i) {
            for (int band = 0; band < 2; ++band) {
                mbe_parms odd = frame;
                const int l = band ? 2 : 7; /* 7 unvoiced, 2 voiced */
                assert(odd.Vl[l] == (band ? 1 : 0));
                memcpy(&odd.log2Ml[l], &not_finite[i], sizeof(float));
                mbe_parms at_floor = odd;
                at_floor.log2Ml[l] = MBE_PHASE_LOG2_FLOOR;
                at_floor.Vl[l] = 1; /* read as decoded: exactly the floor */
                struct mbe_subframe_model got;
                float floor_phases[57];
                mbe_subframe_rendered_own_model(&odd, p25, &got);
                kernel_phases(&odd, 1, want);
                assert(phases_agree(got.phase, want, odd.L, tolerant));
                kernel_phases(&at_floor, 1, floor_phases);
                assert(phases_agree(got.phase, floor_phases, odd.L, tolerant));
                const double entered = shifted_input(&odd, l), floor_value = (double)MBE_PHASE_LOG2_FLOOR;
                assert(same_double_bits(entered, floor_value));
            }
        }
    }
    kernel_phases(&frame, 0, want);
    assert(!phases_agree(own.phase, want, frame.L, 1));
    mbe_subframe_own_model(&frame, &plain);
    assert(phases_agree(plain.phase, want, frame.L, 0));
    for (size_t r = 0; r < sizeof(others) / sizeof(others[0]); ++r) {
        mbe_subframe_rendered_own_model(&frame, others[r], &own);
        assert(same_model(&own, &plain));
    }

    /* The step's response at each distance from the voicing boundary. */
    mbe_parms flat = frame;
    flat.L = 40;
    for (int l = 1; l <= 40; ++l) {
        flat.Vl[l] = (l <= 20) ? 1 : 0;
        flat.log2Ml[l] = 3.0f;
    }
    mbe_subframe_rendered_own_model(&flat, p25, &own);
    mbe_subframe_own_model(&flat, &plain);
    const double step = p25_phase_step(flat.w0);
    for (int l = 1; l <= 20; ++l) {
        const int d = 21 - l;
        double sum = 0.0;
        for (int m = 1; m <= 19; m += 2) {
            sum += (m >= d) ? 1.0 / (double)m : 0.0;
        }
        assert(d != 1 || fabs(sum - 2.133256) < 1.0e-5);
        const double difference = (double)own.phase[l] - (double)plain.phase[l];
        assert(fabs(difference - (0.44 * step * sum)) < 1.0e-5);
    }

    /* The mid-frame envelope: each frame's inputs shifted. */
    mbe_parms before;
    p25_frame(&before, 120, "111000000000");
    for (int l = 1; l <= before.L; ++l) {
        before.log2Ml[l] = (float)(2.0 + cos(0.4 * l));
    }
    struct mbe_subframe_model mid;
    double reference[57], unshifted[57];
    mbe_subframe_mid_model(&before, &frame, 0, MBE_SYNTHESIS_CONTINUES, p25, &mid);
    reference_mid_phases(&before, &frame, (double)mid.w0, mid.L, p25, reference);
    reference_mid_phases(&before, &frame, (double)mid.w0, mid.L, MBE_VOICED_SYNTHESIS_DVSI, unshifted);
    double apart = 0.0;
    for (int l = 1; l <= mid.L; ++l) {
        assert(fabs((double)mid.phase[l] - reference[l]) < 2.0e-5);
        apart = running_max(apart, fabs((double)mid.phase[l] - unshifted[l]));
    }
    assert(apart > 0.05);

    /* A tone model as the decoder plays one (DTMF 1: b0 53, harmonics 4 and
     * 7, a row of that code; the model at b0 53's pitch, L and K) is read as
     * decoded; the same structure in the model of another code (b0 140, the
     * review's forgery, with code 53's word and with a word of code 255) is
     * none, and neither is the mark alone or a word whose flag is not set. */
    mbe_parms tone;
    p25_frame(&tone, 53, "1110000");
    for (int l = 1; l <= tone.L; ++l) {
        tone.Vl[l] = (l == 4 || l == 7) ? 1 : 0;
        tone.Ml[l] = (l == 4 || l == 7) ? tone_level(l) : 0.0f;
        tone.log2Ml[l] = (float)(3.0 + (1.5 * sin(0.7 * l)));
    }
    tone.Vl[0] = (1 << 24) | (53 << 16) | (7 << 8) | 4;
    mbe_set_frame_mark(&tone, MBE_FRAME_MARK_TONE);
    mbe_subframe_rendered_own_model(&tone, p25, &own);
    kernel_phases(&tone, 0, want);
    assert(phases_agree(own.phase, want, tone.L, tolerant));
    kernel_phases(&tone, 1, want);
    assert(!phases_agree(own.phase, want, tone.L, 1));
    mbe_parms elsewhere = frame; /* b0 140 */
    for (int l = 1; l <= elsewhere.L; ++l) {
        elsewhere.Vl[l] = (l == 4 || l == 7) ? 1 : 0;
        elsewhere.Ml[l] = (l == 4 || l == 7) ? tone_level(l) : 0.0f;
    }
    mbe_set_frame_mark(&elsewhere, MBE_FRAME_MARK_TONE);
    static const int words[] = {(1 << 24) | (53 << 16) | (7 << 8) | 4, 0x01ff0704};
    for (size_t i = 0; i < sizeof(words) / sizeof(words[0]); ++i) {
        mbe_parms forged = elsewhere;
        forged.Vl[0] = words[i];
        mbe_subframe_rendered_own_model(&forged, p25, &own);
        kernel_phases(&forged, 1, want);
        assert(phases_agree(own.phase, want, forged.L, tolerant));
    }
    static const int forgeries[] = {0, (1 << 24) | (53 << 16) | (7 << 8) | 5, (1 << 25) | (53 << 16) | (7 << 8) | 4};
    for (size_t i = 0; i < sizeof(forgeries) / sizeof(forgeries[0]); ++i) {
        mbe_parms forged = tone;
        forged.Vl[0] = forgeries[i];
        mbe_subframe_rendered_own_model(&forged, p25, &own);
        kernel_phases(&forged, 1, want);
        assert(phases_agree(own.phase, want, forged.L, tolerant));
    }
    mbe_parms sounding = tone;
    sounding.Ml[10] = 1.0f; /* another band with a magnitude: no tone model */
    mbe_subframe_rendered_own_model(&sounding, p25, &own);
    kernel_phases(&sounding, 1, want);
    assert(phases_agree(own.phase, want, sounding.L, tolerant));
}

/* P25's own model in its rendering against the reference's column reading
 * (reference_own_voicing(), check_own_model()), for one voicing pattern. */
static void
check_own_columns(const mbe_parms* mp) {
    struct mbe_subframe_model want;
    reference_own_model(mp, &want);
    reference_own_voicing(mp, MBE_VOICED_SYNTHESIS_DVSI_IMBE, &want);
    check_own_model(mp, MBE_VOICED_SYNTHESIS_DVSI_IMBE, &want);
}

/*
 * P25's own models voiced by the 500 Hz columns (P25's rendering), against the
 * reading formed here from the decoded bands (reference_own_voicing()): at
 * every pitch code, with the voicing ending after each harmonic, starting at
 * each harmonic and a single harmonic voiced at each place, so that the
 * boundary falls on, just under and just over every sample harmonic and every
 * column edge, the 250 Hz reach on both sides of an edge (a harmonic within
 * 250 Hz below a voiced column turns voiced, one just past it does not), the
 * isolated last band (harmonic 34 voiced, 33 not, more than 36 harmonics) and
 * the harmonics past the last column; a band that turns takes its magnitude
 * across the unvoiced factor, both ways (against the factor formed here). A
 * model with no voiced band, a tone model as the decoder plays one and a band
 * with no state keep their bands. The decoded model the public decoder
 * returns, the history and the stream's states keep the decoded voicing (the
 * reading is the rendering's). Then the mid-frame clause: between b0 20 and 41,
 * both with the word 11011(0), harmonic 8 of the mid-frame model is voiced in
 * both frames' own models (the clause on the column-read states keeps it;
 * read on the decoded states it was unvoiced in both and stayed so) and
 * harmonic 13 too (no clause at all, the columns' M, gives it unvoiced).
 */
static void
test_p25_own_columns(void) {
    long turned_up = 0, turned_down = 0, emptied = 0;
    for (int b0 = 0; b0 <= 207; ++b0) {
        mbe_parms frame;
        p25_frame(&frame, b0, "");
        for (int l = 1; l <= frame.L; ++l) {
            set_amplitude(&frame, l, (float)(10.0 + l));
        }
        for (int kind = 0; kind < 3; ++kind) {
            for (int j = 1; j <= frame.L; ++j) {
                mbe_parms mp = frame;
                for (int l = 1; l <= mp.L; ++l) {
                    mp.Vl[l] = (kind == 0) ? (l <= j) : ((kind == 1) ? (l >= j) : (l == j));
                }
                check_own_columns(&mp);
                struct mbe_subframe_model got;
                mbe_subframe_rendered_own_model(&mp, MBE_VOICED_SYNTHESIS_DVSI_IMBE, &got);
                for (int l = 1; l <= mp.L; ++l) {
                    turned_up += got.voiced[l] == 1 && mp.Vl[l] == 0;
                    turned_down += got.voiced[l] == 0 && mp.Vl[l] == 1;
                }
                emptied += !got.any_voiced;
            }
        }
    }
    assert(turned_up > 0 && turned_down > 0 && emptied > 0);

    /* No voiced band, a tone model, a band with no state: their bands kept. */
    mbe_parms quiet;
    p25_frame(&quiet, 150, "");
    struct mbe_subframe_model got, plain;
    mbe_subframe_rendered_own_model(&quiet, MBE_VOICED_SYNTHESIS_DVSI_IMBE, &got);
    mbe_subframe_own_model(&quiet, &plain);
    assert(memcmp(got.voiced, plain.voiced, sizeof(got.voiced)) == 0 && same_bits(got.magnitude, plain.magnitude, 57));
    mbe_parms tone;
    p25_frame(&tone, 53, "");
    for (int l = 1; l <= tone.L; ++l) {
        tone.Vl[l] = (l == 4 || l == 7) ? 1 : 0;
        tone.Ml[l] = (l == 4 || l == 7) ? tone_level(l) : 0.0f;
    }
    tone.Vl[0] = (1 << 24) | (53 << 16) | (7 << 8) | 4;
    mbe_set_frame_mark(&tone, MBE_FRAME_MARK_TONE);
    assert(reference_tone_model(&tone));
    mbe_subframe_rendered_own_model(&tone, MBE_VOICED_SYNTHESIS_DVSI_IMBE, &got);
    mbe_subframe_own_model(&tone, &plain);
    assert(memcmp(got.voiced, plain.voiced, sizeof(got.voiced)) == 0 && same_bits(got.magnitude, plain.magnitude, 57));
    /* The same structure in the model of a code with no row of those
     * harmonics (b0 60) is no tone model: read by the columns, which turn
     * some of its bands, as the reference's reading says. */
    mbe_parms forged;
    p25_frame(&forged, 60, "");
    for (int l = 1; l <= forged.L; ++l) {
        forged.Vl[l] = (l == 4 || l == 7) ? 1 : 0;
        forged.Ml[l] = (l == 4 || l == 7) ? tone_level(l) : 0.0f;
    }
    forged.Vl[0] = (1 << 24) | (60 << 16) | (7 << 8) | 4;
    mbe_set_frame_mark(&forged, MBE_FRAME_MARK_TONE);
    assert(!reference_tone_model(&forged));
    mbe_subframe_rendered_own_model(&forged, MBE_VOICED_SYNTHESIS_DVSI_IMBE, &got);
    mbe_subframe_own_model(&forged, &plain);
    assert(memcmp(got.voiced, plain.voiced, sizeof(got.voiced)) != 0);
    check_own_columns(&forged);
    mbe_parms none;
    p25_frame(&none, 86, "1000001100");
    none.Vl[18] = 2;
    mbe_subframe_rendered_own_model(&none, MBE_VOICED_SYNTHESIS_DVSI_IMBE, &got);
    assert(got.voiced[18] == 2);
    check_own_columns(&none);

    /* The decoded model, the history and the states keep the decoded voicing. */
    char imbe_d[88];
    set_imbe_voicing(imbe_d, 86, "1000001100");
    mbe_parms decoded, history, cur, prev, enhanced;
    mbe_initMbeParms(&decoded, &history, &enhanced);
    const int kind = mbe_decodeImbe4400Parms(imbe_d, &decoded, &history);
    assert(kind == 0);
    (void)kind;
    mbe_subframe_rendered_own_model(&decoded, MBE_VOICED_SYNTHESIS_DVSI_IMBE, &got);
    assert(decoded.Vl[18] == 0 && got.voiced[18] == 1);
    mbe_initMbeParms(&cur, &prev, &enhanced);
    float out[160];
    const int rc = mbe_processImbe4400Dataf(out, NULL, imbe_d, &cur, &prev, &enhanced);
    assert(rc >= 0);
    (void)rc;
    for (int l = 1; l <= decoded.L; ++l) {
        assert(prev.Vl[l] == decoded.Vl[l] && enhanced.Vl[l] == decoded.Vl[l] && cur.Vl[l] == decoded.Vl[l]);
    }
    assert(same_bits(prev.log2Ml, decoded.log2Ml, 57) && same_bits(&prev.w0, &decoded.w0, 1));

    /* The mid-frame clause, on the column-read states. */
    mbe_parms a, b;
    struct mbe_subframe_model mid;
    int c2[57], c0[57];
    p25_frame(&a, 20, "11011");
    p25_frame(&b, 41, "110110");
    mbe_subframe_mid_model(&a, &b, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI_IMBE, &mid);
    p25_rule_states(&a, "11011", &b, "110110", (double)mid.w0, mid.L, 1, c2);
    p25_rule_states(&a, "11011", &b, "110110", (double)mid.w0, mid.L, 0, c0);
    for (int l = 1; l <= mid.L; ++l) {
        assert(mid.voiced[l] == c2[l]);
    }
    assert(mid.voiced[8] == 1 && c0[8] == 0 && mid.voiced[13] == 1);
    /* Harmonic 13 by the columns' M alone: unvoiced. */
    int pa[9], pb[9];
    p25_word_samples(&a, "11011", pa);
    p25_word_samples(&b, "110110", pb);
    const double hz13 = (double)mid.w0 * 13.0 * 8000.0 / (2.0 * M_PI);
    assert(!(rule_column(pa, pb, p25_word_column(hz13)) || rule_column(pa, pb, p25_word_column(hz13 + 250.0))));
}

/* The voicing words of the P25 sweep for a frame of K bands (at most 12
 * characters and the terminator). */
static void
p25_sweep_word(int K, int pattern, char word[13]) {
    for (int band = 0; band < K; ++band) {
        int voiced = 0;
        switch (pattern) {
            case 0: voiced = 1; break;                  /* every band */
            case 1: voiced = band < (K + 1) / 2; break; /* the lower half */
            case 2: voiced = (band % 2) == 0; break;    /* alternate bands */
            default: voiced = (band % 3) != 1 || band == K - 1; break;
        }
        word[band] = voiced ? '1' : '0';
    }
    word[K] = '\0';
}

/* P25's columns across pitch steps, against the rule's statement on the
 * voicing words (p25_rule_states(): each frame's nearest harmonic in double,
 * ties upward): every pair of a code among every third from 0, with 134 and 161
 * (72 codes), before one among every fourth from 1, with 134 (53 codes), the 19
 * pairs of a code with itself left out (3,797 pairs, steps of up to 205 codes
 * up and 206 down), each with four voicing words in each frame (16 pairs of words:
 * 60,752 frame pairs; about a second in a Debug build), the frames decoded by
 * the P25 decoder. At P25's grid pitches and its floored parabola, 54 ordered
 * pairs of different codes put a mid-frame harmonic where the float quotient
 * and the double one take different nearest harmonics (among them 109 and
 * 163, in either order: test_p25_nearest_harmonic_across_a_step); before the
 * grid only 134 and 161 did, which the sweep keeps. The
 * voicing words are set from each band's parameter bit, found once per code. */
static void
test_p25_mid_columns_across_steps(void) {
    static int band_bits[208][13];
    static mbe_parms frames[208][4];
    static char words[208][4][13];
    static int ready[208];
    long pairs = 0;
    for (int b0 = 0; b0 < 208; ++b0) {
        if (b0 % 3 != 0 && b0 % 4 != 1 && b0 != 134) {
            continue;
        }
        mbe_parms probe;
        p25_frame(&probe, b0, "");
        for (int band = 1; band <= probe.K; ++band) {
            band_bits[b0][band] = imbe_band_bit(b0, band);
            assert(band_bits[b0][band] >= 0);
        }
        for (int w = 0; w < 4; ++w) {
            char imbe_d[88] = {0};
            mbe_parms prev, enhanced;
            p25_sweep_word(probe.K, w, words[b0][w]);
            set_imbe_b0(imbe_d, b0);
            for (int band = 1; band <= probe.K; ++band) {
                imbe_d[band_bits[b0][band]] = (char)(words[b0][w][band - 1] == '1');
            }
            mbe_initMbeParms(&frames[b0][w], &prev, &enhanced);
            const int kind = mbe_decodeImbe4400Parms(imbe_d, &frames[b0][w], &prev);
            assert(kind == 0);
            (void)kind;
        }
        ready[b0] = 1;
    }
    for (int a = 0; a < 208; ++a) {
        for (int b = 0; b < 208; ++b) {
            const int first = (a % 3 == 0) || a == 134 || a == 161;
            const int second = (b % 4 == 1) || b == 134;
            if (a == b || !first || !second) {
                continue;
            }
            assert(ready[a] && ready[b]);
            ++pairs;
            for (int wa = 0; wa < 4; ++wa) {
                for (int wb = 0; wb < 4; ++wb) {
                    struct mbe_subframe_model mid;
                    int want[57];
                    const mbe_parms* prev = &frames[a][wa];
                    const mbe_parms* cur = &frames[b][wb];
                    mbe_subframe_mid_model(prev, cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI_IMBE, &mid);
                    p25_rule_states(prev, words[a][wa], cur, words[b][wb], (double)mid.w0, mid.L, 1, want);
                    for (int l = 1; l <= mid.L; ++l) {
                        assert(mid.voiced[l] == want[l]);
                    }
                }
            }
        }
    }
    assert(pairs == 3797);
}

/* The state of a stream (all three states and the frame's samples) as bits. */
static int
same_stream_state(const mbe_parms* a, const mbe_parms* b) {
    int same = same_bits(&a->w0, &b->w0, 1) && a->L == b->L && a->K == b->K && a->swn == b->swn
               && a->tonePhase == b->tonePhase && a->amplitudeThreshold == b->amplitudeThreshold
               && a->errorCountTotal == b->errorCountTotal && a->errorCount4 == b->errorCount4
               && a->repeatCount == b->repeatCount;
    for (int l = 0; l < 57; ++l) {
        same &= a->Vl[l] == b->Vl[l];
    }
    same &= same_bits(a->Ml, b->Ml, 57) && same_bits(a->log2Ml, b->log2Ml, 57) && same_bits(a->PHIl, b->PHIl, 57);
    same &= same_bits(a->PSIl, b->PSIl, 57) && same_bits(&a->gamma, &b->gamma, 1)
            && same_bits(&a->localEnergy, &b->localEnergy, 1) && same_bits(&a->errorRate, &b->errorRate, 1)
            && same_bits(&a->mutingThreshold, &b->mutingThreshold, 1);
    same &= same_bits(a->previousUw, b->previousUw, 256) && same_bits(&a->noiseSeed, &b->noiseSeed, 1)
            && same_bits(a->noiseOverlap, b->noiseOverlap, 96);
    return same;
}

/* A Golay (23,12) word whose data bits 11..22 are set in `word`: its parity
 * bits 0..10, the remainder of the data times x^11 divided by the code's
 * generator polynomial x^11 + x^10 + x^6 + x^5 + x^4 + x^2 + 1 (0xC75). */
static void
golay_parity(char word[23]) {
    uint32_t v = 0u;
    for (int j = 22; j >= 11; --j) {
        v = (v << 1) | (uint32_t)(word[j] & 1);
    }
    v <<= 11;
    for (int bit = 22; bit >= 11; --bit) {
        if (((v >> bit) & 1u) != 0u) {
            v ^= 0xC75u << (bit - 11);
        }
    }
    for (int j = 0; j < 11; ++j) {
        word[j] = (char)((v >> j) & 1u);
    }
}

/* `received` decodes back to the data of code word `word`, each of its
 * flipped data bits counted as corrected. */
static void
check_golay_decodes_to(const char word[23], const char received[23]) {
    char out[23];
    int data_flips = 0;
    for (int j = 11; j < 23; ++j) {
        data_flips += received[j] != word[j];
    }
    const int corrected = mbe_golay2312(received, out);
    assert(corrected == data_flips);
    assert(memcmp(out + 11, word + 11, 12) == 0);
    (void)corrected;
    (void)data_flips;
}

/* golay_parity() builds code words: every pattern of up to three flipped bits
 * of a built word decodes back to its data. */
static void
test_golay_parity_code_words(void) {
    for (unsigned data = 0u; data < 4096u; data += 37u) {
        char word[23], received[23];
        for (int j = 0; j < 12; ++j) {
            word[11 + j] = (char)((data >> j) & 1u);
        }
        golay_parity(word);
        memcpy(received, word, sizeof(received));
        check_golay_decodes_to(word, received);
        for (int a = 0; a < 23; ++a) {
            received[a] ^= 1;
            check_golay_decodes_to(word, received);
            for (int b = a + 1; b < 23; ++b) {
                received[b] ^= 1;
                check_golay_decodes_to(word, received);
                for (int c = b + 1; c < 23; ++c) {
                    received[c] ^= 1;
                    check_golay_decodes_to(word, received);
                    received[c] ^= 1;
                }
                received[b] ^= 1;
            }
            received[a] ^= 1;
        }
    }
}

/* A ProVoice (15,11) Hamming word with data bits 4..14 set: its parity bits. */
static void
hamming7100_parity(char word[15]) {
    for (int parity = 0; parity < 16; ++parity) {
        char out[15];
        for (int j = 0; j < 4; ++j) {
            word[j] = (char)((parity >> j) & 1);
        }
        if (mbe_7100x4400hamming1511(word, out) == 0) {
            return;
        }
    }
    assert(0);
}

/* The ProVoice (IMBE 7100x4400) layout of parameter bits given in the 7200
 * layout the ProVoice decoder converts to (mbe_convertImbe7100to7200(), whose
 * permutation this runs backwards). */
static void
imbe7100_layout(const char t[88], char d[88]) {
    const int b0 =
        (t[0] << 7) | (t[1] << 6) | (t[2] << 5) | (t[3] << 4) | (t[4] << 3) | (t[5] << 2) | (t[85] << 1) | t[86];
    const float w0 = (float)(4 * M_PI) / (float)((float)b0 + 39.5);
    const int L = (int)(0.9254 * (int)((M_PI / w0) + 0.25));
    const int K = (L < 37) ? (int)((float)(L + 2) / (float)3) : 12;
    memset(d, 0, 88);
    d[0] = t[87];
    d[42] = t[48 + K];
    d[43] = t[49 + K];
    for (int i = 0; i < K; ++i) {
        d[44 + i] = t[48 + i];
    }
    int j = 0, k = 1;
    while (j < 87) {
        d[k] = t[j];
        if (++j == 48) {
            j += K + 2;
        }
        if (++k == 42) {
            k += K + 2;
        }
    }
}

/* A ProVoice frame (7 x 24 bits, as received) that decodes, with no error, to
 * parameter bits `t` in the 7200 layout: the 7100 layout's fields placed in the
 * code words as mbe_decodeImbe7100x4400Frame() reads them, their parity bits
 * found by the decoders themselves, and the code words C1 to C5 modulated with
 * the sequence seeded from C0's data, which the decoder takes off again. */
static void
pack_imbe7100(const char t[88], char fr[7][24]) {
    char d[88], word[23], hword[15];
    imbe7100_layout(t, d);
    memset(fr, 0, sizeof(char[7][24]));
    memset(word, 0, sizeof(word));
    for (int j = 18; j > 11; --j) {
        word[j - 1] = d[18 - j];
    }
    golay_parity(word);
    for (int j = 0; j < 18; ++j) {
        fr[0][j + 1] = word[j];
    }
    int n = 7;
    for (int i = 1; i < 4; ++i) {
        memset(word, 0, sizeof(word));
        for (int j = 22; j > 10; --j) {
            word[j] = d[n++];
        }
        golay_parity(word);
        for (int j = 0; j < 23; ++j) {
            fr[i][(i == 1) ? j + 1 : j] = word[j];
        }
    }
    for (int i = 4; i < 6; ++i) {
        memset(hword, 0, sizeof(hword));
        for (int j = 14; j >= 4; --j) {
            hword[j] = d[n++];
        }
        hamming7100_parity(hword);
        for (int j = 0; j < 15; ++j) {
            fr[i][j] = hword[j];
        }
    }
    for (int j = 22; j >= 0; --j) {
        fr[6][j] = d[n++];
    }
    assert(n == 88);
    /* The modulation is an exclusive or, so modulating is demodulating. */
    const int rc = mbe_demodulateImbe7100x4400Data(fr);
    assert(rc == 0);
    (void)rc;
    char back[88];
    mbe_process_result result;
    const int errors = mbe_decodeImbe7100x4400Frame((const char (*)[24])fr, back, &result);
    assert(errors == 0 && (result.flags & MBE_PROCESS_FLAG_PROVOICE) != 0u);
    (void)errors;
    for (int i = 0; i < 88; ++i) {
        assert(back[i] == t[i]);
    }
}

/* A tone mark forged in a caller's P25 state changes nothing: three frames of
 * b0 86, word 0011110000, then a frame with no voiced band at b0 25 (lacking a
 * pitch), through mbe_processImbe4400Dataf() (P25, and ProVoice with its flag)
 * and through ProVoice's own entry point, mbe_processImbe7100x4400Framef(), the
 * same parameter bits packed in ProVoice frames (pack_imbe7100()). With
 * MBE_FRAME_MARK_TONE in prev_mp_enhanced (the last frame played), in prev_mp
 * or in cur_mp before the last frame, its samples and all three states after it
 * are exactly those of the stream without the mark. (Before the rule was
 * applied after a tone model, the mark in prev_mp_enhanced changed 159 of the
 * 160 samples and the pulse phase.) */
static void
test_p25_forged_tone_in_state(void) {
    char voiced[88], unvoiced[88] = {0};
    char voiced_fr[7][24], unvoiced_fr[7][24];
    const float tone = 4.0f;
    set_imbe_voicing(voiced, 86, "0011110000");
    set_imbe_b0(unvoiced, 25);
    pack_imbe7100(voiced, voiced_fr);
    pack_imbe7100(unvoiced, unvoiced_fr);
    /* 0: P25 through the data path; 1: ProVoice through the data path with its
     * flag; 2: ProVoice through its own frame entry point, which sets it. */
    for (int entry = 0; entry < 3; ++entry) {
        for (int slot = 0; slot < 3; ++slot) {
            mbe_parms s[2][3];
            float out[2][160];
            mbe_initMbeParms(&s[0][0], &s[0][1], &s[0][2]);
            for (int f = 0; f < 4; ++f) {
                if (f == 3) {
                    memcpy(s[1], s[0], sizeof(s[1]));
                    memcpy(&s[1][slot].PHIl[0], &tone, sizeof(tone));
                }
                for (int k = 0; k < ((f == 3) ? 2 : 1); ++k) {
                    mbe_process_result result;
                    char imbe_d[88];
                    int rc;
                    mbe_initProcessResult(&result);
                    if (entry == 2) {
                        rc = mbe_processImbe7100x4400Framef(out[k], &result,
                                                            (const char (*)[24])((f == 3) ? unvoiced_fr : voiced_fr),
                                                            imbe_d, &s[k][0], &s[k][1], &s[k][2]);
                        assert((result.flags & MBE_PROCESS_FLAG_PROVOICE) != 0u);
                    } else {
                        result.flags |= (entry == 1) ? MBE_PROCESS_FLAG_PROVOICE : 0u;
                        rc = mbe_processImbe4400Dataf(out[k], &result, (f == 3) ? unvoiced : voiced, &s[k][0], &s[k][1],
                                                      &s[k][2]);
                    }
                    assert(rc >= 0);
                    (void)rc;
                }
            }
            assert(same_bits(out[0], out[1], 160));
            for (int i = 0; i < 3; ++i) {
                assert(same_stream_state(&s[0][i], &s[1][i]));
            }
        }
    }
}

/* The paths test_row17_mark_in_codec_states() plays. */
enum row17_path { ROW17_DSTAR, ROW17_P25, ROW17_RATE33, ROW17_PROVOICE, ROW17_PATHS };

/* A frame's bits for each path: parameter bits for the data paths, ProVoice
 * frames (7 x 24, pack_imbe7100()) for ProVoice's own entry point. */
struct row17_frame {
    char bits[88];
    char fr[7][24];
};

/* One frame of a path, returning its result's flags: D-STAR, P25 and rate 33
 * through their data paths, ProVoice through mbe_processImbe7100x4400Framef(). */
static unsigned
row17_path_frame(enum row17_path path, const struct row17_frame* frame, float out[160], mbe_parms s[3]) {
    mbe_process_result result;
    char imbe_d[88];
    int rc;
    mbe_initProcessResult(&result);
    switch (path) {
        case ROW17_DSTAR: rc = mbe_processAmbe2400Dataf(out, &result, frame->bits, &s[0], &s[1], &s[2]); break;
        case ROW17_P25: rc = mbe_processImbe4400Dataf(out, &result, frame->bits, &s[0], &s[1], &s[2]); break;
        case ROW17_RATE33: rc = mbe_processAmbe2450Dataf(out, &result, frame->bits, &s[0], &s[1], &s[2]); break;
        default:
            rc = mbe_processImbe7100x4400Framef(out, &result, (const char (*)[24])frame->fr, imbe_d, &s[0], &s[1],
                                                &s[2]);
            assert((result.flags & MBE_PROCESS_FLAG_PROVOICE) != 0u);
            break;
    }
    assert(rc >= 0);
    (void)rc;
    assert(all_finite(out, 160));
    return result.flags;
}

/* The last two frames of the stream test_row17_mark_in_codec_states() plays:
 * the state `s` with `mark` in slot `slot` (cur_mp, prev_mp,
 * prev_mp_enhanced), then, with `lost`, a lost frame, and a voiced frame. The
 * samples go to `out` and the three states the path returns to `t`. */
static void
row17_stream_tail(enum row17_path path, const mbe_parms s[3], int slot, enum mbe_frame_mark mark, int lost,
                  const struct row17_frame* lost_frame, const struct row17_frame* after, float out[320],
                  mbe_parms between[3], mbe_parms t[3]) {
    memcpy(t, s, 3 * sizeof(mbe_parms));
    mbe_set_frame_mark(&t[slot], mark);
    if (lost) {
        const unsigned flags = row17_path_frame(path, lost_frame, out, t);
        assert((flags & MBE_PROCESS_FLAG_REPEAT) != 0u && (flags & MBE_PROCESS_FLAG_MUTE) == 0u);
        (void)flags;
    } else {
        memset(out, 0, 160 * sizeof(float));
    }
    memcpy(between, t, 3 * sizeof(mbe_parms));
    row17_path_frame(path, after, out + 160, t);
}

/* Two returned states alike in everything but the mark word (PHIl[0]). */
static int
same_state_but_mark(const mbe_parms* a, const mbe_parms* b) {
    mbe_parms x = *a, y = *b;
    mbe_set_frame_mark(&x, MBE_FRAME_MARK_NONE);
    mbe_set_frame_mark(&y, MBE_FRAME_MARK_NONE);
    return same_stream_state(&x, &y);
}

/* Frame bits for a path: D-STAR b0 and b1, P25 (and ProVoice) b0 and a voicing
 * word ("" for none), rate 33 b0 and V/UV row. */
static void
row17_frame_for(enum row17_path path, int b0, int voicing, const char* word, struct row17_frame* frame) {
    memset(frame, 0, sizeof(*frame));
    if (path == ROW17_DSTAR) {
        set_ambe2400(frame->bits, b0, voicing);
    } else if (path == ROW17_RATE33) {
        set_ambe2450(frame->bits, b0, voicing);
    } else {
        if (word[0] != '\0') {
            set_imbe_voicing(frame->bits, b0, word);
        } else {
            set_imbe_b0(frame->bits, b0);
        }
        if (path == ROW17_PROVOICE) {
            pack_imbe7100(frame->bits, frame->fr);
        }
    }
}

/*
 * MBE_FRAME_MARK_MID_COLUMN_0 in a caller's state, in each of the three slots
 * (cur_mp, prev_mp, prev_mp_enhanced), through D-STAR's, P25's and rate 33's
 * data paths and ProVoice's own entry point (mbe_processImbe7100x4400Framef(),
 * frames packed for it). The stream: three voiced frames, a frame with no
 * voiced band through whose first half the train ran on (rate 33: V/UV row
 * 17, which its decoder marks MBE_FRAME_MARK_MID_COLUMN_0; D-STAR b0 34 and
 * P25 and ProVoice b0 25, which lack a pitch and are marked
 * MBE_FRAME_MARK_PITCH_ABSENT, the voicing before held to mid-frame in the
 * columns), then a voiced frame of another pitch, directly or after a lost
 * frame (D-STAR b0 125, P25 and ProVoice b0 255, rate 33 b0 121), which
 * repeats the last frame played or the history. Against the same state with
 * no mark in that slot (MBE_FRAME_MARK_NONE in its place):
 * - the samples: on the last frame played (prev_mp_enhanced) of the rate-33
 *   path, before the voiced frame, the train that frame stored is loaded under
 *   the mark, as under MBE_FRAME_MARK_PITCH_ABSENT, whose stream it plays bit
 *   for bit; everywhere else (every slot of D-STAR's, P25's and ProVoice's
 *   paths, rate 33's other slots, and rate 33's last frame played before a
 *   lost frame, whose repeat drops the mark and starts afresh) the samples are
 *   bit for bit those with no mark there;
 * - the three states returned: after the voiced frame, wherever the samples
 *   are alike, all three exactly those of the stream with no mark (and in the
 *   rate-33 case where the mark acts, those of the stream under
 *   PITCH_ABSENT); after a lost frame alike in everything but the mark word,
 *   which is state like any other: the forged 6 in prev_mp travels on where
 *   the path copies it (D-STAR's, P25's and ProVoice's repeat loads the
 *   history, so all three returned states hold 6 where the stream with no mark
 *   holds 0; rate 33's repeat keeps its history in prev_mp, which still holds
 *   6), and every other mark word is the stream's with no mark.
 * The mark in the slot replaces the mark the state held: on D-STAR's and P25's
 * last frame played it replaces MBE_FRAME_MARK_PITCH_ABSENT, whose train the
 * next frame would otherwise take on, so 6 there plays as no mark does, not as
 * the stream with its own mark (shown below).
 */
static void
test_row17_mark_in_codec_states(void) {
    static const enum mbe_frame_mark own_marks[ROW17_PATHS] = {MBE_FRAME_MARK_PITCH_ABSENT, MBE_FRAME_MARK_PITCH_ABSENT,
                                                               MBE_FRAME_MARK_MID_COLUMN_0,
                                                               MBE_FRAME_MARK_PITCH_ABSENT};

    for (int p = 0; p < ROW17_PATHS; ++p) {
        const enum row17_path path = (enum row17_path)p;
        struct row17_frame voiced, held, after, lost;
        row17_frame_for(path, (path == ROW17_RATE33) ? 40 : ((path == ROW17_DSTAR) ? 45 : 86),
                        (path == ROW17_DSTAR) ? 0xC : 0, "1111111100", &voiced);
        row17_frame_for(path, (path == ROW17_RATE33) ? 60 : ((path == ROW17_DSTAR) ? 34 : 25),
                        (path == ROW17_RATE33) ? 17 : 0, "", &held);
        row17_frame_for(path, (path == ROW17_RATE33) ? 50 : ((path == ROW17_DSTAR) ? 50 : 92),
                        (path == ROW17_DSTAR) ? 0xF : 0, "1111111100", &after);
        row17_frame_for(path, (path == ROW17_RATE33) ? 121 : ((path == ROW17_DSTAR) ? 125 : 255),
                        (path == ROW17_DSTAR) ? 0xF : 0, "", &lost);
        mbe_parms s[3];
        float out[160];
        mbe_initMbeParms(&s[0], &s[1], &s[2]);
        for (int f = 0; f < 3; ++f) {
            row17_path_frame(path, &voiced, out, s);
        }
        row17_path_frame(path, &held, out, s);
        /* The last frame played: no voiced band, its decoder's mark, a train
         * that ran on through its first half. */
        assert(!reference_voiced(&s[2]) && mbe_frame_mark(&s[2]) == own_marks[p]);
        assert(s[2].noiseOverlap[0] >= 1.0f && pulse_phase(&s[2]) > 0.0);
        for (int lost_first = 0; lost_first < 2; ++lost_first) {
            for (int slot = 0; slot < 3; ++slot) {
                float plain[320], marked[320];
                mbe_parms plain_s[3], marked_s[3], plain_b[3], marked_b[3];
                row17_stream_tail(path, s, slot, MBE_FRAME_MARK_NONE, lost_first, &lost, &after, plain, plain_b,
                                  plain_s);
                row17_stream_tail(path, s, slot, MBE_FRAME_MARK_MID_COLUMN_0, lost_first, &lost, &after, marked,
                                  marked_b, marked_s);
                const int acts = path == ROW17_RATE33 && slot == 2 && !lost_first;
                assert(same_bits(marked, plain, 320) == !acts);
                if (acts) {
                    /* As the marks already honoured there load it: the samples
                     * and the states those of the stream under PITCH_ABSENT. */
                    float own[320];
                    mbe_parms own_b[3], own_s[3];
                    row17_stream_tail(path, s, slot, MBE_FRAME_MARK_PITCH_ABSENT, 0, &lost, &after, own, own_b, own_s);
                    assert(same_bits(marked, own, 320));
                    for (int i = 0; i < 3; ++i) {
                        assert(same_stream_state(&marked_s[i], &own_s[i]));
                    }
                    continue;
                }
                for (int i = 0; i < 3; ++i) {
                    /* After the voiced frame: every state as with no mark. */
                    assert(same_stream_state(&marked_s[i], &plain_s[i]));
                    if (!lost_first) {
                        continue;
                    }
                    /* After the lost frame: alike but for the mark word, which
                     * the forged prev_mp carries on where the path copies it:
                     * D-STAR's, P25's and ProVoice's repeat loads the history
                     * into all three states; rate 33's keeps its history in
                     * prev_mp and repeats the last frame played. */
                    assert(same_state_but_mark(&marked_b[i], &plain_b[i]));
                    const int travels = slot == 1 && (path != ROW17_RATE33 || i == 1);
                    assert(mbe_frame_mark(&marked_b[i])
                           == (travels ? MBE_FRAME_MARK_MID_COLUMN_0 : mbe_frame_mark(&plain_b[i])));
                    assert(!travels || mbe_frame_mark(&plain_b[i]) == MBE_FRAME_MARK_NONE);
                }
            }
        }
        if (path != ROW17_RATE33) {
            /* The train the last frame played stored is heard when it runs on:
             * under the decoder's own PITCH_ABSENT the samples differ from
             * those with no mark (and so with 6) in its place. */
            float own[320], plain[320];
            mbe_parms own_b[3], own_s[3], plain_b[3], plain_s[3];
            row17_stream_tail(path, s, 2, MBE_FRAME_MARK_PITCH_ABSENT, 0, &lost, &after, own, own_b, own_s);
            row17_stream_tail(path, s, 2, MBE_FRAME_MARK_NONE, 0, &lost, &after, plain, plain_b, plain_s);
            assert(!same_bits(own, plain, 320));
        }
    }
}

/* The tone forgeries test_p25_tone_model_forgeries() tries, on the last frame
 * played (prev_mp_enhanced) of a stream that has just played a real P25 tone
 * frame (DTMF 1: b0 53, harmonics 4 and 7, a row of code 53). */
enum tone_forgery {
    TONE_REAL,          /* the state as played: a tone model, which acts */
    TONE_REVIEW,        /* b0 140's model, harmonics 4 and 7, word 0x01ff0704 (code 255) */
    TONE_CODE_NO_ROWS,  /* b0 60's model and a word of code 60, which has no rows */
    TONE_OTHER_ROW,     /* code 53's word naming harmonics 7 and 9, a row of codes 80 and 97 */
    TONE_NO_SUCH_ROW,   /* code 53's word naming harmonics 5 and 7, a row of no code */
    TONE_PITCH_ULP,     /* the pitch one ulp above code 53's */
    TONE_OTHER_L,       /* L another code's (b0 60's) */
    TONE_OTHER_K,       /* K another code's (b0 60's) */
    TONE_OTHER_SOUNDS,  /* one other magnitude not zero (harmonic 10 at 1e-3) */
    TONE_NEGATIVE_ZERO, /* one other magnitude -0, not 0 by its bits */
    TONE_HALF_VOICED,   /* tone harmonic 7 unvoiced */
    TONE_SILENT_TONE,   /* tone harmonic 7 voiced at 0 */
    TONE_NAN_TONE,      /* tone harmonic 7 voiced at a NaN */
    TONE_BOTH_SILENT,   /* both tone harmonics at 0 (in the ratio: only positivity refuses it) */
    TONE_BOTH_NEG_ZERO, /* both at -0 (likewise) */
    TONE_LEVELS_APART,  /* the two levels 1 and 100 */
    TONE_RATIO_1E3,     /* the levels' ratio off the player's by 1e-3 */
    TONE_RATIO_2E6,     /* by 2e-6 */
    TONE_RATIO_2E7,     /* by 2e-7: inside the 2^-20 allowed, a tone model (it acts) */
    TONE_LOG_NAN,       /* log2Ml[6] a NaN */
    TONE_LOG_INF,       /* log2Ml[6] +infinity */
    TONE_LOG_NINF,      /* log2Ml[6] -infinity */
    TONE_LOG_SUBNORMAL, /* log2Ml[6] the smallest subnormal: finite, a tone model (it acts) */
    TONE_SHORTER,       /* L one less (b0 53: 21 -> 20), K kept */
    TONE_MARK_ALONE,    /* the mark, Vl[0] 0 */
    TONE_WORD_ALONE,    /* the word, no mark */
    TONE_ON_SPEECH,     /* the mark alone on a speech model (b0 80, word 111110000, as decoded) */
    TONE_EXTRA_VOICED,  /* a harmonic the word does not name voiced (harmonic 10, at 0) */
    TONE_FORGERIES
};

/* The model of P25 pitch code b0 (w0, L and K as the decoder stores them) with
 * the tone structure: harmonics l1 and l2 voiced at their tone levels
 * (tone_level()), every other harmonic unvoiced at 0. */
static void
tone_structure_at(mbe_parms* mp, int b0, int l1, int l2) {
    mbe_parms coded;
    p25_frame(&coded, b0, "");
    mp->w0 = coded.w0;
    mp->L = coded.L;
    mp->K = coded.K;
    for (int l = 1; l <= 56; ++l) {
        const int tone = l == l1 || l == l2;
        mp->Vl[l] = tone ? 1 : 0;
        mp->Ml[l] = tone ? tone_level(l) : 0.0f;
    }
}

/* Forgery `kind` on the tone model `mp` (code 53, harmonics 4 and 7). */
static void
forge_tone(mbe_parms* mp, enum tone_forgery kind) {
    mbe_parms other;
    p25_frame(&other, 60, "");
    switch (kind) {
        case TONE_REVIEW:
            tone_structure_at(mp, 140, 4, 7);
            mp->Vl[0] = 0x01ff0704;
            break;
        case TONE_CODE_NO_ROWS:
            tone_structure_at(mp, 60, 4, 7);
            mp->Vl[0] = (1 << 24) | (60 << 16) | (7 << 8) | 4;
            break;
        case TONE_OTHER_ROW:
            tone_structure_at(mp, 53, 7, 9);
            mp->Vl[0] = (1 << 24) | (53 << 16) | (9 << 8) | 7;
            break;
        case TONE_NO_SUCH_ROW:
            tone_structure_at(mp, 53, 5, 7);
            mp->Vl[0] = (1 << 24) | (53 << 16) | (7 << 8) | 5;
            break;
        case TONE_PITCH_ULP: {
            uint32_t bits;
            memcpy(&bits, &mp->w0, sizeof(bits));
            ++bits;
            memcpy(&mp->w0, &bits, sizeof(bits));
            break;
        }
        case TONE_OTHER_L:
            assert(other.L != mp->L);
            mp->L = other.L;
            break;
        case TONE_OTHER_K:
            assert(other.K != mp->K);
            mp->K = other.K;
            break;
        case TONE_OTHER_SOUNDS: mp->Ml[10] = 1.0e-3f; break;
        case TONE_NEGATIVE_ZERO: mp->Ml[10] = -0.0f; break;
        case TONE_HALF_VOICED: mp->Vl[7] = 0; break;
        case TONE_SILENT_TONE: mp->Ml[7] = 0.0f; break;
        case TONE_BOTH_SILENT:
            mp->Ml[4] = 0.0f;
            mp->Ml[7] = 0.0f;
            break;
        case TONE_BOTH_NEG_ZERO:
            mp->Ml[4] = -0.0f;
            mp->Ml[7] = -0.0f;
            break;
        case TONE_NAN_TONE: {
            const uint32_t nan_bits = 0x7FC00000u;
            memcpy(&mp->Ml[7], &nan_bits, sizeof(nan_bits));
            break;
        }
        case TONE_LEVELS_APART:
            mp->Ml[4] = 1.0f;
            mp->Ml[7] = 100.0f;
            break;
        case TONE_RATIO_1E3: mp->Ml[7] = (float)((double)mp->Ml[7] * (1.0 + 1.0e-3)); break;
        case TONE_RATIO_2E6: mp->Ml[7] = (float)((double)mp->Ml[7] * (1.0 + 2.0e-6)); break;
        case TONE_RATIO_2E7: mp->Ml[7] = (float)((double)mp->Ml[7] * (1.0 + 2.0e-7)); break;
        case TONE_LOG_NAN:
        case TONE_LOG_INF:
        case TONE_LOG_NINF:
        case TONE_LOG_SUBNORMAL: {
            static const uint32_t classes[] = {0x7FC00000u, 0x7F800000u, 0xFF800000u, 0x00000001u};
            memcpy(&mp->log2Ml[6], &classes[kind - TONE_LOG_NAN], sizeof(float));
            break;
        }
        case TONE_SHORTER: mp->L -= 1; break;
        case TONE_MARK_ALONE: mp->Vl[0] = 0; break;
        case TONE_WORD_ALONE: mbe_set_frame_mark(mp, MBE_FRAME_MARK_NONE); break;
        case TONE_ON_SPEECH: {
            const mbe_parms keep = *mp;
            p25_frame(mp, 80, "111110000");
            memcpy(mp->noiseOverlap, keep.noiseOverlap, sizeof(mp->noiseOverlap));
            mp->Vl[0] = 0;
            break;
        }
        case TONE_EXTRA_VOICED: mp->Vl[10] = 1; break;
        default: break;
    }
    if (kind != TONE_WORD_ALONE) {
        mbe_set_frame_mark(mp, MBE_FRAME_MARK_TONE);
    }
}

/* The next frame of `path` after the states `s` (copied): its samples and the
 * three states it returns. */
static void
tone_forgery_next(enum row17_path path, const mbe_parms s[3], const struct row17_frame* next, float out[160],
                  mbe_parms after[3]) {
    memcpy(after, s, sizeof(mbe_parms[3]));
    (void)row17_path_frame(path, next, out, after);
}

/*
 * A P25 tone model counts only as the decoder plays one (mbe_imbe4400_tone_model()):
 * a stream plays a real DTMF 1 frame (b0 53, word 1110000, harmonics 4 and 7
 * loud, quantized by the IMBE encoder's quantizer), whose last frame played
 * (prev_mp_enhanced) is then the tone model, and the next frame is a voiced b0
 * 80 frame (word 111110000) through the public P25 data path. Each forgery of
 * that state (enum tone_forgery: the review's, which changed 133 of the next
 * frame's 160 samples before the check, and one per condition dropped: among
 * them the levels 1 and 100, the ratio off the player's by 1e-3 and by 2e-6,
 * a NaN and both infinities in log2Ml, L one less with K kept, the mark alone
 * on a speech model, a harmonic the word does not name voiced) plays exactly
 * as the same history without it (the mark cleared and Vl[0] 0): the samples
 * and all three returned states alike, and the next frame's mid-frame model
 * in P25's rendering the one built after that history, not the frame's own.
 * The real state acts (the samples differ from those without its mark and
 * word, and the next frame takes its own model at mid-frame, the frame after a
 * tone model), and so do two states the test accepts as what stays free: the
 * ratio off by 2e-7 (inside the 2^-20 allowed) and a subnormal log2Ml (finite):
 * a caller's state that passes the decoder's own test is the state of a stream
 * that played that tone model, and plays as one. ProVoice (its own
 * entry point, mbe_processImbe7100x4400Framef(), and the data path with its
 * flag), D-STAR's and rate 33's data paths, given the same forged state in
 * prev_mp_enhanced (in their own streams), play every case, the real one
 * included, as with the mark cleared (their own words in Vl[0] kept, as
 * their decoders read words there).
 */
static void
test_p25_tone_model_forgeries(void) {
    mbe_parms tone_s[3];
    mbe_initMbeParms(&tone_s[0], &tone_s[1], &tone_s[2]);
    {
        float logm[57], out[160];
        const unsigned char bands[12] = {1, 1, 1, 0, 0, 0, 0};
        for (int l = 0; l < 57; ++l) {
            logm[l] = (l == 4 || l == 7) ? 11.0f : 2.0f;
        }
        struct row17_frame tone_frame;
        memset(&tone_frame, 0, sizeof(tone_frame));
        mbe_imbe4400_quantize_amplitudes(53, bands, logm, &tone_s[1], 0, tone_frame.bits);
        (void)row17_path_frame(ROW17_P25, &tone_frame, out, tone_s);
    }
    assert(mbe_frame_mark(&tone_s[2]) == MBE_FRAME_MARK_TONE);
    assert(tone_s[2].Vl[0] == ((1 << 24) | (53 << 16) | (7 << 8) | 4) && reference_tone_model(&tone_s[2]));

    for (int p = 0; p < ROW17_PATHS; ++p) {
        const enum row17_path path = (enum row17_path)p;
        struct row17_frame lead, next;
        row17_frame_for(path, (path == ROW17_RATE33) ? 40 : ((path == ROW17_DSTAR) ? 45 : 86),
                        (path == ROW17_DSTAR) ? 0xC : 0, "1111111100", &lead);
        row17_frame_for(path, (path == ROW17_RATE33) ? 50 : ((path == ROW17_DSTAR) ? 50 : 80),
                        (path == ROW17_DSTAR) ? 0xF : 0, "111110000", &next);
        mbe_parms base[3];
        if (path == ROW17_P25) {
            memcpy(base, tone_s, sizeof(base));
        } else {
            float out[160];
            mbe_initMbeParms(&base[0], &base[1], &base[2]);
            for (int f = 0; f < 3; ++f) {
                row17_path_frame(path, &lead, out, base);
            }
        }
        for (int k = 0; k < TONE_FORGERIES; ++k) {
            mbe_parms forged[3], plain[3], forged_after[3], plain_after[3];
            float forged_out[160], plain_out[160];
            memcpy(forged, base, sizeof(forged));
            forged[2] = tone_s[2];
            forge_tone(&forged[2], (enum tone_forgery)k);
            const int accepted = k == TONE_REAL || k == TONE_RATIO_2E7 || k == TONE_LOG_SUBNORMAL;
            const int reference_accepts = reference_tone_model(&forged[2]);
            assert(accepted == reference_accepts);
            memcpy(plain, forged, sizeof(plain));
            mbe_set_frame_mark(&plain[2], MBE_FRAME_MARK_NONE);
            if (path == ROW17_P25 || path == ROW17_PROVOICE) {
                plain[2].Vl[0] = 0;
            }
            tone_forgery_next(path, forged, &next, forged_out, forged_after);
            tone_forgery_next(path, plain, &next, plain_out, plain_after);
            if (path == ROW17_P25) {
                /* The next frame's mid-frame model as P25's rendering builds it
                 * after the forged last frame: the frame's own model where that
                 * state is a tone model, and otherwise the one it builds after
                 * the same state without the forgery's mark and word. */
                struct mbe_subframe_model mid_forged, mid_plain, own;
                mbe_subframe_mid_model(&forged[2], &forged_after[2], 0, MBE_SYNTHESIS_CONTINUES,
                                       MBE_VOICED_SYNTHESIS_DVSI_IMBE, &mid_forged);
                mbe_subframe_mid_model(&plain[2], &forged_after[2], 0, MBE_SYNTHESIS_CONTINUES,
                                       MBE_VOICED_SYNTHESIS_DVSI_IMBE, &mid_plain);
                mbe_subframe_rendered_own_model(&forged_after[2], MBE_VOICED_SYNTHESIS_DVSI_IMBE, &own);
                assert(same_model(&mid_forged, accepted ? &own : &mid_plain));
                assert(!same_model(&mid_plain, &own));
            }
            const int acts = path == ROW17_P25 && accepted;
            assert(same_bits(forged_out, plain_out, 160) == !acts);
            if (!acts) {
                for (int i = 0; i < 3; ++i) {
                    assert(same_stream_state(&forged_after[i], &plain_after[i]));
                }
            }
            if (path == ROW17_P25) {
                /* ProVoice through the data path with its flag, on the P25 states. */
                mbe_parms pv_f[3], pv_p[3];
                float pv_fo[160] = {0}, pv_po[160] = {0};
                memcpy(pv_f, forged, sizeof(pv_f));
                memcpy(pv_p, plain, sizeof(pv_p));
                for (int w = 0; w < 2; ++w) {
                    mbe_process_result result;
                    mbe_initProcessResult(&result);
                    result.flags |= MBE_PROCESS_FLAG_PROVOICE;
                    const int rc =
                        mbe_processImbe4400Dataf(w ? pv_po : pv_fo, &result, next.bits, w ? &pv_p[0] : &pv_f[0],
                                                 w ? &pv_p[1] : &pv_f[1], w ? &pv_p[2] : &pv_f[2]);
                    assert(rc >= 0);
                    (void)rc;
                }
                assert(same_bits(pv_fo, pv_po, 160));
                for (int i = 0; i < 3; ++i) {
                    assert(same_stream_state(&pv_f[i], &pv_p[i]));
                }
            }
        }
    }
}

/* A D-STAR harmonic exactly on a column edge belongs to the upper column, as
 * the decoder's whole part takes it: at 250 Hz (w0 2 pi / 32, so f0 is 1/32
 * and harmonic l lies at l / 2 columns exactly), 14 harmonics, 1 to 3 voiced,
 * after a frame with no voiced band, harmonic 2 at 500 Hz lies in column 1,
 * which the onset does not cover (its band, 0 to 1 kHz, is covered in column 0
 * only: column 1 is the top of the voiced region), and is unvoiced at
 * mid-frame; harmonic 1 sounds, and harmonic 3 (750 Hz, column 1) does not. */
static void
test_dstar_exact_column_edge(void) {
    mbe_parms prev, cur;
    struct mbe_subframe_model mid;
    set_model(&prev, 250.0, 14, 0, 16.0f);
    set_model(&cur, 250.0, 14, 3, 16.0f);
    prev.w0 = (2.0f * (float)M_PI) / 32.0f;
    cur.w0 = prev.w0;
    mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI, &mid);
    const float f0 = cur.w0 / (2.0f * (float)M_PI);
    const float position = 2.0f * 16.0f * f0;
    assert(same_bits(&position, &(const float){1.0f}, 1));
    assert(mid.voiced[1] == 1 && mid.voiced[2] == 0 && mid.voiced[3] == 0);
}

/* The rate-33 rendering keeps the hold through a frame lacking a pitch at the
 * harmonic at or next above 505 Hz, found in float as the library always found
 * it, a harmonic past L taken at L: a frame of one harmonic at 100 Hz, voiced,
 * holds (its 6th harmonic, past L, read at harmonic 1); at the pitch whose bits
 * are 0x3e0761b7 (14 harmonics) the harmonic is the 3rd, where a double
 * quotient would read the 4th; at FLT_MIN it is L. The reference agrees with
 * the library in each, but at 0x3e0761b7 in builds that evaluate float wider
 * than float (x87), where the library's quotient (an expression unchanged since
 * before the columns) is not rounded to float before ceilf() and can read the
 * 4th harmonic: those two cases are not compared there. */
static void
test_rate33_hold_past_l(void) {
    static const struct {
        uint32_t w0_bits; /* 0: 100 Hz */
        int L, voiced_harmonic, held;
        int on_a_whole; /* the quotient lies on a whole number */
    } cases[] = {
        {0u, 1, 1, 1, 0},            /* the 6th harmonic, past L, read at harmonic 1 */
        {0x3e0761b7u, 14, 3, 1, 1},  /* the float quotient exactly 3: harmonic 3 */
        {0x3e0761b7u, 14, 4, 0, 1},  /* harmonic 4, which a double quotient would read, is not it */
        {0x00800000u, 14, 14, 1, 0}, /* FLT_MIN: a position of about 3.4e37, read at L */
        {0x00800000u, 14, 13, 0, 0},
    };

    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i) {
        mbe_parms prev, cur;
        struct mbe_subframe_model mid;
        unsigned char want[57] = {0};
        set_model(&prev, 100.0, cases[i].L, 0, 16.0f);
        prev.Vl[cases[i].voiced_harmonic] = 1;
        if (cases[i].w0_bits != 0u) {
            memcpy(&prev.w0, &cases[i].w0_bits, sizeof(prev.w0));
        }
        set_model(&cur, 100.0, 10, 0, 16.0f);
        mbe_set_frame_mark(&cur, MBE_FRAME_MARK_PITCH_ABSENT);
        assert(reference_holds_505(&prev) == cases[i].held);
        mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450, &mid);
        /* Where float is evaluated in excess precision (x87), the library's
         * quotient is not rounded to float before ceilf(): on a whole number
         * there it can read the next harmonic, as this hold always has. */
        if (cases[i].on_a_whole && HOLD_QUOTIENT_WIDE) {
            continue;
        }
        assert(mid.any_voiced == cases[i].held);
        reference_mid_voicing(&prev, &cur, (double)mid.w0, mid.L, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450, want);
        for (int l = 1; l <= mid.L; ++l) {
            assert(mid.voiced[l] == want[l]);
        }
    }
}

/* Through the P25 data path: an onset frame muted by the error rate, which the
 * core advances, leaves the pulse train and the noise generator where the same
 * frame heard leaves them. The unvoiced overlap does not end alike (an advanced
 * frame leaves none, a rendered one the second half of its own subframe), so
 * the frame after plays otherwise in its first 80 samples, over which that
 * overlap is added, and alike from sample 80 on. */
static void
test_p25_muted_onset_advances(void) {
    mbe_parms cur[2], prev[2], enhanced[2];
    char unvoiced[88] = {0}, onset[88], voiced[88];
    float out[2][160];
    set_imbe_b0(unvoiced, 150);
    set_imbe_voicing(onset, 86, "1000001100");
    memset(voiced, 1, sizeof(voiced));
    set_imbe_b0(voiced, 86);
    for (int s = 0; s < 2; ++s) {
        mbe_initMbeParms(&cur[s], &prev[s], &enhanced[s]);
    }
    const char* frames[4] = {unvoiced, onset, voiced, voiced};
    for (int f = 0; f < 4; ++f) {
        for (int s = 0; s < 2; ++s) {
            mbe_process_result result;
            mbe_initProcessResult(&result);
            /* Stream 1's onset frame comes with errors enough to mute it: its
             * error rate is back under the limit for the frames after. */
            if (s == 1 && f == 1) {
                prev[s].errorRate = 1.0f;
            } else if (f == 2) {
                prev[s].errorRate = 0.0f;
            }
            const int rc = mbe_processImbe4400Dataf(out[s], &result, frames[f], &cur[s], &prev[s], &enhanced[s]);
            assert(rc >= 0);
            (void)rc;
            assert(((result.flags & MBE_PROCESS_FLAG_MUTE) != 0u) == (s == 1 && f == 1));
        }
        if (f >= 1) {
            assert(same_bits(enhanced[0].noiseOverlap, enhanced[1].noiseOverlap, 96));
            assert(same_bits(enhanced[0].PSIl, enhanced[1].PSIl, 57));
            assert(same_bits(&enhanced[0].noiseSeed, &enhanced[1].noiseSeed, 1));
        }
        if (f == 1) {
            const float none[256] = {0.0f};
            assert(same_bits(enhanced[1].previousUw, none, 256));
            assert(!same_bits(enhanced[0].previousUw, none, 256));
        }
        if (f == 2) {
            assert(!same_bits(out[0], out[1], 80));
            assert(same_bits(&out[0][80], &out[1][80], 80));
        }
    }
}

/*
 * The marks that shape the mid-frame voicing on a caller's state: any pitch
 * bit pattern in either frame (none, subnormal, the largest float, just under
 * and past Nyquist), harmonic counts 1 and 56, and voicing values no decoder
 * gives, render finite samples and state, rendered or advanced, from silence
 * or not, and memory-safely (the sanitizer build runs this).
 */
static void
test_untrusted_mid_voicing_marks(void) {
    static const enum mbe_frame_mark marks[] = {MBE_FRAME_MARK_ONSET_COLUMNS, MBE_FRAME_MARK_MID_COLUMN_0,
                                                MBE_FRAME_MARK_MID_COLUMNS_0_1, MBE_FRAME_MARK_LATE_ONSET};

    static const uint32_t w0_bits[] = {0x00800000u, 0x00000001u, 0x7F7FFFFFu, 0x40490FDAu, 0x40490FDCu,
                                       0x3C000000u, 0x7FC00000u, 0x7F800000u, 0x3E800000u};
    static const int counts[] = {1, 56, 9};
    static const int votes[] = {0, 1, 2, -1, 1000000};
    for (size_t m = 0; m < sizeof(marks) / sizeof(marks[0]); ++m) {
        for (size_t i = 0; i < sizeof(w0_bits) / sizeof(w0_bits[0]); ++i) {
            for (size_t c = 0; c < sizeof(counts) / sizeof(counts[0]); ++c) {
                for (int v = 0; v < 5; ++v) {
                    mbe_parms last, model;
                    float out[160];
                    fresh_stream(&last);
                    set_model(&model, 110.0, 30, 0, 8.0f);
                    next_frame(out, &last, &model);
                    set_model(&model, 200.0, counts[c], counts[c], 16.0f);
                    memcpy(&model.w0, &w0_bits[i], sizeof(model.w0));
                    for (int l = 1; l <= 56; ++l) {
                        model.Vl[l] = ((l + v) % 3 == 0) ? votes[v] : votes[(v + l) % 5];
                    }
                    mbe_set_frame_mark(&model, marks[m]);
                    for (int start = 0; start < 2; ++start) {
                        for (int rendering = 0; rendering < 3; ++rendering) {
                            static const enum mbe_voiced_synthesis kinds[3] = {MBE_VOICED_SYNTHESIS_DVSI,
                                                                               MBE_VOICED_SYNTHESIS_DVSI_AMBE2450,
                                                                               MBE_VOICED_SYNTHESIS_DVSI_IMBE};
                            const enum mbe_voiced_synthesis kind = kinds[rendering];
                            mbe_parms rendered = last, advanced = with_model(&last, &model);
                            mbe_set_frame_mark(&advanced, marks[m]);
                            next_frame_as(out, &rendered, &model, start, kind);
                            assert(all_finite(out, 160) && all_finite(rendered.noiseOverlap, 96));
                            assert(all_finite(&rendered.PSIl[1], 56) && all_finite(&rendered.PHIl[1], 56));
                            mbe_advance_subframes(&advanced, &last,
                                                  start ? MBE_SYNTHESIS_FROM_SILENCE : MBE_SYNTHESIS_CONTINUES, kind);
                            assert(same_bits(rendered.noiseOverlap, advanced.noiseOverlap, 96));
                            /* And a frame on from it, the marked frame now the one before. */
                            set_model(&model, 150.0, 24, 12, 16.0f);
                            mbe_set_frame_mark(&model, marks[m]);
                            next_frame_as(out, &rendered, &model, 0, kind);
                            assert(all_finite(out, 160));
                            set_model(&model, 200.0, counts[c], counts[c], 16.0f);
                            memcpy(&model.w0, &w0_bits[i], sizeof(model.w0));
                            for (int l = 1; l <= 56; ++l) {
                                model.Vl[l] = ((l + v) % 3 == 0) ? votes[v] : votes[(v + l) % 5];
                            }
                            mbe_set_frame_mark(&model, marks[m]);
                        }
                    }
                }
            }
        }
    }
}

/* The P25 and D-STAR decoders mark a frame with no voiced band by its pitch
 * code, and P25 a voiced frame for the onset columns, replacing whatever mark
 * the caller's state held. */
static void
test_decoders_mark_unvoiced_frames(void) {
    mbe_parms cur, prev, enhanced;
    char imbe_d[88];

    for (int b0 = 0; b0 <= 207; ++b0) {
        for (int voiced = 0; voiced < 2; ++voiced) {
            memset(imbe_d, voiced, sizeof(imbe_d));
            set_imbe_b0(imbe_d, b0);
            mbe_initMbeParms(&cur, &prev, &enhanced);
            mbe_set_frame_mark(&cur, MBE_FRAME_MARK_LATE_ONSET);
            const int kind = mbe_decodeImbe4400Parms(imbe_d, &cur, &prev);
            assert(kind == 0);
            (void)kind;
            int any = 0;
            for (int l = 1; l <= cur.L; ++l) {
                any |= cur.Vl[l];
            }
            assert(any == voiced);
            /* b0 128..183 are the codes DVSI's encoder keeps for frames with no voiced band. */
            const int own_code = b0 >= 128 && b0 <= 183;
            const enum mbe_frame_mark want =
                voiced ? MBE_FRAME_MARK_ONSET_COLUMNS : (own_code ? MBE_FRAME_MARK_NONE : MBE_FRAME_MARK_PITCH_ABSENT);
            assert(mbe_frame_mark(&cur) == want);
        }
    }

    for (int b0 = 0; b0 <= 124; ++b0) {
        for (int b1 = 0; b1 < 16; b1 += 15) {
            char ambe_d[49];
            set_ambe2400(ambe_d, b0, b1);
            mbe_initMbeParms(&cur, &prev, &enhanced);
            mbe_set_frame_mark(&cur, MBE_FRAME_MARK_LATE_ONSET);
            const int kind2 = mbe_decodeAmbe2400Parms(ambe_d, &cur, &prev);
            assert(kind2 == 0);
            (void)kind2;
            int any = 0;
            for (int l = 1; l <= cur.L; ++l) {
                any |= cur.Vl[l];
            }
            /* b0 64..119 are D-STAR's codes for frames with no voiced band;
             * three ranges of them carry their pitch. */
            enum mbe_frame_mark want = MBE_FRAME_MARK_NONE;
            if (!any && (b0 < 64 || b0 > 119)) {
                want = MBE_FRAME_MARK_PITCH_ABSENT;
            } else if (!any && ((b0 >= 64 && b0 <= 71) || (b0 >= 88 && b0 <= 103) || (b0 >= 112 && b0 <= 119))) {
                want = MBE_FRAME_MARK_PITCH_CARRIES;
            }
            assert(mbe_frame_mark(&cur) == want);
        }
    }
}

/* Through the P25 data path: a voiced frame, then an unvoiced frame at an
 * ordinary pitch code (b0 25 is the one DVSI's encoder sends), keeps the pulse
 * train running at the voiced frame's pitch; an unvoiced frame at one of the
 * codes kept for such frames ends it. */
static void
test_p25_voicing_persists(void) {
    static const int codes[] = {25, 26, 100, 127, 184, 128, 150, 183};
    for (size_t i = 0; i < sizeof(codes) / sizeof(codes[0]); ++i) {
        const int persists = i < 5;
        mbe_parms cur, prev, enhanced;
        char voiced[88], unvoiced[88];
        float out[160];
        mbe_initMbeParms(&cur, &prev, &enhanced);
        memset(voiced, 1, sizeof(voiced));
        set_imbe_b0(voiced, 100); /* 114.7 Hz, voiced throughout */
        memset(unvoiced, 0, sizeof(unvoiced));
        set_imbe_b0(unvoiced, codes[i]);
        for (int f = 0; f < 3; ++f) {
            const int rc = mbe_processImbe4400Dataf(out, NULL, voiced, &cur, &prev, &enhanced);
            assert(rc >= 0);
            (void)rc;
        }
        const double before = pulse_phase(&enhanced);
        const double hz = (double)enhanced.w0 * 8000.0 / (2.0 * M_PI);
        const int rc2 = mbe_processImbe4400Dataf(out, NULL, unvoiced, &cur, &prev, &enhanced);
        assert(rc2 >= 0);
        (void)rc2;
        assert(mbe_frame_mark(&enhanced) == (persists ? MBE_FRAME_MARK_PITCH_ABSENT : MBE_FRAME_MARK_NONE));
        if (persists) {
            assert(fabs(cycles_apart(pulse_phase(&enhanced), before + cycles_of(hz, 160.0))) < 1e-4);
            assert(pulse_phase(&enhanced) != 0.0);
        } else {
            assert(pulse_phase(&enhanced) == 0.0);
        }
        assert(all_finite(out, 160));
    }
}

/* P25's reset after a run of repeats replaces the frame's model, and the mark
 * the rejected frame's bits gave it goes with the model: two streams that
 * differ only in the bits of their rejected frames play alike, through the
 * reset and after it. */
static void
test_p25_reset_drops_the_mark(void) {
    static const int rejected_codes[2] = {25, 150}; /* marked as lacking a pitch, and not marked */
    mbe_parms cur[2], prev[2], enhanced[2];
    float out[2][160];
    char voiced[88];
    int resets = 0;

    memset(voiced, 1, sizeof(voiced));
    set_imbe_b0(voiced, 100);
    for (int s = 0; s < 2; ++s) {
        mbe_initMbeParms(&cur[s], &prev[s], &enhanced[s]);
    }
    for (int f = 0; f < 16; ++f) {
        const int rejected = f >= 3 && f < 12;
        for (int s = 0; s < 2; ++s) {
            mbe_process_result result;
            char imbe_d[88] = {0};
            mbe_initProcessResult(&result);
            if (rejected) {
                set_imbe_b0(imbe_d, rejected_codes[s]);
                result.total_errors = 6; /* past the repeat criterion of the parameter-bit API */
            } else {
                memcpy(imbe_d, voiced, sizeof(imbe_d));
            }
            /* A frame at the repeat limit plays mute noise from the thread's generator: the same for both. */
            mbe_setThreadRngSeed(1000u + (uint32_t)f);
            const int rc = mbe_processImbe4400Dataf(out[s], &result, imbe_d, &cur[s], &prev[s], &enhanced[s]);
            assert(rc >= 0);
            (void)rc;
            assert(((result.flags & MBE_PROCESS_FLAG_REPEAT) != 0u) == rejected);
            /* A reset frame is a repeat that is neither muted nor a copy of the frame before: count them. */
            if (s == 0 && rejected && enhanced[s].repeatCount == 0) {
                ++resets;
            }
        }
        assert(same_bits(out[0], out[1], 160));
        assert(mbe_frame_mark(&enhanced[0]) == mbe_frame_mark(&enhanced[1]));
        assert(same_bits(enhanced[0].noiseOverlap, enhanced[1].noiseOverlap, 96));
        assert(same_bits(enhanced[0].PSIl, enhanced[1].PSIl, 57));
        assert(same_bits(&enhanced[0].noiseSeed, &enhanced[1].noiseSeed, 1));
    }
    assert(resets > 0);
}

/* A frame of `model` marked `mark` after `last`, rendered the way `rendering`
 * says (the voiced part alone): its samples and the state it leaves. */
static void
render_marked(float out[160], mbe_parms* state, const mbe_parms* last, const mbe_parms* model, enum mbe_frame_mark mark,
              enum mbe_voiced_synthesis rendering) {
    mbe_parms marked = *model;
    *state = *last;
    mbe_set_frame_mark(&marked, mark);
    next_frame_as(out, state, &marked, 0, rendering);
}

/* Whether two frames rendered the same: their samples, phases and pulse train. */
static int
same_rendering(const float a[160], const mbe_parms* a_state, const float b[160], const mbe_parms* b_state) {
    return same_bits(a, b, 160) && same_bits(&a_state->PSIl[1], &b_state->PSIl[1], 56)
           && same_bits(&a_state->PHIl[1], &b_state->PHIl[1], 56)
           && same_bits(a_state->noiseOverlap, b_state->noiseOverlap, 96);
}

/*
 * A frame mark acts only in the rendering of the codec whose decoder writes
 * it. Rate 33's (MBE_FRAME_MARK_MID_COLUMN_0, MBE_FRAME_MARK_MID_COLUMNS_0_1,
 * and MBE_FRAME_MARK_LATE_ONSET whatever the frame before) in the rate-33
 * rendering; P25's (MBE_FRAME_MARK_ONSET_COLUMNS) none since the mid-frame
 * columns change, which read every voiced model in P25's rendering. In
 * D-STAR's (and every other) rendering the marks 5, 6 and 7 play as none, and
 * a late onset acts only after a frame with no voiced band, as before these
 * marks. (P25's rendering replaces the mark of a voiced model:
 * test_p25_rendering_marks_the_model_it_renders().) A voiced frame (127.5 Hz, 23 of 28 harmonics voiced,
 * which covers the 500 Hz column 5) after an unvoiced and after a voiced one.
 * On the previous model, MBE_FRAME_MARK_MID_COLUMN_0 loads the train that
 * model stored in the rate-33 rendering, as MBE_FRAME_MARK_PITCH_ABSENT and
 * MBE_FRAME_MARK_PREVIOUS_HELD do in every rendering, and in D-STAR's and
 * P25's renders the frame after as no mark does: its samples, phases and
 * train (previous_marks_in_their_own_rendering()).
 */
static void previous_marks_in_their_own_rendering(void);

static void
test_marks_act_in_their_own_rendering(void) {
    static const enum mbe_frame_mark marks[] = {MBE_FRAME_MARK_ONSET_COLUMNS, MBE_FRAME_MARK_MID_COLUMN_0,
                                                MBE_FRAME_MARK_MID_COLUMNS_0_1, MBE_FRAME_MARK_LATE_ONSET};

    static const enum mbe_voiced_synthesis renderings[] = {MBE_VOICED_SYNTHESIS_DVSI,
                                                           MBE_VOICED_SYNTHESIS_DVSI_AMBE2450};

    for (int voiced_before = 0; voiced_before < 2; ++voiced_before) {
        mbe_parms last, model;
        float out[160];
        fresh_stream(&last);
        set_model(&model, 150.0, 24, voiced_before ? 20 : 0, 16.0f);
        next_frame(out, &last, &model);
        set_model(&model, 127.5, 28, 23, 16.0f);
        shape_model(&model, 3);
        for (size_t r = 0; r < sizeof(renderings) / sizeof(renderings[0]); ++r) {
            const enum mbe_voiced_synthesis rendering = renderings[r];
            float plain[160], marked[160];
            mbe_parms plain_state, marked_state;
            render_marked(plain, &plain_state, &last, &model, MBE_FRAME_MARK_NONE, rendering);
            for (size_t m = 0; m < sizeof(marks) / sizeof(marks[0]); ++m) {
                const enum mbe_frame_mark mark = marks[m];
                render_marked(marked, &marked_state, &last, &model, mark, rendering);
                int acts;
                if (rendering == MBE_VOICED_SYNTHESIS_DVSI_AMBE2450) {
                    acts = mark != MBE_FRAME_MARK_ONSET_COLUMNS;
                } else {
                    acts = mark == MBE_FRAME_MARK_LATE_ONSET && !voiced_before;
                }
                assert(same_rendering(marked, &marked_state, plain, &plain_state) == !acts);
                assert(all_finite(marked, 160));
            }
        }
    }
    previous_marks_in_their_own_rendering();
}

/* The frame after a model with no voiced band through whose first half the
 * train ran on (a 140 Hz frame lacking a pitch after a 150 Hz one voiced to
 * harmonic 20, the voicing before held to mid-frame), with that model's mark
 * replaced: a voiced 127.5 Hz frame after it, its samples, phases and train.
 * Under MBE_FRAME_MARK_MID_COLUMN_0 it renders as under
 * MBE_FRAME_MARK_PITCH_ABSENT and MBE_FRAME_MARK_PREVIOUS_HELD in the rate-33
 * rendering and as under no mark in D-STAR's and P25's; the two differ in
 * each (the train that model stored is heard). */
static void
previous_marks_in_their_own_rendering(void) {
    static const enum mbe_voiced_synthesis renderings[] = {
        MBE_VOICED_SYNTHESIS_DVSI, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450, MBE_VOICED_SYNTHESIS_DVSI_IMBE};

    static const enum mbe_frame_mark marks[] = {MBE_FRAME_MARK_NONE, MBE_FRAME_MARK_MID_COLUMN_0,
                                                MBE_FRAME_MARK_PITCH_ABSENT, MBE_FRAME_MARK_PREVIOUS_HELD};

    for (size_t r = 0; r < sizeof(renderings) / sizeof(renderings[0]); ++r) {
        mbe_parms last, model, onset;
        float out[160], rendered[4][160];
        mbe_parms states[4];
        fresh_stream(&last);
        set_model(&model, 150.0, 24, 20, 16.0f);
        next_frame_as(out, &last, &model, 0, renderings[r]);
        set_model(&model, 140.0, 26, 0, 8.0f);
        mbe_set_frame_mark(&model, MBE_FRAME_MARK_PITCH_ABSENT);
        next_frame_as(out, &last, &model, 0, renderings[r]);
        assert(!reference_voiced(&last) && last.noiseOverlap[0] >= 1.0f && pulse_phase(&last) > 0.0);
        set_model(&onset, 127.5, 28, 23, 16.0f);
        shape_model(&onset, 5);
        for (size_t m = 0; m < sizeof(marks) / sizeof(marks[0]); ++m) {
            states[m] = last;
            mbe_set_frame_mark(&states[m], marks[m]);
            next_frame_as(rendered[m], &states[m], &onset, 0, renderings[r]);
            assert(all_finite(rendered[m], 160));
        }
        const int rate33 = renderings[r] == MBE_VOICED_SYNTHESIS_DVSI_AMBE2450;
        assert(same_rendering(rendered[1], &states[1], rendered[rate33 ? 2 : 0], &states[rate33 ? 2 : 0]));
        assert(same_rendering(rendered[2], &states[2], rendered[3], &states[3]));
        assert(!same_rendering(rendered[0], &states[0], rendered[2], &states[2]));
    }
}

/*
 * P25's rendering marks the model it renders: a model with a voiced band that
 * is not a tone model carries MBE_FRAME_MARK_ONSET_COLUMNS whatever mark it
 * came with, so a caller's mark on it is overwritten and has no effect, the
 * late onset (80) and the held previous model (3) included, which before these
 * marks, as at the branch point, delayed the voiced bands and held the model
 * before: every one renders as the onset mark (after an unvoiced frame and
 * after a voiced one, at 151 Hz: off the pitches whose harmonics fall on a
 * column edge), the columns reading every voiced model. D-STAR's
 * rendering reads the same frame in its own columns: alike at this onset,
 * otherwise after the voiced frame (until the mid-frame columns change the two
 * rendered alike after a voiced frame, each taking this frame's voicing; since
 * P25's phase kernel reads unvoiced bands with the unvoiced factor taken out,
 * the two renderings differ at the onset too). A tone model keeps
 * MBE_FRAME_MARK_TONE (its own model at mid-frame). A model with no voiced
 * band keeps any other mark (PITCH_CARRIES, PITCH_ABSENT and PREVIOUS_HELD
 * still act there) and loses the onset mark.
 */
static void
test_p25_rendering_marks_the_model_it_renders(void) {
    static const enum mbe_frame_mark marks[] = {MBE_FRAME_MARK_NONE,         MBE_FRAME_MARK_PITCH_CARRIES,
                                                MBE_FRAME_MARK_PITCH_ABSENT, MBE_FRAME_MARK_PREVIOUS_HELD,
                                                MBE_FRAME_MARK_MID_COLUMN_0, MBE_FRAME_MARK_MID_COLUMNS_0_1,
                                                MBE_FRAME_MARK_LATE_ONSET};
    const enum mbe_voiced_synthesis p25 = MBE_VOICED_SYNTHESIS_DVSI_IMBE;
    for (int voiced_before = 0; voiced_before < 2; ++voiced_before) {
        mbe_parms last, model, unvoiced;
        float out[160], onset[160], marked[160], other[160];
        mbe_parms onset_state, marked_state, other_state;
        fresh_stream(&last);
        set_model(&model, 151.0, 24, voiced_before ? 20 : 0, 16.0f);
        next_frame(out, &last, &model);
        set_model(&model, 127.5, 28, 23, 16.0f);
        shape_model(&model, 3);
        mbe_parms onset_model = with_model(&last, &model);
        mbe_set_frame_mark(&onset_model, MBE_FRAME_MARK_ONSET_COLUMNS);
        render_marked(onset, &onset_state, &last, &model, MBE_FRAME_MARK_ONSET_COLUMNS, p25);
        assert(mbe_frame_mark(&onset_state) == MBE_FRAME_MARK_ONSET_COLUMNS);
        /* D-STAR's rendering reads the voicing in its own columns: at this
         * onset both cover columns 0 to 4 (to 2505 Hz in P25's, 2500 Hz in
         * D-STAR's) and voice the mid-frame model alike; after the voiced
         * frame they differ (the mid-frame model's harmonic 22, 3053 Hz,
         * turns unvoiced: D-STAR's column 6 holds it, the column above
         * changing too, P25's does not). The two renderings differ in both
         * cases: P25's phase kernel reads this frame's unvoiced bands, 24 to
         * 28, with the unvoiced factor taken out. */
        render_marked(other, &other_state, &last, &model, MBE_FRAME_MARK_NONE, MBE_VOICED_SYNTHESIS_DVSI);
        assert(!same_rendering(other, &other_state, onset, &onset_state));
        struct mbe_subframe_model dstar_mid_model, p25_mid;
        mbe_subframe_mid_model(&last, &onset_model, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI,
                               &dstar_mid_model);
        mbe_subframe_mid_model(&last, &onset_model, 0, MBE_SYNTHESIS_CONTINUES, p25, &p25_mid);
        if (voiced_before) {
            assert(dstar_mid_model.voiced[22] == 1 && p25_mid.voiced[22] == 0);
        } else {
            assert(dstar_mid_model.L == p25_mid.L
                   && memcmp(dstar_mid_model.voiced, p25_mid.voiced, sizeof(p25_mid.voiced)) == 0);
        }
        for (size_t m = 0; m < sizeof(marks) / sizeof(marks[0]); ++m) {
            render_marked(marked, &marked_state, &last, &model, marks[m], p25);
            assert(same_rendering(marked, &marked_state, onset, &onset_state));
            assert(mbe_frame_mark(&marked_state) == MBE_FRAME_MARK_ONSET_COLUMNS);
        }
        render_marked(marked, &marked_state, &last, &model, MBE_FRAME_MARK_TONE, p25);
        assert(mbe_frame_mark(&marked_state) == MBE_FRAME_MARK_TONE);
        assert(!same_rendering(marked, &marked_state, onset, &onset_state));

        set_model(&unvoiced, 110.0, 30, 0, 8.0f);
        for (size_t m = 0; m < sizeof(marks) / sizeof(marks[0]); ++m) {
            render_marked(marked, &marked_state, &last, &unvoiced, marks[m], p25);
            assert(mbe_frame_mark(&marked_state) == marks[m]);
        }
        render_marked(marked, &marked_state, &last, &unvoiced, MBE_FRAME_MARK_ONSET_COLUMNS, p25);
        assert(mbe_frame_mark(&marked_state) == MBE_FRAME_MARK_NONE);
    }
}

/* Three voiced P25 frames (b0 100, voiced throughout); with `onset`, then a
 * frame with no voiced band and the voiced frames' history put back, as a
 * caller's state can hold it: the history voiced, the last frame played
 * unvoiced. */
static void
p25_foreign_mark_stream(int onset, mbe_parms* cur, mbe_parms* prev, mbe_parms* enhanced) {
    char voiced[88], unvoiced[88] = {0};
    float out[160];
    memset(voiced, 1, sizeof(voiced));
    set_imbe_b0(voiced, 100);
    set_imbe_b0(unvoiced, 150);
    mbe_initMbeParms(cur, prev, enhanced);
    for (int f = 0; f < 3; ++f) {
        const int rc = mbe_processImbe4400Dataf(out, NULL, voiced, cur, prev, enhanced);
        assert(rc >= 0);
        (void)rc;
    }
    if (onset) {
        const mbe_parms history = *prev;
        const int rc = mbe_processImbe4400Dataf(out, NULL, unvoiced, cur, prev, enhanced);
        assert(rc >= 0);
        (void)rc;
        *prev = history;
    }
}

/*
 * A caller's state can hold any frame mark, and P25 plays rate 33's
 * (MBE_FRAME_MARK_MID_COLUMN_0, MBE_FRAME_MARK_MID_COLUMNS_0_1) as none: the
 * history, the last frame played or both so marked, then a frame the decoder
 * rejects (b0 255, which repeats the history over the last frame played) and a
 * voice frame play as the same stream with no mark there; after voiced frames,
 * and with the last frame played unvoiced and the history voiced (an onset).
 */
static void
test_p25_foreign_marks_in_state(void) {
    static const enum mbe_frame_mark marks[] = {MBE_FRAME_MARK_MID_COLUMN_0, MBE_FRAME_MARK_MID_COLUMNS_0_1};

    char rejected[88] = {0}, voiced[88];
    set_imbe_b0(rejected, 255);
    memset(voiced, 1, sizeof(voiced));
    set_imbe_b0(voiced, 104);
    for (int onset = 0; onset < 2; ++onset) {
        for (int target = 0; target < 3; ++target) {
            for (size_t m = 0; m < sizeof(marks) / sizeof(marks[0]); ++m) {
                mbe_parms cur[2], prev[2], enhanced[2];
                float out[2][320];
                p25_foreign_mark_stream(onset, &cur[0], &prev[0], &enhanced[0]);
                cur[1] = cur[0];
                prev[1] = prev[0];
                enhanced[1] = enhanced[0];
                for (int s = 0; s < 2; ++s) {
                    const enum mbe_frame_mark mark = (s == 0) ? MBE_FRAME_MARK_NONE : marks[m];
                    if (target != 1) {
                        mbe_set_frame_mark(&prev[s], mark);
                    }
                    if (target != 0) {
                        mbe_set_frame_mark(&enhanced[s], mark);
                    }
                    mbe_process_result result;
                    mbe_initProcessResult(&result);
                    const int rc = mbe_processImbe4400Dataf(out[s], &result, rejected, &cur[s], &prev[s], &enhanced[s]);
                    assert(rc >= 0 && (result.flags & MBE_PROCESS_FLAG_REPEAT) != 0u);
                    const int rc2 =
                        mbe_processImbe4400Dataf(out[s] + 160, NULL, voiced, &cur[s], &prev[s], &enhanced[s]);
                    assert(rc2 >= 0);
                    (void)rc;
                    (void)rc2;
                }
                assert(same_bits(out[0], out[1], 320));
            }
        }
    }
}

/* P25 parameter bits of pitch code b0 with no voiced band, log2 amplitude
 * `loud` at harmonics first..last and 2 elsewhere, quantized against the
 * history `prev` (the IMBE encoder's quantizer). */
static void
p25_unvoiced_frame(char imbe_d[88], int b0, int first, int last, const mbe_parms* prev) {
    const unsigned char bands[12] = {0};
    float logm[57];
    for (int l = 0; l < 57; ++l) {
        logm[l] = (l >= first && l <= last) ? 11.0f : 2.0f;
    }
    mbe_imbe4400_quantize_amplitudes(b0, bands, logm, prev, 0, imbe_d);
}

/* A P25 frame's result with errors enough for adaptive smoothing to voice its
 * loud harmonics (more than four, one in the Hamming-coded words, so that the
 * voicing threshold is TIA-102.BABA eq 112's second, the smaller), and too few
 * for the parameter-bit API to repeat the frame for them. */
static void
smoothing_result(mbe_process_result* result) {
    mbe_initProcessResult(result);
    result->flags = MBE_PROCESS_FLAG_C4_VALID;
    result->c4_errors = 1;
    result->total_errors = 5;
}

/*
 * A P25 frame that decodes with no voiced band after frames with none, where
 * the adaptive smoothing that channel errors bring voices some of its
 * harmonics: the model the synthesis renders, so voiced, is read in the onset
 * columns, as a decoded onset is, and its own model by the columns. One loud
 * harmonic voiced alone (12, at 1.2 kHz at b0 120; 14, at 1.2 kHz, at b0 150)
 * covers no column and lies on no sample, so its own model reads with no
 * voiced band either and no pulse train starts (until the column reading of
 * the own models it started at mid-frame); loud harmonics 5 to 12 (500 to
 * 1200 Hz at b0 120) cover the column from 505 Hz, and the train starts with
 * the frame. The decoded history
 * keeps the decoded model and its mark (b0 120 lacks a pitch, b0 150 is one of
 * the codes kept for frames with no voiced band); the model rendered carries
 * MBE_FRAME_MARK_ONSET_COLUMNS. Through a repeat of such a history (a rejected
 * frame with the same errors) likewise, and a muted frame advances to the pulse
 * train a heard one leaves.
 */
static void
test_p25_smoothed_onset(void) {
    static const struct {
        int b0, first, last, early;
    } cases[] = {{120, 12, 12, 0}, {150, 14, 14, 0}, {120, 5, 12, 1}};

    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i) {
        for (int repeat = 0; repeat < 2; ++repeat) {
            mbe_parms cur, prev, enhanced;
            char imbe_d[88];
            float out[160];
            mbe_initMbeParms(&cur, &prev, &enhanced);
            for (int f = 0; f < 8; ++f) {
                p25_unvoiced_frame(imbe_d, cases[i].b0, cases[i].first, cases[i].last, &prev);
                const int rc = mbe_processImbe4400Dataf(out, NULL, imbe_d, &cur, &prev, &enhanced);
                assert(rc >= 0);
                (void)rc;
            }
            assert(!reference_voiced(&enhanced));
            const enum mbe_frame_mark decoded =
                (cases[i].b0 >= 128) ? MBE_FRAME_MARK_NONE : MBE_FRAME_MARK_PITCH_ABSENT;
            assert(mbe_frame_mark(&prev) == decoded);
            if (repeat) {
                memset(imbe_d, 1, sizeof(imbe_d)); /* b0 255: rejected */
            } else {
                p25_unvoiced_frame(imbe_d, cases[i].b0, cases[i].first, cases[i].last, &prev);
            }
            mbe_parms muted_cur = cur, muted_prev = prev, muted_enhanced = enhanced;
            mbe_process_result result;
            smoothing_result(&result);
            const int rc = mbe_processImbe4400Dataf(out, &result, imbe_d, &cur, &prev, &enhanced);
            assert(rc >= 0 && ((result.flags & MBE_PROCESS_FLAG_REPEAT) != 0u) == repeat);
            assert((result.flags & MBE_PROCESS_FLAG_MUTE) == 0u);
            (void)rc;
            /* The decoded history: no voiced band, its own mark. */
            assert(!reference_voiced(&prev) && mbe_frame_mark(&prev) == decoded);
            /* The model rendered: the loud harmonics voiced, and marked. */
            for (int l = 1; l <= enhanced.L; ++l) {
                assert(enhanced.Vl[l] == (l >= cases[i].first && l <= cases[i].last));
            }
            assert(mbe_frame_mark(&enhanced) == MBE_FRAME_MARK_ONSET_COLUMNS);
            /* The column reading of its own model: a lone harmonic off every
             * sample leaves no voiced band, so no train starts and the stored
             * phase is the fresh one; the run 5 to 12 covers columns and the
             * train starts with the frame. */
            const double hz = (double)enhanced.w0 * 8000.0 / (2.0 * M_PI);
            assert(fabs(cycles_apart(pulse_phase(&enhanced), cases[i].early ? cycles_of(hz, 160.0) : 0.0)) < 1e-4);
            assert(cases[i].early || !(enhanced.noiseOverlap[0] > 0.0f));
            assert(all_finite(out, 160));

            /* The same frame muted by the error rate: the train the heard one leaves. */
            muted_prev.errorRate = 1.0f;
            smoothing_result(&result);
            const int rc2 = mbe_processImbe4400Dataf(out, &result, imbe_d, &muted_cur, &muted_prev, &muted_enhanced);
            assert(rc2 >= 0 && (result.flags & MBE_PROCESS_FLAG_MUTE) != 0u);
            (void)rc2;
            assert(mbe_frame_mark(&muted_enhanced) == MBE_FRAME_MARK_ONSET_COLUMNS);
            assert(same_bits(muted_enhanced.noiseOverlap, enhanced.noiseOverlap, 96));
            assert(same_bits(&muted_enhanced.PSIl[1], &enhanced.PSIl[1], 56));
        }
    }
}

/* ---- the pulsed state through the codecs' data paths ---- */

/* A purpose-specific generator for the tests' random fields (xorshift32). */
static uint32_t
pulsed_rng(uint32_t* x) {
    *x ^= *x << 13;
    *x ^= *x >> 17;
    *x ^= *x << 5;
    return *x;
}

/* P25 parameter bits of pitch code b0 with no voiced band: log2 amplitudes
 * random about 5 (within 1.5), quantized against the stream's prediction
 * history `history` by the IMBE encoder's own quantizer. */
static void
p25_unvoiced_bits(char imbe_d[88], int b0, uint32_t* rng, const mbe_parms* history) {
    const unsigned char bands[12] = {0};
    float logm[57] = {0.0f};
    for (int l = 1; l < 57; ++l) {
        logm[l] = 3.5f + (3.0f * (float)(pulsed_rng(rng) % 1024u) / 1023.0f);
    }
    mbe_imbe4400_quantize_amplitudes(b0, bands, logm, history, 0, imbe_d);
}

/* D-STAR parameter bits of pitch code b0 with no voiced band (b1 0), the gain
 * index b2 (bits 6..9, 42 and 43) random in 16..47, the other fields random. */
static void
dstar_unvoiced_bits(char ambe_d[49], int b0, uint32_t* rng) {
    static const int gain_bits[6] = {6, 7, 8, 9, 42, 43};
    for (int i = 0; i < 49; ++i) {
        ambe_d[i] = (char)(pulsed_rng(rng) & 1u);
    }
    const int b2 = 16 + (int)(pulsed_rng(rng) % 32u);
    for (int i = 0; i < 6; ++i) {
        ambe_d[gain_bits[i]] = (char)((b2 >> (5 - i)) & 1);
    }
    for (int i = 0; i < 6; ++i) {
        ambe_d[i] = (char)((b0 >> (6 - i)) & 1);
    }
    ambe_d[48] = (char)(b0 & 1);
    for (int i = 38; i < 42; ++i) {
        ambe_d[i] = 0;
    }
}

/* One frame through a codec's data path: the last frame as synthesized
 * (prev_mp_enhanced before the call), the prediction history before it
 * (prev_mp), this frame as synthesized (prev_mp_enhanced after it), the noise
 * state it drew from, and what it played. */
struct path_step {
    mbe_parms before, history, after;
    float seed;
    float out[160];
};

enum path_codec { PATH_DSTAR, PATH_P25, PATH_PROVOICE };

/* Run one frame of parameter bits (49 for D-STAR, 88 in the 7200 layout for
 * P25 and ProVoice, whose frames are packed for its own entry point) through
 * the codec's data path on the stream `s` (cur_mp, prev_mp, prev_mp_enhanced). */
static void
path_frame(enum path_codec codec, const char* bits, mbe_parms s[3], struct path_step* step) {
    int status;
    step->before = s[2];
    step->history = s[1];
    step->seed = s[0].noiseSeed;
    if (codec == PATH_DSTAR) {
        status = mbe_processAmbe2400Dataf(step->out, NULL, bits, &s[0], &s[1], &s[2]);
    } else if (codec == PATH_P25) {
        status = mbe_processImbe4400Dataf(step->out, NULL, bits, &s[0], &s[1], &s[2]);
    } else {
        char fr[7][24], imbe_d[88];
        mbe_process_result result;
        pack_imbe7100(bits, fr);
        status =
            mbe_processImbe7100x4400Framef(step->out, &result, (const char (*)[24])fr, imbe_d, &s[0], &s[1], &s[2]);
    }
    assert(status >= 0);
    (void)status;
    step->after = s[2];
}

/* The rendering a codec's data path synthesizes with. */
static enum mbe_voiced_synthesis
path_rendering(enum path_codec codec) {
    if (codec == PATH_DSTAR) {
        return MBE_VOICED_SYNTHESIS_DVSI;
    }
    return (codec == PATH_P25) ? MBE_VOICED_SYNTHESIS_DVSI_IMBE : MBE_VOICED_SYNTHESIS_DVSI_PROVOICE;
}

/*
 * What a frame a data path rendered with no voiced band in it or in the frame
 * before plays by the rule, on the output scale (want[]), from `last` (the
 * frame before as the path renders from it) to `cur` (this frame as
 * synthesized) on the noise state `seed`: the pulses this test renders
 * (reference_pulsed_frame(): which bands are pulsed, which model emits; the
 * mid-frame pitch of clause 5 from reference_mid_pitch(); the response, the
 * window and the low-band roll-off from this test's own arithmetic, at the
 * codec's voiced gain) plus the noise of the bands it leaves unpulsed. The
 * library's own pieces: the three models' pitch, harmonic count, magnitudes and
 * regenerated phases (mbe_subframe_own_model(), mbe_subframe_mid_model(); the
 * mid-frame pitch and harmonic count checked against this test's), and the
 * unvoiced synthesis of the unpulsed bands (mbe_synthesizeUnvoicedSubframes(),
 * DVSI's generator). Checks that `cur` stored what the frame leaves the next
 * (stored_as()) and returns the energy of the pulses.
 */
static double
reference_path_frame(const mbe_parms* last, const mbe_parms* cur, float seed, enum mbe_voiced_synthesis rendering,
                     struct reference_stream* stream, mbe_fft_plan* plan, double want[160]) {
    struct mbe_subframe_model models[3];
    struct reference_pulses p;
    int codes[2];
    double phase[3][57], pulses[160] = {0.0}, energy = 0.0;

    assert(!reference_voiced(last) && !reference_voiced(cur));
    mbe_subframe_rendered_own_model(last, rendering, &models[0]);
    mbe_subframe_mid_model(last, cur, 0, MBE_SYNTHESIS_CONTINUES, rendering, &models[1]);
    mbe_subframe_rendered_own_model(cur, rendering, &models[2]);
    reference_read_codes(last, cur, rendering, stream, codes);
    const float mid_pitch = reference_mid_pitch(last, cur, rendering, codes);
    assert(same_bits(&models[1].w0, &mid_pitch, 1) || (MID_PITCH_INEXACT && within_an_ulp(models[1].w0, mid_pitch)));
    const int shorter = (last->L < cur->L) ? last->L : cur->L, longer = (last->L < cur->L) ? cur->L : last->L;
    assert(count_is(models[1].L, mid_pitch, shorter, longer, MID_PITCH_INEXACT));
    reference_pulsed_frame(cur, models, rendering, codes, &p, stream);
    for (int i = 0; i < 3; ++i) {
        for (int l = 0; l < 57; ++l) {
            phase[i][l] = (double)models[i].phase[l];
        }
    }
    /* The low band: the rendering's filter and, in D-STAR's and P25's, the cut
     * at the corner of the tracker the state before stored (its rule is
     * test_low_cut_tracker()'s; a frame with no voiced band leaves it, so the
     * last frame's own model takes the same corner). */
    struct reference_band band = reference_band_of(rendering);
    if (band.dvsi) {
        const double track =
            mbe_subframe_state_is_marked(last) ? (double)last->noiseOverlap[MBE_LOW_CUT_TRACK_SLOT] : 0.0;
        band.corner = fmin((track >= 50.0 && track <= 500.0) ? track : 110.0, 200.0);
    }
    const struct reference_band bands[3] = {band, band, band};
    reference_pulses_render(pulses, models, bands, &p, (const double (*)[57])phase);
    struct mbe_unvoiced_subframe sub[2];
    memset(sub, 0, sizeof(sub));
    for (int k = 0; k < 2; ++k) {
        const struct mbe_subframe_model* model = &models[k + 1];
        sub[k].w0 = model->w0;
        sub[k].L = model->L;
        sub[k].dvsi_low_band = band.dvsi;
        sub[k].cut_hz = (float)band.corner;
        for (int l = 1; l <= model->L; ++l) {
            if (model->voiced[l] == 0 && !p.pulsed[k + 1][l]) {
                sub[k].amplitude[l] = MBE_UNVOICED_SUBFRAME_SCALE * model->magnitude[l];
            }
        }
    }
    float noise[160] = {0.0f};
    mbe_parms drawn = *cur;
    drawn.noiseSeed = seed;
    mbe_synthesizeUnvoicedSubframes(noise, &drawn, last, plan, &sub[0], &sub[1]);
    for (int n = 0; n < 160; ++n) {
        want[n] = (double)MBE_SPEECH_OUTPUT_GAIN * ((double)MBE_RENDER_VOICED_GAIN_DVSI * pulses[n] + (double)noise[n]);
        assert(fabs(want[n]) < 4000.0); /* far under the output limit */
        energy += pulses[n] * pulses[n];
    }
    assert(stored_as(cur, stream, rendering));
    return energy;
}

/* Whether a sample is the reference's, within `noise_bound` more where the
 * path adds mute noise. */
static void
assert_path_sample(float out, double want, double noise_bound) {
    assert(fabs((double)out - want) <= noise_bound + 1.0e-3 + (1.0e-4 * fabs(want)));
}

/*
 * A frame a data path rendered with no voiced band in it or in the frame
 * before, against the rule (reference_path_frame()), from sample `first` on
 * (160: none). Returns the energy of the pulses.
 */
static double
check_path_frame_from(const struct path_step* step, enum mbe_voiced_synthesis rendering,
                      struct reference_stream* stream, mbe_fft_plan* plan, double noise_bound, int first) {
    double want[160];
    const double energy = reference_path_frame(&step->before, &step->after, step->seed, rendering, stream, plan, want);
    for (int n = first; n < 160; ++n) {
        assert_path_sample(step->out[n], want[n], noise_bound);
    }
    return energy;
}

static double
check_unvoiced_path_frame(const struct path_step* step, enum mbe_voiced_synthesis rendering,
                          struct reference_stream* stream, mbe_fft_plan* plan, double noise_bound) {
    return check_path_frame_from(step, rendering, stream, plan, noise_bound, 0);
}

/*
 * A D-STAR frame whose first MBE_AMBE2400_TONE_FADE (80) samples crossfade the
 * frame's speech with `other` (on the output scale): the speech (the rule's,
 * reference_path_frame(), from the frame before as synthesized to the model
 * the frame left as synthesized) fading out under a tone that fades in
 * (`speech_fades_out`: a tone's first frame, whose speech is the repeat of the
 * last frame, `other` the tone) or fading in under a tone's tail that fades
 * out (the voice frame after a tone, `other` the tail). Linearly, the speech's
 * gain 1 - n / 80 or n / 80 at sample n; after the crossfade the frame plays
 * `other` alone or the speech alone. Returns the energy of the pulses.
 */
static double
check_path_crossfade(const struct path_step* step, struct reference_stream* stream, mbe_fft_plan* plan,
                     const float other[160], int speech_fades_out) {
    double want[160];
    const double energy =
        reference_path_frame(&step->before, &step->after, step->seed, MBE_VOICED_SYNTHESIS_DVSI, stream, plan, want);
    for (int n = 0; n < 160; ++n) {
        const double fade = (n < 80) ? (double)n / 80.0 : 1.0;
        const double gain = speech_fades_out ? 1.0 - fade : fade;
        assert_path_sample(step->out[n], (gain * want[n]) + ((1.0 - gain) * (double)other[n]), 0.0);
    }
    return energy;
}

/* The pitch code of a reserved code (0..55) in a codec, or, for -1, of the
 * default code DVSI's encoders give a frame with no voiced band (P25 b0 25,
 * D-STAR b0 34). */
static int
code_b0(enum path_codec codec, int code) {
    if (codec == PATH_DSTAR) {
        return (code < 0) ? 34 : 64 + code;
    }
    return (code < 0) ? 25 : 128 + code;
}

/* Parameter bits of a frame with no voiced band at pitch code b0, in the
 * codec's layout. */
static void
unvoiced_frame_bits(enum path_codec codec, int b0, uint32_t* rng, const mbe_parms* history, char bits[88]) {
    if (codec == PATH_DSTAR) {
        dstar_unvoiced_bits(bits, b0, rng);
    } else {
        p25_unvoiced_bits(bits, b0, rng, history);
    }
}

/* One frame with no voiced band at pitch code b0 through a codec's data path:
 * its random fields drawn again (from the stream's state as it was) while the
 * frame plays loud enough to come near the output limit, which the checks
 * keep clear of. The bits it played go to `played` (NULL: nowhere). */
static void
path_unvoiced_b0(enum path_codec codec, int b0, uint32_t* rng, mbe_parms s[3], struct path_step* step,
                 char played[88]) {
    mbe_parms saved[3];
    memcpy(saved, s, sizeof(saved));
    for (int attempt = 0; attempt < 64; ++attempt) {
        char bits[88] = {0};
        float peak = 0.0f;
        memcpy(s, saved, sizeof(saved));
        unvoiced_frame_bits(codec, b0, rng, &s[1], bits);
        path_frame(codec, bits, s, step);
        for (int n = 0; n < 160; ++n) {
            peak = running_maxf(peak, fabsf(step->out[n]));
        }
        if (peak < 2000.0f) {
            if (played != NULL) {
                memcpy(played, bits, sizeof(bits));
            }
            return;
        }
    }
    assert(0 && "no frame quiet enough");
}

/* path_unvoiced_b0() at a reserved code (0..55) or the default code (-1). */
static void
path_unvoiced_frame(enum path_codec codec, int code, uint32_t* rng, mbe_parms s[3], struct path_step* step) {
    path_unvoiced_b0(codec, code_b0(codec, code), rng, s, step, NULL);
}

/* A fresh stream for a codec's data path. D-STAR's first call replaces the
 * generic initial state with the AMBE one before it synthesizes, so that the
 * state captured before it is not the one it renders from: a D-STAR stream
 * first plays one default-code frame (not checked), after which every frame
 * renders from the state captured before it. */
static void
path_stream(enum path_codec codec, uint32_t* rng, mbe_parms s[3]) {
    mbe_initMbeParms(&s[0], &s[1], &s[2]);
    if (codec == PATH_DSTAR) {
        struct path_step step;
        path_unvoiced_frame(PATH_DSTAR, -1, rng, s, &step);
    }
}

/*
 * Every reserved code of D-STAR and P25 through its codec's data path, in a
 * stream of frames with no voiced band: the default code, the reserved code
 * three times, the default code, the reserved code and the default code
 * again, each frame's amplitude fields random. Each of the seven frames is
 * checked against the rule (check_unvoiced_path_frame()): the pattern's bands
 * silent in the noise, the pulse where clause 3 puts it, emitted or not as the
 * model before decides (the reserved code's second and third frames emit at
 * sample 24 only when the frame before's mid-frame model did not), the
 * mid-frame pitch of clause 5, the state stored. ProVoice, through its own
 * entry point, plays the same bits as P25 (the P25 stream's, frame for frame)
 * at eq 46's pitch with no pulsed band. D-STAR and P25 emit pulses in every
 * code's stream.
 */
static void
test_pulsed_codes_through_data_paths(void) {
    static const int sequence[7] = {-1, 0, 0, 0, -1, 0, -1}; /* -1 the default code, 0 the reserved code */
    mbe_fft_plan* plan = mbe_fft_plan_alloc();
    assert(plan != NULL);
    for (int code = 0; code < 56; ++code) {
        for (int codec = PATH_DSTAR; codec <= PATH_P25; ++codec) {
            uint32_t rng = 0x9E3779B9u ^ (uint32_t)(code + 1);
            mbe_parms s[3];
            struct path_step step;
            struct reference_stream stream = {0, 0, 0};
            char played[7][88];
            double energy = 0.0;
            path_stream((enum path_codec)codec, &rng, s);
            for (int f = 0; f < 7; ++f) {
                path_unvoiced_b0((enum path_codec)codec, code_b0((enum path_codec)codec, (sequence[f] < 0) ? -1 : code),
                                 &rng, s, &step, played[f]);
                energy += check_unvoiced_path_frame(&step, path_rendering((enum path_codec)codec), &stream, plan, 0.0);
            }
            assert(energy > 1.0);
            if (codec != PATH_P25) {
                continue;
            }
            struct reference_stream provoice = {0, 0, 0};
            double provoice_energy = 0.0;
            mbe_initMbeParms(&s[0], &s[1], &s[2]);
            for (int f = 0; f < 7; ++f) {
                path_frame(PATH_PROVOICE, played[f], s, &step);
                provoice_energy +=
                    check_unvoiced_path_frame(&step, MBE_VOICED_SYNTHESIS_DVSI_PROVOICE, &provoice, plan, 0.0);
            }
            assert(provoice_energy <= 0.0);
        }
    }
    mbe_fft_plan_free(plan);
}

/* Bits of a voiced P25 frame at b0 97, every band voiced. */
static void
p25_voiced_bits(char imbe_d[88], uint32_t* rng, const mbe_parms* history) {
    unsigned char bands[12];
    float logm[57] = {0.0f};
    memset(bands, 1, sizeof(bands));
    for (int l = 1; l < 57; ++l) {
        logm[l] = 3.5f + (3.0f * (float)(pulsed_rng(rng) % 1024u) / 1023.0f);
    }
    mbe_imbe4400_quantize_amplitudes(97, bands, logm, history, 0, imbe_d);
}

/* The validity counter a frame stored, by its bits: -10..3, or 99 for any other value. */
static int
stored_count_of(const mbe_parms* mp) {
    for (int count = -10; count <= 3; ++count) {
        const float value = (float)count;
        if (same_bits(&mp->noiseOverlap[TEST_COUNT_SLOT], &value, 1)) {
            return count;
        }
    }
    return 99;
}

/* One frame of the counter's walk through P25's data path at pitch code b0
 * (all bands unvoiced), checked against the rule, with the counter it must
 * leave and whether its pulses sound. */
static void
walk_frame(int b0, int count, int sounds, uint32_t* rng, mbe_parms s[3], struct reference_stream* stream,
           mbe_fft_plan* plan) {
    struct path_step step;
    path_unvoiced_b0(PATH_P25, b0, rng, s, &step, NULL);
    const double energy = check_unvoiced_path_frame(&step, MBE_VOICED_SYNTHESIS_DVSI_IMBE, stream, plan, 0.0);
    assert(stored_count_of(&step.after) == count);
    assert(sounds ? energy > 1.0 : energy <= 0.0);
}

/* One P25 frame of pitch code b0 with no voiced band (b0 220: no usable
 * code) through the data path, every log2 amplitude 5 (level, so that the
 * adaptive smoothing an error rate brings voices no band), the error rate set
 * to `error_rate` before it (1 mutes the frame, 0 does not); returns the
 * frame's result flags. */
static uint32_t
p25_frame_at_rate(int b0, float error_rate, mbe_parms s[3]) {
    char bits[88] = {0};
    float out[160];
    mbe_process_result result;
    if (b0 > 207) {
        set_imbe_b0(bits, b0);
    } else {
        const unsigned char bands[12] = {0};
        float logm[57];
        for (int l = 0; l < 57; ++l) {
            logm[l] = 5.0f;
        }
        mbe_imbe4400_quantize_amplitudes(b0, bands, logm, &s[1], 0, bits);
    }
    mbe_initProcessResult(&result);
    s[1].errorRate = error_rate;
    const int status = mbe_processImbe4400Dataf(out, &result, bits, &s[0], &s[1], &s[2]);
    assert(status >= 0);
    (void)status;
    return result.flags;
}

static int
muted_flags(uint32_t flags) {
    return (flags & MBE_PROCESS_FLAG_MUTE) != 0u;
}

/* Whether the state says its frame's code was read. */
static int
stored_read(const mbe_parms* mp) {
    uint32_t read;
    memcpy(&read, &mp->noiseOverlap[TEST_READ_SLOT], sizeof(read));
    return read == TEST_ONE_BITS;
}

/*
 * Fifteen lost P25 frames (b0 220) after a frame of pitch code `last_b0`,
 * each checked for the model it plays and what it leaves: losses 1 to 4
 * repeat the last decoded model (repeat counts 1 to 4; the 4th is muted and
 * advances that model), loss 5 installs the repeat limit's reset model (eq 46's
 * nominal pitch of b0 134, which no code decodes to) with a repeat count of 0
 * and renders it with the mute flag clear, and the run goes on so, muting at
 * losses 9 and 14. The replayed model counts by its own code (raising a
 * counter at 3 to 3, lowering one at -10 to -10, and read only at 0 or more:
 * `count` stays), the reset model leaves the counter and reads nothing.
 */
static void
p25_lost_run(mbe_parms s[3], int count, int last_read) {
    static const int repeats[15] = {1, 2, 3, 4, 0, 1, 2, 3, 4, 0, 1, 2, 3, 4, 0};
    const float decoded = s[2].w0;
    mbe_parms prev, enhanced, reset;
    mbe_initMbeParms(&reset, &prev, &enhanced);
    for (int f = 0; f < 15; ++f) {
        const uint32_t flags = p25_frame_at_rate(220, 0.0f, s);
        assert((flags & MBE_PROCESS_FLAG_REPEAT) != 0u);
        assert(muted_flags(flags) == (f == 3 || f == 8 || f == 13));
        assert(s[2].repeatCount == repeats[f]);
        assert(same_bits(&s[2].w0, (f < 4) ? &decoded : &reset.w0, 1));
        assert(stored_count_of(&s[2]) == count);
        assert(stored_read(&s[2]) == ((f < 4) ? last_read : 0));
    }
}

/*
 * P25's counter where the data path repeats and mutes frames. It counts the
 * model each frame renders or advances, and moves only for a model at the
 * pitch some P25 code decodes to (the document counts received frames). Lost
 * frames leave the counter where the replayed model and the reset model leave
 * it (p25_lost_run()), so the first code frame after them is read only if the
 * counter stood at 0 or more before the run: three frames at b0 176 (code 48)
 * take it to 3, fifteen losses leave it at 3, and the next b0 176 frame is
 * read; twelve frames at b0 127 take it to -10, fifteen losses leave it there,
 * and the next b0 176 frame is not read and raises it to -9. Frames muted by
 * the error rate are decoded and advanced as rendered, counting by the model
 * advanced, after adaptive smoothing: three muted frames at b0 127 (with level
 * amplitudes, which the smoothing leaves unvoiced) lower the counter from 1 to
 * -2, so the next two b0 176 frames are not read and the third is.
 */
static void
test_p25_counter_through_a_mute(void) {
    uint32_t rng = 0xA11CEu;
    mbe_parms s[3];
    path_stream(PATH_P25, &rng, s);
    for (int f = 0; f < 3; ++f) {
        const int muted1 = muted_flags(p25_frame_at_rate(176, 0.0f, s));
        assert(!muted1);
        (void)muted1;
        assert(stored_count_of(&s[2]) == f + 1 && stored_read(&s[2]));
    }
    p25_lost_run(s, 3, 1);
    const int muted2 = muted_flags(p25_frame_at_rate(176, 0.0f, s));
    assert(!muted2);
    (void)muted2;
    assert(stored_count_of(&s[2]) == 3 && stored_read(&s[2]));

    path_stream(PATH_P25, &rng, s);
    for (int f = 0; f < 12; ++f) {
        const int muted3 = muted_flags(p25_frame_at_rate(127, 0.0f, s));
        assert(!muted3);
        (void)muted3;
        assert(stored_count_of(&s[2]) == ((f < 10) ? -(f + 1) : -10));
    }
    p25_lost_run(s, -10, 0);
    const int muted4 = muted_flags(p25_frame_at_rate(176, 0.0f, s));
    assert(!muted4);
    (void)muted4;
    assert(stored_count_of(&s[2]) == -9 && !stored_read(&s[2]));

    path_stream(PATH_P25, &rng, s);
    const int muted5 = muted_flags(p25_frame_at_rate(176, 0.0f, s));
    assert(!muted5);
    (void)muted5;
    assert(stored_count_of(&s[2]) == 1);
    for (int f = 0; f < 3; ++f) {
        const int muted6 = muted_flags(p25_frame_at_rate(127, 1.0f, s));
        assert(muted6);
        (void)muted6;
        assert(!reference_voiced(&s[2]));
        assert(stored_count_of(&s[2]) == -f && !stored_read(&s[2]));
    }
    for (int f = 0; f < 3; ++f) {
        const int muted7 = muted_flags(p25_frame_at_rate(176, 0.0f, s));
        assert(!muted7);
        (void)muted7;
        assert(stored_count_of(&s[2]) == -1 + f && stored_read(&s[2]) == (f == 2));
    }
}

/*
 * P25's validity counter through its data path (US 7,970,606, FIG. 8), every
 * frame against the rule and the counter it leaves stated here: a fresh
 * stream reads its first code (code 48: both patterns pulse, so every frame
 * whose code is read sounds a pulse); frames with no voiced band at b0 127,
 * the code this library's own P25 encoder sends them with, take the counter
 * down to -10 and keep it there; the next ten code-48 frames are not read
 * (their pulses do not sound) and bring it back to 0, the eleventh is read,
 * three more take it to its ceiling of 3; down to -10 again, ten frames at the
 * default code b0 25 bring it to 0 and the next code frame is read. A voiced
 * frame (b0 97) leaves it: a code frame after one at -1 with a voiced frame
 * between is still not read. D-STAR has no counter: after twelve frames with
 * no voiced band at b0 123 (outside its table) every code frame is read.
 */
static void
test_p25_validity_counter_walk(void) {
    mbe_fft_plan* plan = mbe_fft_plan_alloc();
    const int code48 = 128 + 48;
    uint32_t rng = 0x5EEDu;
    mbe_parms s[3];
    struct reference_stream stream = {0, 0, 0};
    int count = 1;
    assert(plan != NULL);
    path_stream(PATH_P25, &rng, s);
    walk_frame(code48, 1, 1, &rng, s, &stream, plan);
    for (int f = 0; f < 12; ++f) {
        count = (count > -10) ? count - 1 : -10;
        walk_frame(127, count, 0, &rng, s, &stream, plan);
    }
    assert(count == -10);
    for (int f = 0; f < 9; ++f) {
        walk_frame(code48, ++count, 0, &rng, s, &stream, plan);
    }
    /* At -1: a voiced frame between leaves it, and the code after it is still
     * not read (the frame after a voiced one is not the rule's alone to
     * check: its stored state is). */
    struct path_step step;
    char bits[88];
    const float zero = 0.0f;
    p25_voiced_bits(bits, &rng, &s[1]);
    path_frame(PATH_P25, bits, s, &step);
    assert(reference_voiced(&step.after) && stored_count_of(&step.after) == -1);
    path_unvoiced_b0(PATH_P25, code48, &rng, s, &step, NULL);
    assert(stored_count_of(&step.after) == 0);
    assert(same_bits(&step.after.noiseOverlap[TEST_READ_SLOT], &zero, 1));
    assert(same_bits(&step.after.noiseOverlap[TEST_EMITTED_SLOT], &zero, 1));
    stream.emitted = 0;
    stream.read = 0;
    stream.count = 0;
    walk_frame(code48, 1, 1, &rng, s, &stream, plan);
    walk_frame(code48, 2, 1, &rng, s, &stream, plan);
    walk_frame(code48, 3, 1, &rng, s, &stream, plan);
    walk_frame(code48, 3, 1, &rng, s, &stream, plan);
    count = 3;
    for (int f = 0; f < 13; ++f) {
        count = (count > -10) ? count - 1 : -10;
        walk_frame(127, count, 0, &rng, s, &stream, plan);
    }
    for (int f = 0; f < 10; ++f) {
        walk_frame(25, ++count, 0, &rng, s, &stream, plan);
    }
    assert(count == 0);
    walk_frame(code48, 1, 1, &rng, s, &stream, plan);

    /* D-STAR reads every code, whatever came before, and stores no counter. */
    struct reference_stream dstar = {0, 0, 0};
    path_stream(PATH_DSTAR, &rng, s);
    for (int f = 0; f < 12; ++f) {
        path_unvoiced_b0(PATH_DSTAR, 123, &rng, s, &step, NULL);
        (void)check_unvoiced_path_frame(&step, MBE_VOICED_SYNTHESIS_DVSI, &dstar, plan, 0.0);
    }
    for (int f = 0; f < 11; ++f) {
        path_unvoiced_frame(PATH_DSTAR, 48, &rng, s, &step);
        assert(check_unvoiced_path_frame(&step, MBE_VOICED_SYNTHESIS_DVSI, &dstar, plan, 0.0) > 1.0);
        assert(stored_count_of(&step.after) == 0);
    }
    mbe_fft_plan_free(plan);
}

/* A model with no voiced band at the pitch of reserved code `code` in the
 * codec of `rendering` (reserved_pitch()), every band at `amplitude`, with
 * as many harmonics as fit under 0.9254 of Nyquist, in an initialized state
 * (blank_model()). */
static void
pulsed_model(mbe_parms* mp, enum mbe_voiced_synthesis rendering, int code, float amplitude) {
    const float w0 = reserved_pitch(rendering, code);
    const int L = (int)floor(0.9254 * M_PI / (double)w0);
    blank_model(mp, 100.0, (L > 56) ? 56 : L, 0, amplitude);
    mp->w0 = w0;
}

/* Whether any sample of a frame is not 0. */
static int
frame_sounds(const float out[160]) {
    for (int n = 0; n < 160; ++n) {
        if (fabsf(out[n]) > 0.0f) {
            return 1;
        }
    }
    return 0;
}

/* Float bit patterns a caller's state can hold in a slot of the pulsed state:
 * not-a-number (quiet, negative, signalling), the infinities, subnormals, the
 * zeros, the largest float, 0.5, 1.0 and its neighbours, every whole number a
 * counter can hold and its neighbours, and whole numbers past its range. */
static const uint32_t k_slot_values[] = {
    0x7FC00000u,
    0xFFC00000u,
    0x7F800001u,
    0x7F800000u,
    0xFF800000u,
    0x00000001u,
    0x007FFFFFu,
    0x80000001u,
    0x00000000u,
    0x80000000u,
    0x7F7FFFFFu,
    0xFF7FFFFFu,
    0x3F000000u,
    0x3F800000u,
    0x3F800001u,
    0x3F7FFFFFu,
    0xBF800000u,
    0xBF800001u,
    0x40000000u,
    0x40400000u,
    0x40400001u,
    0x403FFFFFu,
    0x40600000u,
    0x40800000u,
    0xC0000000u,
    0xC0400000u,
    0xC0800000u,
    0xC0A00000u,
    0xC0C00000u,
    0xC0E00000u,
    0xC1000000u,
    0xC1100000u,
    0xC1200000u,
    0xC1200001u,
    0xC11FFFFFu,
    0xC1280000u,
    0xC1300000u,
    0x41200000u,
    0x4B000000u,
    0xCB000000u,
    /* the neighbours of every whole number the counter holds (and so of 1.0) not listed above */
    0x3FFFFFFFu,
    0x40000001u,
    0xBF7FFFFFu,
    0xBFFFFFFFu,
    0xC0000001u,
    0xC03FFFFFu,
    0xC0400001u,
    0xC07FFFFFu,
    0xC0800001u,
    0xC09FFFFFu,
    0xC0A00001u,
    0xC0BFFFFFu,
    0xC0C00001u,
    0xC0DFFFFFu,
    0xC0E00001u,
    0xC0FFFFFFu,
    0xC1000001u,
    0xC10FFFFFu,
    0xC1100001u,
};

/* Whether k_slot_values holds `bits`. */
static int
slot_value_listed(uint32_t bits) {
    for (size_t i = 0; i < sizeof(k_slot_values) / sizeof(k_slot_values[0]); ++i) {
        if (k_slot_values[i] == bits) {
            return 1;
        }
    }
    return 0;
}

/* What a caller's value in each slot reads as: exactly 1.0 for "emitted" and
 * "read", one of the whole numbers -10..3 for the counter (else 0). */
static float
slot_reading(int slot, uint32_t bits) {
    float value;
    memcpy(&value, &bits, sizeof(value));
    if (slot != TEST_COUNT_SLOT) {
        return (bits == TEST_ONE_BITS) ? 1.0f : 0.0f;
    }
    for (int count = -10; count <= 3; ++count) {
        const float whole = (float)count;
        if (same_bits(&whole, &value, 1)) {
            return whole;
        }
    }
    return 0.0f;
}

/* A code-48 frame (both patterns pulse) after `last`, played and stored. */
static void
code48_after(const mbe_parms* last, enum mbe_voiced_synthesis rendering, float out[160], mbe_parms* stored) {
    mbe_parms frame;
    pulsed_model(&frame, rendering, 48, 8.0f);
    *stored = *last;
    next_frame_as(out, stored, &frame, 0, rendering);
}

/*
 * The pulsed state's slots are caller state, read by their bit patterns: a
 * code-48 frame after a state holding any of k_slot_values in any of the three
 * slots plays, and stores, exactly what it does after the same state holding
 * the value it reads as (slot_reading()); in D-STAR's rendering the read flag
 * and the counter are not read at all (the frame is the same whatever they
 * hold, and stores 0 in both). The readings themselves differ where the rule
 * says they do: emitted or not, read or not (P25), and a counter of -1 against
 * 0 (P25), which decides whether the code is read; and the counter each value
 * reads as is what the frame raises by one (to 3 at most). A state without
 * this rendering's subframe mark reads as a fresh stream's: not emitted, not
 * read, a counter of 0.
 */
static void
test_untrusted_pulsed_state(enum mbe_voiced_synthesis rendering) {
    static const int slots[3] = {TEST_EMITTED_SLOT, TEST_READ_SLOT, TEST_COUNT_SLOT};
    const int p25 = rendering == MBE_VOICED_SYNTHESIS_DVSI_IMBE;
    mbe_parms first, fresh, stored, clean_stored;
    float out[160], clean[160];

    /* The list holds every value a frame stores and both its neighbours. */
    for (int count = -10; count <= 3; ++count) {
        const float value = (float)count;
        const float below = nextafterf(value, -INFINITY), above = nextafterf(value, INFINITY);
        uint32_t bits[3];
        memcpy(&bits[0], &value, sizeof(bits[0]));
        memcpy(&bits[1], &below, sizeof(bits[1]));
        memcpy(&bits[2], &above, sizeof(bits[2]));
        assert(slot_value_listed(bits[0]) && slot_value_listed(bits[1]) && slot_value_listed(bits[2]));
    }
    fresh_stream(&fresh);
    code48_after(&fresh, rendering, out, &first);
    for (int i = 0; i < 3; ++i) {
        for (size_t v = 0; v < sizeof(k_slot_values) / sizeof(k_slot_values[0]); ++v) {
            mbe_parms forged = first, canonical = first;
            /* The read flag and the counter matter to a frame whose last
             * model did not emit (the emitted slot is then the one forged). */
            forged.noiseOverlap[TEST_EMITTED_SLOT] = 0.0f;
            canonical.noiseOverlap[TEST_EMITTED_SLOT] = 0.0f;
            memcpy(&forged.noiseOverlap[slots[i]], &k_slot_values[v], sizeof(float));
            canonical.noiseOverlap[slots[i]] = (p25 || slots[i] == TEST_EMITTED_SLOT)
                                                   ? slot_reading(slots[i], k_slot_values[v])
                                                   : first.noiseOverlap[slots[i]];
            code48_after(&forged, rendering, out, &stored);
            code48_after(&canonical, rendering, clean, &clean_stored);
            assert(same_bits(out, clean, 160));
            assert(same_bits(stored.noiseOverlap, clean_stored.noiseOverlap, 96));
            if (slots[i] == TEST_COUNT_SLOT && p25) {
                const int reads_as = (int)slot_reading(TEST_COUNT_SLOT, k_slot_values[v]);
                assert(stored_count_of(&stored) == ((reads_as < 3) ? reads_as + 1 : 3));
            } else if (!p25) {
                assert(stored_count_of(&stored) == 0);
            }
        }
    }
    /* The readings differ where the rule says. */
    float a[160], b[160];
    mbe_parms x = first, y = first;
    x.noiseOverlap[TEST_EMITTED_SLOT] = 1.0f;
    y.noiseOverlap[TEST_EMITTED_SLOT] = 0.0f;
    code48_after(&x, rendering, a, &stored);
    code48_after(&y, rendering, b, &stored);
    assert(!same_bits(a, b, 160));
    if (p25) {
        x = first;
        y = first;
        x.noiseOverlap[TEST_EMITTED_SLOT] = 0.0f;
        y.noiseOverlap[TEST_EMITTED_SLOT] = 0.0f;
        y.noiseOverlap[TEST_READ_SLOT] = 0.0f;
        code48_after(&x, rendering, a, &stored);
        code48_after(&y, rendering, b, &stored);
        assert(!same_bits(a, b, 160));
        x = first;
        y = first;
        x.noiseOverlap[TEST_COUNT_SLOT] = 0.0f;
        y.noiseOverlap[TEST_COUNT_SLOT] = -1.0f;
        code48_after(&x, rendering, a, &stored);
        code48_after(&y, rendering, b, &stored);
        assert(frame_sounds(a) && !frame_sounds(b));
    }
    /* Without the subframe mark: a fresh stream's reading. */
    mbe_parms unmarked = first, zeroed = first;
    unmarked.noiseOverlap[MBE_SUBFRAME_STATE_SLOT] = 0.0f;
    for (int i = 0; i < 3; ++i) {
        unmarked.noiseOverlap[slots[i]] = 1.0f;
        zeroed.noiseOverlap[slots[i]] = 0.0f;
    }
    unmarked.noiseOverlap[TEST_COUNT_SLOT] = -1.0f;
    code48_after(&unmarked, rendering, a, &stored);
    code48_after(&zeroed, rendering, b, &clean_stored);
    assert(same_bits(a, b, 160));
    assert(same_bits(&stored.noiseOverlap[TEST_EMITTED_SLOT], &clean_stored.noiseOverlap[TEST_EMITTED_SLOT], 3));
}

/* A model of a kind the counter steps on, in P25's codec: 0 a voiced model,
 * 1 a tone model (MBE_FRAME_MARK_TONE, two voiced harmonics), 2 no voiced band
 * at the default code b0 25's pitch, 3 at a reserved code's (48), 4 at b0
 * 127's, 5 at an ulp above code 48's (no code's), 6 at the pitch of the
 * initial state and the repeat limit's reset model (eq 46's nominal pitch of
 * b0 134, no code's), 7 and 8 at the floats just below and just above the
 * default code's pitch (no code's). */
static void
count_kind_model(mbe_parms* mp, int kind) {
    if (kind == 0 || kind == 1) {
        blank_model(mp, 150.0, 24, (kind == 0) ? 20 : 2, 16.0f);
        mbe_set_frame_mark(mp, (kind == 1) ? MBE_FRAME_MARK_TONE : MBE_FRAME_MARK_NONE);
        return;
    }
    pulsed_model(mp, MBE_VOICED_SYNTHESIS_DVSI_IMBE, 48, 8.0f);
    if (kind == 2) {
        mp->w0 = p25_default_pitch();
        mp->L = 14;
    } else if (kind == 4) {
        mp->w0 = decoded_pitch(0, 127);
        mp->L = 37;
    } else if (kind == 5) {
        mp->w0 = nextafterf(mp->w0, 1.0f);
    } else if (kind == 6) {
        mbe_parms prev, enhanced, initial;
        mbe_initMbeParms(&initial, &prev, &enhanced);
        mp->w0 = initial.w0;
    } else if (kind == 7 || kind == 8) {
        mp->w0 = nextafterf(p25_default_pitch(), (kind == 7) ? 0.0f : 1.0f);
        mp->L = 14;
    }
}

/*
 * The counter's steps, frame by frame, in P25's rendering, from every value
 * it can hold (a state that stored it), rendered and advanced alike (a muted
 * frame, mbe_advance_subframes()): a voiced model and a tone model leave it,
 * a model with no voiced band at the default code's pitch or a reserved
 * code's raises it by one to 3 at most, one at another code's pitch (b0
 * 127's) lowers it by one to -10 at least, one at a pitch no code decodes to
 * (an ulp off a reserved code's or off the default code's either way, the
 * initial state's and the reset model's) leaves it; the reserved code is
 * read (stored as read, and its pulses sound) only from 0 up. The advanced
 * state stores exactly what the rendered one does. D-STAR's rendering, from
 * the same states, stores no counter and no read flag, and reads the code
 * whatever the counter says.
 */
static void
test_pulsed_count_steps(void) {
    static const int expected_step[9] = {0, 0, 1, 1, -1, 0, 0, 0, 0};
    for (int count = -10; count <= 3; ++count) {
        mbe_parms base, out_state;
        float out[160];
        fresh_stream(&base);
        code48_after(&base, MBE_VOICED_SYNTHESIS_DVSI_IMBE, out, &out_state);
        out_state.noiseOverlap[TEST_COUNT_SLOT] = (float)count;
        for (int kind = 0; kind < 9; ++kind) {
            mbe_parms model;
            count_kind_model(&model, kind);
            mbe_parms rendered = out_state;
            next_frame_as(out, &rendered, &model, 0, MBE_VOICED_SYNTHESIS_DVSI_IMBE);
            mbe_parms advanced = with_model(&out_state, &model);
            mbe_set_frame_mark(&advanced, mbe_frame_mark(&model));
            mbe_advance_subframes(&advanced, &out_state, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI_IMBE);
            int want = count + expected_step[kind];
            want = (want > 3) ? 3 : ((want < -10) ? -10 : want);
            assert(stored_count_of(&rendered) == want && stored_count_of(&advanced) == want);
            assert(same_bits(&rendered.noiseOverlap[TEST_EMITTED_SLOT], &advanced.noiseOverlap[TEST_EMITTED_SLOT], 3));
            uint32_t read;
            memcpy(&read, &rendered.noiseOverlap[TEST_READ_SLOT], sizeof(read));
            assert(read == ((kind == 3 && count >= 0) ? TEST_ONE_BITS : 0u));
            if (kind == 3) {
                assert(frame_sounds(out) == (count >= 0));
            }
            mbe_parms dstar = out_state;
            next_frame_as(out, &dstar, &model, 0, MBE_VOICED_SYNTHESIS_DVSI);
            assert(stored_count_of(&dstar) == 0);
            memcpy(&read, &dstar.noiseOverlap[TEST_READ_SLOT], sizeof(read));
            assert(read == 0u);
        }
        /* D-STAR reads its own code 48 at any counter value in the state. */
        mbe_parms dstar_model, dstar_state = out_state;
        pulsed_model(&dstar_model, MBE_VOICED_SYNTHESIS_DVSI, 48, 8.0f);
        next_frame_as(out, &dstar_state, &dstar_model, 0, MBE_VOICED_SYNTHESIS_DVSI);
        assert(frame_sounds(out));
    }
    /* A fresh stream (no subframe mark) reads its first code. */
    mbe_parms fresh, model;
    float out[160];
    fresh_stream(&fresh);
    pulsed_model(&model, MBE_VOICED_SYNTHESIS_DVSI_IMBE, 48, 8.0f);
    next_frame_as(out, &fresh, &model, 0, MBE_VOICED_SYNTHESIS_DVSI_IMBE);
    assert(frame_sounds(out) && stored_count_of(&fresh) == 1);
}

/*
 * What P25 reads of the frame before is what that frame read: a code-48 model
 * whose state says its code was not read plays no pulse of its own (the frame
 * after plays as after the same model an ulp off the code, within the change
 * of pitch), and takes no part in clause 5: between it and a code frame whose
 * code is not read either (a counter of -1), the mid-frame pitch is the
 * geometric mean, and with the read flag set it is this frame's pitch. In
 * D-STAR the flag is not read: the mid-frame pitch is the same either way.
 */
static void
test_pulsed_read_flag(void) {
    mbe_parms fresh, last, model, off_last;
    float out[160], read_out[160], off_out[160];
    fresh_stream(&fresh);
    code48_after(&fresh, MBE_VOICED_SYNTHESIS_DVSI_IMBE, out, &last);
    last.noiseOverlap[TEST_EMITTED_SLOT] = 0.0f;
    last.noiseOverlap[TEST_COUNT_SLOT] = 0.0f;
    mbe_parms unread = last;
    unread.noiseOverlap[TEST_READ_SLOT] = 0.0f;
    off_last = unread;
    off_last.w0 = nextafterf(last.w0, 1.0f);
    pulsed_model(&model, MBE_VOICED_SYNTHESIS_DVSI_IMBE, 48, 8.0f);
    mbe_parms a = unread, b = last, c = off_last;
    next_frame_as(out, &a, &model, 0, MBE_VOICED_SYNTHESIS_DVSI_IMBE);
    next_frame_as(read_out, &b, &model, 0, MBE_VOICED_SYNTHESIS_DVSI_IMBE);
    next_frame_as(off_out, &c, &model, 0, MBE_VOICED_SYNTHESIS_DVSI_IMBE);
    double energy = 0.0, difference = 0.0, apart = 0.0;
    for (int n = 0; n < 160; ++n) {
        energy += (double)off_out[n] * (double)off_out[n];
        difference += ((double)out[n] - (double)off_out[n]) * ((double)out[n] - (double)off_out[n]);
        apart += ((double)out[n] - (double)read_out[n]) * ((double)out[n] - (double)read_out[n]);
    }
    assert(energy > 1.0 && difference < 1.0e-6 * energy && apart > 1.0e-2 * energy);
    /* Clause 5. The current frame at code 8's pitch, so that the two pitches differ. */
    for (int dstar = 0; dstar <= 1; ++dstar) {
        const enum mbe_voiced_synthesis rendering = dstar ? MBE_VOICED_SYNTHESIS_DVSI : MBE_VOICED_SYNTHESIS_DVSI_IMBE;
        mbe_parms prev, cur;
        struct mbe_subframe_model mid_read, mid_unread;
        fresh_stream(&fresh);
        code48_after(&fresh, rendering, out, &prev);
        prev.noiseOverlap[TEST_READ_SLOT] = 1.0f;
        prev.noiseOverlap[TEST_COUNT_SLOT] = -1.0f;
        pulsed_model(&model, rendering, 8, 8.0f);
        cur = with_model(&prev, &model);
        mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, rendering, &mid_read);
        prev.noiseOverlap[TEST_READ_SLOT] = 0.0f;
        mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, rendering, &mid_unread);
        const float mean = sqrtf(prev.w0 * cur.w0);
        if (dstar) {
            /* Code 8's own pattern pulses nothing: the frame before's pitch, flag or not. */
            assert(same_bits(&mid_read.w0, &prev.w0, 1) && same_bits(&mid_unread.w0, &prev.w0, 1));
        } else {
            assert(same_bits(&mid_read.w0, &cur.w0, 1));
            assert(same_bits(&mid_unread.w0, &mean, 1) || (MID_PITCH_INEXACT && within_an_ulp(mid_unread.w0, mean)));
        }
    }
}

/*
 * Only D-STAR's and P25's renderings have the pulsed state: in rate 33's,
 * ProVoice's and the TIA rendering's (MBE_VOICED_SYNTHESIS_SPEC, passed to the
 * subframe synthesizer, which the public TIA path never does) a model at
 * either codec's code-48 pitch with no voiced band plays nothing (no voiced
 * band, no transform plan, no pulse), rendered or advanced, from silence or
 * not, and stores 0 in the three slots; in D-STAR's and P25's it pulses.
 */
static void
test_pulsed_renderings(void) {
    static const enum mbe_voiced_synthesis none[3] = {MBE_VOICED_SYNTHESIS_DVSI_AMBE2450,
                                                      MBE_VOICED_SYNTHESIS_DVSI_PROVOICE, MBE_VOICED_SYNTHESIS_SPEC};

    const float zero[3] = {0.0f, 0.0f, 0.0f};
    for (int codec = 0; codec < 2; ++codec) {
        const enum mbe_voiced_synthesis own = codec ? MBE_VOICED_SYNTHESIS_DVSI_IMBE : MBE_VOICED_SYNTHESIS_DVSI;
        mbe_parms model, last;
        float out[160];
        pulsed_model(&model, own, 48, 8.0f);
        fresh_stream(&last);
        next_frame_as(out, &last, &model, 0, own);
        assert(frame_sounds(out));
        for (int r = 0; r < 3; ++r) {
            for (int from_silence = 0; from_silence <= 1; ++from_silence) {
                fresh_stream(&last);
                mbe_parms advanced = with_model(&last, &model), prev = last;
                mbe_advance_subframes(&advanced, &prev,
                                      from_silence ? MBE_SYNTHESIS_FROM_SILENCE : MBE_SYNTHESIS_CONTINUES, none[r]);
                assert(same_bits(&advanced.noiseOverlap[TEST_EMITTED_SLOT], zero, 3));
                for (int f = 0; f < 2; ++f) {
                    next_frame_as(out, &last, &model, from_silence, none[r]);
                    assert(!frame_sounds(out));
                    assert(same_bits(&last.noiseOverlap[TEST_EMITTED_SLOT], zero, 3));
                }
            }
        }
    }
}

/* A frame of pitch code b0 with no voiced band through the codec's public
 * parameter decoder (D-STAR's when `dstar`, P25's else), every band at
 * amplitude 8 (the decode's own amplitudes are those of all-zero bits);
 * returns 0 if the code does not decode to a voice frame with no voiced
 * band. */
static int
decoded_unvoiced_model(int dstar, int b0, mbe_parms* model) {
    mbe_parms prev, enhanced;
    mbe_initMbeParms(model, &prev, &enhanced);
    int status;
    if (dstar) {
        char ambe_d[49] = {0};
        for (int i = 0; i < 6; ++i) {
            ambe_d[i] = (char)((b0 >> (6 - i)) & 1);
        }
        ambe_d[48] = (char)(b0 & 1);
        status = mbe_decodeAmbe2400Parms(ambe_d, model, &prev);
    } else {
        char imbe_d[88] = {0};
        set_imbe_b0(imbe_d, b0);
        status = mbe_decodeImbe4400Parms(imbe_d, model, &prev);
    }
    if (status != 0 || reference_voiced(model) || !(model->w0 > 0.0f) || model->L < 1 || model->L > 56) {
        return 0;
    }
    for (int l = 1; l <= 56; ++l) {
        set_amplitude(model, l, (l <= model->L) ? 8.0f : 0.0f);
    }
    mbe_set_frame_mark(model, MBE_FRAME_MARK_NONE);
    return 1;
}

/*
 * Only the reserved codes carry a pattern, and every code steps P25's counter
 * as the rule says: every P25 code (0..207) and D-STAR code (0..123) the public
 * decoders give as a voice frame with no voiced band, and the test requires
 * every one of them to decode so (208 and 124, none skipped). An ordinary code
 * plays nothing in its codec's rendering (no voiced band, no transform plan: a
 * pattern would sound a pulse) in a stream's first frame or second, while each
 * reserved code sounds in its second. From a fresh stream, a P25 code of the
 * table (b0 25 and the 56) leaves the counter at 1 and then 2, every other P25
 * code at -1 and then -2; D-STAR leaves it 0.
 */
static void
test_ordinary_codes_carry_no_pattern(void) {
    for (int dstar = 0; dstar <= 1; ++dstar) {
        const enum mbe_voiced_synthesis rendering = dstar ? MBE_VOICED_SYNTHESIS_DVSI : MBE_VOICED_SYNTHESIS_DVSI_IMBE;
        const int first = dstar ? 64 : 128;
        const int codes = dstar ? 124 : 208;
        int ordinary = 0, reserved = 0;
        for (int b0 = 0; b0 < codes; ++b0) {
            mbe_parms model, last;
            float out[2][160];
            const int decoded = decoded_unvoiced_model(dstar, b0, &model);
            assert(decoded);
            (void)decoded;
            fresh_stream(&last);
            const int is_reserved = b0 >= first && b0 < first + 56;
            const int step = dstar ? 0 : ((is_reserved || b0 == 25) ? 1 : -1);
            for (int f = 0; f < 2; ++f) {
                next_frame_as(out[f], &last, &model, 0, rendering);
                assert(stored_count_of(&last) == step * (f + 1));
            }
            /* A code whose own pattern alone pulses emits in its second frame. */
            assert(is_reserved ? frame_sounds(out[1]) : (!frame_sounds(out[0]) && !frame_sounds(out[1])));
            ordinary += !is_reserved;
            reserved += is_reserved;
        }
        assert(reserved == 56 && ordinary == codes - 56);
    }
}

/*
 * What has a code is the model itself, and nothing else: a pitch one ulp from
 * a reserved code's has none (the frame plays nothing at all with no voiced
 * band and no transform plan), the reserved pitch itself pulses; a band with
 * no state (a voicing neither 0 nor 1) is not pulsed, so it plays as an
 * unvoiced band of no amplitude would (the same log2Ml, so the same phases;
 * in P25's rendering the same phase input, the unvoiced band's log2Ml put
 * lower by the step its kernel adds);
 * and a voiced band takes the code away. No frame mark of either frame
 * changes which bands are pulsed, but those that put another model at
 * mid-frame (MBE_FRAME_MARK_PREVIOUS_HELD, MBE_FRAME_MARK_TONE), whose
 * mid-frame model takes no pattern: a code-40 frame (its mid-frame pattern
 * alone pulses) after another plays only its mid-frame pulse, and nothing
 * with those two marks. A caller's model at a reserved pitch is a frame with
 * that code: there is nothing to forge.
 */
static void
test_pulsed_state_is_the_models(enum mbe_voiced_synthesis rendering) {
    static const float marks[] = {0.0f, 1.0f, 2.0f, 5.0f, 6.0f, 7.0f, 80.0f, 1.5f, -1.0f, 1000.0f};
    mbe_parms last, frame;
    float out[160], reference[160];

    for (int code = 0; code < 56; ++code) {
        pulsed_model(&frame, rendering, code, 8.0f);
        fresh_stream(&last);
        next_frame_as(out, &last, &frame, 0, rendering);
        next_frame_as(out, &last, &frame, 0, rendering);
        assert(frame_sounds(out));
        for (int step = -1; step <= 1; step += 2) {
            mbe_parms off = frame;
            off.w0 = nextafterf(frame.w0, (step < 0) ? 0.0f : 1.0f);
            fresh_stream(&last);
            next_frame_as(out, &last, &off, 0, rendering);
            next_frame_as(out, &last, &off, 0, rendering);
            assert(!frame_sounds(out));
        }
        /* One band voiced (as adaptive smoothing could leave it): no code. */
        mbe_parms voiced = frame;
        voiced.Vl[3] = 1;
        voiced.Ml[3] = 0.0f;
        fresh_stream(&last);
        next_frame_as(out, &last, &voiced, 0, rendering);
        next_frame_as(out, &last, &voiced, 0, rendering);
        assert(!frame_sounds(out));
    }
    /* A band with no state is not pulsed: it plays as an unvoiced band of no
     * amplitude would, within 1e-6 of the frame's energy. Not bit for bit: the
     * float quotient of a mid-frame harmonic's frequency over a frame's pitch
     * need not be the whole number it stands for, and the log-domain
     * interpolation then gives the neighbouring band a weight of the order of
     * 1e-7, under which that band's log2 magnitude (3 for an amplitude of 8,
     * or the floor of a band of no amplitude, -1000) moves the mid-frame
     * magnitudes by about 1e-4. Code 40: its mid-frame pattern pulses every
     * channel. */
    pulsed_model(&frame, rendering, 40, 8.0f);
    mbe_parms none = frame, silent = frame;
    for (int l = 2; l <= frame.L; l += 3) {
        none.Vl[l] = 2;
        silent.Ml[l] = 0.0f;
        /* P25's phase kernel reads an unvoiced band with the unvoiced factor
         * taken out and a band with no state as decoded: the silent band's
         * log2Ml is put that much lower, so that the two kernels read alike. */
        if (rendering == MBE_VOICED_SYNTHESIS_DVSI_IMBE) {
            silent.log2Ml[l] = (float)((double)frame.log2Ml[l] + log2((double)0.2046f / sqrt((double)frame.w0)));
        }
    }
    fresh_stream(&last);
    next_frame_as(out, &last, &none, 0, rendering);
    next_frame_as(out, &last, &none, 0, rendering);
    fresh_stream(&last);
    next_frame_as(reference, &last, &silent, 0, rendering);
    next_frame_as(reference, &last, &silent, 0, rendering);
    double energy = 0.0, difference = 0.0;
    for (int n = 0; n < 160; ++n) {
        energy += (double)reference[n] * (double)reference[n];
        difference += ((double)out[n] - (double)reference[n]) * ((double)out[n] - (double)reference[n]);
    }
    assert(energy > 1.0 && difference < 1.0e-6 * energy);
    /* Marks. */
    pulsed_model(&frame, rendering, 40, 8.0f);
    fresh_stream(&last);
    next_frame_as(reference, &last, &frame, 0, rendering);
    const mbe_parms first = last;
    next_frame_as(reference, &last, &frame, 0, rendering);
    assert(frame_sounds(reference));
    for (size_t i = 0; i < sizeof(marks) / sizeof(marks[0]); ++i) {
        for (size_t j = 0; j < sizeof(marks) / sizeof(marks[0]); ++j) {
            mbe_parms marked = frame;
            last = first;
            last.PHIl[0] = marks[i];
            marked.PHIl[0] = marks[j];
            /* next_frame_as() takes the mark from the model's mbe_frame_mark(). */
            mbe_parms cur = last;
            cur.w0 = marked.w0;
            cur.L = marked.L;
            memcpy(cur.Vl, marked.Vl, sizeof(cur.Vl));
            copy_amplitudes(&cur, &marked);
            cur.PHIl[0] = marks[j];
            memset(out, 0, sizeof(out));
            mbe_synthesize_subframes(out, &cur, &last, NULL, 1.0f, MBE_SYNTHESIS_CONTINUES, rendering);
            assert(same_bits(out, reference, 160));
        }
    }
    for (int k = 0; k < 2; ++k) {
        mbe_parms cur = first;
        cur.w0 = frame.w0;
        cur.L = frame.L;
        memcpy(cur.Vl, frame.Vl, sizeof(cur.Vl));
        copy_amplitudes(&cur, &frame);
        mbe_set_frame_mark(&cur, (k == 0) ? MBE_FRAME_MARK_PREVIOUS_HELD : MBE_FRAME_MARK_TONE);
        last = first;
        memset(out, 0, sizeof(out));
        mbe_synthesize_subframes(out, &cur, &last, NULL, 1.0f, MBE_SYNTHESIS_CONTINUES, rendering);
        assert(!frame_sounds(out));
    }
}

/*
 * A caller's MBE_FRAME_MARK_PITCH_ABSENT on a frame with a code after a voiced
 * frame holds that frame's covered columns to mid-frame, as on any frame with
 * no voiced band (the rules of the mid-frame voicing are a code's as a frame's
 * with no voiced band), and a mid-frame model with a voiced band takes no
 * pulsed band: the frame (code 40, whose mid-frame pattern alone pulses)
 * plays as the same frame one ulp off the code does, within the change of
 * pitch, and without the mark its mid-frame pulse sounds.
 */
static void
test_pulsed_held_by_a_forged_mark(enum mbe_voiced_synthesis rendering) {
    mbe_parms start, voiced, frame;
    float out[160], off_out[160], plain_out[160];
    fresh_stream(&start);
    blank_model(&voiced, 150.0 * 1.001, 24, 24, 16.0f);
    shape_model(&voiced, 3);
    next_frame_as(out, &start, &voiced, 0, rendering);
    next_frame_as(out, &start, &voiced, 0, rendering);
    pulsed_model(&frame, rendering, 40, 8.0f);
    mbe_set_frame_mark(&frame, MBE_FRAME_MARK_PITCH_ABSENT);
    mbe_parms last = start;
    next_frame_as(out, &last, &frame, 0, rendering);
    mbe_parms off = frame;
    off.w0 = nextafterf(frame.w0, 1.0f);
    last = start;
    next_frame_as(off_out, &last, &off, 0, rendering);
    double energy = 0.0, difference = 0.0;
    for (int n = 0; n < 160; ++n) {
        energy += (double)out[n] * (double)out[n];
        difference += ((double)out[n] - (double)off_out[n]) * ((double)out[n] - (double)off_out[n]);
    }
    assert(energy > 1.0 && difference < 1.0e-6 * energy);
    mbe_set_frame_mark(&frame, MBE_FRAME_MARK_NONE);
    last = start;
    next_frame_as(plain_out, &last, &frame, 0, rendering);
    double apart = 0.0;
    for (int n = 80; n < 160; ++n) {
        apart += ((double)plain_out[n] - (double)out[n]) * ((double)plain_out[n] - (double)out[n]);
    }
    assert(apart > 1.0e-2 * energy);
}

/*
 * A muted frame (mbe_advance_subframes()) stores whether its mid-frame model
 * emitted, as rendering it does: a code-48 frame after a default-code frame
 * (no pattern) emits from its mid-frame model and so stores it, and the next
 * code-48 frame's first model then does not emit; rendered after the advanced
 * frame it plays exactly as after the rendered one (no transform plan, so no
 * unvoiced overlap is lost). The advanced state starts from a slot that says
 * otherwise. (The counter and the read flag: test_pulsed_count_steps().)
 */
static void
test_pulsed_advance_stores_the_emission(enum mbe_voiced_synthesis rendering) {
    mbe_parms rendered, advanced, frame, plain;
    float out[160], after_rendered[160], after_advanced[160];
    fresh_stream(&rendered);
    blank_model(&plain, 125.0 * 1.001, 14, 0, 8.0f);
    plain.w0 = edge_pitch(rendering, -3);
    next_frame_as(out, &rendered, &plain, 0, rendering);
    advanced = rendered;
    pulsed_model(&frame, rendering, 48, 8.0f);
    next_frame_as(out, &rendered, &frame, 0, rendering);
    mbe_parms cur = with_model(&advanced, &frame);
    cur.noiseOverlap[TEST_EMITTED_SLOT] = 0.25f;
    mbe_advance_subframes(&cur, &advanced, MBE_SYNTHESIS_CONTINUES, rendering);
    advanced = cur;
    const uint32_t one_bits = TEST_ONE_BITS;
    float one;
    memcpy(&one, &one_bits, sizeof(one));
    assert(same_bits(&rendered.noiseOverlap[TEST_EMITTED_SLOT], &one, 1));
    assert(same_bits(&advanced.noiseOverlap[TEST_EMITTED_SLOT], &one, 1));
    assert(same_bits(rendered.noiseOverlap, advanced.noiseOverlap, 96));
    next_frame_as(after_rendered, &rendered, &frame, 0, rendering);
    next_frame_as(after_advanced, &advanced, &frame, 0, rendering);
    assert(frame_sounds(after_rendered) && same_bits(after_rendered, after_advanced, 160));
}

/*
 * Adaptive smoothing can voice a band of a frame decoded with none; the frame
 * then has no code. A P25 frame at a reserved pitch with one loud band and the
 * error count that makes the smoothing voice it, through the synthesis core:
 * the frame it renders has a voiced band and plays as the same frame one ulp
 * off the code does, within the change of pitch, and stores no emission, no
 * read code and the counter it found (0: a voiced model leaves it). The same
 * frame with an error rate over the muting threshold, which the core mutes and
 * advances, is voiced by the smoothing as well and stores the same.
 */
static void
test_pulsed_smoothing_takes_the_code(void) {
    mbe_parms prev, frame, off, first, second;
    float out[160], off_out[160];
    mbe_initMbeParms(&prev, &first, &second);
    pulsed_model(&frame, MBE_VOICED_SYNTHESIS_DVSI_IMBE, 11, 4.0f);
    frame.Ml[5] = 4000.0f;
    frame.errorCountTotal = 5;
    frame.errorRate = 0.002f;
    frame.localEnergy = 1.0f;
    frame.mutingThreshold = 0.0875f;
    off = frame;
    off.w0 = nextafterf(frame.w0, 1.0f);
    first = frame;
    second = off;
    mbe_parms prev_a = prev, prev_b = prev;
    mbe_synthesizeSpeechWithPreEnhRm0f(out, &first, &prev_a, 1.0f, MBE_MUTE_NOISE_SPEC, MBE_VOICED_SYNTHESIS_DVSI_IMBE,
                                       MBE_AMPLITUDE_LIMIT_NONE);
    mbe_synthesizeSpeechWithPreEnhRm0f(off_out, &second, &prev_b, 1.0f, MBE_MUTE_NOISE_SPEC,
                                       MBE_VOICED_SYNTHESIS_DVSI_IMBE, MBE_AMPLITUDE_LIMIT_NONE);
    assert(reference_voiced(&first));
    double energy = 0.0, difference = 0.0;
    for (int n = 0; n < 160; ++n) {
        energy += (double)out[n] * (double)out[n];
        difference += ((double)out[n] - (double)off_out[n]) * ((double)out[n] - (double)off_out[n]);
    }
    assert(energy > 1.0 && difference < 1.0e-6 * energy);
    const float zeros[3] = {0.0f, 0.0f, 0.0f};
    assert(same_bits(&first.noiseOverlap[TEST_EMITTED_SLOT], zeros, 3));
    mbe_parms muted = frame, prev_c = prev;
    float muted_out[160];
    muted.errorRate = 0.2f;
    mbe_synthesizeSpeechWithPreEnhRm0f(muted_out, &muted, &prev_c, 1.0f, MBE_MUTE_NOISE_SPEC,
                                       MBE_VOICED_SYNTHESIS_DVSI_IMBE, MBE_AMPLITUDE_LIMIT_NONE);
    /* Muted: the specification's mute noise, far under the rendered frame. */
    assert(peak_of(muted_out) < 0.01f * peak_of(out));
    assert(reference_voiced(&muted) && mbe_subframe_state_is_marked(&muted));
    assert(same_bits(&muted.noiseOverlap[TEST_EMITTED_SLOT], zeros, 3));
}

/* D-STAR bits of a lost frame (b0 125), or of a tone frame (b0 126) of tone
 * index `index` at volume 0x40. */
static void
dstar_special_bits(char ambe_d[49], int b0, int index) {
    memset(ambe_d, 0, 49);
    for (int i = 0; i < 6; ++i) {
        ambe_d[i] = (char)((b0 >> (6 - i)) & 1);
    }
    ambe_d[48] = (char)(b0 & 1);
    if (b0 == 126) {
        mbe_ambe2400_set_tone_index(ambe_d, index);
        mbe_tone_dstar_set_volume(ambe_d, 0x40);
    }
}

/*
 * The state D-STAR's first voice frame after the repeat limit's mute renders
 * from, as its decoder builds it (ambe2400_resume_after_mute() in
 * ambe3600x2400.c, restated here): the last frame as the mute left it, given
 * the prediction history's model (pitch, harmonic count, voicing, log2Ml) at
 * 0.3 times the amplitudes the decoder builds from log2Ml (an unvoiced band's
 * with the factor 0.2046 / sqrt(w0)), then the library's spectral enhancement
 * (mbe_spectralAmpEnhanceWithRm0()), and the unvoiced overlap a frame of that
 * model leaves, from the noise block after the one the next frame draws: two
 * scratch repeats of it by the library's repeat synthesis
 * (mbe_synthesizeRepeatedSpeechf()), the second's overlap kept, as the
 * decoder forms it (ambe2400_resume_overlap()).
 */
static void
dstar_resumed_state(const struct path_step* step, mbe_parms* resumed) {
    const mbe_parms* history = &step->history;
    mbe_parms enhanced = step->before;
    const float unvoiced_scale = 0.2046f / sqrtf(history->w0);
    enhanced.L = history->L;
    enhanced.w0 = history->w0;
    memcpy(enhanced.log2Ml, history->log2Ml, sizeof(enhanced.log2Ml));
    memset(enhanced.Ml, 0, sizeof(enhanced.Ml));
    for (int l = 1; l <= history->L; ++l) {
        enhanced.Vl[l] = history->Vl[l];
        enhanced.Ml[l] = 0.3f * ((history->Vl[l] == 1) ? 1.0f : unvoiced_scale) * exp2f(history->log2Ml[l]);
    }
    (void)mbe_spectralAmpEnhanceWithRm0(&enhanced, MBE_HIGH_BAND_GAIN_AMBE2400);
    mbe_parms first = enhanced, second = enhanced, prev = enhanced;
    float scratch[160];
    first.repeatCount = 0;
    second.repeatCount = 0;
    prev.repeatCount = 0;
    mbe_synthesizeRepeatedSpeechf(scratch, &first, &prev, MBE_VOICED_SYNTHESIS_DVSI);
    second.noiseSeed = first.noiseSeed;
    memcpy(second.noiseOverlap, first.noiseOverlap, sizeof(second.noiseOverlap));
    prev = enhanced;
    prev.repeatCount = 0;
    mbe_synthesizeRepeatedSpeechf(scratch, &second, &prev, MBE_VOICED_SYNTHESIS_DVSI);
    *resumed = step->before;
    memcpy(resumed->previousUw, second.previousUw, sizeof(resumed->previousUw));
    mbe_subframe_state_adopt(resumed);
    memcpy(resumed->Ml, enhanced.Ml, sizeof(resumed->Ml));
    memcpy(resumed->log2Ml, enhanced.log2Ml, sizeof(resumed->log2Ml));
    memcpy(&resumed->Vl[1], &enhanced.Vl[1], sizeof(enhanced.Vl) - sizeof(enhanced.Vl[0]));
    resumed->L = enhanced.L;
    resumed->w0 = enhanced.w0;
}

/* The tone of D-STAR index `index` at volume 0x40 plays from fresh phases (a
 * tone's first frame), or from the phases a state holds (the tail after it, a
 * tone that goes on), by the library's tone renderer. */
static void dstar_tone_samples_of(float out[160], const mbe_parms* phases, int index);

/* The DTMF tone of D-STAR index 130 (dstar_tone_samples_of()). */
static void
dstar_tone_samples(float out[160], const mbe_parms* phases) {
    dstar_tone_samples_of(out, phases, 130);
}

static void
dstar_tone_samples_of(float out[160], const mbe_parms* phases, int index) {
    mbe_parms tone;
    memset(&tone, 0, sizeof(tone));
    memset(out, 0, 160 * sizeof(float));
    if (phases == NULL) {
        mbe_startToneDstar(&tone, index);
    } else {
        tone.swn = phases->swn;
        tone.tonePhase = phases->tonePhase;
    }
    mbe_renderToneDstarf(out, &tone, index, 0x40, MBE_OUTPUT_LIMITED_FULL_SCALE);
}

/*
 * The pulsed state through D-STAR's lost frames, its repeat limit's mute, the
 * voice after it and its tone crossfades, and P25's repeats, each frame
 * against the rule (reference_path_frame()) within one stream each: a lost
 * frame repeats a model with its code, the alternation going on; the repeat
 * limit's 4th frame fades the last frame out (whose own model emits at sample
 * 24 unless its frame's mid-frame model did) under DVSI's mute noise, within
 * that noise's amplitude; the next voice frame resumes from the prediction
 * history at 0.3 of its amplitudes (dstar_resumed_state(), its unvoiced
 * overlap rebuilt with the library's repeat synthesis), compared wholly, and
 * the two after it wholly.
 * Into a tone (DTMF, D-STAR index 130): the tone's first frame crossfades the
 * repeat of the last frame (the rule's, to the model it left) out under the
 * tone over its first 80 samples and plays the tone alone after them; the
 * voice frame after the tone crossfades in under the tone's tail over its
 * first 80, the one after it plays wholly (check_path_crossfade(); the tone
 * and its tail from the library's tone renderer). A P25 frame with no usable
 * pitch code (b0 220) repeats the last model, code and all.
 */
static void
test_pulsed_repeats_mutes_and_tones(void) {
    mbe_fft_plan* plan = mbe_fft_plan_alloc();
    const double mute = (double)MBE_AMBE_MUTE_NOISE_AMPLITUDE * (double)MBE_SPEECH_OUTPUT_GAIN;
    const int codes[] = {5, 11, 48, 50};
    assert(plan != NULL);
    for (size_t c = 0; c < sizeof(codes) / sizeof(codes[0]); ++c) {
        uint32_t rng = 0xC0FFEEu + (uint32_t)c;
        mbe_parms s[3], resumed;
        struct path_step step;
        struct reference_stream stream = {0, 0, 0};
        char bits[88];
        double want[160];
        /* Lost frames up to the repeat limit's mute, and the voice after it. */
        path_stream(PATH_DSTAR, &rng, s);
        path_unvoiced_frame(PATH_DSTAR, codes[c], &rng, s, &step);
        (void)check_unvoiced_path_frame(&step, MBE_VOICED_SYNTHESIS_DVSI, &stream, plan, 0.0);
        for (int lost = 1; lost <= 4; ++lost) {
            dstar_special_bits(bits, 125, 0);
            path_frame(PATH_DSTAR, bits, s, &step);
            (void)check_unvoiced_path_frame(&step, MBE_VOICED_SYNTHESIS_DVSI, &stream, plan,
                                            (lost == 4) ? mute + 1.0e-6 : 0.0);
        }
        path_unvoiced_frame(PATH_DSTAR, codes[c], &rng, s, &step);
        dstar_resumed_state(&step, &resumed);
        (void)reference_path_frame(&resumed, &step.after, step.seed, MBE_VOICED_SYNTHESIS_DVSI, &stream, plan, want);
        for (int n = 0; n < 160; ++n) {
            assert_path_sample(step.out[n], want[n], 0.0);
        }
        for (int f = 0; f < 2; ++f) {
            path_unvoiced_frame(PATH_DSTAR, codes[c], &rng, s, &step);
            (void)check_unvoiced_path_frame(&step, MBE_VOICED_SYNTHESIS_DVSI, &stream, plan, 0.0);
        }
        /* Into and out of a tone. */
        float tone[160];
        memset(&stream, 0, sizeof(stream));
        path_stream(PATH_DSTAR, &rng, s);
        for (int f = 0; f < 2; ++f) {
            path_unvoiced_frame(PATH_DSTAR, codes[c], &rng, s, &step);
            (void)check_unvoiced_path_frame(&step, MBE_VOICED_SYNTHESIS_DVSI, &stream, plan, 0.0);
        }
        dstar_special_bits(bits, 126, 130);
        path_frame(PATH_DSTAR, bits, s, &step);
        dstar_tone_samples(tone, NULL);
        (void)check_path_crossfade(&step, &stream, plan, tone, 1);
        path_unvoiced_frame(PATH_DSTAR, codes[c], &rng, s, &step);
        dstar_tone_samples(tone, &step.history);
        (void)check_path_crossfade(&step, &stream, plan, tone, 0);
        path_unvoiced_frame(PATH_DSTAR, codes[c], &rng, s, &step);
        (void)check_unvoiced_path_frame(&step, MBE_VOICED_SYNTHESIS_DVSI, &stream, plan, 0.0);
    }
    for (size_t c = 0; c < sizeof(codes) / sizeof(codes[0]); ++c) {
        uint32_t rng = 0xFACADEu + (uint32_t)c;
        mbe_parms s[3];
        struct path_step step;
        char bits[88];
        struct reference_stream stream = {0, 0, 0};
        path_stream(PATH_P25, &rng, s);
        path_unvoiced_frame(PATH_P25, -1, &rng, s, &step);
        (void)check_unvoiced_path_frame(&step, MBE_VOICED_SYNTHESIS_DVSI_IMBE, &stream, plan, 0.0);
        path_unvoiced_frame(PATH_P25, codes[c], &rng, s, &step);
        (void)check_unvoiced_path_frame(&step, MBE_VOICED_SYNTHESIS_DVSI_IMBE, &stream, plan, 0.0);
        for (int lost = 1; lost <= 2; ++lost) {
            memset(bits, 0, sizeof(bits));
            set_imbe_b0(bits, 220);
            path_frame(PATH_P25, bits, s, &step);
            (void)check_unvoiced_path_frame(&step, MBE_VOICED_SYNTHESIS_DVSI_IMBE, &stream, plan, 0.0);
        }
        path_unvoiced_frame(PATH_P25, codes[c], &rng, s, &step);
        (void)check_unvoiced_path_frame(&step, MBE_VOICED_SYNTHESIS_DVSI_IMBE, &stream, plan, 0.0);
    }
    mbe_fft_plan_free(plan);
}

/* ---- #231: D-STAR's pulse past its interval, the follower's mid-frame model and repeats ---- */

/* D-STAR's reserved code (0..55) of pitch code b0 (64..119). */
#define LATE_CODE(b0) ((b0) - 64)

/* A D-STAR model of the late-pulse cases: no voiced band, at the pitch of
 * reserved code `code` (-1: the default code, b0 34) as the public decoder
 * gives it, with L harmonics (0: as many as fit under 0.9254 of Nyquist), its
 * amplitudes shaped (shape_model(), `shape`) so that every model of a case
 * differs from the others in every band. */
static void
late_model(mbe_parms* mp, int code, int L, size_t shape) {
    const float w0 =
        (code >= 0) ? reserved_pitch(MBE_VOICED_SYNTHESIS_DVSI, code) : edge_pitch(MBE_VOICED_SYNTHESIS_DVSI, -3);
    const int fit = (int)floor(0.9254 * M_PI / (double)w0);
    blank_model(mp, 100.0, (L > 0) ? L : ((fit > 56) ? 56 : fit), 0, 8.0f);
    mp->w0 = w0;
    shape_model(mp, shape);
}

/*
 * One frame through the subframe synthesis in `rendering` (D-STAR's for
 * late_frame()) (mbe_synthesize_subframes(),
 * the codec paths' voiced gain, a transform plan) from `last` (the frame
 * before as synthesized) to `model` (its pitch, harmonics, voicing, amplitudes
 * and mark) at repeat count `repeats`, checked sample for sample against the
 * rule (reference_path_frame(), on the output scale: `out` is left there);
 * advancing the same frame (mbe_advance_subframes()) stores the same pulsed
 * state, by bits. Leaves the frame as synthesized in `last` and returns the
 * energy of the reference's pulses.
 */
static double
late_frame_in(enum mbe_voiced_synthesis rendering, mbe_parms* last, const mbe_parms* model, int repeats,
              struct reference_stream* stream, mbe_fft_plan* plan, float out[160]) {
    mbe_parms cur = with_model(last, model);
    mbe_set_frame_mark(&cur, mbe_frame_mark(model));
    cur.repeatCount = repeats;
    mbe_parms advanced = cur;
    const float seed = cur.noiseSeed;
    double want[160];
    memset(out, 0, 160 * sizeof(float));
    mbe_synthesize_subframes(out, &cur, last, plan, MBE_RENDER_VOICED_GAIN_DVSI, MBE_SYNTHESIS_CONTINUES, rendering);
    mbe_advance_subframes(&advanced, last, MBE_SYNTHESIS_CONTINUES, rendering);
    assert(same_bits(&advanced.noiseOverlap[TEST_EMITTED_SLOT], &cur.noiseOverlap[TEST_EMITTED_SLOT], 3));
    const double energy = reference_path_frame(last, &cur, seed, rendering, stream, plan, want);
    for (int n = 0; n < 160; ++n) {
        out[n] *= MBE_SPEECH_OUTPUT_GAIN;
        assert_path_sample(out[n], want[n], 0.0);
    }
    *last = cur;
    return energy;
}

/* late_frame_in() in D-STAR's rendering. */
static double
late_frame(mbe_parms* last, const mbe_parms* model, int repeats, struct reference_stream* stream, mbe_fft_plan* plan,
           float out[160]) {
    return late_frame_in(MBE_VOICED_SYNTHESIS_DVSI, last, model, repeats, stream, plan, out);
}

/* The energy of a - b over samples n0..n1 - 1. */
static double
late_difference(const float* a, const float* b, int n0, int n1) {
    double sum = 0.0;
    for (int n = n0; n < n1; ++n) {
        const double d = (double)a[n] - (double)b[n];
        sum += d * d;
    }
    return sum;
}

/* The energy of samples n0..n1 - 1. */
static double
late_energy(const float* x, int n0, int n1) {
    double sum = 0.0;
    for (int n = n0; n < n1; ++n) {
        sum += (double)x[n] * (double)x[n];
    }
    return sum;
}

/*
 * The pulse plays on past its interval in D-STAR's rendering (#231,
 * docs/dvsi-parity.md "D-STAR and P25: the pulsed state", clause 9), each frame
 * against the rule (late_frame()). After a b0 113 frame, whose mid-frame model
 * emits at its sample 104, a b0 34 frame plays that pulse on over its first
 * interval through its first model (the 113 frame's own, every channel pulsed)
 * under that model's falling crossfade: before sample 24, where nothing else
 * of the pulsed state sounds, it differs from the same frame after a stored
 * slot that reads "not emitted". The slot is read exactly: of a marked 1.0f,
 * an unmarked 1.0f, the floats on either side of 1 and a NaN, only the first
 * plays the pulse on. A marked 1.0f after a frame whose own model has no
 * pulsed band (b0 104, its mid-frame pattern alone pulsed) plays nothing on.
 * Where a frame's first model emits at sample 24 (after a b0 96 frame, whose
 * mid-frame model has no pulsed band), that pulse plays on past sample 80
 * through the mid-frame model (a b0 113 frame's, under its mid-frame
 * pattern), under its falling crossfade.
 */
static void
test_late_pulse_plays_on(void) {
    static const uint32_t slots[5] = {0x3F800000u, 0x3F800000u, 0x3F7FFFFFu, 0x3F800001u, 0x7FC00000u};
    mbe_fft_plan* plan = mbe_fft_plan_alloc();
    mbe_parms plain, p113, p96, p104, follower, last, before;
    struct reference_stream stream = {0, 0, 0}, at;
    float out[160], other[160];
    assert(plan != NULL);
    late_model(&plain, -1, 0, 1);
    late_model(&p113, LATE_CODE(113), 0, 2);
    late_model(&p96, LATE_CODE(96), 0, 3);
    late_model(&p104, LATE_CODE(104), 0, 5);
    late_model(&follower, -1, 0, 4);

    fresh_stream(&last);
    (void)late_frame(&last, &plain, 0, &stream, plan, out);
    (void)late_frame(&last, &p113, 0, &stream, plan, out);
    assert(stream.emitted);
    before = last;
    at = stream;
    for (int i = 0; i < 5; ++i) {
        last = before;
        stream = at;
        memcpy(&last.noiseOverlap[TEST_EMITTED_SLOT], &slots[i], sizeof(float));
        if (i == 1) {
            last.noiseOverlap[MBE_SUBFRAME_STATE_SLOT] = 0.0f;
        }
        stream.emitted = (i == 0);
        (void)late_frame(&last, &follower, 0, &stream, plan, (i == 0) ? out : other);
        if (i == 2) {
            /* Before sample 24 only the incoming pulse tells the two apart. */
            assert(late_difference(out, other, 0, 24) > 1.0e-3 * late_energy(out, 0, 80));
        }
    }

    stream = (struct reference_stream){0, 0, 0};
    fresh_stream(&last);
    (void)late_frame(&last, &plain, 0, &stream, plan, out);
    (void)late_frame(&last, &p104, 0, &stream, plan, out);
    assert(stream.emitted);
    (void)late_frame(&last, &follower, 0, &stream, plan, out);

    stream = (struct reference_stream){0, 0, 0};
    fresh_stream(&last);
    (void)late_frame(&last, &plain, 0, &stream, plan, out);
    (void)late_frame(&last, &p96, 0, &stream, plan, out);
    assert(!stream.emitted);
    before = last;
    {
        const double pulses_energy = late_frame(&last, &p113, 0, &stream, plan, out);
        assert(pulses_energy > 0.0);
        (void)pulses_energy;
    }
    /* The same frame after a b0 113 frame emits at 104 and plays nothing on
     * past 80 from a pulse at 24: what lies past 80 differs. */
    last = before;
    last.noiseOverlap[TEST_EMITTED_SLOT] = 1.0f;
    stream.emitted = 1;
    (void)late_frame(&last, &p113, 0, &stream, plan, other);
    assert(late_difference(out, other, 80, 104) > 1.0e-3 * late_energy(out, 80, 104));
    mbe_fft_plan_free(plan);
}

/*
 * The follower's mid-frame model in D-STAR's rendering (#231, clause 10), each
 * frame against the rule (late_frame()). A frame with no code of its own after
 * a frame whose own model has a pulsed band, no voiced band at mid-frame or in
 * its own model, and no mark that puts another model at mid-frame, gives its
 * mid-frame model the pair channels of the last frame's own pattern (channel
 * k where that pattern pulses k and k + 1, channel 7 never), and that model
 * emits at 104 where it has a pulsed band and the first model did not emit:
 * after b0 113 (the incoming pulse playing on too) it emits; after b0 96 the
 * first model emits at 24 and plays on through the pair channels past 80;
 * after b0 100 (one channel alone) the pair is empty, nothing is emitted at
 * mid-frame and the slot stores 0; after b0 102 (channels 1 to 7) channel 7
 * stays unpulsed. Only a follower at b0 34's or b0 120's pitch (bit for bit)
 * takes them: not one at b0 40's or one unit in the last place off b0 34's (the incoming
 * pulse still plays on, nothing is emitted at mid-frame). Not on a frame
 * marked MBE_FRAME_MARK_PREVIOUS_HELD (the incoming pulse still plays on) or
 * MBE_FRAME_MARK_TONE, nor on one with a code (b0 96), nor after a frame whose own pattern pulses channels 4 to 7
 * but whose own model has no harmonic there or within 250 Hz under them (b0
 * 69 at 8 harmonics, up to 1181 Hz): its mid-frame model then has harmonics
 * in the pair channels and plays them as noise. Where the pair channels hold
 * no band of the mid-frame model that can be pulsed (bands with no state),
 * nothing is emitted at mid-frame and the slot stores 0. Nor after b0 113
 * on a frame at b0 34's pitch with a voiced band in its own model and none
 * at mid-frame (one voiced below 500 Hz alone, one whose voicing starts
 * late), through the
 * voiced-capable independent rendering (run_waveform()). P25's rendering
 * takes no pair channels: after a read b0 177 frame, a caller's model at D-STAR
 * b0 34's exact pitch keeps its mid-frame model, and the slot stores 0.
 */
static void
test_late_pulse_follower(void) {
    mbe_fft_plan* plan = mbe_fft_plan_alloc();
    mbe_parms plain, follower, held, tone, p96, last, before;
    struct reference_stream stream, at;
    float out[160];
    static const int codes[4] = {113, 96, 100, 102};
    assert(plan != NULL);
    late_model(&plain, -1, 0, 11);
    late_model(&follower, -1, 0, 12);
    late_model(&p96, LATE_CODE(96), 0, 13);
    held = follower;
    mbe_set_frame_mark(&held, MBE_FRAME_MARK_PREVIOUS_HELD);
    tone = follower;
    mbe_set_frame_mark(&tone, MBE_FRAME_MARK_TONE);
    for (int c = 0; c < 4; ++c) {
        mbe_parms coded;
        late_model(&coded, LATE_CODE(codes[c]), 0, 14 + (size_t)c);
        stream = (struct reference_stream){0, 0, 0};
        fresh_stream(&last);
        (void)late_frame(&last, &plain, 0, &stream, plan, out);
        (void)late_frame(&last, &coded, 0, &stream, plan, out);
        before = last;
        at = stream;
        if (codes[c] == 100 || codes[c] == 102) {
            /* As after a frame whose mid-frame model emitted, so that the
             * first model does not emit and the mid-frame model may. */
            last.noiseOverlap[TEST_EMITTED_SLOT] = 1.0f;
            stream.emitted = 1;
        }
        {
            const double pulses_energy = late_frame(&last, &follower, 0, &stream, plan, out);
            assert(pulses_energy > 0.0);
        }
        /* b0 113 and 102: the mid-frame model emits; b0 96: the first model
         * did; b0 100: nothing at mid-frame, and the slot stores 0. */
        const float zero = 0.0f;
        assert(stream.emitted == (codes[c] == 113 || codes[c] == 102));
        assert(stream.emitted || same_bits(&last.noiseOverlap[TEST_EMITTED_SLOT], &zero, 1));
        if (codes[c] == 113) {
            const mbe_parms* vetoes[3] = {&held, &tone, &p96};
            for (int v = 0; v < 3; ++v) {
                last = before;
                stream = at;
                (void)late_frame(&last, vetoes[v], 0, &stream, plan, out);
            }
            /* A follower at b0 120's pitch takes the pair channels (its
             * mid-frame model emits); followers with no code of their own at
             * another pitch: b0 40's, and a float one unit in the last place
             * above b0 34's. No pair channels (the mid-frame model emits
             * nothing, the slot stores 0), the incoming pulse still playing on. */
            mbe_parms b120 = follower;
            b120.w0 = decoded_pitch(1, 120);
            b120.L = (int)floor(0.9254 * M_PI / (double)b120.w0);
            last = before;
            stream = at;
            {
                const double pulses_energy = late_frame(&last, &b120, 0, &stream, plan, out);
                assert(pulses_energy > 0.0 && stream.emitted);
            }
            mbe_parms other = follower, off = follower;
            other.w0 = decoded_pitch(1, 40);
            other.L = (int)floor(0.9254 * M_PI / (double)other.w0);
            off.w0 = nextafterf(follower.w0, 1.0f);
            const mbe_parms* pitches[2] = {&other, &off};
            for (int v = 0; v < 2; ++v) {
                last = before;
                stream = at;
                const double pulses_energy = late_frame(&last, pitches[v], 0, &stream, plan, out);
                assert(pulses_energy > 0.0 && !stream.emitted);
                (void)pulses_energy;
                assert(same_bits(&last.noiseOverlap[TEST_EMITTED_SLOT], &zero, 1));
            }
        }
    }
    /* b0 69 (code 5, channels 4 to 7) on 8 harmonics: no harmonic of its own
     * model reaches 1750 Hz, the follower's mid-frame model has some there. */
    mbe_parms low;
    late_model(&low, LATE_CODE(69), 8, 20);
    stream = (struct reference_stream){0, 0, 0};
    fresh_stream(&last);
    (void)late_frame(&last, &plain, 0, &stream, plan, out);
    (void)late_frame(&last, &low, 0, &stream, plan, out);
    {
        struct mbe_subframe_model own, mid;
        mbe_parms cur = with_model(&last, &follower);
        mbe_subframe_rendered_own_model(&last, MBE_VOICED_SYNTHESIS_DVSI, &own);
        mbe_subframe_mid_model(&last, &cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI, &mid);
        assert((double)own.L * (double)own.w0 * (4000.0 / M_PI) < 1750.0);
        assert((double)mid.L * (double)mid.w0 * (4000.0 / M_PI) >= 1800.0);
    }
    (void)late_frame(&last, &follower, 0, &stream, plan, out);
    assert(!stream.emitted);
    /* b0 66 (code 2: channels 6 and 7, the pair channel 6) on 40 harmonics,
     * harmonics 16 to 22 (2471 to 3397 Hz) with no state, after a stored
     * emission, then a b0 34 frame whose harmonics 10 to 14 (2503 to 3504 Hz)
     * have none: the pair channel holds no band of the mid-frame model that
     * can be pulsed, so it emits nothing and the slot stores 0. */
    mbe_parms gap, gap_follower;
    late_model(&gap, LATE_CODE(66), 40, 23);
    late_model(&gap_follower, -1, 14, 24);
    for (int l = 16; l <= 22; ++l) {
        gap.Vl[l] = 2;
    }
    for (int l = 10; l <= 14; ++l) {
        gap_follower.Vl[l] = 2;
    }
    stream = (struct reference_stream){0, 0, 0};
    fresh_stream(&last);
    (void)late_frame(&last, &plain, 0, &stream, plan, out);
    (void)late_frame(&last, &gap, 0, &stream, plan, out);
    last.noiseOverlap[TEST_EMITTED_SLOT] = 1.0f;
    stream.emitted = 1;
    {
        struct mbe_subframe_model own, mid;
        mbe_parms cur = with_model(&last, &gap_follower);
        int pulsable = 0;
        mbe_subframe_rendered_own_model(&last, MBE_VOICED_SYNTHESIS_DVSI, &own);
        mbe_subframe_mid_model(&last, &cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI, &mid);
        assert(!mid.any_voiced && (double)own.L * (double)own.w0 * (4000.0 / M_PI) > 3500.0);
        for (int l = 1; l <= mid.L; ++l) {
            const double hz = (double)l * (double)mid.w0 * (4000.0 / M_PI);
            pulsable |= mid.voiced[l] == 0 && hz >= 2750.0 && hz < 3500.0;
        }
        assert(!pulsable);
    }
    (void)late_frame(&last, &gap_follower, 0, &stream, plan, out);
    const float zero = 0.0f;
    assert(!stream.emitted && same_bits(&last.noiseOverlap[TEST_EMITTED_SLOT], &zero, 1));
    (void)zero;
    /* The voiced vetoes, through the independent rendering (run_waveform()):
     * after b0 113 a frame at b0 34's pitch voiced below 500 Hz alone (its
     * first harmonic: no two neighbouring voiced columns, so none at
     * mid-frame) and one at that pitch whose voicing starts late
     * (MBE_FRAME_MARK_LATE_ONSET): each has a voiced band in its own model and
     * none at mid-frame, and its mid-frame model takes no pair channels. */
    struct wave_frame frames[6];
    frames[0] = (struct wave_frame){125.0, 30, 0, 8.0f, MBE_FRAME_MARK_NONE, 0, -3};
    frames[1] = code_frame(MBE_VOICED_SYNTHESIS_DVSI, LATE_CODE(113), 0);
    frames[2] = (struct wave_frame){125.0, 14, 1, 16.0f, MBE_FRAME_MARK_NONE, 0, -3};
    frames[3] = frames[1];
    frames[4] = (struct wave_frame){125.0, 14, 8, 16.0f, MBE_FRAME_MARK_LATE_ONSET, 0, -3};
    frames[5] = frames[0];
    const struct waveform_levels levels = run_waveform(MBE_VOICED_SYNTHESIS_DVSI, MID_PITCH_INEXACT, frames, 6);
    assert(levels.pulsed_rms > 1.0);
    (void)levels;
    /* P25's rendering keeps none of it: after a P25 b0 177 frame (code 49, both
     * patterns pulsed, its code read) a caller's model with no voiced band at
     * D-STAR b0 34's exact pitch (no P25 code) takes no pair channels and
     * nothing plays on; the slot stores 0. */
    {
        mbe_parms p25_plain, p177, p25_follower;
        pulsed_model(&p25_plain, MBE_VOICED_SYNTHESIS_DVSI_IMBE, 0, 8.0f);
        p25_plain.w0 = p25_default_pitch();
        p25_plain.L = (int)floor(0.9254 * M_PI / (double)p25_plain.w0);
        shape_model(&p25_plain, 70);
        pulsed_model(&p177, MBE_VOICED_SYNTHESIS_DVSI_IMBE, 177 - 128, 8.0f);
        shape_model(&p177, 71);
        late_model(&p25_follower, -1, 0, 72);
        stream = (struct reference_stream){0, 0, 0};
        fresh_stream(&last);
        (void)late_frame_in(MBE_VOICED_SYNTHESIS_DVSI_IMBE, &last, &p25_plain, 0, &stream, plan, out);
        (void)late_frame_in(MBE_VOICED_SYNTHESIS_DVSI_IMBE, &last, &p177, 0, &stream, plan, out);
        assert(stream.read && stream.emitted);
        (void)late_frame_in(MBE_VOICED_SYNTHESIS_DVSI_IMBE, &last, &p25_follower, 0, &stream, plan, out);
        assert(!stream.emitted && same_bits(&last.noiseOverlap[TEST_EMITTED_SLOT], &zero, 1));
    }
    mbe_fft_plan_free(plan);
}

/*
 * Repeats of a pulsed frame in D-STAR's rendering (#231, clause 11), each frame
 * against the rule (late_frame()): a frame rendered with a repeat count of 1
 * to 3 whose code is not one whose own pattern alone pulses gives its
 * mid-frame model the code's own pattern, every model with a pulsed band
 * emits, and each emitted pulse plays through the next model alone, rising;
 * the pulses that play on do so as anywhere (through the model at the point
 * they cross, falling). A repeat count of -1, 0, 4 or INT_MAX is no repeat and
 * plays as 0 does, bit for bit; 1 and 3 alike. Cases, the repeated model
 * differing from the one before: b0 117 (own pattern every channel, mid-frame
 * pattern three), b0 112 (every channel in both), b0 104 (mid-frame pattern
 * alone: the repeat plays no pulse), b0 96 (own pattern alone: as without the
 * rule), b0 117 marked MBE_FRAME_MARK_PREVIOUS_HELD (its mid-frame model takes
 * no pattern), and a b0 34 repeat after a b0 113 frame (the follower's pair
 * channels, then the repeat's emissions). Two repeats of b0 117 on three
 * distinct models: in each interval the fresh pulse through the next model,
 * rising, and the earlier one through the model at the interval's start,
 * falling.
 */
static void
test_late_pulse_repeats(void) {
    static const int counts[6] = {0, 1, -1, 3, 4, INT_MAX};
    static const int codes[5] = {117, 112, 104, 96, 117};
    mbe_fft_plan* plan = mbe_fft_plan_alloc();
    mbe_parms plain, last, before;
    struct reference_stream stream, at;
    float out[160], none[160], once[160];
    assert(plan != NULL);
    late_model(&plain, -1, 0, 21);
    for (int c = 0; c < 5; ++c) {
        mbe_parms coded, again;
        late_model(&coded, LATE_CODE(codes[c]), 0, 22 + (size_t)c);
        late_model(&again, LATE_CODE(codes[c]), 0, 32 + (size_t)c);
        if (c == 4) {
            mbe_set_frame_mark(&again, MBE_FRAME_MARK_PREVIOUS_HELD);
        }
        stream = (struct reference_stream){0, 0, 0};
        fresh_stream(&last);
        (void)late_frame(&last, &plain, 0, &stream, plan, out);
        (void)late_frame(&last, &coded, 0, &stream, plan, out);
        before = last;
        at = stream;
        for (int r = 0; r < 6; ++r) {
            last = before;
            stream = at;
            (void)late_frame(&last, &again, counts[r], &stream, plan, out);
            if (counts[r] == 0) {
                memcpy(none, out, sizeof(none));
            } else if (counts[r] == 1) {
                memcpy(once, out, sizeof(once));
            }
            const int repeat = counts[r] >= 1 && counts[r] <= 3;
            assert(same_bits(out, repeat ? once : none, 160));
        }
        /* A repeat plays apart from the same frame unrepeated but for a code
         * whose own pattern alone pulses, and under the held mark, where the
         * mid-frame model has no pulsed band for the first model's pulse to
         * rise into. */
        assert(same_bits(once, none, 160) == (codes[c] == 96 || c == 4));
    }
    /* A b0 34 repeat after b0 113. */
    {
        mbe_parms p113, follower;
        late_model(&p113, LATE_CODE(113), 0, 40);
        late_model(&follower, -1, 0, 41);
        stream = (struct reference_stream){0, 0, 0};
        fresh_stream(&last);
        (void)late_frame(&last, &plain, 0, &stream, plan, out);
        (void)late_frame(&last, &p113, 0, &stream, plan, out);
        {
            const double pulses_energy = late_frame(&last, &follower, 1, &stream, plan, out);
            assert(pulses_energy > 0.0);
        }
        assert(stream.emitted);
    }
    /* Two repeats of b0 117 on distinct models. */
    {
        mbe_parms a, b, c2;
        late_model(&a, LATE_CODE(117), 0, 50);
        late_model(&b, LATE_CODE(117), 0, 51);
        late_model(&c2, LATE_CODE(117), 0, 52);
        stream = (struct reference_stream){0, 0, 0};
        fresh_stream(&last);
        (void)late_frame(&last, &plain, 0, &stream, plan, out);
        (void)late_frame(&last, &a, 0, &stream, plan, out);
        {
            const double pulses_energy = late_frame(&last, &b, 1, &stream, plan, out);
            assert(pulses_energy > 0.0);
        }
        {
            const double pulses_energy = late_frame(&last, &c2, 2, &stream, plan, out);
            assert(pulses_energy > 0.0);
            (void)pulses_energy;
        }
    }
    mbe_fft_plan_free(plan);
}

/* One D-STAR frame as received (`fr`) through the hard-decision frame entry
 * point, mbe_processAmbe3600x2400Framef(), on the stream `s`; the result and
 * the parameter bits it recovered are returned. */
static void
dstar_frame_step(const char fr[4][24], mbe_parms s[3], struct path_step* step, mbe_process_result* r, char d[49]) {
    step->before = s[2];
    step->history = s[1];
    step->seed = s[0].noiseSeed;
    const int status = mbe_processAmbe3600x2400Framef(step->out, r, fr, d, &s[0], &s[1], &s[2]);
    assert(status >= 0);
    (void)status;
    step->after = s[2];
}

/* Parameter bits as received with three corrected errors in C0 and three in
 * C1 (`f` places them): six corrections a frame, which the hard decoder
 * reports, and enough to raise the error level to the mute from the 189th
 * frame on. */
static void
dstar_noisy_frame(const char bits[49], int f, char fr[4][24]) {
    const int encoded = mbe_encodeAmbe3600x2400Frame(bits, fr);
    assert(encoded == 0);
    (void)encoded;
    for (int i = 0; i < 3; ++i) {
        fr[0][((5 * i) + f) % 24] ^= 1;
        fr[1][((7 * i) + f) % 23] ^= 1;
    }
}

/*
 * A b0 117 frame then five lost frames (b0 125) through D-STAR's data path
 * (#231): the three repeats play the repeat rule (two pulses each, clause 11)
 * against the rule frame by frame; the repeat limit's 4th frame fades the 3rd
 * repeat out under the mute noise, its first samples carrying the 3rd repeat's
 * mid-frame pulse playing on through that repeat's own model (clause 9): the
 * frame, less the noise the thread's generator gives on the same seed (the
 * control, mbe_setThreadRngSeed() before each), is the rule's within the
 * path's tolerance, its last 80 samples the control alone; the 5th is the
 * control. The same stream as received, through the hard-decision frame entry
 * point, every frame with three corrected errors in C0 and three in C1, which
 * raise the error level to the mute, the 117 frame at gain index 0 so that the
 * error level's adaptive smoothing voices none of its bands: the 117 frame and
 * its repeats stay pulsed (no voiced band; the 3rd repeat's mid-frame model
 * emitted, its slot exactly 1.0f), every muted frame plays the reseeded
 * control alone, and the 4th advances the state as the fade synthesizes it
 * (the noise seed and the pulse state the same, by bits, as the 3rd repeat's
 * state advanced independently to its silent copy, mbe_advance_subframes()).
 */
static void
test_late_pulse_lost_frames(void) {
    mbe_fft_plan* plan = mbe_fft_plan_alloc();
    const float mute = MBE_AMBE_MUTE_NOISE_AMPLITUDE * MBE_SPEECH_OUTPUT_GAIN;
    assert(plan != NULL);
    for (int muted = 0; muted < 2; ++muted) {
        uint32_t rng = 0xA117u;
        mbe_parms s[3];
        struct path_step step;
        struct reference_stream stream = {0, 0, 0};
        mbe_process_result result;
        char bits[88];
        float control[160];
        double want[160];
        path_stream(PATH_DSTAR, &rng, s);
        if (muted) {
            /* Six corrections a frame mute from the 189th frame on: the 117
             * frame comes after 200 of them. */
            enum { LEAD = 200 };

            char fr[4][24], d[49];
            for (int f = 0; f < LEAD + 6; ++f) {
                if (f < LEAD) {
                    dstar_unvoiced_bits(bits, 34, &rng);
                } else if (f == LEAD) {
                    /* At gain index 0, so that the error level's adaptive
                     * smoothing leaves the model with no voiced band: the
                     * repeats are of a pulsed model. */
                    static const int gain_bits[6] = {6, 7, 8, 9, 42, 43};
                    dstar_unvoiced_bits(bits, 117, &rng);
                    for (int i = 0; i < 6; ++i) {
                        bits[gain_bits[i]] = 0;
                    }
                } else {
                    dstar_special_bits(bits, 125, 0);
                }
                dstar_noisy_frame(bits, f, fr);
                mbe_setThreadRngSeed(0x5EED0000u + (uint32_t)f);
                dstar_frame_step((const char (*)[24])fr, s, &step, &result, d);
                assert(result.c0_errors == 3 && result.protected_errors == 3);
                assert(f < LEAD || (result.flags & MBE_PROCESS_FLAG_MUTE) != 0u);
                if (f >= LEAD && f <= LEAD + 3) {
                    /* The 117 frame and its three repeats: no voiced band as
                     * synthesized, and the 3rd repeat's mid-frame model emitted
                     * (its slot exactly 1.0f). */
                    const uint32_t one = TEST_ONE_BITS;
                    uint32_t slot;
                    memcpy(&slot, &s[2].noiseOverlap[TEST_EMITTED_SLOT], sizeof(slot));
                    assert(!reference_voiced(&s[2]) && reference_code(&s[2], MBE_VOICED_SYNTHESIS_DVSI) == 53);
                    assert(f != LEAD + 3 || slot == one);
                }
                if (f == LEAD + 4) {
                    /* The 4th lost frame: the repeat limit's fade, silent, the
                     * state advanced as the 3rd repeat's state advanced
                     * independently to its silent copy. */
                    mbe_parms advanced = step.before;
                    memset(advanced.Ml, 0, sizeof(advanced.Ml));
                    advanced.repeatCount = 0;
                    mbe_advance_subframes(&advanced, &step.before, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI);
                    assert(same_bits(&s[2].noiseSeed, &advanced.noiseSeed, 1));
                    assert(same_bits(s[2].noiseOverlap, advanced.noiseOverlap, MBE_PULSED_COUNT_SLOT + 1));
                }
                if (f >= LEAD) {
                    /* Muted: the noise the reseeded generator gives, alone. */
                    mbe_setThreadRngSeed(0x5EED0000u + (uint32_t)f);
                    mbe_synthesizeUniformNoisef(control, mute);
                    for (int n = 0; n < 160; ++n) {
                        assert_path_sample(step.out[n], (double)control[n], 0.0);
                    }
                }
            }
            assert((result.flags & MBE_PROCESS_FLAG_MUTE) != 0u);
            continue;
        }
        path_unvoiced_frame(PATH_DSTAR, -1, &rng, s, &step);
        (void)check_unvoiced_path_frame(&step, MBE_VOICED_SYNTHESIS_DVSI, &stream, plan, 0.0);
        path_unvoiced_b0(PATH_DSTAR, 117, &rng, s, &step, NULL);
        (void)check_unvoiced_path_frame(&step, MBE_VOICED_SYNTHESIS_DVSI, &stream, plan, 0.0);
        for (int lost = 1; lost <= 5; ++lost) {
            dstar_special_bits(bits, 125, 0);
            mbe_setThreadRngSeed(0x5EED0000u + (uint32_t)lost);
            path_frame(PATH_DSTAR, bits, s, &step);
            mbe_setThreadRngSeed(0x5EED0000u + (uint32_t)lost);
            mbe_synthesizeUniformNoisef(control, mute);
            if (lost <= 3) {
                assert(step.after.repeatCount == lost);
                {
                    const double pulses_energy =
                        check_unvoiced_path_frame(&step, MBE_VOICED_SYNTHESIS_DVSI, &stream, plan, 0.0);
                    assert(pulses_energy > 0.0);
                    (void)pulses_energy;
                }
                assert(stream.emitted);
            } else if (lost == 4) {
                const double energy = reference_path_frame(&step.before, &step.after, step.seed,
                                                           MBE_VOICED_SYNTHESIS_DVSI, &stream, plan, want);
                assert(energy > 0.0);
                (void)energy;
                for (int n = 0; n < 160; ++n) {
                    assert_path_sample(step.out[n] - control[n], want[n], 0.0);
                    assert(n < 80 || fabs(want[n]) <= 0.0);
                }
            } else {
                for (int n = 0; n < 160; ++n) {
                    assert_path_sample(step.out[n], (double)control[n], 0.0);
                }
            }
        }
    }
    mbe_fft_plan_free(plan);
}

/*
 * A frame whose C0 word is uncorrectable after a b0 117 frame (#231), as
 * received: a b0 34 voice frame with four of its C0 bits flipped (bits 0 to 3,
 * which the decoder detects and cannot correct; the payload it recovers is a
 * voice frame, its b0 the frame's own), through the hard-decision frame entry
 * point. It plays as a lost
 * frame, the repeat of the 117 frame's model (clause 11, against the rule),
 * and commits nothing of its own (#253): its samples and the three states it
 * leaves are those of a b0 125 lost frame with the same counts from the same
 * states, with no history held (the releases from 2.6.3 to 2.6.15 held the
 * recovered frame's decode); the b0 34 voice frame after it plays against the
 * rule from that repeat.
 */
static void
test_late_pulse_uncorrectable_c0(void) {
    mbe_fft_plan* plan = mbe_fft_plan_alloc();
    uint32_t rng = 0xC0C0u;
    mbe_parms s[3];
    struct path_step step;
    struct reference_stream stream = {0, 0, 0};
    mbe_process_result result;
    char bits[49], fr[4][24], d[49];
    assert(plan != NULL);
    path_stream(PATH_DSTAR, &rng, s);
    path_unvoiced_frame(PATH_DSTAR, -1, &rng, s, &step);
    (void)check_unvoiced_path_frame(&step, MBE_VOICED_SYNTHESIS_DVSI, &stream, plan, 0.0);
    path_unvoiced_b0(PATH_DSTAR, 117, &rng, s, &step, NULL);
    (void)check_unvoiced_path_frame(&step, MBE_VOICED_SYNTHESIS_DVSI, &stream, plan, 0.0);
    dstar_unvoiced_bits(bits, 34, &rng);
    const int encoded = mbe_encodeAmbe3600x2400Frame(bits, fr);
    assert(encoded == 0);
    (void)encoded;
    for (int i = 0; i < 4; ++i) {
        fr[0][i] ^= 1;
    }
    mbe_parms lost[3];
    memcpy(lost, s, sizeof(lost));
    dstar_frame_step((const char (*)[24])fr, s, &step, &result, d);
    assert((result.flags & MBE_PROCESS_FLAG_C0_UNCORRECTABLE) != 0u && (result.flags & MBE_PROCESS_FLAG_REPEAT) != 0u);
    /* The recovered payload is a voice frame at b0 34 (its b0 bits are the frame's own). */
    unsigned recovered_b0 = (unsigned char)d[48];
    for (int i = 0; i < 6; ++i) {
        recovered_b0 |= (unsigned)(unsigned char)d[i] << (6 - i);
    }
    assert(result.c0_errors == 4 && recovered_b0 == 34u);
    assert(step.after.repeatCount == 1);
    const float pitch117 = decoded_pitch(1, 117);
    assert(!mbe_ambe2400_history_held(&s[1]) && !mbe_ambe2400_history_held(&step.history));
    assert(same_bits(&step.after.w0, &pitch117, 1));
    (void)pitch117;
    /* What it leaves is a b0 125 lost frame's, with the same counts, from the
     * same states: nothing of the recovered frame's decode. */
    {
        mbe_process_result lost_result;
        float lost_out[160];
        char b125[49];
        dstar_special_bits(b125, 125, 0);
        mbe_initProcessResult(&lost_result);
        lost_result.flags = MBE_PROCESS_FLAG_C0_VALID;
        lost_result.c0_errors = result.c0_errors;
        lost_result.protected_errors = result.protected_errors;
        lost_result.total_errors = result.total_errors;
        const int status = mbe_processAmbe2400Dataf(lost_out, &lost_result, b125, &lost[0], &lost[1], &lost[2]);
        assert(status >= 0);
        (void)status;
        assert(same_bits(lost_out, step.out, 160));
        for (int i = 0; i < 3; ++i) {
            assert(same_stream_state(&lost[i], &s[i]));
        }
    }
    {
        const double pulses_energy = check_unvoiced_path_frame(&step, MBE_VOICED_SYNTHESIS_DVSI, &stream, plan, 0.0);
        assert(pulses_energy > 0.0);
    }
    path_unvoiced_frame(PATH_DSTAR, -1, &rng, s, &step);
    {
        const double pulses_energy = check_unvoiced_path_frame(&step, MBE_VOICED_SYNTHESIS_DVSI, &stream, plan, 0.0);
        assert(pulses_energy > 0.0);
        (void)pulses_energy;
    }
    mbe_fft_plan_free(plan);
}

/*
 * The staged decode carries the rules as the one-call paths do (#231): a
 * stream of b0 34, 117, a b0 34 voice payload whose C0 word arrives with four
 * flipped bits (a repeat only by the decoder's result, which says it is
 * uncorrectable before the handoff), 34, 117, two lost frames (b0 125) and 34,
 * its frames built as received (mbe_encodeAmbe3600x2400Frame()), decoded by
 * mbe_decodeAmbe3600x2400Frame() and by mbe_decodeAmbe3600x2400SoftFrame()
 * (every bit at full reliability; the soft decoder trusts the damaged frame,
 * four changed cells of C0 alone, 2 * 4 + 0 not above 8, and it plays as the
 * voice frame recovered), the bits and the populated result handed
 * to mbe_processAmbe2400Dataf() and to mbe_processAmbe2400Data(): each staged
 * float frame equals the one-call path's (mbe_processAmbe3600x2400Framef(),
 * ...SoftFramef()) bit for bit, with the same returned flags and the same
 * three states after it, the int16
 * path gives the float path's samples rounded to nearest, and each frame plays
 * as the rule says (reference_path_frame()).
 */
static void
test_late_pulse_staged_decode(void) {
    /* -34: a b0 34 voice payload whose C0 word arrives with four flipped bits
     * (uncorrectable: a repeat, as the decoder's result says). */
    static const int b0s[8] = {34, 117, -34, 34, 117, 125, 125, 34};
    mbe_fft_plan* plan = mbe_fft_plan_alloc();
    assert(plan != NULL);
    for (int soft = 0; soft < 2; ++soft) {
        uint32_t rng = 0x57A6Eu;
        mbe_parms one[3], staged[3], shorts[3];
        struct reference_stream stream = {0, 0, 0};
        path_stream(PATH_DSTAR, &rng, one);
        memcpy(staged, one, sizeof(staged));
        memcpy(shorts, one, sizeof(shorts));
        for (int f = 0; f < 8; ++f) {
            char d[49], fr[4][24], d_one[49], d_staged[49];
            mbe_soft_bit soft_fr[4][24];
            mbe_process_result r_one, r_staged, r_short;
            float out_one[160], out_staged[160];
            short pcm[160], rounded[160];
            if (b0s[f] == 125) {
                dstar_special_bits(d, 125, 0);
            } else {
                dstar_unvoiced_bits(d, (b0s[f] < 0) ? -b0s[f] : b0s[f], &rng);
            }
            const int encoded = mbe_encodeAmbe3600x2400Frame(d, fr);
            assert(encoded == 0);
            (void)encoded;
            for (int i = 0; i < 4 && b0s[f] < 0; ++i) {
                fr[0][i] ^= 1;
            }
            for (int i = 0; i < 4; ++i) {
                for (int j = 0; j < 24; ++j) {
                    soft_fr[i][j].bit = (uint8_t)fr[i][j];
                    soft_fr[i][j].reliability = 255;
                }
            }
            struct path_step step;
            step.before = staged[2];
            step.seed = staged[0].noiseSeed;
            int status_one, status_decode;
            if (soft) {
                status_one = mbe_processAmbe3600x2400SoftFramef(out_one, &r_one, (const mbe_soft_bit(*)[24])soft_fr,
                                                                d_one, &one[0], &one[1], &one[2]);
                status_decode =
                    mbe_decodeAmbe3600x2400SoftFrame((const mbe_soft_bit(*)[24])soft_fr, d_staged, &r_staged);
            } else {
                status_one = mbe_processAmbe3600x2400Framef(out_one, &r_one, (const char (*)[24])fr, d_one, &one[0],
                                                            &one[1], &one[2]);
                status_decode = mbe_decodeAmbe3600x2400Frame((const char (*)[24])fr, d_staged, &r_staged);
            }
            assert(status_one >= 0 && status_decode >= 0);
            (void)status_one;
            (void)status_decode;
            /* The staged result carries what the decoder found: the hard
             * decoder's C0 loss that makes the frame a repeat, which the bits
             * alone do not say. The soft decoder sets neither that flag nor
             * its own verdict's: the frame's four full-confidence changes in
             * C0 are trusted. */
            const int lost = b0s[f] < 0 && !soft;
            assert(((r_staged.flags & MBE_PROCESS_FLAG_C0_UNCORRECTABLE) != 0u) == lost);
            assert((r_staged.flags & MBE_PROCESS_FLAG_SOFT_REJECTED) == 0u);
            assert(b0s[f] >= 0 || r_staged.c0_errors == 4);
            r_short = r_staged;
            const int status_f =
                mbe_processAmbe2400Dataf(out_staged, &r_staged, d_staged, &staged[0], &staged[1], &staged[2]);
            const int status_s = mbe_processAmbe2400Data(pcm, &r_short, d_staged, &shorts[0], &shorts[1], &shorts[2]);
            assert(status_f >= 0 && status_s >= 0);
            (void)status_f;
            (void)status_s;
            assert(same_bits(out_one, out_staged, 160));
            assert(r_staged.flags == r_one.flags && r_short.flags == r_one.flags);
            assert(((r_one.flags & MBE_PROCESS_FLAG_REPEAT) != 0u) == (lost || b0s[f] == 125));
            for (int i = 0; i < 3; ++i) {
                assert(same_stream_state(&one[i], &staged[i]) && same_stream_state(&staged[i], &shorts[i]));
            }
            mbe_floattoshort_nearest(out_staged, rounded);
            assert(memcmp(pcm, rounded, sizeof(pcm)) == 0);
            memcpy(step.out, out_staged, sizeof(step.out));
            step.after = staged[2];
            (void)check_unvoiced_path_frame(&step, MBE_VOICED_SYNTHESIS_DVSI, &stream, plan, 0.0);
        }
    }
    mbe_fft_plan_free(plan);
}

/*
 * The rules around tones and b0 124 frames (#231), each frame checked with the
 * frame after it and the slot stored: into a DTMF tone (index 130) after a b0
 * 117 frame, the tone's first frame crossfading the repeat of the 117 frame
 * out (clauses 9 and 10 as for any frame), the tone going on a second frame
 * (the tone alone from its phases, the last synthesized frame and its slot
 * untouched), the b0 34 voice frame after it crossfading in under the tone's
 * tail and the next b0 34 frame wholly; a single tone (index 32) after a b0
 * 117 frame, its first frame crossfading the repeat out, a lost frame after it
 * (the tone's tail fading out over the repeat of the silenced last frame,
 * which plays nothing, and the slot that repeat stores) and the b0 34 frames
 * after that; a b0 124 frame after a
 * b0 113 frame with three distinct states, synthesized with the 113 frame's
 * model held to mid-frame for that call (the follower's rule off, the
 * incoming pulse playing on), and the same frame with one state as cur_mp and
 * prev_mp_enhanced, where nothing is held and the frame synthesizes against
 * its own model (no code before it: nothing plays on, no pair, the slot
 * stores 0); and a frame
 * the subframe synthesis starts from silence after a b0 113 frame (nothing of
 * the last frame plays on, whatever its slot holds).
 */
static void
test_late_pulse_tones_and_holds(void) {
    mbe_fft_plan* plan = mbe_fft_plan_alloc();
    float tone[160];
    char bits[88];
    assert(plan != NULL);
    for (int single = 0; single < 2; ++single) {
        uint32_t rng = 0x70E5u + (uint32_t)single;
        mbe_parms s[3];
        struct path_step step;
        struct reference_stream stream = {0, 0, 0};
        path_stream(PATH_DSTAR, &rng, s);
        path_unvoiced_frame(PATH_DSTAR, -1, &rng, s, &step);
        (void)check_unvoiced_path_frame(&step, MBE_VOICED_SYNTHESIS_DVSI, &stream, plan, 0.0);
        path_unvoiced_b0(PATH_DSTAR, 117, &rng, s, &step, NULL);
        (void)check_unvoiced_path_frame(&step, MBE_VOICED_SYNTHESIS_DVSI, &stream, plan, 0.0);
        if (!single) {
            dstar_special_bits(bits, 126, 130);
            path_frame(PATH_DSTAR, bits, s, &step);
            dstar_tone_samples(tone, NULL);
            (void)check_path_crossfade(&step, &stream, plan, tone, 1);
            /* The tone goes on from its phases: the tone alone, the last
             * synthesized frame and its slot as the first tone frame left them. */
            path_frame(PATH_DSTAR, bits, s, &step);
            dstar_tone_samples(tone, &step.history);
            for (int n = 0; n < 160; ++n) {
                assert_path_sample(step.out[n], (double)tone[n], 0.0);
            }
            assert(same_bits(step.after.noiseOverlap, step.before.noiseOverlap, 96));
            assert(stored_as(&step.after, &stream, MBE_VOICED_SYNTHESIS_DVSI));
            path_unvoiced_frame(PATH_DSTAR, -1, &rng, s, &step);
            dstar_tone_samples(tone, &step.history);
            {
                const double pulses_energy = check_path_crossfade(&step, &stream, plan, tone, 0);
                assert(pulses_energy > 0.0);
            }
        } else {
            /* A single tone: its first frame crossfades the repeat out; the
             * lost frame after it plays the tone's tail fading out over a
             * silent repeat (the rule's frame, silent, under the tail). */
            dstar_special_bits(bits, 126, 32);
            path_frame(PATH_DSTAR, bits, s, &step);
            dstar_tone_samples_of(tone, NULL, 32);
            (void)check_path_crossfade(&step, &stream, plan, tone, 1);
            dstar_special_bits(bits, 125, 0);
            path_frame(PATH_DSTAR, bits, s, &step);
            dstar_tone_samples_of(tone, &step.history, 32);
            {
                /* The decoder silences the last synthesized frame it repeats
                 * (amplitudes and unvoiced overlap) before the repeat. */
                struct path_step silenced = step;
                memset(silenced.before.Ml, 0, sizeof(silenced.before.Ml));
                memset(silenced.before.previousUw, 0, sizeof(silenced.before.previousUw));
                const double pulses_energy = check_path_crossfade(&silenced, &stream, plan, tone, 0);
                assert(pulses_energy <= 0.0);
            }
            path_unvoiced_frame(PATH_DSTAR, -1, &rng, s, &step);
            (void)check_unvoiced_path_frame(&step, MBE_VOICED_SYNTHESIS_DVSI, &stream, plan, 0.0);
        }
        path_unvoiced_frame(PATH_DSTAR, -1, &rng, s, &step);
        (void)check_unvoiced_path_frame(&step, MBE_VOICED_SYNTHESIS_DVSI, &stream, plan, 0.0);
    }
    for (int aliased = 0; aliased < 2; ++aliased) {
        uint32_t rng = 0x124u;
        mbe_parms s[3];
        struct path_step step;
        struct reference_stream stream = {0, 0, 0};
        double want[160];
        path_stream(PATH_DSTAR, &rng, s);
        path_unvoiced_frame(PATH_DSTAR, -1, &rng, s, &step);
        (void)check_unvoiced_path_frame(&step, MBE_VOICED_SYNTHESIS_DVSI, &stream, plan, 0.0);
        path_unvoiced_b0(PATH_DSTAR, 113, &rng, s, &step, NULL);
        (void)check_unvoiced_path_frame(&step, MBE_VOICED_SYNTHESIS_DVSI, &stream, plan, 0.0);
        dstar_special_bits(bits, 124, 0);
        step.before = s[2];
        step.history = s[1];
        step.seed = aliased ? s[2].noiseSeed : s[0].noiseSeed;
        const int status = aliased ? mbe_processAmbe2400Dataf(step.out, NULL, bits, &s[2], &s[1], &s[2])
                                   : mbe_processAmbe2400Dataf(step.out, NULL, bits, &s[0], &s[1], &s[2]);
        assert(status >= 0);
        (void)status;
        step.after = s[2];
        mbe_parms rendered = step.after, from = step.before;
        if (!aliased) {
            mbe_set_frame_mark(&rendered, MBE_FRAME_MARK_PREVIOUS_HELD);
        } else {
            /* One state: the frame synthesizes against itself, its decoded
             * model over the state the 113 frame left (slot, tracker,
             * overlap): no code before it, nothing plays on or pairs. */
            from = step.after;
            memcpy(from.noiseOverlap, step.before.noiseOverlap, sizeof(from.noiseOverlap));
            memcpy(from.previousUw, step.before.previousUw, sizeof(from.previousUw));
        }
        const double pulses_energy =
            reference_path_frame(&from, &rendered, step.seed, MBE_VOICED_SYNTHESIS_DVSI, &stream, plan, want);
        assert((pulses_energy > 0.0) == !aliased);
        (void)pulses_energy;
        for (int n = 0; n < 160; ++n) {
            assert_path_sample(step.out[n], want[n], 0.0);
        }
        if (aliased) {
            s[0] = s[2];
        }
        path_unvoiced_frame(PATH_DSTAR, -1, &rng, s, &step);
        (void)check_unvoiced_path_frame(&step, MBE_VOICED_SYNTHESIS_DVSI, &stream, plan, 0.0);
    }
    /* From silence. */
    {
        mbe_parms plain, p113, follower, last, cleared;
        struct reference_stream stream = {0, 0, 0};
        float out[160], other[160];
        late_model(&plain, -1, 0, 61);
        late_model(&p113, LATE_CODE(113), 0, 62);
        late_model(&follower, -1, 0, 63);
        fresh_stream(&last);
        (void)late_frame(&last, &plain, 0, &stream, plan, out);
        (void)late_frame(&last, &p113, 0, &stream, plan, out);
        cleared = last;
        cleared.noiseOverlap[TEST_EMITTED_SLOT] = 0.0f;
        mbe_parms a = with_model(&last, &follower), b = with_model(&cleared, &follower);
        memset(out, 0, sizeof(out));
        memset(other, 0, sizeof(other));
        mbe_synthesize_subframes(out, &a, &last, plan, MBE_RENDER_VOICED_GAIN_DVSI, MBE_SYNTHESIS_FROM_SILENCE,
                                 MBE_VOICED_SYNTHESIS_DVSI);
        mbe_synthesize_subframes(other, &b, &cleared, plan, MBE_RENDER_VOICED_GAIN_DVSI, MBE_SYNTHESIS_FROM_SILENCE,
                                 MBE_VOICED_SYNTHESIS_DVSI);
        const float zero = 0.0f;
        assert(same_bits(out, other, 160) && frame_sounds(out));
        assert(same_bits(&a.noiseOverlap[TEST_EMITTED_SLOT], &zero, 1));
        (void)zero;
    }
    mbe_fft_plan_free(plan);
}

/* Frame marks a caller's state can hold: every mark (0..7), 80 (a P25 frame
 * voiced only below 505 Hz, as P25's decoder once marked it), and values
 * that are no mark (1.5, -1, a large one, not-a-number). */
static const uint32_t k_mark_values[] = {0x00000000u, 0x3F800000u, 0x40000000u, 0x40400000u, 0x40800000u,
                                         0x40A00000u, 0x40C00000u, 0x40E00000u, 0x42A00000u, 0x3FC00000u,
                                         0xBF800000u, 0x447A0000u, 0x7FC00000u};

/*
 * ProVoice has no pulsed state, whatever its states hold: a ProVoice frame
 * after a caller's model at a P25 reserved pitch with no voiced band (code 32,
 * whose own pattern pulses every channel), with each value of k_slot_values
 * in each of the three slots of the pulsed state (the others as a P25 frame
 * of that code leaves them: emitted 0, read 1.0, a counter of 1) and with
 * each mark of k_mark_values, plays as the rule without the pulsed state says
 * (noise in every unvoiced band, no pulse, the geometric mean at mid-frame),
 * and stores 0 in the three slots.
 */
static void
test_provoice_has_no_pulsed_state(void) {
    static const int slots[3] = {TEST_EMITTED_SLOT, TEST_READ_SLOT, TEST_COUNT_SLOT};
    const size_t values = sizeof(k_slot_values) / sizeof(k_slot_values[0]);
    const size_t marks = sizeof(k_mark_values) / sizeof(k_mark_values[0]);
    mbe_fft_plan* plan = mbe_fft_plan_alloc();
    assert(plan != NULL);
    for (size_t i = 0; i < 3 * values + marks; ++i) {
        uint32_t rng = 0xBEEFu + (uint32_t)i;
        mbe_parms s[3];
        struct path_step step;
        struct reference_stream stream = {0, 0, 0};
        mbe_initMbeParms(&s[0], &s[1], &s[2]);
        path_unvoiced_frame(PATH_PROVOICE, 32, &rng, s, &step);
        s[2].w0 = reserved_pitch(MBE_VOICED_SYNTHESIS_DVSI_IMBE, 32);
        s[2].noiseOverlap[TEST_EMITTED_SLOT] = 0.0f;
        s[2].noiseOverlap[TEST_READ_SLOT] = 1.0f;
        s[2].noiseOverlap[TEST_COUNT_SLOT] = 1.0f;
        if (i < 3 * values) {
            memcpy(&s[2].noiseOverlap[slots[i / values]], &k_slot_values[i % values], sizeof(float));
        } else {
            memcpy(&s[2].PHIl[0], &k_mark_values[i - 3 * values], sizeof(float));
        }
        path_unvoiced_frame(PATH_PROVOICE, 32, &rng, s, &step);
        (void)check_unvoiced_path_frame(&step, MBE_VOICED_SYNTHESIS_DVSI_PROVOICE, &stream, plan, 0.0);
        assert(!stream.emitted);
    }
    mbe_fft_plan_free(plan);
}

/* ---- rate 33's pulsed rows through the decoder and the data path ---- */

/* Rate-33 tone frame bits (TIA-102.BABA-1 7.2 Table 10) of tone `id` at
 * amplitude field `ad`. */
static void
r33_tone_bits(char d[49], int id, int ad) {
    const int fields[][3] = {{0, 63, 6},       {6, ad >> 1, 6}, {12, id, 8}, {20, id >> 4, 4}, {24, id, 4},
                             {28, id >> 1, 7}, {35, id, 1},     {36, id, 8}, {44, ad, 1},      {45, 0, 4}};
    for (size_t f = 0; f < sizeof(fields) / sizeof(fields[0]); ++f) {
        for (int i = 0; i < fields[f][2]; ++i) {
            d[fields[f][0] + i] = (char)((fields[f][1] >> (fields[f][2] - 1 - i)) & 1);
        }
    }
}

/* A PHIl[0] (or slot) holds the word of row, b0 and held, by its bits. */
static int
holds_word(const float* stored, int row, int b0, int held) {
    uint32_t bits;
    memcpy(&bits, stored, sizeof(bits));
    return bits == test_row_word_bits(test_row_word(row, b0, held));
}

/* Whether a stored value is at least the smallest word, 1024.0f, by its bits:
 * no mark (0..80) is. */
static int
holds_a_word(const float* stored) {
    uint32_t bits;
    memcpy(&bits, stored, sizeof(bits));
    return bits >= test_row_word_bits(TEST_ROW_WORD_BASE) && bits < UINT32_C(0x80000000);
}

/* One rate-33 frame through its data path, with C0's error count when
 * `c0_errors` is 0 or more (4 makes the frame a rejected repeat). */
static unsigned
r33_frame(const char bits[49], float out[160], mbe_parms s[3], int c0_errors) {
    mbe_process_result result;
    mbe_initProcessResult(&result);
    if (c0_errors >= 0) {
        result.flags |= MBE_PROCESS_FLAG_C0_VALID;
        result.c0_errors = c0_errors;
    }
    const int rc = mbe_processAmbe2450Dataf(out, &result, bits, &s[0], &s[1], &s[2]);
    assert(rc >= 0);
    (void)rc;
    assert(all_finite(out, 160));
    return result.flags;
}

/*
 * The decoder's word. Every V/UV row 0..31 at every voice code 0..119, decoded
 * from a fresh state by the public decoder and through the data path: a row
 * of 18..31 gives exactly the word of that row and code in cur_mp (the public
 * decoder) and in all three returned states (the data path), which
 * mbe_frame_mark() reads as no mark, on the band-grid model of the code; no
 * other row gives a word. No frame of b0 124 or 125 at any row (silence frames
 * on rows 16 to 23, erasures under them, tone frames above), no other
 * erasure (b0 120..123, 126, 127), no tone frame and no rejected repeat gives
 * one from a fresh state; after a frame of row 20 (code 50) a rejected repeat,
 * whatever row it was coded with, holds the held word of the repeated frame,
 * not a word of its own bits, and the prediction history keeps the word as
 * decoded.
 */
static void
test_r33_rows_decoder_word(void) {
    for (int row = 0; row < 32; ++row) {
        for (int b0 = 0; b0 < 120; ++b0) {
            char bits[49];
            float out[160];
            mbe_parms cur, prev, enhanced, s[3];
            set_ambe2450(bits, b0, row);
            mbe_initMbeParms(&cur, &prev, &enhanced);
            const int kind = mbe_decodeAmbe2450Parms(bits, &cur, &prev);
            assert(kind == MBE_AMBE2450_FRAME_VOICE);
            (void)kind;
            assert(mbe_frame_mark(&cur) == MBE_FRAME_MARK_NONE || row < 18);
            assert(holds_a_word(&cur.PHIl[0]) == (row >= 18));
            if (row >= 18) {
                float w0;
                int L;
                r33_grid(b0, &w0, &L);
                assert(holds_word(&cur.PHIl[0], row, b0, 0) && same_bits(&cur.w0, &w0, 1) && cur.L == L);
            }
            mbe_initMbeParms(&s[0], &s[1], &s[2]);
            (void)r33_frame(bits, out, s, -1);
            for (int i = 0; i < 3; ++i) {
                assert(holds_a_word(&s[i].PHIl[0]) == (row >= 18));
                assert(row < 18 || holds_word(&s[i].PHIl[0], row, b0, 0));
            }
        }
    }
    static const int specials[] = {120, 121, 122, 123, 124, 125, 126, 127};
    for (size_t k = 0; k < sizeof(specials) / sizeof(specials[0]); ++k) {
        for (int row = 0; row < 32; ++row) {
            char bits[49];
            float out[160];
            mbe_parms s[3];
            set_ambe2450(bits, specials[k], row);
            mbe_initMbeParms(&s[0], &s[1], &s[2]);
            (void)r33_frame(bits, out, s, -1);
            for (int i = 0; i < 3; ++i) {
                assert(!holds_a_word(&s[i].PHIl[0]));
            }
        }
    }
    char tone[49], rejected[49], word[49];
    float out[160];
    mbe_parms s[3];
    r33_tone_bits(tone, 130, 64);
    mbe_initMbeParms(&s[0], &s[1], &s[2]);
    const unsigned tone_flags = r33_frame(tone, out, s, -1);
    assert((tone_flags & MBE_PROCESS_FLAG_TONE) != 0u);
    (void)tone_flags;
    for (int i = 0; i < 3; ++i) {
        assert(!holds_a_word(&s[i].PHIl[0]));
    }
    set_ambe2450(rejected, 70, 25);
    mbe_initMbeParms(&s[0], &s[1], &s[2]);
    const unsigned rejected_flags = r33_frame(rejected, out, s, 4);
    assert((rejected_flags & MBE_PROCESS_FLAG_REPEAT) != 0u);
    (void)rejected_flags;
    for (int i = 0; i < 3; ++i) {
        assert(!holds_a_word(&s[i].PHIl[0]));
    }
    set_ambe2450(word, 50, 20);
    mbe_initMbeParms(&s[0], &s[1], &s[2]);
    (void)r33_frame(word, out, s, 0);
    const unsigned repeat_flags = r33_frame(rejected, out, s, 4);
    assert((repeat_flags & MBE_PROCESS_FLAG_REPEAT) != 0u);
    (void)repeat_flags;
    assert(holds_word(&s[2].PHIl[0], 20, 50, 1) && holds_word(&s[0].PHIl[0], 20, 50, 1));
    assert(holds_word(&s[1].PHIl[0], 20, 50, 0));
}

/* The stored pulsed-row word (slot 37) of a state, as test_row_word() bits,
 * or 0. */
static uint32_t
stored_row_bits(const mbe_parms* mp) {
    uint32_t bits;
    memcpy(&bits, &mp->noiseOverlap[TEST_ROW_SLOT], sizeof(bits));
    return bits;
}

/* A stream that reaches a frame of `row` at code b0 after voiced frames. */
static void
r33_stream_to_row(mbe_parms s[3], int row, int b0) {
    char voiced[49], frame[49];
    float out[160];
    set_ambe2450(voiced, 40, 0);
    set_ambe2450(frame, b0, row);
    mbe_initMbeParms(&s[0], &s[1], &s[2]);
    for (int f = 0; f < 3; ++f) {
        (void)r33_frame(voiced, out, s, 0);
    }
    (void)r33_frame(frame, out, s, 0);
}

/*
 * A lost frame's repeat through the data path, clause 7: after a frame of row
 * 19 (own subframe pulsed), 24 (both) or 27 (mid-frame only), two lost frames
 * (b0 121) and a voiced frame. A repeat of rows 19 and 24 holds the held word
 * (both repeats) and stores the word, not held, for the frame after (its own
 * model pulsed); one of row 27 clears the word and stores none. Against the
 * same stream with the word cleared from the last frame played before the lost
 * frames (no word to repeat): the repeats of rows 19 and 24 sound otherwise,
 * and so does the frame after them (the second repeat's own model's pulse
 * carried into it); the repeat of row 27 and the frame after it are the same
 * bit for bit, as are the states but for the word (its own mask pulses
 * nothing). The repeat's own pulsed bands are its own mask: tested on the
 * rendering itself in test_waveform_through_pulsed_rows().
 */
static void
test_r33_rows_repeat(void) {
    static const int rows[3] = {19, 24, 27};
    char lost[49], after[49];
    set_ambe2450(lost, 121, 0);
    set_ambe2450(after, 45, 0);
    for (int r = 0; r < 3; ++r) {
        const int row = rows[r], b0 = 82;
        const int own = row <= 25;
        mbe_parms s[3], plain[3];
        float out[3][160], plain_out[3][160];
        r33_stream_to_row(s, row, b0);
        assert(holds_word(&s[2].PHIl[0], row, b0, 0));
        assert(stored_row_bits(&s[2]) == (own ? test_row_word_bits(test_row_word(row, b0, 0)) : 0u));
        memcpy(plain, s, sizeof(plain));
        mbe_set_frame_mark(&plain[2], MBE_FRAME_MARK_NONE);
        for (int f = 0; f < 2; ++f) {
            const unsigned flags = r33_frame(lost, out[f], s, 0);
            const unsigned plain_flags = r33_frame(lost, plain_out[f], plain, 0);
            assert((flags & MBE_PROCESS_FLAG_REPEAT) != 0u && (plain_flags & MBE_PROCESS_FLAG_REPEAT) != 0u);
            (void)flags;
            (void)plain_flags;
            assert(own ? holds_word(&s[2].PHIl[0], row, b0, 1) : !holds_a_word(&s[2].PHIl[0]));
            assert(stored_row_bits(&s[2]) == (own ? test_row_word_bits(test_row_word(row, b0, 0)) : 0u));
            assert(same_bits(out[f], plain_out[f], 160) == !own);
        }
        (void)r33_frame(after, out[2], s, 0);
        (void)r33_frame(after, plain_out[2], plain, 0);
        assert(same_bits(out[2], plain_out[2], 160) == !own);
        assert(stored_row_bits(&s[2]) == 0u);
        if (!own) {
            for (int i = 0; i < 3; ++i) {
                assert(same_state_but_mark(&s[i], &plain[i]));
            }
        }
    }
}

/*
 * The repeat under a tone's first frame loads the last frame as a lost frame's
 * repeat does: after a frame of row 20, the tone's first frame plays the
 * repeat with the held word under its first 80 samples. Against the same state
 * with the word cleared from the last frame played (no pulse), the tone frame
 * differs in its first 80 samples only, and there by 1 - n / 80 of the
 * difference between the repeat with the held word and the repeat without it
 * (each rendered here as the tone frame renders its outgoing speech, with the
 * library's mbe_repeat_load_model() and mbe_synthesizeRepeatedSpeechStartf(),
 * unlimited: what the test takes from the library), and that through the
 * rate-33 filter over time from rest (the tone frame's speech part runs
 * through it from the state the two streams share, the tone after it, so the
 * difference rings on past sample 80 as that filter's response; the library's
 * filter, mbe_ambe2450_highpass_run(), whose own tests are in
 * test_r33_highpass.c); with the held word written there by the caller it is
 * the same bit for bit (the load gives the held form either way). After a frame
 * of row 27 (no own pulse) the three are the same.
 */
static void
test_r33_rows_under_tone(void) {
    static const int rows[2] = {20, 27};
    char tone[49];
    r33_tone_bits(tone, 130, 64);
    for (int r = 0; r < 2; ++r) {
        mbe_parms s[3], none[3], held[3];
        float out[160], none_out[160], held_out[160];
        r33_stream_to_row(s, rows[r], 30);
        memcpy(none, s, sizeof(none));
        memcpy(held, s, sizeof(held));
        mbe_set_frame_mark(&none[2], MBE_FRAME_MARK_NONE);
        held[2].PHIl[0] = (float)test_row_word(rows[r], 30, 1);
        /* The outgoing speech, with the held word and without any. */
        float speech[2][160];
        for (int k = 0; k < 2; ++k) {
            mbe_parms repeated = (k == 0) ? s[0] : none[0];
            mbe_parms last = (k == 0) ? s[2] : none[2];
            mbe_repeat_load_model(&repeated, &last);
            repeated.PHIl[0] = (k == 0 && rows[r] == 20) ? (float)test_row_word(20, 30, 1) : 0.0f;
            repeated.repeatCount = 0;
            mbe_synthesizeRepeatedSpeechStartf(speech[k], &repeated, &last, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450,
                                               MBE_SYNTHESIS_CONTINUES, MBE_OUTPUT_UNLIMITED);
        }
        const unsigned flags = r33_frame(tone, out, s, 0);
        assert((flags & MBE_PROCESS_FLAG_TONE) != 0u);
        (void)flags;
        (void)r33_frame(tone, none_out, none, 0);
        (void)r33_frame(tone, held_out, held, 0);
        assert(same_bits(out, held_out, 160));
        assert(same_bits(out, none_out, 160) == (rows[r] != 20));
        double scale = 0.0;
        float diff[160];
        for (int n = 0; n < 160; ++n) {
            scale = running_max(scale, fmax(fabs((double)speech[0][n]), fabs((double)out[n])));
            diff[n] =
                (n < 80) ? (float)((1.0 - ((double)n / 80.0)) * ((double)speech[0][n] - (double)speech[1][n])) : 0.0f;
        }
        struct mbe_ambe2450_highpass rest = {0.0, 0.0, 0.0};
        mbe_ambe2450_highpass_run(diff, 160, &rest);
        for (int n = 0; n < 160; ++n) {
            assert(fabs(((double)out[n] - (double)none_out[n]) - (double)diff[n]) <= 1.0e-5 * scale + 1.0e-6);
        }
        assert(rows[r] != 20 || scale > 1.0e-3);
    }
}

/*
 * A frame advanced unrendered (mbe_advance_subframes(), as the synthesis core
 * advances a frame it mutes) stores the pulsed-row state rendering leaves:
 * after a plain frame, a frame of row 23 (own pulsed, code 60) rendered and the
 * same frame advanced, the second starting from a slot that says otherwise,
 * leave the same noiseOverlap, the word of row 23 among it, and the next frame
 * (row 23 again) plays the same samples after either, its last frame's own
 * pulse in them.
 */
static void
test_r33_rows_advance(void) {
    const enum mbe_voiced_synthesis r33 = MBE_VOICED_SYNTHESIS_DVSI_AMBE2450;
    mbe_parms rendered, advanced, frame, plain;
    float out[160], after_rendered[160], after_advanced[160];
    float w0;
    int L;
    fresh_stream(&rendered);
    blank_model(&plain, 125.0, 30, 0, 8.0f);
    next_frame_as(out, &rendered, &plain, 0, r33);
    advanced = rendered;
    r33_grid(60, &w0, &L);
    blank_model(&frame, 125.0, L, 0, 8.0f);
    frame.w0 = w0;
    frame.PHIl[0] = (float)test_row_word(23, 60, 0);
    next_frame_with_word(out, &rendered, &frame, 0, r33);
    mbe_parms cur = with_model(&advanced, &frame);
    cur.PHIl[0] = frame.PHIl[0];
    cur.noiseOverlap[TEST_ROW_SLOT] = (float)test_row_word(19, 7, 0);
    mbe_advance_subframes(&cur, &advanced, MBE_SYNTHESIS_CONTINUES, r33);
    advanced = cur;
    assert(stored_row_bits(&rendered) == test_row_word_bits(test_row_word(23, 60, 0)));
    assert(same_bits(rendered.noiseOverlap, advanced.noiseOverlap, 96));
    next_frame_with_word(after_rendered, &rendered, &frame, 0, r33);
    next_frame_with_word(after_advanced, &advanced, &frame, 0, r33);
    assert(frame_sounds(after_rendered) && same_bits(after_rendered, after_advanced, 160));
}

/*
 * A voiced model is no pulsed-row frame, and rate 33's adaptive smoothing
 * voices no band (docs/dvsi-parity.md, "Rate 33 and D-STAR: adaptive smoothing
 * voices no band"). A grid model of row 20 (code 40) carrying its word, with one loud
 * band and the error count under which TIA-102.BABA's smoothing voices it
 * (P25's rendering, which keeps that smoothing, voices it; D-STAR's does
 * not, docs/dvsi-parity.md, "Rate 33 and D-STAR: adaptive smoothing voices no
 * band"), through the
 * rate-33 synthesis core: it stays unvoiced, keeps its pulse, plays and stores
 * exactly what the same frame without the error count does (its word in the
 * slot and, by its bits, in the returned model's PHIl[0]), and differs from the same model without the word; muted (an error
 * rate over the threshold) the core advances it unvoiced and stores its word
 * too. The same grid model with that band voiced by the caller has a voiced
 * band: it plays and stores exactly what the same model without the word does,
 * the slot 0.
 */
static void
test_r33_rows_smoothing(void) {
    mbe_parms prev, frame, plain, first, second;
    float out[160], plain_out[160];
    float w0;
    int L;
    mbe_initMbeParms(&prev, &first, &second);
    r33_grid(40, &w0, &L);
    blank_model(&frame, 125.0, L, 0, 4.0f);
    frame.w0 = w0;
    frame.Ml[5] = 4000.0f;
    frame.errorCountTotal = 5;
    frame.errorRate = 0.002f;
    frame.localEnergy = 1.0f;
    frame.mutingThreshold = MBE_MUTING_THRESHOLD_AMBE;
    plain = frame;
    frame.PHIl[0] = (float)test_row_word(20, 40, 0);
    /* P25's rendering keeps TIA-102.BABA's smoothing, which voices the band;
     * D-STAR's, like rate 33's, keeps the model's voicing. */
    mbe_parms p25 = frame, prev_s = prev;
    mbe_synthesizeSpeechWithPreEnhRm0f(out, &p25, &prev_s, 1.0f, MBE_MUTE_NOISE_SPEC, MBE_VOICED_SYNTHESIS_DVSI_IMBE,
                                       MBE_AMPLITUDE_LIMIT_NONE);
    assert(reference_voiced(&p25));
    mbe_parms dstar = frame;
    prev_s = prev;
    mbe_synthesizeSpeechWithPreEnhRm0f(out, &dstar, &prev_s, 1.0f, MBE_MUTE_NOISE_SPEC, MBE_VOICED_SYNTHESIS_DVSI,
                                       MBE_AMPLITUDE_LIMIT_NONE);
    assert(!reference_voiced(&dstar));
    first = frame;
    second = plain;
    mbe_parms prev_a = prev, prev_b = prev;
    mbe_synthesizeSpeechWithPreEnhRm0f(out, &first, &prev_a, 1.0f, MBE_MUTE_NOISE_SPEC,
                                       MBE_VOICED_SYNTHESIS_DVSI_AMBE2450, MBE_AMPLITUDE_LIMIT_NONE);
    mbe_synthesizeSpeechWithPreEnhRm0f(plain_out, &second, &prev_b, 1.0f, MBE_MUTE_NOISE_SPEC,
                                       MBE_VOICED_SYNTHESIS_DVSI_AMBE2450, MBE_AMPLITUDE_LIMIT_NONE);
    assert(!reference_voiced(&first) && frame_sounds(out));
    assert(!same_bits(out, plain_out, 160));
    assert(stored_row_bits(&first) == test_row_word_bits(test_row_word(20, 40, 0)));
    /* Without the error count: the same samples and state, the error count aside. */
    mbe_parms clean = frame, prev_c = prev;
    float clean_out[160];
    clean.errorCountTotal = 0;
    mbe_synthesizeSpeechWithPreEnhRm0f(clean_out, &clean, &prev_c, 1.0f, MBE_MUTE_NOISE_SPEC,
                                       MBE_VOICED_SYNTHESIS_DVSI_AMBE2450, MBE_AMPLITUDE_LIMIT_NONE);
    clean.errorCountTotal = first.errorCountTotal;
    clean.amplitudeThreshold = first.amplitudeThreshold;
    assert(same_bits(out, clean_out, 160) && same_state_but_mark(&first, &clean));
    /* Both returned models keep the frame's word, by its bits (the repeat
     * loader of a lost frame after it reads it there). */
    const float word20 = (float)test_row_word(20, 40, 0);
    assert(same_bits(&first.PHIl[0], &word20, 1) && same_bits(&clean.PHIl[0], &word20, 1));
    mbe_parms muted = frame, prev_e = prev;
    muted.errorRate = 0.2f;
    mbe_synthesizeSpeechWithPreEnhRm0f(out, &muted, &prev_e, 1.0f, MBE_MUTE_NOISE_SPEC,
                                       MBE_VOICED_SYNTHESIS_DVSI_AMBE2450, MBE_AMPLITUDE_LIMIT_NONE);
    assert(!reference_voiced(&muted) && mbe_subframe_state_is_marked(&muted));
    assert(stored_row_bits(&muted) == test_row_word_bits(test_row_word(20, 40, 0)));
    assert(same_bits(&muted.PHIl[0], &word20, 1));
    /* Voiced by the caller: no pulsed-row frame. */
    mbe_parms voiced = frame, voiced_plain = plain, prev_f = prev, prev_g = prev;
    voiced.Vl[5] = 1;
    voiced_plain.Vl[5] = 1;
    mbe_synthesizeSpeechWithPreEnhRm0f(out, &voiced, &prev_f, 1.0f, MBE_MUTE_NOISE_SPEC,
                                       MBE_VOICED_SYNTHESIS_DVSI_AMBE2450, MBE_AMPLITUDE_LIMIT_NONE);
    mbe_synthesizeSpeechWithPreEnhRm0f(plain_out, &voiced_plain, &prev_g, 1.0f, MBE_MUTE_NOISE_SPEC,
                                       MBE_VOICED_SYNTHESIS_DVSI_AMBE2450, MBE_AMPLITUDE_LIMIT_NONE);
    assert(reference_voiced(&voiced) && frame_sounds(out));
    assert(same_bits(out, plain_out, 160) && same_state_but_mark(&voiced, &voiced_plain));
    assert(stored_row_bits(&voiced) == 0u);
}

/*
 * Pulsed bands play no noise: two frames of row 24 (every channel pulsed in
 * both subframes, codes 30 and 75) after a plain frame, rendered with the
 * unvoiced part (a transform plan) and without it: the second plays the same
 * samples either way (its two models have no unvoiced band and the first left
 * no unvoiced overlap), while a plain frame does not.
 */
static void
test_r33_pulsed_bands_play_no_noise(void) {
    const enum mbe_voiced_synthesis r33 = MBE_VOICED_SYNTHESIS_DVSI_AMBE2450;
    mbe_fft_plan* plan = mbe_fft_plan_alloc();
    assert(plan != NULL);
    mbe_parms with_plan, without, plain;
    float a[160], b[160];
    fresh_stream(&with_plan);
    blank_model(&plain, 125.0, 30, 0, 8.0f);
    for (int f = 0; f < 3; ++f) {
        mbe_parms model = plain;
        float w0;
        int L;
        if (f > 0) {
            r33_grid((f == 1) ? 30 : 75, &w0, &L);
            blank_model(&model, 125.0, L, 0, 8.0f);
            model.w0 = w0;
            model.PHIl[0] = (float)test_row_word(24, (f == 1) ? 30 : 75, 0);
        }
        without = with_plan;
        mbe_parms cur_a = with_model(&with_plan, &model), cur_b = with_model(&without, &model);
        cur_a.PHIl[0] = model.PHIl[0];
        cur_b.PHIl[0] = model.PHIl[0];
        memset(a, 0, sizeof(a));
        memset(b, 0, sizeof(b));
        mbe_synthesize_subframes(a, &cur_a, &with_plan, plan, 1.0f, MBE_SYNTHESIS_CONTINUES, r33);
        mbe_synthesize_subframes(b, &cur_b, &without, NULL, 1.0f, MBE_SYNTHESIS_CONTINUES, r33);
        assert(same_bits(a, b, 160) == (f == 2));
        with_plan = cur_a;
    }
    mbe_fft_plan_free(plan);
}

/* The samples and the state a frame of `model` (its PHIl[0] as given) plays
 * after `last` in the rate-33 rendering. */
static void
r33_after(const mbe_parms* last, const mbe_parms* model, float out[160], mbe_parms* state) {
    *state = *last;
    next_frame_with_word(out, state, model, 0, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450);
}

/* Float bit patterns of each class a caller's state can hold, beside the
 * words: k_slot_values (not-a-number, the infinities, subnormals, the zeros,
 * the largest float, small whole numbers and their neighbours) and these. */
static const uint32_t k_row_values[] = {
    0x44800000u, /* 1024.0f, the first word */
    0x447FFFFFu, /* just under it */
    0x44800001u, /* just over it */
    0x44801000u, /* 1024.5 */
    0xC4800000u, /* -1024.0 */
    0x447FC000u, /* 1023.0 */
    0x457F7000u, /* 4087.0, the last word (held row 25, code 119) */
    0x457F7001u, /* just over it */
    0x457F8000u, /* 4088.0: held row 25 with code 120, which is no code */
    0x45800000u, /* 4096.0: held row 26, code 0, which nothing writes */
    0x4597B800u, /* 4855.0: held row 31, code 119, which nothing writes */
    0x4597C000u, /* 4856.0 */
    0x459C4000u, /* 5000.0 */
    0x44F00000u, /* 1920.0: row 25's code 0 (1024 + 7 * 128) */
    0x44AF0000u, /* 1400.0: row 20's code 120 (1024 + 2 * 128 + 120) */
    0x44AFE000u, /* 1407.0: row 20's code 127 */
    0x45300000u, /* 2816.0: row 32's code 0 */
    0x46000000u, /* 8192.0 */
    0x4B000000u, /* 2^23 */
};

/*
 * Words in a caller's state, by their bit patterns. The reader
 * (mbe_pulsed_row_read()) takes exactly the 2,640 values a writer gives (rows
 * 18..31 at codes 0..119 not held, the decoder's 1,680; rows 18..25 held, the
 * repeat's 960) with their fields, and neither neighbour of any of them, nor a
 * held form of rows 26..31, nor any of k_slot_values and k_row_values that is
 * not one of them. On the grid model (56 bands, every code's since the
 * 56-band grid) after a plain frame, each value in PHIl[0] that is no word
 * plays and stores exactly what the frame with no word does, and every word,
 * of any code (the model cannot tell the codes apart), stores the word of its
 * row and plays otherwise than the frame with no word when one of its pulses
 * sounds in the frame: always for rows 24..31 and held words (which pulse the
 * mid-frame subframe), for rows 18..23 while the own pulse's first sample lies
 * inside the frame (that each pair plays as the rule says is the waveform
 * test's); a word on the model with a voiced band, on a pitch an ulp off the
 * grid's, on the grid with 55 bands, on an earlier release's grid of the
 * code's own harmonic count (L bands at 2.81 / L), and a held
 * word of rows 26..31 play as no word. In slot 37 of the last frame's state,
 * after a frame of row 21 at code 40 (which stores its word), each value plays
 * the next frame (row 16) as with 0 there, but for a word as a frame stores
 * it, whose pulse sounds where its response reaches the frame; the state each
 * leaves is the one with 0. A held word, a word of rows 26..31, the stored
 * word with the last model an ulp off its grid pitch or on an earlier
 * release's grid, and a state without the subframe mark are all as 0.
 */
static void
test_untrusted_row_words(void) {
    /* The reader. */
    for (int row = 18; row <= 31; ++row) {
        for (int b0 = 0; b0 < 120; ++b0) {
            for (int held = 0; held < 2; ++held) {
                const float value = (float)test_row_word(row, b0, held);
                const float below = nextafterf(value, -INFINITY), above = nextafterf(value, INFINITY);
                struct mbe_pulsed_row word = {0, 0, 0};
                /* A held word is a repeat's of a row with an own mask, 18..25. */
                const int is_word = !held || row <= 25;
                const int read = mbe_pulsed_row_read(&value, &word);
                assert(read == is_word);
                assert(!is_word || (word.row == row && word.b0 == b0 && word.held == held));
                const int read_below = mbe_pulsed_row_read(&below, &word);
                const int read_above = mbe_pulsed_row_read(&above, &word);
                assert(!read_below && !read_above);
                (void)read;
                (void)read_below;
                (void)read_above;
            }
        }
    }
    uint32_t values[sizeof(k_slot_values) / sizeof(k_slot_values[0]) + sizeof(k_row_values) / sizeof(k_row_values[0])];
    size_t count = 0;
    for (size_t i = 0; i < sizeof(k_slot_values) / sizeof(k_slot_values[0]); ++i) {
        values[count++] = k_slot_values[i];
    }
    for (size_t i = 0; i < sizeof(k_row_values) / sizeof(k_row_values[0]); ++i) {
        values[count++] = k_row_values[i];
    }
    for (size_t i = 0; i < count; ++i) {
        float value;
        struct mbe_pulsed_row word;
        memcpy(&value, &values[i], sizeof(value));
        const int is_word = values[i] == 0x44800000u || values[i] == 0x457F7000u || values[i] == 0x44F00000u;
        const int read = mbe_pulsed_row_read(&value, &word);
        assert(read == is_word);
        (void)read;
    }
    /* In PHIl[0]. */
    float w0;
    int L;
    r33_grid(40, &w0, &L);
    mbe_parms last, model, plain_state, state, canonical_state;
    float plain_out[160], out[160], canonical[160];
    fresh_stream(&last);
    blank_model(&model, 125.0, 30, 0, 8.0f);
    next_frame_as(out, &last, &model, 0, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450);
    blank_model(&model, 125.0, L, 0, 8.0f);
    model.w0 = w0;
    r33_after(&last, &model, plain_out, &plain_state);
    const float own_word = (float)test_row_word(21, 40, 0);
    model.PHIl[0] = own_word;
    r33_after(&last, &model, out, &state);
    assert(!same_bits(out, plain_out, 160) && holds_word(&state.noiseOverlap[TEST_ROW_SLOT], 21, 40, 0));
    const float own_neighbours[2] = {nextafterf(own_word, -INFINITY), nextafterf(own_word, INFINITY)};
    for (size_t i = 0; i < count + 2 + 3360; ++i) {
        float value;
        if (i < count) {
            memcpy(&value, &values[i], sizeof(value));
        } else if (i < count + 2) {
            value = own_neighbours[i - count];
        } else {
            const int k = (int)(i - count - 2);
            value = (float)test_row_word(18 + (k / 240), (k / 2) % 120, k % 2);
        }
        struct mbe_pulsed_row word;
        int same_L = 0;
        if (mbe_pulsed_row_read(&value, &word)) {
            float other_w0;
            int other_L;
            r33_grid(word.b0, &other_w0, &other_L);
            same_L = other_L == L;
            assert(same_bits(&other_w0, &w0, 1) == same_L);
        }
        model.PHIl[0] = value;
        r33_after(&last, &model, out, &state);
        if (same_L) {
            /* Every code's word is taken (the grid model is one for every code)
             * and the frame stores the word of a row with an own mask. A row
             * that pulses the mid-frame subframe (24..31) plays its pulse there,
             * so the frame differs from the one with no word; one that pulses
             * its own subframe alone (18..23) plays its pulse in this frame when
             * the pulse's first sample, the whole sample at or after its time
             * 160 + 1.016 b0 - 80.89, lies inside it (b0 up to 78), and else in
             * the next one. That each pair plays as the rule says, its times
             * included, is checked against the independent rendering in
             * test_waveform_through_pulsed_rows(). */
            const uint32_t stored_want =
                (word.row <= 25) ? test_row_word_bits(test_row_word(word.row, word.b0, 0)) : 0u;
            const double own_time = 160.0 + (1.016 * (double)word.b0) - 80.89;
            const int sounds = word.row >= 24 || word.held || ceil(own_time) < 160.0;
            assert(same_bits(out, plain_out, 160) != sounds && stored_row_bits(&state) == stored_want);
            (void)stored_want;
            (void)sounds;
        } else {
            assert(same_bits(out, plain_out, 160) && same_state_but_mark(&state, &plain_state));
        }
    }
    /* A word on a model it is not the word of (with a voiced band; a pitch an
     * ulp off the grid's; the grid an earlier release stored, code 40's own
     * harmonic count at 2.81 / L), and a held word of a row whose own mask
     * pulses nothing. */
    assert(L == 56);
    mbe_parms checks[5][2];
    for (int c = 0; c < 4; ++c) {
        checks[c][0] = model;
        checks[c][0].PHIl[0] = own_word;
    }
    checks[0][0].Vl[3] = 1;
    checks[1][0].w0 = nextafterf(w0, 1.0f);
    {
        const int legacy_L = mbe_ambe2450_harmonic_count(40);
        const volatile float span = 2.81f;
        assert(legacy_L >= 9 && legacy_L < 56);
        blank_model(&checks[2][0], 125.0, legacy_L, 0, 8.0f);
        checks[2][0].w0 = span / (float)legacy_L;
        checks[2][0].PHIl[0] = own_word;
    }
    checks[3][0].PHIl[0] = (float)test_row_word(28, 40, 1);
    /* The grid pitch with a harmonic count one below the grid's. */
    blank_model(&checks[4][0], 125.0, L - 1, 0, 8.0f);
    checks[4][0].w0 = w0;
    checks[4][0].PHIl[0] = own_word;
    for (int c = 0; c < 5; ++c) {
        float with_word[160], without_word[160];
        mbe_parms with_state, without_state;
        checks[c][1] = checks[c][0];
        mbe_set_frame_mark(&checks[c][1], MBE_FRAME_MARK_NONE);
        r33_after(&last, &checks[c][0], with_word, &with_state);
        r33_after(&last, &checks[c][1], without_word, &without_state);
        assert(same_bits(with_word, without_word, 160) && same_state_but_mark(&with_state, &without_state));
    }
    /* A word on a model whose one voiced band is harmonic 1, after a voiced frame at about four times
     * its pitch: the mid-frame model, at about twice it, has no voiced band (its harmonics fall on
     * the frame's even ones), so the word's mid-frame mask could pulse it; the frame is no pulsed-row
     * frame all the same, and plays as with no word. */
    int b40 = 0;
    float w40;
    int L40 = 0;
    while (L40 < 40) {
        r33_grid(++b40, &w40, &L40);
    }
    mbe_parms high, top, top_plain, high_state, top_state, top_plain_state;
    float high_out[160], top_out[160], top_plain_out[160];
    fresh_stream(&high_state);
    blank_model(&high, 125.0, 10, 10, 8.0f);
    high.w0 = 4.0f * w40;
    next_frame_as(high_out, &high_state, &high, 0, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450);
    blank_model(&top, 125.0, L40, 1, 8.0f);
    top.w0 = w40;
    top_plain = top;
    top.PHIl[0] = (float)test_row_word(28, b40, 0);
    struct mbe_subframe_model mid_of_top;
    mbe_subframe_mid_model(&high_state, &top, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450,
                           &mid_of_top);
    assert(!mid_of_top.any_voiced && mid_of_top.L >= 10);
    r33_after(&high_state, &top, top_out, &top_state);
    r33_after(&high_state, &top_plain, top_plain_out, &top_plain_state);
    assert(same_bits(top_out, top_plain_out, 160) && same_state_but_mark(&top_state, &top_plain_state));
    /* In slot 37 of the last frame's state. */
    mbe_parms stored = state;
    model.PHIl[0] = own_word;
    r33_after(&last, &model, out, &stored);
    blank_model(&model, 125.0, 30, 0, 8.0f);
    mbe_parms zero = stored;
    zero.noiseOverlap[TEST_ROW_SLOT] = 0.0f;
    r33_after(&zero, &model, plain_out, &plain_state);
    r33_after(&stored, &model, out, &state);
    assert(!same_bits(out, plain_out, 160));
    for (size_t i = 0; i < count + 2 + 3360; ++i) {
        float value;
        if (i < count) {
            memcpy(&value, &values[i], sizeof(value));
        } else if (i < count + 2) {
            value = own_neighbours[i - count];
        } else {
            const int k = (int)(i - count - 2);
            value = (float)test_row_word(18 + (k / 240), (k / 2) % 120, k % 2);
        }
        struct mbe_pulsed_row word;
        int takes = 0;
        if (mbe_pulsed_row_read(&value, &word) && !word.held && word.row <= 25) {
            float other_pitch;
            int other_count;
            r33_grid(word.b0, &other_pitch, &other_count);
            takes = other_count == L;
        }
        mbe_parms forged = stored;
        forged.noiseOverlap[TEST_ROW_SLOT] = value;
        r33_after(&forged, &model, out, &state);
        /* A word taken plays the last frame's own pulse, at its time less 160,
         * through that model's bands: audible where its response reaches the
         * frame (its time plus the model's period and 16 samples past 0), and
         * leaving the stored state as it is. */
        const int sounds =
            takes && reference_row_time(word.row, word.b0, 0, 0) + (2.0 * M_PI / (double)w0) + 16.0 > 0.0;
        assert(same_bits(out, plain_out, 160) == !sounds && same_stream_state(&state, &plain_state));
        (void)sounds;
    }
    /* A word as a frame stores it, with the last frame's model a unit in the
     * last place off its code's grid pitch: no slot is read. */
    mbe_parms off = stored, off_zero = zero;
    off.w0 = nextafterf(stored.w0, 1.0f);
    off_zero.w0 = off.w0;
    r33_after(&off, &model, out, &state);
    r33_after(&off_zero, &model, canonical, &canonical_state);
    assert(same_bits(out, canonical, 160) && same_stream_state(&state, &canonical_state));
    /* The same with the last frame's model on an earlier release's grid (code
     * 40's own harmonic count at 2.81 / L): no slot is read. */
    {
        const volatile float span = 2.81f;
        mbe_parms legacy = stored, legacy_zero = zero;
        legacy.L = mbe_ambe2450_harmonic_count(40);
        legacy.w0 = span / (float)legacy.L;
        legacy_zero.L = legacy.L;
        legacy_zero.w0 = legacy.w0;
        r33_after(&legacy, &model, out, &state);
        r33_after(&legacy_zero, &model, canonical, &canonical_state);
        assert(same_bits(out, canonical, 160) && same_stream_state(&state, &canonical_state));
    }
    /* Without the subframe mark: no slot is read. */
    mbe_parms unmarked = stored, unmarked_zero = zero;
    unmarked.noiseOverlap[MBE_SUBFRAME_STATE_SLOT] = 0.0f;
    unmarked_zero.noiseOverlap[MBE_SUBFRAME_STATE_SLOT] = 0.0f;
    r33_after(&unmarked, &model, out, &state);
    r33_after(&unmarked_zero, &model, plain_out, &plain_state);
    assert(same_bits(out, plain_out, 160) && same_stream_state(&state, &plain_state));
}

/*
 * The state another rendering wrote, read by rate 33's and the other way
 * round. A P25 frame at reserved code 48 (both patterns) leaves its emission,
 * read flag and counter (slots 34 to 36: 1.0, 1.0, 1.0) and 0 in slot 37; a
 * rate-33 frame after that state plays as after the same state with those
 * slots 0 (they are no row). A rate-33 frame of row 21 leaves its word in slot
 * 37; a D-STAR, P25 or ProVoice frame after that state (its rendering) plays
 * and stores as after the same state with slot 37 at 0, and stores 0 there.
 */
static void
test_row_slot_between_renderings(void) {
    static const enum mbe_voiced_synthesis others[3] = {MBE_VOICED_SYNTHESIS_DVSI, MBE_VOICED_SYNTHESIS_DVSI_IMBE,
                                                        MBE_VOICED_SYNTHESIS_DVSI_PROVOICE};

    mbe_parms fresh, p25, zeroed, a_state, b_state, model;
    float out[160], a[160], b[160];
    fresh_stream(&fresh);
    code48_after(&fresh, MBE_VOICED_SYNTHESIS_DVSI_IMBE, out, &p25);
    assert(p25.noiseOverlap[TEST_EMITTED_SLOT] > 0.0f || p25.noiseOverlap[TEST_READ_SLOT] > 0.0f);
    zeroed = p25;
    for (int slot = TEST_EMITTED_SLOT; slot <= TEST_ROW_SLOT; ++slot) {
        zeroed.noiseOverlap[slot] = 0.0f;
    }
    float w0;
    int L;
    r33_grid(40, &w0, &L);
    blank_model(&model, 125.0, L, 0, 8.0f);
    model.w0 = w0;
    model.PHIl[0] = (float)test_row_word(21, 40, 0);
    r33_after(&p25, &model, a, &a_state);
    r33_after(&zeroed, &model, b, &b_state);
    assert(same_bits(a, b, 160) && same_stream_state(&a_state, &b_state));
    mbe_parms r33_state;
    r33_after(&fresh, &model, out, &r33_state);
    assert(holds_word(&r33_state.noiseOverlap[TEST_ROW_SLOT], 21, 40, 0));
    mbe_parms r33_zero = r33_state;
    r33_zero.noiseOverlap[TEST_ROW_SLOT] = 0.0f;
    for (int i = 0; i < 3; ++i) {
        mbe_parms next;
        blank_model(&next, 125.0, 30, 0, 8.0f);
        a_state = r33_state;
        b_state = r33_zero;
        next_frame_as(a, &a_state, &next, 0, others[i]);
        next_frame_as(b, &b_state, &next, 0, others[i]);
        assert(same_bits(a, b, 160) && same_stream_state(&a_state, &b_state));
        assert(stored_row_bits(&a_state) == 0u);
    }
}

/* One frame of D-STAR's, P25's or ProVoice's path (row17_path_frame()), its
 * PHIl[0] in slot `slot` and noiseOverlap[37] of prev_mp_enhanced forged
 * first. */
static void
row_word_stream_tail(enum row17_path path, const mbe_parms s[3], int slot, float word, float row_slot,
                     const struct row17_frame* lost, const struct row17_frame* after, float out[320], mbe_parms t[3]) {
    memcpy(t, s, 3 * sizeof(mbe_parms));
    t[slot].PHIl[0] = word;
    t[2].noiseOverlap[TEST_ROW_SLOT] = row_slot;
    row17_path_frame(path, lost, out, t);
    row17_path_frame(path, after, out + 160, t);
}

/*
 * The word in the other codecs' paths, set in caller state: D-STAR's, P25's
 * and ProVoice's streams (their own entry points: the data paths and
 * mbe_processImbe7100x4400Framef()), with a pulsed-row word (held or not, of a
 * row with an own mask and of one without) in each of the three states'
 * PHIl[0], and the word in noiseOverlap[37] of the last frame played, then a
 * lost frame and a voiced frame: the samples are bit for bit those of the same
 * state with no mark (0) in that slot and 0 in noiseOverlap[37], and the
 * returned states alike in everything but the mark word, which travels where
 * the path copies the state (a lost frame's repeat loads the history from
 * prev_mp in these codecs): the word stands where the stream with no word
 * holds none, or where a decoder has since written its own mark.
 */
static void
test_row_words_in_codec_states(void) {
    static const enum row17_path paths[3] = {ROW17_DSTAR, ROW17_P25, ROW17_PROVOICE};

    static const int words[4][3] = {{20, 50, 0}, {20, 50, 1}, {28, 3, 0}, {31, 119, 1}};
    for (int p = 0; p < 3; ++p) {
        const enum row17_path path = paths[p];
        struct row17_frame voiced, unvoiced, after, lost;
        row17_frame_for(path, (path == ROW17_DSTAR) ? 45 : 86, (path == ROW17_DSTAR) ? 0xC : 0, "1111111100", &voiced);
        row17_frame_for(path, (path == ROW17_DSTAR) ? 76 : 150, 0, "", &unvoiced);
        row17_frame_for(path, (path == ROW17_DSTAR) ? 50 : 92, (path == ROW17_DSTAR) ? 0xF : 0, "1111111100", &after);
        row17_frame_for(path, (path == ROW17_DSTAR) ? 125 : 255, (path == ROW17_DSTAR) ? 0xF : 0, "", &lost);
        mbe_parms s[3];
        float out[160];
        mbe_initMbeParms(&s[0], &s[1], &s[2]);
        for (int f = 0; f < 3; ++f) {
            row17_path_frame(path, &voiced, out, s);
        }
        row17_path_frame(path, &unvoiced, out, s);
        for (int w = 0; w < 4; ++w) {
            const float word = (float)test_row_word(words[w][0], words[w][1], words[w][2]);
            for (int slot = 0; slot < 3; ++slot) {
                float plain[320], forged[320];
                mbe_parms plain_s[3], forged_s[3];
                mbe_parms base[3];
                memcpy(base, s, sizeof(base));
                row_word_stream_tail(path, base, slot, 0.0f, 0.0f, &lost, &after, plain, plain_s);
                row_word_stream_tail(path, base, slot, word, word, &lost, &after, forged, forged_s);
                assert(same_bits(plain, forged, 320));
                for (int i = 0; i < 3; ++i) {
                    assert(same_state_but_mark(&forged_s[i], &plain_s[i]));
                    assert(stored_row_bits(&forged_s[i]) == stored_row_bits(&plain_s[i]));
                }
            }
        }
    }
}

/*
 * Finding 1 of the review: the repeat loader reads the word only on the
 * band-grid model of its code. Through mbe_processAmbe2450Dataf(): a frame of
 * row 16 at b0 40 (a coded pitch, no grid model), a caller's value in the
 * enhanced model's PHIl[0], then an erasure (b0 121). For each of a word of
 * row 20 (1320.0f), one of row 28, a held word of row 20, and, on the grid
 * model an earlier release stored for code 0 (its own 9 bands at 2.81 / 9; the
 * 56-band grid is every code's), a word of code 40 and the matching word of
 * code 0 (the word such a release's decode of row 20 at code 0 left, which a
 * repeat must not take for this grid's word), the three returned PHIl[0]
 * are the branch point's values, the value itself in cur_mp and
 * prev_mp_enhanced and 0 in prev_mp ([1320, 0, 1320] for the first), and the
 * samples and the states but for that word are those of the same stream
 * without the forged value.
 */
static void
test_r33_repeat_leaves_foreign_words(void) {
    const float values[5] = {(float)test_row_word(20, 40, 0), (float)test_row_word(28, 40, 0),
                             (float)test_row_word(20, 40, 1), (float)test_row_word(20, 40, 0),
                             (float)test_row_word(20, 0, 0)};
    char frame[49], lost[49];
    set_ambe2450(frame, 40, 16);
    set_ambe2450(lost, 121, 0);
    const int grid0_L = mbe_ambe2450_harmonic_count(0);
    const volatile float span = 2.81f;
    const float grid0_w0 = span / (float)grid0_L;
    assert(grid0_L == 9);
    for (int c = 0; c < 5; ++c) {
        mbe_parms s[3], plain[3];
        float out[2][160];
        mbe_initMbeParms(&s[0], &s[1], &s[2]);
        (void)r33_frame(frame, out[0], s, 0);
        if (c >= 3) {
            s[2].w0 = grid0_w0;
            s[2].L = grid0_L;
        }
        memcpy(plain, s, sizeof(plain));
        s[2].PHIl[0] = values[c];
        const unsigned flags = r33_frame(lost, out[0], s, -1);
        const unsigned plain_flags = r33_frame(lost, out[1], plain, -1);
        assert(flags == plain_flags && (flags & MBE_PROCESS_FLAG_REPEAT) != 0u);
        (void)flags;
        (void)plain_flags;
        assert(same_bits(&s[0].PHIl[0], &values[c], 1) && same_bits(&s[2].PHIl[0], &values[c], 1));
        assert(test_row_word_bits(0) == 0u);
        uint32_t history;
        memcpy(&history, &s[1].PHIl[0], sizeof(history));
        assert(history == 0u);
        assert(same_bits(out[0], out[1], 160));
        for (int i = 0; i < 3; ++i) {
            assert(same_state_but_mark(&s[i], &plain[i]));
        }
    }
}

/*
 * The repeat loader reads a word of any code on the grid model, which is
 * every code's since the 56-band grid. Through mbe_processAmbe2450Dataf(): a
 * frame of row 16 at b0 40, the enhanced model given the grid model (56 bands
 * at the grid's pitch, no voiced band), a word of row 20 or of row 28 at code
 * 0, 40 or 119 in its PHIl[0], then an erasure: a word of row 20 comes back in
 * its held form (that code's) in cur_mp and prev_mp_enhanced, a word of row 28
 * cleared, and 0 in prev_mp, as the repeat loader's rule gives them.
 */
static void
test_r33_repeat_word_of_any_code(void) {
    static const int codes[3] = {0, 40, 119};
    char frame[49], lost[49];
    set_ambe2450(frame, 40, 16);
    set_ambe2450(lost, 121, 0);
    float w0;
    int L;
    r33_grid(40, &w0, &L);
    assert(L == 56);
    for (int c = 0; c < 3; ++c) {
        for (int r = 0; r < 2; ++r) {
            const int row = r ? 28 : 20;
            const float value = (float)test_row_word(row, codes[c], 0);
            const float want = r ? 0.0f : (float)test_row_word(row, codes[c], 1);
            mbe_parms s[3];
            float out[160];
            mbe_initMbeParms(&s[0], &s[1], &s[2]);
            (void)r33_frame(frame, out, s, 0);
            s[2].w0 = w0;
            s[2].L = L;
            s[2].PHIl[0] = value;
            const unsigned flags = r33_frame(lost, out, s, -1);
            assert((flags & MBE_PROCESS_FLAG_REPEAT) != 0u);
            (void)flags;
            assert(same_bits(&s[0].PHIl[0], &want, 1) && same_bits(&s[2].PHIl[0], &want, 1));
            uint32_t history;
            memcpy(&history, &s[1].PHIl[0], sizeof(history));
            assert(history == 0u);
        }
    }
}

/*
 * The repeat loader tests the grid model (pitch by bit pattern, harmonic
 * count), not voicing: on the grid model of the word's code the word is read
 * whatever the voicing, as it is for a decoded frame whose adaptive smoothing
 * voiced a band. Through mbe_processAmbe2450Dataf(): a frame of row 16 at b0
 * 40, the enhanced model given code 40's grid pitch and harmonic count with
 * harmonic 1 voiced, a word of row 20 (1320.0f) or of row 28 in its PHIl[0],
 * then four erasures (three repeats and the repeat limit's mute). The returned
 * words are the library's (row 20: its held form, 3368.0f, in cur_mp and
 * prev_mp_enhanced, 0 in prev_mp; row 28: cleared, where the branch point
 * returned the value itself), and the samples, slot 37 and every other field
 * of the three states are those of the same stream without the word (the mute
 * noise's generator seeded alike for both streams).
 */
static void
test_r33_repeat_on_a_voiced_grid_model(void) {
    const float values[2] = {(float)test_row_word(20, 40, 0), (float)test_row_word(28, 40, 0)};
    const float returned[2] = {(float)test_row_word(20, 40, 1), 0.0f};
    char frame[49], lost[49];
    set_ambe2450(frame, 40, 16);
    set_ambe2450(lost, 121, 0);
    float w0;
    int L;
    r33_grid(40, &w0, &L);
    for (int c = 0; c < 2; ++c) {
        mbe_parms s[3], plain[3];
        float out[2][160];
        mbe_initMbeParms(&s[0], &s[1], &s[2]);
        (void)r33_frame(frame, out[0], s, 0);
        s[2].w0 = w0;
        s[2].L = L;
        s[2].Vl[1] = 1;
        memcpy(plain, s, sizeof(plain));
        s[2].PHIl[0] = values[c];
        for (int f = 0; f < 4; ++f) {
            mbe_setThreadRngSeed(12345u);
            const unsigned flags = r33_frame(lost, out[0], s, -1);
            mbe_setThreadRngSeed(12345u);
            const unsigned plain_flags = r33_frame(lost, out[1], plain, -1);
            assert(flags == plain_flags && (flags & MBE_PROCESS_FLAG_REPEAT) != 0u);
            assert(f < 3 || (flags & MBE_PROCESS_FLAG_MUTE) != 0u);
            (void)flags;
            (void)plain_flags;
            assert(same_bits(&s[0].PHIl[0], &returned[c], 1) && same_bits(&s[2].PHIl[0], &returned[c], 1));
            uint32_t history;
            memcpy(&history, &s[1].PHIl[0], sizeof(history));
            assert(history == 0u);
            (void)history;
            assert(same_bits(out[0], out[1], 160));
            assert(same_bits(&s[2].noiseOverlap[TEST_ROW_SLOT], &plain[2].noiseOverlap[TEST_ROW_SLOT], 1));
            for (int i = 0; i < 3; ++i) {
                assert(same_state_but_mark(&s[i], &plain[i]));
            }
        }
    }
}

/*
 * What is not promised: a caller's state that holds a word on the band-grid
 * model of its code, or the word in slot 37 with such a last model, is to the
 * library the history of a frame of that row, which its bits never held. The
 * representation cannot tell the two apart (and every code shares the one grid
 * model of 56 bands). After a frame of row 16 at b0 40, the enhanced model set
 * to the grid model of code 40 with the word of row 20 at code 40: the erasure
 * after it repeats a pulsed-row frame (the held word in the returned states,
 * its samples other than the same stream's without the word: 159 of 160 in
 * dev-debug); the same grid model with no word but that word in slot 37: the
 * next frame of row 16 plays the last own model's pulse (14 samples in
 * dev-debug). Pinned as the limit of the representation.
 */
static void
test_r33_forged_history_plays(void) {
    char frame[49], lost[49];
    set_ambe2450(frame, 40, 16);
    set_ambe2450(lost, 121, 0);
    float w0;
    int L;
    r33_grid(40, &w0, &L);
    for (int slot = 0; slot < 2; ++slot) {
        mbe_parms s[3], plain[3];
        float out[2][160];
        mbe_initMbeParms(&s[0], &s[1], &s[2]);
        (void)r33_frame(frame, out[0], s, 0);
        s[2].w0 = w0;
        s[2].L = L;
        memcpy(plain, s, sizeof(plain));
        if (slot) {
            s[2].noiseOverlap[TEST_ROW_SLOT] = (float)test_row_word(20, 40, 0);
        } else {
            s[2].PHIl[0] = (float)test_row_word(20, 40, 0);
        }
        (void)r33_frame(slot ? frame : lost, out[0], s, -1);
        (void)r33_frame(slot ? frame : lost, out[1], plain, -1);
        int differ = 0;
        for (int n = 0; n < 160; ++n) {
            differ += !same_bits(&out[0][n], &out[1][n], 1);
        }
        assert(differ > 0);
        assert(slot || (holds_word(&s[0].PHIl[0], 20, 40, 1) && holds_word(&s[2].PHIl[0], 20, 40, 1)));
        (void)differ;
    }
}

/*
 * The cap on a pulsed band's magnitude. A grid model of row 24 at code 30
 * (every channel pulsed in both halves) with every Ml at 1e30, the largest
 * magnitude a model takes, after a frame of no amplitude: its own model's
 * pulsed bands take 1e30 divided by the unvoiced factor, over the cap, and so
 * the cap itself; the mid-frame model, between a silent frame and this one,
 * has no amplitude. The frame (no unvoiced part) is the independent rendering
 * of the own model's pulse at the capped magnitude
 * (reference_pulsed_magnitude(), which states the library's arithmetic), to a
 * thousandth of its peak; the models are the library's
 * (mbe_subframe_own_model()), the phases the test's own.
 */
static void
test_r33_pulsed_magnitude_cap(void) {
    float w0;
    int L;
    r33_grid(30, &w0, &L);
    mbe_parms last, model;
    float out[160];
    fresh_stream(&last);
    blank_model(&model, 125.0, L, 0, 1.0f);
    model.w0 = w0;
    for (int l = 1; l <= L; ++l) {
        model.Ml[l] = 1.0e30f;
        model.log2Ml[l] = (float)(0.3 * sin(0.9 * l));
    }
    model.PHIl[0] = (float)test_row_word(24, 30, 0);
    struct mbe_subframe_model own;
    mbe_parms cur = with_model(&last, &model);
    cur.PHIl[0] = model.PHIl[0];
    mbe_subframe_own_model(&cur, &own);
    int pulsed[57];
    const int any_pulsed = reference_row_bands(&own, 24, 0, pulsed);
    assert(any_pulsed);
    (void)any_pulsed;
    double phase[57], want[160] = {0.0};
    reference_own_phases(&cur, MBE_VOICED_SYNTHESIS_DVSI, phase);
    /* A fresh stream's corner, 110 Hz, and rate 33's band response (its
     * filter's ratio to the filter over time). */
    const struct reference_band band = {2, 110.0};
    reference_row_render(want, &own, &band, pulsed, phase, 2, reference_row_time(24, 30, 0, 2));
    next_frame_with_word(out, &last, &model, 0, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450);
    double peak = 0.0;
    for (int n = 0; n < 160; ++n) {
        peak = running_max(peak, fabs(want[n]));
    }
    assert(peak > 1.0e30);
    for (int n = 0; n < 160; ++n) {
        assert(fabs((double)out[n] - want[n]) <= 1.0e-3 * peak);
    }
}

/*
 * The pulse times bit for bit, where the test can reproduce the library's
 * arithmetic (PULSE_REPLICA_EXACT; elsewhere the library and this test may
 * round apart, and a tolerance cannot tell the times in float from the times
 * in double). A replica of the library's float rendering of one
 * pulse (prepare_render_dvsi(), start_oscillators(), render_pulse() and
 * response_window() in mbe_subframe.c, op for op), fed the time the rule gives,
 * formed in double and rounded to float once, reproduces the library's frame
 * sample for sample. Taken from the library: the three models
 * (mbe_subframe_own_model(), mbe_subframe_mid_model()), their pulsed bands
 * chosen here as the rule says, and the helpers the rendering itself calls
 * (mbe_sincosf(), mbe_low_band_dvsi_gain(), mbe_low_band_dvsi_phase(),
 * mbe_low_cut_gain(), at a fresh stream's corner, 110 Hz: no frame of these
 * streams has a voiced band, so the tracker stays where it starts). Every row at every
 * code after a frame with no voiced band and no pulse, and the plain frame
 * after it, which plays the rest of an own pulse that falls past the frame;
 * every pair sounds in one of the two. Computing the grid rows' times in float,
 * which gives other floats at 132 of rows 24 and 25's 480 time evaluations (and
 * the single law's at 212 of its 360), moves samples here.
 */
struct exact_render {
    int count;
    float w0, period;
    float real[56], imag[56], step_c[56], step_s[56];
    short harmonic[56];
};

/* prepare_render_ratio() (the rate-33 rendering's) op for op, at the corner
 * `corner`. */
static void
exact_prepare(const struct mbe_subframe_model* model, const int pulsed[57], float corner, struct exact_render* r) {
    const float hz_per_harmonic = mbe_round_to_float(model->w0 * (8000.0f / (2.0f * (float)M_PI)));
    const float factor = mbe_round_to_float(MBE_UNVOICED_MAGNITUDE_FACTOR / sqrtf(model->w0));
    r->count = 0;
    r->w0 = model->w0;
    r->period = (2.0f * (float)M_PI) / model->w0;
    for (int l = 1; l <= model->L; l++) {
        const float w = model->w0 * (float)l;
        if (!pulsed[l] || !(w < (float)M_PI)) {
            continue;
        }
        const double magnitude = (double)model->magnitude[l] / (double)factor;
        const float m = (magnitude < (double)1.0e30f) ? (float)magnitude : 1.0e30f;
        const float hz = mbe_round_to_float(hz_per_harmonic * (float)l);
        const float cut = mbe_low_cut_gain(hz, corner);
        float ratio_gain, ratio_phase;
        mbe_low_band_dvsi_ratio(hz, &ratio_gain, &ratio_phase);
        const float amplitude = 2.0f * m * 1.0f * ratio_gain * cut;
        const int k = r->count++;
        float sn, cs;
        mbe_sincosf(model->phase[l] + ratio_phase, &sn, &cs);
        r->real[k] = amplitude * cs;
        r->imag[k] = amplitude * sn;
        mbe_sincosf(w, &r->step_s[k], &r->step_c[k]);
        r->harmonic[k] = (short)l;
    }
}

static float
exact_window(float t, float period) {
    float sn, cs;
    if (t < 16.0f) {
        mbe_sincosf((float)M_PI * (t / 16.0f), &sn, &cs);
        return 0.5f * (1.0f - cs);
    }
    if (t < period) {
        return 1.0f;
    }
    mbe_sincosf((float)M_PI * ((t - period) / 16.0f), &sn, &cs);
    return 0.5f * (1.0f + cs);
}

static void
exact_pulse(float* out, const struct exact_render* r, float pulse, int rising) {
    const float last = pulse + r->period + 16.0f;
    float real[56], imag[56];
    int first = (pulse > 0.0f) ? (int)ceilf(pulse) : 0;
    if (r->count == 0 || !(last > 0.0f) || first >= 80) {
        return;
    }
    float turn_s, turn_c, sn = 0.0f, cs = 1.0f;
    int harmonic = 0;
    const float t = (float)first - pulse;
    mbe_sincosf(r->w0 * (t - 16.0f), &turn_s, &turn_c);
    for (int k = 0; k < r->count; k++) {
        for (; harmonic < r->harmonic[k]; harmonic++) {
            const float next = (cs * turn_c) - (sn * turn_s);
            sn = (sn * turn_c) + (cs * turn_s);
            cs = next;
        }
        real[k] = (r->real[k] * cs) - (r->imag[k] * sn);
        imag[k] = (r->imag[k] * cs) + (r->real[k] * sn);
    }
    for (int n = first; n < 80 && (float)n < last; n++) {
        const float fade = (float)n * (1.0f / 80.0f);
        float sum = 0.0f;
        for (int k = 0; k < r->count; k++) {
            sum += real[k];
            const float next = (real[k] * r->step_c[k]) - (imag[k] * r->step_s[k]);
            imag[k] = (imag[k] * r->step_c[k]) + (real[k] * r->step_s[k]);
            real[k] = next;
        }
        out[n] += exact_window((float)n - pulse, r->period) * (rising ? fade : (1.0f - fade)) * sum;
    }
}

static void
test_r33_pulse_times_by_bits(void) {
    const enum mbe_voiced_synthesis r33 = MBE_VOICED_SYNTHESIS_DVSI_AMBE2450;
    mbe_parms last, plain;
    float out[160];
    fresh_stream(&last);
    blank_model(&plain, 125.0, 30, 0, 8.0f);
    next_frame_as(out, &last, &plain, 0, r33);
    int checked = 0, heard = 0;
    for (int row = 18; row <= 31; ++row) {
        for (int b0 = 0; b0 < 120; ++b0) {
            float w0;
            int L;
            mbe_parms model, state = last;
            r33_grid(b0, &w0, &L);
            blank_model(&model, 125.0, L, 0, 8.0f);
            model.w0 = w0;
            shape_model(&model, (size_t)b0);
            model.PHIl[0] = (float)test_row_word(row, b0, 0);
            mbe_parms cur = with_model(&last, &model);
            cur.PHIl[0] = model.PHIl[0];
            struct mbe_subframe_model models[3];
            mbe_subframe_mid_model(&last, &cur, 0, MBE_SYNTHESIS_CONTINUES, r33, &models[1]);
            mbe_subframe_own_model(&cur, &models[2]);
            int pulsed[3][57];
            const int any_mid = reference_row_bands(&models[1], row, 1, pulsed[1]);
            const int any_own = reference_row_bands(&models[2], row, 0, pulsed[2]);
            struct exact_render render[3];
            exact_prepare(&models[1], pulsed[1], MBE_LOW_CUT_START_HZ, &render[1]);
            exact_prepare(&models[2], pulsed[2], MBE_LOW_CUT_START_HZ, &render[2]);
            const float t1 = (float)reference_row_time(row, b0, 0, 1);
            const float t2 = (float)reference_row_time(row, b0, 0, 2);
            float want[160] = {0.0f};
            if (any_mid) {
                exact_pulse(want, &render[1], t1, 1);
                exact_pulse(want + 80, &render[1], t1 - 80.0f, 0);
            }
            if (any_own) {
                exact_pulse(want + 80, &render[2], t2 - 80.0f, 1);
            }
            /* The frame, then a plain frame after it, in which the frame's own
             * model plays the rest of its pulse falling, at its time less 160
             * (formed as every time is, in double and rounded once). */
            float next_want[160] = {0.0f}, next_out[160];
            if (any_own) {
                exact_pulse(next_want, &render[2], (float)reference_row_time(row, b0, 0, 0), 0);
            }
            next_frame_with_word(out, &state, &model, 0, r33);
            next_frame_as(next_out, &state, &plain, 0, r33);
            /* Elsewhere (fast-math, optimized x87, contracted multiply-adds)
             * the library may order or round the oscillators' sums otherwise:
             * within a thousandth of the pair's peak, a tolerance relative to
             * the parts, which the float-times mutation passes. */
            float peak = 0.0f;
            for (int n = 0; n < 160; ++n) {
                peak = running_maxf(peak, fmaxf(fabsf(want[n]), fabsf(next_want[n])));
            }
            for (int n = 0; n < 160; ++n) {
                if (PULSE_REPLICA_EXACT) {
                    assert(same_bits(&out[n], &want[n], 1) && same_bits(&next_out[n], &next_want[n], 1));
                } else {
                    assert(fabsf(out[n] - want[n]) <= 1.0e-3f * peak
                           && fabsf(next_out[n] - next_want[n]) <= 1.0e-3f * peak);
                }
            }
            checked += any_mid || any_own;
            heard += peak > 1.0f;
        }
    }
    assert(checked == 14 * 120 && heard == 14 * 120);
    (void)checked;
    (void)heard;
}

/* ---- DVSI's low band: the tracker, the corner, the cut ---- */

/* The low cut's slots of a state, as floats. */
static float
stored_track(const mbe_parms* mp) {
    return mp->noiseOverlap[MBE_LOW_CUT_TRACK_SLOT];
}

static float
stored_corner(const mbe_parms* mp) {
    return mp->noiseOverlap[MBE_LOW_CUT_CORNER_SLOT];
}

/* Whether a float is exactly `want`, by its bits. */
static int
is_value(float x, float want) {
    return same_bits(&x, &want, 1);
}

/* A float of the given bits. */
static float
float_of(uint32_t bits) {
    float value;
    memcpy(&value, &bits, sizeof(value));
    return value;
}

/* A stream's state with its low cut's slots set (and the subframe mark). */
static void
force_low_cut(mbe_parms* mp, float track, float corner) {
    mbe_subframe_state_adopt(mp);
    mp->noiseOverlap[MBE_LOW_CUT_TRACK_SLOT] = track;
    mp->noiseOverlap[MBE_LOW_CUT_CORNER_SLOT] = corner;
}

/* One frame of `model` (with its mark) after `last` in `rendering`, the voiced
 * part alone (no plan), at unit gain; the new state in `last`. */
static void
low_frame(float out[160], mbe_parms* last, const mbe_parms* model, enum mbe_voiced_synthesis rendering) {
    next_frame_as(out, last, model, 0, rendering);
}

/* A model of every kind the tracker's rule tells apart (kind 0..14), at 180
 * Hz but for the silence models (250 Hz) and the reserved code: see
 * test_low_cut_tracker(). */
static void
low_cut_kind(mbe_parms* model, int kind, enum mbe_voiced_synthesis rendering) {
    blank_model(model, 180.0, 21, 21, 10.0f);
    switch (kind) {
        case 1: model->Vl[21] = 0; break;                              /* the top band unvoiced */
        case 2: model->Vl[1] = 0; break;                               /* the bottom one */
        case 3: model->Vl[10] = 0; break;                              /* one in the middle */
        case 4: model->Vl[7] = 2; break;                               /* a band with no state */
        case 5: set_model(model, 180.0, 21, 0, 10.0f); break;          /* no voiced band */
        case 6: mbe_set_frame_mark(model, MBE_FRAME_MARK_TONE); break; /* a tone model */
        case 7:
            mbe_set_frame_mark(model, MBE_FRAME_MARK_PREVIOUS_HELD); /* a silence mark, fully voiced */
            break;
        case 8: /* the AMBE silence model of the rendering, fully voiced (as adaptive smoothing can leave it) */
            set_model(model, 250.0, (rendering == MBE_VOICED_SYNTHESIS_DVSI) ? 14 : 15, 15, 1.6f);
            break;
        case 9: /* the silence pitch with the other AMBE codec's harmonic count, fully voiced */
            set_model(model, 250.0, (rendering == MBE_VOICED_SYNTHESIS_DVSI) ? 15 : 14, 15, 1.6f);
            break;
        case 10: /* a reserved code with no voiced band: D-STAR's pulsed state at b0 76, P25's at b0 140 */
            set_model(model, 125.0, 30, 0, 8.0f);
            model->w0 = decoded_pitch(rendering == MBE_VOICED_SYNTHESIS_DVSI,
                                      (rendering == MBE_VOICED_SYNTHESIS_DVSI) ? 76 : 140);
            model->L = (int)floor(0.9254 * M_PI / (double)model->w0);
            break;
        case 11: /* the same reserved code, every band voiced (as smoothing can leave it) */
            set_model(model, 125.0, 30, 56, 8.0f);
            model->w0 = decoded_pitch(rendering == MBE_VOICED_SYNTHESIS_DVSI,
                                      (rendering == MBE_VOICED_SYNTHESIS_DVSI) ? 76 : 140);
            model->L = (int)floor(0.9254 * M_PI / (double)model->w0);
            break;
        case 13: model->w0 = float_of(0x00000001u); break; /* a subnormal pitch, every band voiced */
        case 14: model->w0 = float_of(0x7F800000u); break; /* an infinite pitch, every band voiced */
        default: break;                                    /* 0, 12: fully voiced */
    }
}

/* Whether kind `kind` of low_cut_kind() moves the tracker in `rendering`, as
 * the rule states it: fully voiced speech (0, 12), a fully voiced reserved
 * code (11), the silence pitch with the other codec's count (9); the silence
 * mark (7) and the AMBE silence model (8) only in P25's rendering, which
 * replaces a voiced model's mark and has no silence model. */
static int
low_cut_kind_moves(int kind, enum mbe_voiced_synthesis rendering) {
    const int imbe = rendering == MBE_VOICED_SYNTHESIS_DVSI_IMBE;
    return kind == 0 || kind == 9 || kind == 11 || kind == 12 || ((kind == 7 || kind == 8) && imbe);
}

/*
 * The tracker's rule in D-STAR's, P25's and rate 33's renderings, and none in
 * ProVoice's: 110 Hz on a fresh state (the corner the first frame applies too);
 * a fully voiced frame moves it by the rule (track_is(): the step in double,
 * rounded once), the corner the frame stores being the one it applied, min of
 * the tracker before it and 200 Hz; the kinds of low_cut_kind() move it or
 * leave it as low_cut_kind_moves() says (one band unvoiced at the top, at the
 * bottom or in the middle, a band with no state, no voiced band, a tone model,
 * a reserved code with no voiced band leave it; a silence mark on a fully
 * voiced model and the AMBE silence model of the rendering, fully voiced, leave
 * it but in P25's rendering; the silence pitch with the other codec's harmonic
 * count and a fully voiced model at a reserved code move it), and advancing
 * each (mbe_advance_subframes(), a frame the core mutes) leaves the tracker and
 * the corner where rendering it does. Above 200 Hz the corner stands at the
 * ceiling while the tracker goes on (a stream at 252 Hz takes the tracker past
 * 240), and coming down to 180 Hz the corner stays at 200 (a plateau) until the
 * tracker falls under it. A caller's pitch outside the codecs' keeps the
 * tracker within 50 to 500 Hz. ProVoice's rendering stores 0 in both slots.
 */
static void
test_low_cut_tracker(enum mbe_voiced_synthesis rendering) {
    const int dvsi = reference_dvsi_band(rendering);
    float out[160];
    mbe_parms last, model;
    fresh_stream(&last);
    blank_model(&model, 150.0, 26, 0, 8.0f);
    low_frame(out, &last, &model, rendering);
    const float fresh = dvsi ? 110.0f : 0.0f;
    assert(same_bits(&last.noiseOverlap[MBE_LOW_CUT_TRACK_SLOT], &fresh, 1));
    assert(same_bits(&last.noiseOverlap[MBE_LOW_CUT_CORNER_SLOT], &fresh, 1));

    for (int kind = 0; kind <= 14; ++kind) {
        low_cut_kind(&model, kind, rendering);
        const float before = stored_track(&last);
        /* Advanced from the same state, it stores what rendering stores. */
        mbe_parms advanced = with_model(&last, &model);
        mbe_set_frame_mark(&advanced, mbe_frame_mark(&model));
        mbe_advance_subframes(&advanced, &last, MBE_SYNTHESIS_CONTINUES, rendering);
        low_frame(out, &last, &model, rendering);
        assert(
            same_bits(&advanced.noiseOverlap[MBE_LOW_CUT_TRACK_SLOT], &last.noiseOverlap[MBE_LOW_CUT_TRACK_SLOT], 2));
        if (!dvsi) {
            assert(is_value(stored_track(&last), 0.0f) && is_value(stored_corner(&last), 0.0f));
            continue;
        }
        const float corner = (before < 200.0f) ? before : 200.0f;
        assert(same_bits(&last.noiseOverlap[MBE_LOW_CUT_CORNER_SLOT], &corner, 1));
        const int moves = low_cut_kind_moves(kind, rendering);
        assert(moves == reference_moves_tracker(&model, rendering));
        assert(track_is(stored_track(&last), before, &model, rendering));
        assert(moves ? !is_value(stored_track(&last), before)
                     : same_bits(&last.noiseOverlap[MBE_LOW_CUT_TRACK_SLOT], &before, 1));
    }

    /* The ceiling: the corner stands at 200 Hz while the tracker passes it. */
    blank_model(&model, 252.0, 14, 14, 10.0f);
    for (int f = 0; f < 80; ++f) {
        const float before = stored_track(&last);
        low_frame(out, &last, &model, rendering);
        if (dvsi) {
            assert(track_is(stored_track(&last), before, &model, rendering));
            assert(!is_value(stored_track(&last), before));
            const float corner = (before < 200.0f) ? before : 200.0f;
            assert(same_bits(&last.noiseOverlap[MBE_LOW_CUT_CORNER_SLOT], &corner, 1));
        }
    }
    if (dvsi) {
        assert(stored_track(&last) > 240.0f);
    }
    /* Down to 180 Hz: a plateau at the ceiling while the tracker comes down. */
    blank_model(&model, 180.0, 21, 21, 10.0f);
    int plateau = 0, below = 0;
    for (int f = 0; f < 80; ++f) {
        const float before = stored_track(&last);
        low_frame(out, &last, &model, rendering);
        if (!dvsi) {
            continue;
        }
        assert(track_is(stored_track(&last), before, &model, rendering));
        if (before > 200.0f) {
            assert(is_value(stored_corner(&last), 200.0f));
            plateau++;
        } else {
            assert(same_bits(&last.noiseOverlap[MBE_LOW_CUT_CORNER_SLOT], &before, 1));
            below++;
        }
    }
    assert(!dvsi || (plateau >= 5 && below >= 5));

    /* A caller's pitch outside the codecs' keeps the tracker within 50..500 Hz. */
    blank_model(&model, 1000.0, 3, 3, 10.0f);
    for (int f = 0; f < 200; ++f) {
        low_frame(out, &last, &model, rendering);
    }
    assert(!dvsi || is_value(stored_track(&last), 500.0f));
    blank_model(&model, 40.0, 56, 56, 10.0f);
    for (int f = 0; f < 200; ++f) {
        low_frame(out, &last, &model, rendering);
    }
    assert(!dvsi || is_value(stored_track(&last), 50.0f));
}

/*
 * The tolerance's near-tie exception, bounded: the review's case (T 110 Hz,
 * pitch bits 0x3d8504c0, whose exact step lies 3.9e-8 of a spacing from the tie
 * between 108.825989 and 108.825996) is within TRACK_TIE_BAND, the only place
 * where track_is() accepts the float on the wrong side; a step 2e-7 of a
 * spacing from a tie is not. On this file's inputs, every tracker step that
 * moves the tracker and is compared up to here (the direct tests, the data
 * paths and the waveform streams: 741 of them) lies outside the band, so on them no
 * value an ulp off can pass by the exception.
 */
static void
test_low_cut_ties(void) {
    assert(g_track_steps > 700 && g_track_near_ties == 0);
    mbe_parms model;
    blank_model(&model, 108.0, 20, 20, 10.0f);
    model.w0 = float_of(0x3d8504c0u);
    const long before = g_track_near_ties;
    const float right = 108.82599639892578f, wrong = 108.82598876953125f;
    assert(track_is(right, 110.0f, &model, MBE_VOICED_SYNTHESIS_DVSI));
    assert(g_track_near_ties == before + 1);
    assert(MID_PITCH_INEXACT == track_is(wrong, 110.0f, &model, MBE_VOICED_SYNTHESIS_DVSI));
    g_track_near_ties = before;
}

/*
 * The tracker's range and the silence models: every pitch code of the three
 * codecs decodes to a fundamental from 50 to 500 Hz (mbe_low_band.h, the
 * range a stored tracker is read in: D-STAR b0 0..124, P25 b0 0..207, rate 33
 * b0 0..119 on every V/UV row (the pulsed rows' band grid, rows 18 to 31,
 * included) and its silence frames, b0 124 and 125 on rows 16 to 23 (under row
 * 16 the two codes are erasures that decode no model, as DVSI's decoder plays
 * them; from row 24 their bits make a tone frame of them), so that a tracker
 * moved only by the decoders' models stays inside it; and the AMBE silence
 * pitch, 2 pi / 32: D-STAR's b0 124
 * decodes to it with 14 harmonics, rate 33's b0 124 and 125 with 15 (and the
 * silence mark), and no voice code of either codec decodes to that pitch at
 * any harmonic count (the pitch alone, by bit pattern).
 */
static void
test_low_cut_range(void) {
    const float silence = (float)(2.0 * M_PI / 32.0);
    for (int b0 = 0; b0 <= 124; ++b0) {
        for (int b1 = 0; b1 < 16; ++b1) {
            char ambe_d[49];
            mbe_parms cur, prev, enhanced;
            mbe_initMbeParms(&cur, &prev, &enhanced);
            set_ambe2400(ambe_d, b0, b1);
            const int status = mbe_decodeAmbe2400Parms(ambe_d, &cur, &prev);
            assert(status == 0);
            (void)status;
            const double f0 = (double)cur.w0 * 8000.0 / (2.0 * M_PI);
            assert(f0 >= 50.0 && f0 <= 500.0);
            assert((b0 == 124) == same_bits(&cur.w0, &silence, 1));
            assert(b0 != 124 || cur.L == 14);
        }
    }
    for (int b0 = 0; b0 <= 207; ++b0) {
        const double f0 = (double)decoded_pitch(0, b0) * 8000.0 / (2.0 * M_PI);
        assert(f0 >= 50.0 && f0 <= 500.0);
    }
    for (int row = 0; row < 32; ++row) {
        /* b0 124 and 125 with rows 24 to 31 set the first six bits of u0: tone frames. */
        for (int b0 = 0; b0 <= ((row < 24) ? 125 : 119); b0 += ((b0 == 119) ? 5 : 1)) {
            char ambe_d[49];
            mbe_parms cur, prev, enhanced;
            mbe_initMbeParms(&cur, &prev, &enhanced);
            set_ambe2450(ambe_d, b0, row);
            const int status = mbe_decodeAmbe2450Parms(ambe_d, &cur, &prev);
            if (b0 >= 124 && row < 16) {
                assert(status == MBE_AMBE2450_FRAME_ERASURE);
                assert(mbe_classifyAmbe2450Frame(ambe_d) == MBE_AMBE2450_FRAME_ERASURE);
                continue;
            }
            assert(status == MBE_AMBE2450_FRAME_VOICE);
            (void)status;
            const double f0 = (double)cur.w0 * 8000.0 / (2.0 * M_PI);
            assert(f0 >= 50.0 && f0 <= 500.0);
            const int is_silence = b0 >= 124;
            assert(!is_silence || mbe_classifyAmbe2450Frame(ambe_d) == MBE_AMBE2450_FRAME_SILENCE);
            assert(is_silence == same_bits(&cur.w0, &silence, 1));
            assert(!is_silence || (cur.L == 15 && mbe_frame_mark(&cur) == MBE_FRAME_MARK_PREVIOUS_HELD));
        }
    }
}

/*
 * The cut's knee: mbe_low_cut_gain() is exactly 1 at the corner and above it,
 * (f / corner)^2 in double rounded once under it, a float under 1 a float
 * above f; and through the rendering, a fully voiced 120 Hz stream whose
 * tracker is forced to its fundamental as the renderer forms it
 * (reference_knee_hz()) plays the same bits as with the tracker forced to
 * 50 Hz (no cut) and with it forced to the float under the fundamental; with
 * the float above it, harmonic 1 is cut and the frame plays otherwise.
 */
static void
test_low_cut_knee(void) {
    const float hz = 137.5f;
    const float at = mbe_low_cut_gain(hz, hz), above = mbe_low_cut_gain(hz, nextafterf(hz, 0.0f));
    const float under = mbe_low_cut_gain(hz, nextafterf(hz, INFINITY)), deep = mbe_low_cut_gain(hz, 200.0f);
    const float high = mbe_low_cut_gain(250.0f, 200.0f);
    assert(is_value(at, 1.0f) && is_value(above, 1.0f) && is_value(high, 1.0f));
    assert(under < 1.0f && under > 0.9999f);
    assert(is_value(deep, (float)((137.5 / 200.0) * (137.5 / 200.0))));

    mbe_parms model;
    blank_model(&model, 120.0, 30, 30, 12.0f);
    const float knee = reference_knee_hz(model.w0, 1);
    const float corners[4] = {knee, 50.0f, nextafterf(knee, 0.0f), nextafterf(knee, INFINITY)};
    float out[4][160];
    for (int c = 0; c < 4; ++c) {
        mbe_parms last;
        fresh_stream(&last);
        last.w0 = model.w0;
        last.L = model.L;
        memcpy(last.Vl, model.Vl, sizeof(last.Vl));
        copy_amplitudes(&last, &model);
        force_low_cut(&last, corners[c], corners[c]);
        low_frame(out[c], &last, &model, MBE_VOICED_SYNTHESIS_DVSI);
    }
    assert(same_bits(out[0], out[1], 160));
    assert(same_bits(out[2], out[1], 160));
    assert(!same_bits(out[3], out[1], 160));
}

/*
 * The cut's level: a steady fully voiced 100 Hz stream (125 Hz in P25's) in
 * each of D-STAR's, P25's and rate 33's renderings, its tracker forced before every frame to
 * 150 Hz (and the stored corner with it), against the same stream forced to
 * 50 Hz, under every harmonic. Harmonic 1, under the corner, plays at
 * (f / 150)^2 of its uncut level (f as the renderer forms it), measured by the
 * component at its frequency over eight frames, 1280 samples, 16 periods (20
 * at 125 Hz; a measure
 * whose leakage from the other harmonics is nil, the window holding whole
 * periods of each: within 1e-6 here), to 1e-4; every other harmonic, at
 * 200 Hz or above, is untouched bit for bit: with harmonic 1's amplitude 0,
 * the two streams play the same samples. The state keeps the decoded
 * amplitudes: the cut belongs to the rendering.
 */
static void
test_low_cut_level(enum mbe_voiced_synthesis rendering) {
    static float out[2][2][10 * 160];
    mbe_parms model;
    /* P25's at 125 Hz, 2^-6 cycle per sample, whose square's mantissa is 1:
     * there its floored parabola gives the frame's own pitch back at
     * mid-frame (2^19 times the root is 8192 and 2.3e-4), so that the stream
     * stays steady; 20 periods in the 1280 samples. */
    const int p25 = rendering == MBE_VOICED_SYNTHESIS_DVSI_IMBE;
    const double hz = p25 ? 125.0 : 100.0;
    blank_model(&model, hz, p25 ? 29 : 37, p25 ? 29 : 37, 12.0f);
    for (int quiet = 0; quiet < 2; ++quiet) {
        mbe_parms frame = model;
        if (quiet) {
            set_amplitude(&frame, 1, 0.0f);
        }
        for (int forced = 0; forced < 2; ++forced) {
            const float corner = forced ? 150.0f : 50.0f;
            mbe_parms last;
            fresh_stream(&last);
            for (int f = 0; f < 10; ++f) {
                force_low_cut(&last, corner, corner);
                next_frame_as(out[quiet][forced] + ((size_t)f * 160u), &last, &frame, 0, rendering);
                /* The stored model keeps its amplitudes. */
                assert(same_bits(last.Ml, frame.Ml, 57));
            }
        }
    }
    const double f = (double)reference_knee_hz(model.w0, 1);
    const double want = (f / 150.0) * (f / 150.0);
    const double cut = component_amplitude(out[0][1] + 320, 1280, hz);
    const double uncut = component_amplitude(out[0][0] + 320, 1280, hz);
    assert(uncut > 1.0 && fabs(cut / uncut - want) < 1.0e-4);
    assert(same_bits(out[1][0], out[1][1], 10 * 160));
    assert(!same_bits(out[0][0], out[0][1], 10 * 160));
}

/*
 * The cut on the unvoiced bands through the rendering: a frame with no voiced
 * band, its tracker forced to 190 Hz, plays exactly what the library's unvoiced
 * synthesis (mbe_synthesizeUnvoicedSubframes(), whose bins the equations of
 * test_unvoiced_subframes.c pin) plays for the frame's mid-frame and own models
 * (mbe_subframe_mid_model(), mbe_subframe_own_model()) under DVSI's filter and
 * a cut at 190 Hz in both subframes; ProVoice's rendering, the second-order
 * filter and no cut.
 */
static void
test_low_cut_unvoiced_frame(enum mbe_voiced_synthesis rendering) {
    mbe_fft_plan* plan = mbe_fft_plan_alloc();
    assert(plan != NULL);
    mbe_parms last, model;
    fresh_stream(&last);
    set_model(&last, 133.0, 27, 0, 30.0f);
    blank_model(&model, 117.0, 31, 0, 40.0f);
    shape_model(&model, 3);
    force_low_cut(&last, 190.0f, 170.0f);
    last.noiseSeed = 1234.0f;
    mbe_parms cur = with_model(&last, &model);
    mbe_parms expected = cur, before = last;
    float out[160] = {0.0f}, want[160] = {0.0f};
    mbe_synthesize_subframes(out, &cur, &last, plan, 1.0f, MBE_SYNTHESIS_CONTINUES, rendering);

    struct mbe_subframe_model models[3];
    mbe_subframe_mid_model(&before, &expected, 0, MBE_SYNTHESIS_CONTINUES, rendering, &models[1]);
    mbe_subframe_rendered_own_model(&expected, rendering, &models[2]);
    struct mbe_unvoiced_subframe sub[2];
    memset(sub, 0, sizeof(sub));
    for (int k = 0; k < 2; ++k) {
        sub[k].w0 = models[k + 1].w0;
        sub[k].L = models[k + 1].L;
        sub[k].dvsi_low_band = reference_dvsi_band(rendering);
        sub[k].cut_hz = sub[k].dvsi_low_band ? 190.0f : 0.0f;
        for (int l = 1; l <= sub[k].L; ++l) {
            if (models[k + 1].voiced[l] == 0) {
                sub[k].amplitude[l] = MBE_UNVOICED_SUBFRAME_SCALE * models[k + 1].magnitude[l];
            }
        }
    }
    mbe_synthesizeUnvoicedSubframes(want, &expected, &before, plan, &sub[0], &sub[1]);
    assert(same_bits(out, want, 160));
    mbe_fft_plan_free(plan);
}

/*
 * The low cut's slots as untrusted caller state, D-STAR's rendering: every
 * float class and both neighbours of every bound the library reads, in the
 * tracker's slot (read from 50 to 500 Hz, else a fresh stream's 110) and in the
 * corner's (read from 50 to 200 Hz, else the corner this frame applies), play
 * exactly as the state holding the value they read as, and store what that
 * state stores; every value read, the bounds 50 and 500 (tracker), 50 and 200
 * (corner) among them, plays otherwise than the value a rejected one falls back
 * to (110, and 160 for the corner: the last frame's own model, at 45 Hz and its
 * harmonics, lies across both corners, so a corner of 50 cuts harmonic 1
 * alone and 160 three); a state without the subframe mark reads neither (as a
 * fresh one); a state the TIA-102.BABA rendering wrote (its noise samples in
 * those elements) reads as a fresh one; ProVoice's rendering reads neither
 * slot and stores 0 in both, whatever they held. The frame's harmonics lie
 * under every corner a value can choose, so that a corner read otherwise
 * sounds.
 */
static void
test_untrusted_low_cut(void) {
    static const uint32_t values[] = {0x00000000u, 0x80000000u, 0x7FC00000u, 0xFFC00000u, 0x7F800001u, 0x7F800000u,
                                      0xFF800000u, 0x00000001u, 0x007FFFFFu, 0x00800000u, 0x42480000u, 0x4247FFFFu,
                                      0x42480001u, 0x43FA0000u, 0x43F9FFFFu, 0x43FA0001u, 0x43480000u, 0x4347FFFFu,
                                      0x43480001u, 0x42DC0000u, 0x7F7FFFFFu, 0xC2DC0000u, 0x3F800000u, 0x474F8400u};
    mbe_parms model, base;
    int accepted = 0;
    blank_model(&model, 70.0, 52, 52, 12.0f);
    fresh_stream(&base);
    set_model(&base, 45.0, 51, 51, 12.0f);
    for (int slot = 0; slot < 2; ++slot) {
        for (size_t i = 0; i < sizeof(values) / sizeof(values[0]); ++i) {
            const float value = float_of(values[i]);
            const float low = 50.0f, high = slot ? 200.0f : 500.0f;
            uint32_t low_bits, high_bits;
            memcpy(&low_bits, &low, sizeof(low_bits));
            memcpy(&high_bits, &high, sizeof(high_bits));
            const int valid = values[i] >= low_bits && values[i] <= high_bits;
            mbe_parms forged = base, canonical = base;
            float a[160], b[160];
            if (slot == 0) {
                force_low_cut(&forged, value, 150.0f);
                force_low_cut(&canonical, valid ? value : 110.0f, 150.0f);
            } else {
                force_low_cut(&forged, 160.0f, value);
                force_low_cut(&canonical, 160.0f, valid ? value : 160.0f);
            }
            low_frame(a, &forged, &model, MBE_VOICED_SYNTHESIS_DVSI);
            low_frame(b, &canonical, &model, MBE_VOICED_SYNTHESIS_DVSI);
            assert(all_finite(a, 160));
            assert(same_bits(a, b, 160));
            assert(same_bits(forged.noiseOverlap, canonical.noiseOverlap, 96));
            /* A value read is not the fallback: where the two differ, a frame
             * whose harmonics lie between them plays otherwise (so that the
             * library and this test cannot fall back together unnoticed). */
            const float fallback = slot ? 160.0f : 110.0f;
            if (valid && !is_value(value, fallback)) {
                mbe_parms fell = base;
                float c[160];
                if (slot == 0) {
                    force_low_cut(&fell, fallback, 150.0f);
                } else {
                    force_low_cut(&fell, 160.0f, fallback);
                }
                low_frame(c, &fell, &model, MBE_VOICED_SYNTHESIS_DVSI);
                assert(!same_bits(a, c, 160));
                accepted++;
            }
        }
    }
    /* 50, 500 (tracker) and 50, 200 (corner): the bounds themselves are read. */
    assert(accepted >= 6);
    /* Without the subframe mark: as a fresh state, whatever the slots hold. */
    mbe_parms unmarked = base, fresh = base;
    float a[160], b[160];
    memset(unmarked.noiseOverlap, 0, sizeof(unmarked.noiseOverlap));
    memset(fresh.noiseOverlap, 0, sizeof(fresh.noiseOverlap));
    unmarked.noiseOverlap[MBE_LOW_CUT_TRACK_SLOT] = 190.0f;
    unmarked.noiseOverlap[MBE_LOW_CUT_CORNER_SLOT] = 180.0f;
    low_frame(a, &unmarked, &model, MBE_VOICED_SYNTHESIS_DVSI);
    low_frame(b, &fresh, &model, MBE_VOICED_SYNTHESIS_DVSI);
    assert(same_bits(a, b, 160) && same_bits(unmarked.noiseOverlap, fresh.noiseOverlap, 96));
    /* A state the TIA-102.BABA rendering wrote: its noise overlap is no tracker. */
    mbe_parms spec_cur = base, spec_prev = base;
    float scratch[160];
    for (int f = 0; f < 3; ++f) {
        mbe_synthesizeSpeechf(scratch, &spec_cur, &spec_prev);
        spec_prev = spec_cur;
    }
    assert(!mbe_subframe_state_is_marked(&spec_cur));
    /* Its noise samples in the slots (any of 0..53124: here not 0). */
    assert(!is_value(stored_track(&spec_cur), 0.0f));
    mbe_parms from_spec = spec_cur, from_zero = spec_cur;
    memset(from_zero.noiseOverlap, 0, sizeof(from_zero.noiseOverlap));
    low_frame(a, &from_spec, &model, MBE_VOICED_SYNTHESIS_DVSI);
    low_frame(b, &from_zero, &model, MBE_VOICED_SYNTHESIS_DVSI);
    assert(same_bits(a, b, 160) && same_bits(from_spec.noiseOverlap, from_zero.noiseOverlap, 96));
    assert(track_is(stored_track(&from_spec), 110.0f, &model, MBE_VOICED_SYNTHESIS_DVSI));
    /* ProVoice reads neither slot and stores 0 in both. */
    for (size_t i = 0; i < sizeof(values) / sizeof(values[0]); ++i) {
        mbe_parms forged = base, plain = base;
        force_low_cut(&forged, float_of(values[i]), float_of(values[(i + 7) % (sizeof(values) / sizeof(values[0]))]));
        force_low_cut(&plain, 0.0f, 0.0f);
        low_frame(a, &forged, &model, MBE_VOICED_SYNTHESIS_DVSI_PROVOICE);
        low_frame(b, &plain, &model, MBE_VOICED_SYNTHESIS_DVSI_PROVOICE);
        assert(same_bits(a, b, 160) && same_bits(forged.noiseOverlap, plain.noiseOverlap, 96));
        assert(is_value(stored_track(&forged), 0.0f) && is_value(stored_corner(&forged), 0.0f));
    }
}

/*
 * A state moved between renderings: P25's tracker, after fully voiced frames,
 * goes on in rate 33's and D-STAR's renderings (each a subframe rendering that
 * reads it by the same rule), ProVoice's leaves 0 in both slots, and the
 * rendering after it starts from a fresh stream's 110 Hz.
 */
static void
test_low_cut_between_renderings(void) {
    float out[160];
    mbe_parms last, model;
    fresh_stream(&last);
    blank_model(&model, 160.0, 23, 23, 12.0f);
    for (int f = 0; f < 40; ++f) {
        low_frame(out, &last, &model, MBE_VOICED_SYNTHESIS_DVSI_IMBE);
    }
    float track = stored_track(&last);
    assert(track > 150.0f);
    low_frame(out, &last, &model, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450);
    assert(track_is(stored_track(&last), track, &model, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450));
    track = stored_track(&last);
    low_frame(out, &last, &model, MBE_VOICED_SYNTHESIS_DVSI);
    assert(track_is(stored_track(&last), track, &model, MBE_VOICED_SYNTHESIS_DVSI));
    low_frame(out, &last, &model, MBE_VOICED_SYNTHESIS_DVSI_PROVOICE);
    assert(is_value(stored_track(&last), 0.0f) && is_value(stored_corner(&last), 0.0f));
    low_frame(out, &last, &model, MBE_VOICED_SYNTHESIS_DVSI_IMBE);
    assert(track_is(stored_track(&last), 110.0f, &model, MBE_VOICED_SYNTHESIS_DVSI_IMBE));
    assert(is_value(stored_corner(&last), 110.0f));
}

/* Through a codec's data path. */
enum low_path { LOW_DSTAR, LOW_P25, LOW_R33 };

enum low_expect { LOW_HOLDS, LOW_MOVES };

static enum mbe_voiced_synthesis
low_path_rendering(enum low_path path) {
    if (path == LOW_DSTAR) {
        return MBE_VOICED_SYNTHESIS_DVSI;
    }
    return (path == LOW_P25) ? MBE_VOICED_SYNTHESIS_DVSI_IMBE : MBE_VOICED_SYNTHESIS_DVSI_AMBE2450;
}

/* The tracker a stream's last synthesized state carries as the next frame
 * reads it: a fresh stream's 110 Hz before its first frame. */
static float
low_path_track(const mbe_parms* enhanced) {
    return mbe_subframe_state_is_marked(enhanced) ? stored_track(enhanced) : 110.0f;
}

/*
 * One frame of `bits` through a codec's data path (rate 33 with C0's error
 * count `c0_errors`, or none for -1), and the tracker the stream's last
 * synthesized state (prev_mp_enhanced, s[2]) carries after it: LOW_MOVES, the
 * rule's step (track_is()) from the tracker before on `model`, or, where
 * `model` is NULL, on s[2] as the frame leaves it (the model rendered or
 * advanced), a model the rule says moves it; LOW_HOLDS, the tracker before,
 * by its bits. The output is finite. Returns the result's flags.
 */
static unsigned
low_path_frame(enum low_path path, const char* bits, mbe_parms s[3], enum low_expect expect, const mbe_parms* model,
               int c0_errors) {
    const float before = low_path_track(&s[2]);
    float out[160];
    mbe_process_result result;
    mbe_initProcessResult(&result);
    int status;
    if (path == LOW_DSTAR) {
        status = mbe_processAmbe2400Dataf(out, &result, bits, &s[0], &s[1], &s[2]);
    } else if (path == LOW_P25) {
        status = mbe_processImbe4400Dataf(out, &result, bits, &s[0], &s[1], &s[2]);
    } else {
        if (c0_errors >= 0) {
            result.flags |= MBE_PROCESS_FLAG_C0_VALID;
            result.c0_errors = c0_errors;
        }
        status = mbe_processAmbe2450Dataf(out, &result, bits, &s[0], &s[1], &s[2]);
    }
    assert(status >= 0);
    (void)status;
    assert(all_finite(out, 160));
    const enum mbe_voiced_synthesis rendering = low_path_rendering(path);
    const mbe_parms* rendered = (model != NULL) ? model : &s[2];
    if (expect == LOW_MOVES) {
        assert(reference_moves_tracker(rendered, rendering));
        assert(track_is(stored_track(&s[2]), before, rendered, rendering));
        assert(!is_value(stored_track(&s[2]), before));
    } else {
        assert(mbe_subframe_state_is_marked(&s[2]) && is_value(stored_track(&s[2]), before));
    }
    return result.flags;
}

/* Whether every band of a model is voiced (as adaptive smoothing can leave a
 * frame decoded with none). */
static int
fully_voiced(const mbe_parms* mp) {
    for (int l = 1; l <= mp->L; ++l) {
        if (mp->Vl[l] != 1) {
            return 0;
        }
    }
    return mp->L >= 1;
}

/* Whether any band of a model is voiced. */
static int
low_any_voiced(const mbe_parms* mp) {
    for (int l = 1; l <= mp->L; ++l) {
        if (mp->Vl[l] == 1) {
            return 1;
        }
    }
    return 0;
}

/* A forged prediction history (prev_mp, s[1]) under which `bits` decode, by
 * the codec's public parameter decoder, to a flatter spectrum: the history's
 * log2Ml less the decoded shape over the prediction coefficient (D-STAR's 0.8,
 * P25's 0.65), at the decoded harmonic count (twice for a flat one, the first
 * decode reading the history at its own count). */
static void
low_flatten(enum low_path path, const char* bits, mbe_parms s[3]) {
    const double rho = (path == LOW_DSTAR) ? 0.8 : 0.65;
    mbe_parms cur = s[1], prev = s[1];
    const int status =
        (path == LOW_DSTAR) ? mbe_decodeAmbe2400Parms(bits, &cur, &prev) : mbe_decodeImbe4400Parms(bits, &cur, &prev);
    assert(status >= 0);
    (void)status;
    double mean = 0.0;
    for (int l = 1; l <= cur.L; ++l) {
        mean += (double)cur.log2Ml[l];
    }
    mean /= (double)cur.L;
    for (int l = 1; l <= cur.L; ++l) {
        s[1].log2Ml[l] -= (float)(((double)cur.log2Ml[l] - mean) / rho);
    }
    s[1].L = cur.L;
}

/* The error rate the next frame starts from (prev_mp's) and the local energy
 * adaptive smoothing starts from (prev_mp_enhanced's), at its floor: under an
 * error rate above 0.0125 the smoothing voices every band whose amplitude
 * passes 1.414 E^(3/8) (eq 112-113). */
static void
low_errors(mbe_parms s[3], float rate) {
    s[1].errorRate = rate;
    s[2].localEnergy = 10000.0f;
}

/* The silent copy of a model a mute's fade renders (ambe2450_fade_out_last()):
 * the model's pitch and voicing, no amplitude, no mark. */
static mbe_parms
low_silent_copy(const mbe_parms* model) {
    mbe_parms copy = *model;
    memset(copy.Ml, 0, sizeof(copy.Ml));
    mbe_set_frame_mark(&copy, MBE_FRAME_MARK_NONE);
    return copy;
}

/*
 * The tracker through D-STAR's data path, one row of the table of frame kinds
 * each (docs/dvsi-parity.md, "DVSI's low band"): fully voiced frames (b1 15)
 * move it and a frame with no voiced band (b1 0) leaves it; every lost frame
 * (b0 125) renders the repeated model and moves it as that model does, through
 * the repeat limit's mute (whose fade renders a silent copy of it, its voicing
 * kept) and the muted repeats after it; the first frame after the mute starts
 * from the resumed history in the last frame and moves it by its own model;
 * a frame the error level mutes is synthesized first and moves it; a tone's
 * first frame after an audible frame renders the repeat of that frame under it
 * into the stream's state (it moves it), after an inaudible one (muted by the
 * error level, or by the repeat limit) renders nothing (it holds), and the
 * tone frames after it hold.
 */
static void
test_low_cut_dstar_path(void) {
    char voiced[49], voiced2[49], unvoiced[49], lost[49], tone[49];
    mbe_parms s[3];
    set_ambe2400(voiced, 40, 15);
    set_ambe2400(voiced2, 20, 15);
    set_ambe2400(unvoiced, 40, 0);
    dstar_special_bits(lost, 125, 0);
    dstar_special_bits(tone, 126, 130);
    mbe_initMbeParms(&s[0], &s[1], &s[2]);
    for (int f = 0; f < 6; ++f) {
        (void)low_path_frame(LOW_DSTAR, voiced, s, LOW_MOVES, NULL, -1);
    }
    (void)low_path_frame(LOW_DSTAR, unvoiced, s, LOW_HOLDS, NULL, -1);
    for (int f = 0; f < 6; ++f) {
        (void)low_path_frame(LOW_DSTAR, voiced2, s, LOW_MOVES, NULL, -1);
    }
    int muted = 0;
    for (int f = 0; f < 6; ++f) {
        const unsigned flags = low_path_frame(LOW_DSTAR, lost, s, LOW_MOVES, NULL, -1);
        assert((flags & MBE_PROCESS_FLAG_REPEAT) != 0u);
        muted |= (flags & MBE_PROCESS_FLAG_MUTE) != 0u;
    }
    assert(muted);
    for (int f = 0; f < 3; ++f) {
        (void)low_path_frame(LOW_DSTAR, voiced, s, LOW_MOVES, NULL, -1);
    }
    /* A frame the error level mutes (hard decisions) is synthesized first. */
    s[1].PSIl[0] = 1000.0f;
    const unsigned level_flags = low_path_frame(LOW_DSTAR, voiced2, s, LOW_MOVES, NULL, -1);
    assert((level_flags & MBE_PROCESS_FLAG_MUTE) != 0u);
    s[0].PSIl[0] = s[1].PSIl[0] = s[2].PSIl[0] = 0.0f;
    /* A tone after that inaudible frame: no repeat under it, nothing rendered. */
    (void)low_path_frame(LOW_DSTAR, tone, s, LOW_HOLDS, NULL, -1);
    (void)low_path_frame(LOW_DSTAR, tone, s, LOW_HOLDS, NULL, -1);
    for (int f = 0; f < 2; ++f) {
        (void)low_path_frame(LOW_DSTAR, voiced, s, LOW_MOVES, NULL, -1);
    }
    /* A tone after an audible frame: the repeat under its first frame moves it. */
    (void)low_path_frame(LOW_DSTAR, tone, s, LOW_MOVES, NULL, -1);
    for (int f = 0; f < 3; ++f) {
        (void)low_path_frame(LOW_DSTAR, tone, s, LOW_HOLDS, NULL, -1);
    }
    (void)low_path_frame(LOW_DSTAR, voiced2, s, LOW_MOVES, NULL, -1);
    /* A tone after the repeat limit's mute: inaudible, it holds. */
    for (int f = 0; f < 5; ++f) {
        (void)low_path_frame(LOW_DSTAR, lost, s, LOW_MOVES, NULL, -1);
    }
    (void)low_path_frame(LOW_DSTAR, tone, s, LOW_HOLDS, NULL, -1);
    /* Lost frames after a single tone (index 20) render the tone's tail over a
     * silent copy of the last speech model (its voicing kept): each moves it;
     * after a dual tone (index 130) they go on playing the tone, holding it,
     * until the repeat limit's 4th frame fades the tone out over a muted repeat
     * of the speech model, which moves it, as do the muted repeats after it. */
    char single[49];
    dstar_special_bits(single, 126, 20);
    for (int dual = 0; dual < 2; ++dual) {
        mbe_initMbeParms(&s[0], &s[1], &s[2]);
        for (int f = 0; f < 3; ++f) {
            (void)low_path_frame(LOW_DSTAR, voiced, s, LOW_MOVES, NULL, -1);
        }
        (void)low_path_frame(LOW_DSTAR, dual ? tone : single, s, LOW_MOVES, NULL, -1);
        (void)low_path_frame(LOW_DSTAR, dual ? tone : single, s, LOW_HOLDS, NULL, -1);
        for (int f = 0; f < 5; ++f) {
            (void)low_path_frame(LOW_DSTAR, lost, s, (dual && f < 3) ? LOW_HOLDS : LOW_MOVES, NULL, -1);
        }
    }
}

/*
 * D-STAR's silence frame and reserved codes under the conditions in which
 * TIA-102.BABA's adaptive smoothing voices them throughout: an error rate of
 * 0.08, the highest gain (b2 63) and a prediction history that flattens the
 * frame's spectrum (low_flatten()). D-STAR's smoothing voices no band
 * (docs/dvsi-parity.md, "Rate 33 and D-STAR: adaptive smoothing voices no
 * band"), so b0 124 (the silence model, 250 Hz and 14 harmonics, with no
 * mark) comes out with no voiced band and leaves the tracker, as it does
 * without the errors, and a frame of no voiced band at reserved code b0 76
 * comes out with none and leaves it too (TIA-102.BABA's smoothing voiced it
 * throughout, and it moved the tracker). The same reserved code with b1 15,
 * which voices every band, moves it, by the rule on the model rendered. A
 * caller's PREVIOUS_HELD mark on the prediction history, which a lost frame
 * repeats, holds the tracker on a fully voiced repeat, where the same history
 * without the mark moves it.
 */
static void
test_low_cut_dstar_smoothed(void) {
    static const int gain_bits[6] = {6, 7, 8, 9, 42, 43};
    char voiced[49], silence[49], reserved[49], reserved_voiced[49], lost[49];
    set_ambe2400(voiced, 40, 15);
    set_ambe2400(silence, 124, 0);
    set_ambe2400(reserved, 76, 0);
    set_ambe2400(reserved_voiced, 76, 15);
    dstar_special_bits(lost, 125, 0);
    for (int i = 0; i < 6; ++i) {
        silence[gain_bits[i]] = 1;
        reserved[gain_bits[i]] = 1;
        reserved_voiced[gain_bits[i]] = 1;
    }
    /* 0: b0 124 under errors; 1: b0 76 b1 0 under errors; 2: b0 124 without
     * them; 3: b0 76 b1 15 under errors. */
    for (int which = 0; which < 4; ++which) {
        mbe_parms s[3];
        mbe_initMbeParms(&s[0], &s[1], &s[2]);
        for (int f = 0; f < 3; ++f) {
            (void)low_path_frame(LOW_DSTAR, voiced, s, LOW_MOVES, NULL, -1);
        }
        const char* bits = (which == 1) ? reserved : (which == 3) ? reserved_voiced : silence;
        if (which != 2) {
            /* Twice: the first at the history's own harmonic count. */
            low_flatten(LOW_DSTAR, bits, s);
            low_flatten(LOW_DSTAR, bits, s);
            low_errors(s, 0.08f);
        }
        if (which < 2) {
            /* The premise: TIA-102.BABA's smoothing (eqs 111-116) of the
             * frame's decoded, enhanced model, at the error rate the path
             * computes, voices it throughout. */
            mbe_parms model = s[0], history = s[1];
            const int kind = mbe_decodeAmbe2400Parms(bits, &model, &history);
            assert(kind >= 0);
            (void)kind;
            model.errorRate = (0.95f * s[1].errorRate);
            model.errorCountTotal = 0;
            const float rm0 = mbe_spectralAmpEnhanceWithRm0(&model, MBE_HIGH_BAND_GAIN_AMBE2400);
            mbe_applyAdaptiveSmoothingWithRm0Limit(&model, &s[2], rm0, MBE_AMPLITUDE_LIMIT_SPEC);
            assert(fully_voiced(&model));
        }
        (void)low_path_frame(LOW_DSTAR, bits, s, (which == 3) ? LOW_MOVES : LOW_HOLDS, NULL, -1);
        assert(fully_voiced(&s[2]) == (which == 3));
        assert((which == 3) || !low_any_voiced(&s[2]));
        assert(which % 2 == 1 || (s[2].L == 14 && reference_silence_model(&s[2], MBE_VOICED_SYNTHESIS_DVSI)));
    }
    for (int forged = 0; forged < 2; ++forged) {
        mbe_parms s[3];
        mbe_initMbeParms(&s[0], &s[1], &s[2]);
        for (int f = 0; f < 3; ++f) {
            (void)low_path_frame(LOW_DSTAR, voiced, s, LOW_MOVES, NULL, -1);
        }
        if (forged) {
            mbe_set_frame_mark(&s[1], MBE_FRAME_MARK_PREVIOUS_HELD);
        }
        (void)low_path_frame(LOW_DSTAR, lost, s, forged ? LOW_HOLDS : LOW_MOVES, NULL, -1);
        assert(fully_voiced(&s[2]));
    }
}

/*
 * The tracker through P25's data path: fully voiced frames (every band, b0 97)
 * move it; a frame the error rate mutes is advanced and moves it as rendering
 * would; lost frames (b0 220) repeat the last decoded model and move it, the
 * 4th muted and advanced, and the repeat limit's reset model (no voiced band)
 * leaves it; a frame with no voiced band leaves it. The reset model cannot be
 * voiced by adaptive smoothing: every amplitude 1, where the smoothing's
 * threshold is at least 1.414 E^(3/8) with E at least 10000, about 44.7 (eq
 * 112-113), so at error rates on both sides of each threshold (0.005 and
 * 0.0125 of the voicing threshold, 0.0875 of the mute), with the energy at its
 * floor and a loud prediction history, it plays with no voiced band and
 * leaves the tracker. A frame of no voiced band at reserved code b0 140 that
 * smoothing voices throughout (a loud flat spectrum under an error rate of
 * 0.05) moves it. A caller's PREVIOUS_HELD on the history a lost frame repeats
 * changes nothing: P25's rendering gives a voiced model its own mark first.
 */
static void
test_low_cut_p25_path(void) {
    char bits[88];
    mbe_parms s[3];
    uint32_t rng = 0x10203u;
    mbe_initMbeParms(&s[0], &s[1], &s[2]);
    for (int f = 0; f < 8; ++f) {
        p25_voiced_bits(bits, &rng, &s[1]);
        (void)low_path_frame(LOW_P25, bits, s, LOW_MOVES, NULL, -1);
    }
    p25_voiced_bits(bits, &rng, &s[1]);
    s[1].errorRate = 1.0f;
    const unsigned flags = low_path_frame(LOW_P25, bits, s, LOW_MOVES, NULL, -1);
    assert((flags & MBE_PROCESS_FLAG_MUTE) != 0u);
    s[1].errorRate = 0.0f;
    char lost[88] = {0};
    set_imbe_b0(lost, 220);
    for (int f = 0; f < 8; ++f) {
        (void)low_path_frame(LOW_P25, lost, s, (f < 4) ? LOW_MOVES : LOW_HOLDS, NULL, -1);
    }
    p25_unvoiced_bits(bits, 140, &rng, &s[1]);
    (void)low_path_frame(LOW_P25, bits, s, LOW_HOLDS, NULL, -1);
    p25_voiced_bits(bits, &rng, &s[1]);
    (void)low_path_frame(LOW_P25, bits, s, LOW_MOVES, NULL, -1);

    /* The reset model under every error rate. */
    static const float rates[] = {0.004f, 0.01f, 0.05f, 0.085f, 0.1f};
    for (size_t r = 0; r < sizeof(rates) / sizeof(rates[0]); ++r) {
        mbe_initMbeParms(&s[0], &s[1], &s[2]);
        for (int f = 0; f < 3; ++f) {
            p25_voiced_bits(bits, &rng, &s[1]);
            (void)low_path_frame(LOW_P25, bits, s, LOW_MOVES, NULL, -1);
        }
        for (int f = 0; f < 8; ++f) {
            low_errors(s, rates[r]);
            for (int l = 1; l <= 56; ++l) {
                s[1].log2Ml[l] = 30.0f;
            }
            /* Four repeats of the voiced model, then the reset model. */
            (void)low_path_frame(LOW_P25, lost, s, (f < 4) ? LOW_MOVES : LOW_HOLDS, NULL, -1);
            assert((f < 4) == low_any_voiced(&s[2]));
        }
    }
    /* A reserved code that smoothing voices throughout. */
    mbe_initMbeParms(&s[0], &s[1], &s[2]);
    for (int f = 0; f < 3; ++f) {
        p25_voiced_bits(bits, &rng, &s[1]);
        (void)low_path_frame(LOW_P25, bits, s, LOW_MOVES, NULL, -1);
    }
    {
        float logm[57];
        const unsigned char bands[12] = {0};
        for (int l = 0; l < 57; ++l) {
            logm[l] = 12.0f;
        }
        mbe_imbe4400_quantize_amplitudes(140, bands, logm, &s[1], 0, bits);
    }
    low_flatten(LOW_P25, bits, s);
    low_flatten(LOW_P25, bits, s);
    low_errors(s, 0.05f);
    (void)low_path_frame(LOW_P25, bits, s, LOW_MOVES, NULL, -1);
    assert(fully_voiced(&s[2]) && mbe_imbe4400_pulsed_code(s[2].w0) == 12);
    /* A forged PREVIOUS_HELD on the history a lost frame repeats (a voiced
     * decoded frame): replaced by the rendering, it moves. */
    p25_voiced_bits(bits, &rng, &s[1]);
    (void)low_path_frame(LOW_P25, bits, s, LOW_MOVES, NULL, -1);
    mbe_set_frame_mark(&s[1], MBE_FRAME_MARK_PREVIOUS_HELD);
    (void)low_path_frame(LOW_P25, lost, s, LOW_MOVES, NULL, -1);
    assert(mbe_frame_mark(&s[2]) == MBE_FRAME_MARK_ONSET_COLUMNS);
}

/*
 * The tracker through rate 33's data path: fully voiced frames (V/UV row 0)
 * move it; a silence frame (b0 124) leaves it; lost frames (C0 with four
 * errors) repeat the last model and move it, and the repeat limit's mute fades
 * that model out (a silent copy, its voicing kept: it moves it once more),
 * after which muted frames render nothing; the frame after the mute starts
 * from silence and moves it by its own model; a tone's first frame leaves it
 * (the repeat of the last frame it crossfades with is rendered in a scratch
 * state, ambe3600x2450.c, and the stream's last synthesized frame stays the
 * last speech frame), as do the tone frames after it and a lost frame under the
 * tone, and the frame after the tone starts from silence and moves it.
 */
static void
test_low_cut_r33_path(void) {
    char voiced[49], voiced2[49], silence[49], tone[49] = {0};
    mbe_parms s[3];
    set_ambe2450(voiced, 40, 0);
    set_ambe2450(voiced2, 70, 0);
    set_ambe2450(silence, 124, 16);
    r33_tone_bits(tone, 132, 100);
    mbe_initMbeParms(&s[0], &s[1], &s[2]);
    for (int f = 0; f < 6; ++f) {
        (void)low_path_frame(LOW_R33, voiced, s, LOW_MOVES, NULL, 0);
    }
    (void)low_path_frame(LOW_R33, silence, s, LOW_HOLDS, NULL, 0);
    (void)low_path_frame(LOW_R33, voiced2, s, LOW_MOVES, NULL, 0);
    for (int f = 0; f < 3; ++f) {
        (void)low_path_frame(LOW_R33, voiced2, s, LOW_MOVES, NULL, 4);
    }
    const unsigned flags = low_path_frame(LOW_R33, voiced2, s, LOW_MOVES, NULL, 4);
    assert((flags & MBE_PROCESS_FLAG_MUTE) != 0u);
    (void)low_path_frame(LOW_R33, voiced2, s, LOW_HOLDS, NULL, 4);
    (void)low_path_frame(LOW_R33, voiced, s, LOW_MOVES, NULL, 0);
    (void)low_path_frame(LOW_R33, voiced, s, LOW_MOVES, NULL, 0);
    (void)low_path_frame(LOW_R33, tone, s, LOW_HOLDS, NULL, 0);
    (void)low_path_frame(LOW_R33, tone, s, LOW_HOLDS, NULL, 0);
    (void)low_path_frame(LOW_R33, voiced, s, LOW_HOLDS, NULL, 4);
    (void)low_path_frame(LOW_R33, voiced2, s, LOW_MOVES, NULL, 0);
}

/*
 * Rate 33's mutes and tone entries, transition by transition, each against the
 * rule on the model the transition renders: one, two and three consecutive
 * valid voice frames the error rate mutes (0.2, above 0.096) are each
 * synthesized unheard and each moves it; an invalid frame muted after them
 * renders nothing (no fade: nothing was heard) and leaves it; an invalid frame
 * muted right after a heard frame fades that frame out, rendering its silent
 * copy (its pitch and voicing), which moves it, and the next muted invalid
 * frame leaves it; a usable tone (ID 132) straight after heard voice leaves it
 * at an ordinary error rate (its first frame's repeat is a scratch state) and,
 * at one that mutes (0.2), takes the mute's fade of the last frame, which moves
 * it; its next frame holds it, and a lost frame after it holds it while the
 * tone is held and, after the muted tone (no tone held), repeats the kept
 * speech model and moves it.
 */
static void
test_low_cut_r33_mutes(void) {
    char voiced[49], voiced2[49], invalid[49], tone[49] = {0};
    mbe_parms s[3];
    set_ambe2450(voiced, 40, 0);
    set_ambe2450(voiced2, 70, 0);
    set_ambe2450(invalid, 40, 0);
    r33_tone_bits(tone, 132, 100);
    mbe_initMbeParms(&s[0], &s[1], &s[2]);
    for (int f = 0; f < 3; ++f) {
        (void)low_path_frame(LOW_R33, voiced2, s, LOW_MOVES, NULL, 0);
    }
    for (int f = 0; f < 3; ++f) {
        s[1].errorRate = 0.2f;
        const unsigned flags = low_path_frame(LOW_R33, voiced2, s, LOW_MOVES, NULL, 0);
        assert((flags & MBE_PROCESS_FLAG_MUTE) != 0u && (flags & MBE_PROCESS_FLAG_REPEAT) == 0u);
    }
    s[1].errorRate = 0.2f;
    (void)low_path_frame(LOW_R33, invalid, s, LOW_HOLDS, NULL, 4);
    s[1].errorRate = 0.0f;
    (void)low_path_frame(LOW_R33, voiced, s, LOW_MOVES, NULL, 0);
    (void)low_path_frame(LOW_R33, voiced, s, LOW_MOVES, NULL, 0);
    {
        const mbe_parms copy = low_silent_copy(&s[2]);
        s[1].errorRate = 0.2f;
        const unsigned flags = low_path_frame(LOW_R33, invalid, s, LOW_MOVES, &copy, 4);
        assert((flags & MBE_PROCESS_FLAG_MUTE) != 0u);
    }
    s[1].errorRate = 0.2f;
    (void)low_path_frame(LOW_R33, invalid, s, LOW_HOLDS, NULL, 4);
    for (int muting = 0; muting < 2; ++muting) {
        mbe_initMbeParms(&s[0], &s[1], &s[2]);
        for (int f = 0; f < 3; ++f) {
            (void)low_path_frame(LOW_R33, voiced, s, LOW_MOVES, NULL, 0);
        }
        const mbe_parms copy = low_silent_copy(&s[2]);
        s[1].errorRate = muting ? 0.2f : 0.0f;
        const unsigned flags = low_path_frame(LOW_R33, tone, s, muting ? LOW_MOVES : LOW_HOLDS, &copy, 0);
        assert((flags & MBE_PROCESS_FLAG_TONE) != 0u && ((flags & MBE_PROCESS_FLAG_MUTE) != 0u) == muting);
        /* The tone's next frame renders nothing; a lost frame after it plays
         * the held tone (it holds), unless the error rate muted the tone,
         * which then left no held tone: the lost frame repeats the kept speech
         * model from silence and moves it. */
        s[1].errorRate = muting ? 0.2f : 0.0f;
        (void)low_path_frame(LOW_R33, tone, s, LOW_HOLDS, NULL, 0);
        s[1].errorRate = 0.0f;
        (void)low_path_frame(LOW_R33, invalid, s, muting ? LOW_MOVES : LOW_HOLDS, NULL, 4);
    }
}

/*
 * Rate 33's silence frames and pulsed rows under the conditions in which
 * TIA-102.BABA's adaptive smoothing voices them throughout (the review's
 * reproductions): after three voiced frames at b0 40, a prediction history of
 * gain and log2 amplitudes 21, an error rate of 0.08 and the smoothing's energy
 * at its floor, that smoothing (mbe_applyAdaptiveSmoothingWithRm0Limit()) of a
 * silence frame's (b0 124) decoded, enhanced model at the error rate the path
 * computes voices all 15 bands, and of a voice frame of V/UV row 18 at b0 37
 * under a history of 17 47 of its 56 bands (every band of its code's own count
 * before the 56-band grid). Rate 33's smoothing voices no band
 * (docs/dvsi-parity.md, "Rate 33 and D-STAR: adaptive smoothing voices no
 * band"), so the path renders each as decoded, with no voiced band: the
 * silence frame leaves the tracker (its mark, MBE_FRAME_MARK_PREVIOUS_HELD,
 * and the silence model),
 * at 0.2, muted, synthesized unheard, it leaves it too; a lost frame repeating
 * it (the mark kept) leaves it, and so does an invalid frame muted right after
 * it, whose fade renders its silent copy (the silence model with no mark); the
 * row-18 frame, no voiced band, leaves it and keeps its word. A caller's
 * PREVIOUS_HELD on a fully voiced last model holds it through the lost frame
 * that repeats that model, where the same model without the mark moves it.
 */
static void
test_low_cut_r33_smoothed(void) {
    char voiced[49], silence[49], row18[49], invalid[49];
    set_ambe2450(voiced, 40, 0);
    {
        /* A silence frame whose spectrum the smoothing would voice throughout:
         * since rate 33's gain cap holds its gain at 13 (the history of 21
         * gave 14.42 before), the frame's vector indices are chosen so that
         * its weakest band still passes the voicing threshold. */
        const int fields[9] = {124, 16, 20, 76, 0, 10, 5, 5, 3};
        mbe_ambe2450_pack(fields, silence);
    }
    set_ambe2450(row18, 37, 18);
    set_ambe2450(invalid, 40, 0);
    for (int kind = 0; kind < 5; ++kind) {
        mbe_parms s[3];
        mbe_initMbeParms(&s[0], &s[1], &s[2]);
        for (int f = 0; f < 3; ++f) {
            (void)low_path_frame(LOW_R33, voiced, s, LOW_MOVES, NULL, 0);
        }
        const float level = (kind == 4) ? 17.0f : 21.0f;
        s[1].gamma = level;
        for (int l = 1; l <= 56; ++l) {
            s[1].log2Ml[l] = level;
        }
        low_errors(s, (kind == 1) ? 0.2f : 0.08f);
        const char* bits = (kind == 4) ? row18 : silence;
        {
            mbe_parms dcur = s[0], dprev = s[1];
            const int decoded = mbe_decodeAmbe2450Parms(bits, &dcur, &dprev);
            assert(decoded >= 0 && !low_any_voiced(&dcur));
            (void)decoded;
            dcur.errorRate = 0.95f * s[1].errorRate;
            dcur.errorCountTotal = 0;
            dcur.errorCount4 = 0;
            const float rm0 = mbe_spectralAmpEnhanceWithRm0(&dcur, MBE_HIGH_BAND_GAIN_AMBE2450);
            mbe_applyAdaptiveSmoothingWithRm0Limit(&dcur, &s[2], rm0, MBE_AMPLITUDE_LIMIT_NONE);
            int voiced_bands = 0;
            for (int l = 1; l <= dcur.L; ++l) {
                voiced_bands += dcur.Vl[l] == 1;
            }
            assert((kind == 4) ? (dcur.L == 56 && voiced_bands == 47) : fully_voiced(&dcur));
            (void)voiced_bands;
        }
        const unsigned flags = low_path_frame(LOW_R33, bits, s, LOW_HOLDS, NULL, 0);
        assert(!low_any_voiced(&s[2]));
        assert(((flags & MBE_PROCESS_FLAG_SILENCE) != 0u) == (kind != 4));
        assert(((flags & MBE_PROCESS_FLAG_MUTE) != 0u) == (kind == 1));
        if (kind == 2) {
            /* A lost frame repeats the silence frame, its mark kept. */
            (void)low_path_frame(LOW_R33, invalid, s, LOW_HOLDS, NULL, 4);
            assert(!low_any_voiced(&s[2]) && mbe_frame_mark(&s[2]) == MBE_FRAME_MARK_PREVIOUS_HELD);
        } else if (kind == 3) {
            /* A mute right after it fades it out: the silent copy holds it. */
            s[1].errorRate = 0.2f;
            (void)low_path_frame(LOW_R33, invalid, s, LOW_HOLDS, NULL, 4);
        } else if (kind == 4) {
            assert(holds_a_word(&s[2].PHIl[0]));
        }
    }
    for (int forged = 0; forged < 2; ++forged) {
        mbe_parms s[3];
        mbe_initMbeParms(&s[0], &s[1], &s[2]);
        for (int f = 0; f < 3; ++f) {
            (void)low_path_frame(LOW_R33, voiced, s, LOW_MOVES, NULL, 0);
        }
        if (forged) {
            mbe_set_frame_mark(&s[2], MBE_FRAME_MARK_PREVIOUS_HELD);
        }
        (void)low_path_frame(LOW_R33, invalid, s, forged ? LOW_HOLDS : LOW_MOVES, NULL, 4);
        assert(fully_voiced(&s[2]));
    }
}

/*
 * The conditions of the table of frame kinds: a frame that repeats, copies or
 * renders a model moves the tracker only where that model would, every band
 * voiced, no mark that holds it and no silence model. Through the public data
 * paths: D-STAR's tone entry after an audible frame with no voiced band (b1 0)
 * renders the repeat of that model and holds it; lost frames after a single
 * tone whose history has no voiced band render a silent copy of it and hold
 * it, all five; a caller's PREVIOUS_HELD on a fully voiced history holds it
 * through the three repeats, the repeat limit's fade and the muted repeat after
 * it. Rate 33's valid voice frames of V/UV row 16 (no voiced band as decoded)
 * that the error rate mutes, one after another, hold it; after a tone the error
 * rate muted, a lost frame with the error rate still high is a muted invalid
 * frame after a muted one and holds it (with it cleared it repeats the kept
 * model and moves it, test_low_cut_r33_mutes()); a caller's PREVIOUS_HELD on
 * a fully voiced last model does not hold the fade's silent copy, which drops
 * the mark, and the first muted frame moves it; under a tone entered at an
 * ordinary error rate, three lost frames play the held tone and the fourth,
 * the repeat limit's, mutes with the tone's tail, all holding it, the speech
 * before the tone fully voiced.
 */
static void
test_low_cut_conditional_rows(void) {
    char voiced[49], unvoiced[49], lost[49], tone[49], single[49];
    mbe_parms s[3];
    set_ambe2400(voiced, 40, 15);
    set_ambe2400(unvoiced, 40, 0);
    dstar_special_bits(lost, 125, 0);
    dstar_special_bits(tone, 126, 130);
    dstar_special_bits(single, 126, 20);
    for (int which = 0; which < 2; ++which) {
        mbe_initMbeParms(&s[0], &s[1], &s[2]);
        for (int f = 0; f < 3; ++f) {
            (void)low_path_frame(LOW_DSTAR, voiced, s, LOW_MOVES, NULL, -1);
        }
        (void)low_path_frame(LOW_DSTAR, unvoiced, s, LOW_HOLDS, NULL, -1);
        assert(!low_any_voiced(&s[2]));
        (void)low_path_frame(LOW_DSTAR, which ? single : tone, s, LOW_HOLDS, NULL, -1);
        (void)low_path_frame(LOW_DSTAR, which ? single : tone, s, LOW_HOLDS, NULL, -1);
        for (int f = 0; f < 5 && which; ++f) {
            (void)low_path_frame(LOW_DSTAR, lost, s, LOW_HOLDS, NULL, -1);
        }
    }
    mbe_initMbeParms(&s[0], &s[1], &s[2]);
    for (int f = 0; f < 3; ++f) {
        (void)low_path_frame(LOW_DSTAR, voiced, s, LOW_MOVES, NULL, -1);
    }
    mbe_set_frame_mark(&s[1], MBE_FRAME_MARK_PREVIOUS_HELD);
    int muted = 0;
    for (int f = 0; f < 5; ++f) {
        const unsigned flags = low_path_frame(LOW_DSTAR, lost, s, LOW_HOLDS, NULL, -1);
        muted += (flags & MBE_PROCESS_FLAG_MUTE) != 0u;
    }
    assert(muted == 2);

    char r_voiced[49], r_row16[49], r_invalid[49], r_tone[49] = {0};
    set_ambe2450(r_voiced, 40, 0);
    set_ambe2450(r_row16, 40, 16);
    set_ambe2450(r_invalid, 40, 0);
    r33_tone_bits(r_tone, 132, 100);
    mbe_initMbeParms(&s[0], &s[1], &s[2]);
    for (int f = 0; f < 3; ++f) {
        (void)low_path_frame(LOW_R33, r_voiced, s, LOW_MOVES, NULL, 0);
    }
    for (int f = 0; f < 3; ++f) {
        s[1].errorRate = 0.2f;
        const unsigned flags = low_path_frame(LOW_R33, r_row16, s, LOW_HOLDS, NULL, 0);
        assert((flags & MBE_PROCESS_FLAG_MUTE) != 0u && !fully_voiced(&s[2]));
    }
    mbe_initMbeParms(&s[0], &s[1], &s[2]);
    for (int f = 0; f < 3; ++f) {
        (void)low_path_frame(LOW_R33, r_voiced, s, LOW_MOVES, NULL, 0);
    }
    {
        const mbe_parms copy = low_silent_copy(&s[2]);
        s[1].errorRate = 0.2f;
        (void)low_path_frame(LOW_R33, r_tone, s, LOW_MOVES, &copy, 0);
    }
    s[1].errorRate = 0.2f;
    (void)low_path_frame(LOW_R33, r_tone, s, LOW_HOLDS, NULL, 0);
    s[1].errorRate = 0.2f;
    const unsigned high = low_path_frame(LOW_R33, r_invalid, s, LOW_HOLDS, NULL, 4);
    assert((high & MBE_PROCESS_FLAG_MUTE) != 0u);
    /* A caller's PREVIOUS_HELD on the last fully voiced model: the fade's
     * silent copy drops the mark and moves it. */
    mbe_initMbeParms(&s[0], &s[1], &s[2]);
    for (int f = 0; f < 3; ++f) {
        (void)low_path_frame(LOW_R33, r_voiced, s, LOW_MOVES, NULL, 0);
    }
    mbe_set_frame_mark(&s[2], MBE_FRAME_MARK_PREVIOUS_HELD);
    {
        const mbe_parms copy = low_silent_copy(&s[2]);
        s[1].errorRate = 0.2f;
        (void)low_path_frame(LOW_R33, r_invalid, s, LOW_MOVES, &copy, 4);
    }
    mbe_initMbeParms(&s[0], &s[1], &s[2]);
    for (int f = 0; f < 3; ++f) {
        (void)low_path_frame(LOW_R33, r_voiced, s, LOW_MOVES, NULL, 0);
    }
    (void)low_path_frame(LOW_R33, r_tone, s, LOW_HOLDS, NULL, 0);
    for (int f = 0; f < 4; ++f) {
        const unsigned flags = low_path_frame(LOW_R33, r_invalid, s, LOW_HOLDS, NULL, 4);
        assert(((flags & MBE_PROCESS_FLAG_MUTE) != 0u) == (f == 3));
    }
}

/*
 * No caller state brings a frequency the low band cannot take, or a sample
 * that is not finite: through each codec's data path, a voiced frame and then
 * a lost frame (which renders the caller's last model as this frame's) after
 * states whose models (in all three states at once) hold a pitch of FLT_MAX,
 * 1e30, pi, 3.0, FLT_MIN, a subnormal, 0, a negative value, infinity or NaN,
 * every band voiced, loud, at harmonic counts 1 and 56; the output stays
 * finite, and the tracker the frame leaves is a fresh one's or lies within 50
 * to 500 Hz, its corner within 50 to 200 Hz (a pitch above the codecs' moves
 * it to 500 at most, a model at a pitch no positive normal float holds does
 * not move it). The renderers form the filter's frequency only for a harmonic
 * under Nyquist of a positive normal pitch (prepare_render_dvsi()), so the
 * helpers see a positive normal value of about 4 kHz at most.
 */
static void
test_low_cut_caller_pitches(void) {
    static const uint32_t pitches[] = {0x7F7FFFFFu, 0x7149F2CAu, 0x40490FDBu, 0x40400000u, 0x00800000u,
                                       0x00000001u, 0x00000000u, 0xBE000000u, 0x7F800000u, 0x7FC00000u};
    static const int counts[] = {1, 56};
    for (int path = 0; path < 3; ++path) {
        char voiced[88] = {0}, lost[88] = {0};
        uint32_t rng = 0x3141u;
        if (path == LOW_DSTAR) {
            set_ambe2400(voiced, 40, 15);
            dstar_special_bits(lost, 125, 0);
        } else if (path == LOW_P25) {
            set_imbe_b0(lost, 220);
        } else {
            set_ambe2450(voiced, 40, 0);
            set_ambe2450(lost, 40, 0);
        }
        for (size_t p = 0; p < sizeof(pitches) / sizeof(pitches[0]); ++p) {
            for (size_t c = 0; c < 2; ++c) {
                for (int frame = 0; frame < 2; ++frame) {
                    mbe_parms s[3];
                    mbe_initMbeParms(&s[0], &s[1], &s[2]);
                    if (path == LOW_P25) {
                        p25_voiced_bits(voiced, &rng, &s[1]);
                    }
                    for (int i = 0; i < 3; ++i) {
                        s[i].w0 = float_of(pitches[p]);
                        s[i].L = counts[c];
                        for (int l = 1; l <= 56; ++l) {
                            s[i].Vl[l] = 1;
                            s[i].Ml[l] = 3000.0f;
                            s[i].log2Ml[l] = 11.5f;
                        }
                    }
                    force_low_cut(&s[2], 180.0f, 150.0f);
                    float out[160];
                    mbe_process_result result;
                    mbe_initProcessResult(&result);
                    const char* bits = frame ? lost : voiced;
                    if (path == LOW_DSTAR) {
                        (void)mbe_processAmbe2400Dataf(out, &result, bits, &s[0], &s[1], &s[2]);
                    } else if (path == LOW_P25) {
                        (void)mbe_processImbe4400Dataf(out, &result, bits, &s[0], &s[1], &s[2]);
                    } else {
                        result.flags |= MBE_PROCESS_FLAG_C0_VALID;
                        result.c0_errors = frame ? 4 : 0;
                        (void)mbe_processAmbe2450Dataf(out, &result, bits, &s[0], &s[1], &s[2]);
                    }
                    assert(all_finite(out, 160));
                    if (mbe_subframe_state_is_marked(&s[2])) {
                        const float track = stored_track(&s[2]), corner = stored_corner(&s[2]);
                        assert(track >= 50.0f && track <= 500.0f && corner >= 50.0f && corner <= 200.0f);
                    }
                }
            }
        }
    }
}

int
main(void) {
    test_golay_parity_code_words();
    test_p25_train_by_steps();
    test_p25_train_ownership();
    test_frame_marks();
    test_steady_model_is_its_harmonics();
    test_onset_starts_the_train();
    test_late_onset();
    test_pitch_step_keeps_the_train();
    test_waveform_through_changes(MBE_VOICED_SYNTHESIS_DVSI, MID_PITCH_INEXACT);
    test_waveform_through_changes(MBE_VOICED_SYNTHESIS_DVSI_AMBE2450, MID_PITCH_INEXACT);
    test_waveform_through_changes(MBE_VOICED_SYNTHESIS_DVSI_IMBE, MID_PITCH_INEXACT);
    test_waveform_through_changes(MBE_VOICED_SYNTHESIS_DVSI_PROVOICE, MID_PITCH_INEXACT);
    test_waveform_through_pulsed_codes(MBE_VOICED_SYNTHESIS_DVSI, MID_PITCH_INEXACT);
    test_waveform_through_pulsed_codes(MBE_VOICED_SYNTHESIS_DVSI_IMBE, MID_PITCH_INEXACT);
    test_waveform_through_pulsed_codes(MBE_VOICED_SYNTHESIS_DVSI_AMBE2450, MID_PITCH_INEXACT);
    test_waveform_through_pulsed_codes(MBE_VOICED_SYNTHESIS_DVSI_PROVOICE, MID_PITCH_INEXACT);
    test_pulsed_channel_edges(MID_PITCH_INEXACT);
    test_waveform_through_pulsed_rows(MBE_VOICED_SYNTHESIS_DVSI_AMBE2450, MID_PITCH_INEXACT);
    test_waveform_through_pulsed_rows(MBE_VOICED_SYNTHESIS_DVSI, MID_PITCH_INEXACT);
    test_waveform_through_pulsed_rows(MBE_VOICED_SYNTHESIS_DVSI_IMBE, MID_PITCH_INEXACT);
    test_waveform_through_pulsed_rows(MBE_VOICED_SYNTHESIS_DVSI_PROVOICE, MID_PITCH_INEXACT);
    test_octave_steps();
    test_stored_phase_range();
    test_unvoiced_pitch_carries();
    test_voicing_held_by_columns_without_a_pitch();
    test_mid_model();
    test_phases_follow_decoded_amplitudes();
    test_mid_model_phases();
    test_mid_model_reads_by_position(MID_PITCH_INEXACT);
    test_untrusted_log2_amplitudes();
    test_previous_model_held();
    test_subframes_crossfade_linearly();
    test_muted_frame_advances(MBE_VOICED_SYNTHESIS_DVSI);
    test_muted_frame_advances(MBE_VOICED_SYNTHESIS_DVSI_AMBE2450);
    test_muted_frame_advances(MBE_VOICED_SYNTHESIS_DVSI_IMBE);
    test_advance_follows_the_marks(MBE_VOICED_SYNTHESIS_DVSI);
    test_advance_follows_the_marks(MBE_VOICED_SYNTHESIS_DVSI_AMBE2450);
    test_advance_follows_the_marks(MBE_VOICED_SYNTHESIS_DVSI_IMBE);
    test_ambe2450_mid_pitch(MID_PITCH_FAST_MATH, MID_PITCH_INEXACT);
    test_ambe2450_mid_pitch_codes(MID_PITCH_FAST_MATH, MID_PITCH_INEXACT);
    test_r33_train_counts_steps();
    test_dstar_mid_pitch(MID_PITCH_INEXACT);
    test_mid_whole_positions();
    test_mid_floor_before_factor();
    test_r33_alternating_waveform(MID_PITCH_INEXACT);
    test_from_silence();
    test_output_limit_option();
    test_untrusted_unvoiced_overlap();
    test_noise_overlap_guard();
    test_pulse_state_is_validated();
    test_invalid_models();
    test_subnormal_pitch_is_no_pitch();
    test_decoders_mark_unvoiced_frames();
    test_p25_onset_columns();
    test_p25_onset_columns_only_at_onsets();
    test_p25_onset_edges();
    test_p25_code_tests_on_the_grid();
    test_p25_mid_pitch_pairs(MID_PITCH_FAST_MATH, MID_PITCH_INEXACT);
    test_p25_phase_source(MID_PITCH_FAST_MATH);
    test_p25_own_columns();
    test_dstar_mid_columns_by_words();
    test_dstar_mid_columns_table();
    test_p25_mid_columns_by_words();
    test_p25_mid_columns_cases();
    test_dstar_column_edges();
    test_train_through_held_columns();
    test_mid_columns_bands_with_no_state();
    test_marks_with_columns();
    test_marks_in_codec_states();
    test_p25_nearest_harmonic_across_a_step();
    test_p25_mid_columns_across_steps();
    test_p25_forged_tone_in_state();
    test_p25_tone_model_forgeries();
    test_row17_mark_in_codec_states();
    test_dstar_exact_column_edge();
    test_rate33_hold_past_l();
    test_p25_muted_onset_advances();
    test_untrusted_mid_voicing_marks();
    test_p25_voicing_persists();
    test_p25_reset_drops_the_mark();
    test_p25_foreign_marks_in_state();
    test_marks_act_in_their_own_rendering();
    test_p25_rendering_marks_the_model_it_renders();
    test_p25_smoothed_onset();
    test_pulsed_codes_through_data_paths();
    test_p25_validity_counter_walk();
    test_p25_counter_through_a_mute();
    test_untrusted_pulsed_state(MBE_VOICED_SYNTHESIS_DVSI);
    test_untrusted_pulsed_state(MBE_VOICED_SYNTHESIS_DVSI_IMBE);
    test_pulsed_count_steps();
    test_pulsed_read_flag();
    test_pulsed_renderings();
    test_ordinary_codes_carry_no_pattern();
    test_pulsed_state_is_the_models(MBE_VOICED_SYNTHESIS_DVSI);
    test_pulsed_state_is_the_models(MBE_VOICED_SYNTHESIS_DVSI_IMBE);
    test_pulsed_held_by_a_forged_mark(MBE_VOICED_SYNTHESIS_DVSI);
    test_pulsed_held_by_a_forged_mark(MBE_VOICED_SYNTHESIS_DVSI_IMBE);
    test_pulsed_advance_stores_the_emission(MBE_VOICED_SYNTHESIS_DVSI);
    test_pulsed_advance_stores_the_emission(MBE_VOICED_SYNTHESIS_DVSI_IMBE);
    test_pulsed_smoothing_takes_the_code();
    test_pulsed_repeats_mutes_and_tones();
    test_late_pulse_plays_on();
    test_late_pulse_follower();
    test_late_pulse_repeats();
    test_late_pulse_lost_frames();
    test_late_pulse_uncorrectable_c0();
    test_late_pulse_staged_decode();
    test_late_pulse_tones_and_holds();
    test_provoice_has_no_pulsed_state();
    test_r33_rows_decoder_word();
    test_r33_rows_repeat();
    test_r33_rows_under_tone();
    test_r33_rows_advance();
    test_r33_rows_smoothing();
    test_r33_pulsed_bands_play_no_noise();
    test_untrusted_row_words();
    test_row_slot_between_renderings();
    test_row_words_in_codec_states();
    test_r33_repeat_leaves_foreign_words();
    test_r33_repeat_word_of_any_code();
    test_r33_repeat_on_a_voiced_grid_model();
    test_r33_forged_history_plays();
    test_r33_pulsed_magnitude_cap();
    test_r33_pulse_times_by_bits();
    test_low_cut_tracker(MBE_VOICED_SYNTHESIS_DVSI);
    test_low_cut_tracker(MBE_VOICED_SYNTHESIS_DVSI_IMBE);
    test_low_cut_tracker(MBE_VOICED_SYNTHESIS_DVSI_AMBE2450);
    test_low_cut_tracker(MBE_VOICED_SYNTHESIS_DVSI_PROVOICE);
    test_low_cut_knee();
    test_low_cut_level(MBE_VOICED_SYNTHESIS_DVSI);
    test_low_cut_level(MBE_VOICED_SYNTHESIS_DVSI_IMBE);
    test_low_cut_level(MBE_VOICED_SYNTHESIS_DVSI_AMBE2450);
    test_low_cut_unvoiced_frame(MBE_VOICED_SYNTHESIS_DVSI);
    test_low_cut_unvoiced_frame(MBE_VOICED_SYNTHESIS_DVSI_IMBE);
    test_low_cut_unvoiced_frame(MBE_VOICED_SYNTHESIS_DVSI_AMBE2450);
    test_low_cut_unvoiced_frame(MBE_VOICED_SYNTHESIS_DVSI_PROVOICE);
    test_untrusted_low_cut();
    test_low_cut_between_renderings();
    test_low_cut_range();
    test_low_cut_dstar_path();
    test_low_cut_dstar_smoothed();
    test_low_cut_p25_path();
    test_low_cut_r33_path();
    test_low_cut_r33_mutes();
    test_low_cut_r33_smoothed();
    test_low_cut_conditional_rows();
    test_low_cut_caller_pitches();
    test_low_cut_ties();
    return 0;
}
