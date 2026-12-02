// SPDX-License-Identifier: GPL-2.0-or-later
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 */

/** @file Speech synthesis in 10 ms subframes, as DVSI's decoders render it (mbe_subframe.h). */
#include "mbe_subframe.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <string.h>

#include "ambe3600x2450_internal.h"
#include "ambe_common.h"
#include "mbe_adaptive.h"
#include "mbe_compiler.h"
#include "mbe_low_band.h"
#include "mbe_math.h"
#include "mbe_p25_tone_model.h"
#include "mbe_pulsed.h"
#include "mbe_validation.h"
#include "mbe_voiced.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define FRAME             MBE_VOICED_FRAME
#define SUBFRAME          MBE_SUBFRAME
#define PEAK              MBE_PULSE_PEAK
/* Pulses one interval may start (a pitch period of 5 samples: no codec's
 * pitch comes near it) and pulses a frame's rendering can see. */
#define INTERVAL_PULSES   16
#define TRAIN_PULSES      (MBE_PULSE_HISTORY + 2 * INTERVAL_PULSES)
/* Band states of a model: a pulsed band (D-STAR's and P25's pulsed state,
 * pulse_bands()) plays neither the voiced pulse train nor noise. */
#define BAND_UNVOICED     0
#define BAND_VOICED       1
#define BAND_NONE         2
#define BAND_PULSED       3
/* log2 magnitude of a band with no amplitude, and the level under which an
 * interpolated magnitude counts as none. */
#define LOG2_SILENT       (-1000.0)
#define LOG2_FLOOR        (-200.0)
/* The largest magnitude a model takes. */
#define MAGNITUDE_LIMIT   1.0e30f
/* Where noiseOverlap holds the pulse phase, after the count and the pulses. */
#define PHASE_SLOT        MBE_PULSE_PHASE_SLOT
/* Where it holds whether the frame's mid-frame model emitted its pulse
 * (pulsed_frame()): exactly PULSED_EMITTED for one that did, 0 otherwise. */
#define PULSED_SLOT       MBE_PULSED_SLOT
#define PULSED_EMITTED    MBE_PULSED_EMITTED
/* Where P25's rendering holds whether the frame's reserved code was read
 * (exactly PULSED_READ if it was) and the validity counter it left. */
#define PULSED_READ_SLOT  MBE_PULSED_READ_SLOT
#define PULSED_READ       MBE_PULSED_READ
#define PULSED_COUNT_SLOT MBE_PULSED_COUNT_SLOT
/* The bound on a log2 amplitude the phases are regenerated from: far past
 * any codec's (D-STAR's decoder reaches about 49), where a caller's state can
 * put anything. */
#define PHASE_LOG2_MAX    1000.0f

/* A positive, finite float that is not subnormal, read from its bit pattern
 * so that fast-math cannot fold the test into accepting NaN (see
 * mbe_encoder.c). Subnormal values are left out: where the caller's
 * floating-point environment flushes them to zero, as audio hosts set it,
 * they are zero to the arithmetic, and a pitch of zero divides into positions
 * that are not numbers. */
static int
positive_normal(const float* x) {
    uint32_t bits;
    memcpy(&bits, x, sizeof(bits));
    return bits - UINT32_C(0x00800000) < UINT32_C(0x7F000000);
}

static int
any_finite(const float* x) {
    uint32_t bits;
    memcpy(&bits, x, sizeof(bits));
    return (bits & 0x7FFFFFFFu) < 0x7F800000u;
}

/* A model's magnitude, kept where sums of 56 harmonics stay in the float
 * range: no codec's amplitudes come near the limit, but a caller's state can
 * hold anything. Takes a positive finite value or +infinity. */
static float
limited_magnitude(float magnitude) {
    const float limit = MAGNITUDE_LIMIT;
    uint32_t bits, limit_bits;
    memcpy(&bits, &magnitude, sizeof(bits));
    memcpy(&limit_bits, &limit, sizeof(limit_bits));
    return (bits > limit_bits) ? limit : magnitude;
}

static int
band_state(const mbe_parms* mp, int l) {
    if (mp->Vl[l] == 0) {
        return BAND_UNVOICED;
    }
    return (mp->Vl[l] == 1) ? BAND_VOICED : BAND_NONE;
}

static void
note_voiced(struct mbe_subframe_model* model) {
    model->any_voiced = 0;
    for (int l = 1; l <= model->L; l++) {
        if (model->voiced[l] == BAND_VOICED) {
            model->any_voiced = 1;
        }
    }
}

/* A frame's decoded log2 amplitude (log2Ml), which its harmonic phases are
 * regenerated from: not a finite number, the phase kernel's floor; finite,
 * kept within +-PHASE_LOG2_MAX. Read from the bit pattern (see
 * positive_normal()). */
static double
phase_log2_amplitude(const float* x) {
    const float limit = PHASE_LOG2_MAX;
    uint32_t bits, limit_bits;
    memcpy(&bits, x, sizeof(bits));
    memcpy(&limit_bits, &limit, sizeof(limit_bits));
    const uint32_t magnitude = bits & UINT32_C(0x7FFFFFFF);
    if (magnitude >= UINT32_C(0x7F800000)) {
        return (double)MBE_PHASE_LOG2_FLOOR;
    }
    if (magnitude > limit_bits) {
        return (bits >> 31) ? -(double)limit : (double)limit;
    }
    return (double)*x;
}

/* The log2 amplitudes a frame's phases come from, [1..L]. DVSI's decoders
 * regenerate the phase of a voiced harmonic from the frame's decoded log2
 * spectral amplitudes, before spectral enhancement, the high-band shelf and
 * any scaling, whatever each band's voicing, not from the amplitudes they
 * render (as US 5,701,390 applies its kernel to the decoded magnitudes;
 * docs/dvsi-parity.md, "Phase regeneration"). */
static void
phase_log2_amplitudes(const mbe_parms* mp, double out[57]) {
    for (int l = 1; l <= mp->L; l++) {
        out[l] = phase_log2_amplitude(&mp->log2Ml[l]);
    }
}

/* log2 of the unvoiced factor MBE_UNVOICED_MAGNITUDE_FACTOR / sqrt(w0) at a
 * pitch w0 (positive and normal), in double: an unvoiced band's magnitude is
 * the voiced one's times the factor, so its log2 is the voiced one's plus
 * this (about -2.289 - 0.5 log2(w0)). Its one definition: the magnitudes'
 * move between the two domains and the phase kernel's input in P25's
 * rendering (p25_phase_log2_inputs()) take it here. */
static double
unvoiced_log2_factor(float w0) {
    return log2((double)MBE_UNVOICED_MAGNITUDE_FACTOR / sqrt((double)w0));
}

/*
 * Whether a model is a P25 tone model as imbe4400_play_tone() leaves it, by
 * the decoder's own test (mbe_imbe4400_tone_model(), mbe_p25_tone_model.h):
 * the mark, a tone word naming a row of its code, the model at that code's
 * pitch (by bit pattern), L and K, exactly the row's harmonics voiced at a
 * positive normal magnitude and every other magnitude 0. The mark alone does
 * not make one: it is read on the previous model too, which is caller state,
 * and a mark only that function earns is checked where it is read. One body
 * serves every reader in P25's rendering that spares a tone model (the phase
 * source, p25_phase_log2_inputs(), and the column reading,
 * p25_reads_by_columns()) and the one that reads it on the previous model to
 * give the frame after a tone model its own model at mid-frame
 * (mbe_subframe_mid_model()). A caller's previous model that passes it is the
 * state of a stream that played that tone model, and plays as one.
 */
static int
p25_tone_model(const mbe_parms* mp) {
    return mbe_imbe4400_tone_model(mp);
}

/* Whether a float is finite, by its bit pattern (fast-math folds isfinite()). */
static int
finite_bits(const float* x) {
    uint32_t bits;
    memcpy(&bits, x, sizeof(bits));
    return (bits & UINT32_C(0x7FFFFFFF)) < UINT32_C(0x7F800000);
}

/*
 * The phase kernel's input in P25's rendering (docs/dvsi-parity.md, "Phase
 * regeneration"): a frame's decoded log2 amplitudes, those of each band the
 * model holds as unvoiced (Vl 0, as the synthesis renders it: after adaptive
 * smoothing, which can voice a band, and then reads it as voiced) with the
 * unvoiced factor taken out, minus unvoiced_log2_factor() at the frame's own
 * pitch, about 2.289 + 0.5 log2(w0) more: the domain of TIA-102.BABA-1's log
 * magnitudes, in which an AMBE decoder's unvoiced bands already are (its
 * encoder adds that before coding) and in which DVSI's P25 decoder evidently
 * reads P25's bands too. A voiced band, a band with no state (neither 0 nor
 * 1) and a tone model's bands (p25_tone_model()) are read as decoded. The
 * order: each log2Ml is read as phase_log2_amplitude() reads it (a finite
 * value kept within +-PHASE_LOG2_MAX), the step is added to a finite unvoiced
 * one, and then the kernel floors every value at MBE_PHASE_LOG2_FLOOR
 * (mbe_regenerate_phases_log2()); so a finite value below the floor is
 * shifted first and floored after (one the step lifts across the floor
 * enters above it), while a log2Ml that is not finite enters at the floor
 * exactly, the step not added to the floor that stands in for it. The tail
 * past L (the kernel's extrapolation) starts from band L's input, shifted
 * where band L is unvoiced. The pitch is positive and normal here.
 */
static void
p25_phase_log2_inputs(const mbe_parms* mp, double out[57]) {
    phase_log2_amplitudes(mp, out);
    if (p25_tone_model(mp)) {
        return;
    }
    const double step = -unvoiced_log2_factor(mp->w0);
    for (int l = 1; l <= mp->L; l++) {
        if (mp->Vl[l] == 0 && finite_bits(&mp->log2Ml[l])) {
            out[l] += step;
        }
    }
}

void
mbe_subframe_own_model(const mbe_parms* mp, struct mbe_subframe_model* model) {
    double log2_amplitudes[57] = {0};
    float envelope[57] = {0};

    memset(model, 0, sizeof(*model));
    if (!mbe_harmonic_count_is_valid(mp->L)) {
        return;
    }
    model->L = mp->L;
    if (!positive_normal(&mp->w0)) {
        for (int l = 1; l <= model->L; l++) {
            model->voiced[l] = BAND_NONE;
        }
        return;
    }
    model->w0 = mp->w0;
    for (int l = 1; l <= mp->L; l++) {
        model->voiced[l] = (unsigned char)band_state(mp, l);
        model->magnitude[l] = positive_normal(&mp->Ml[l]) ? limited_magnitude(mp->Ml[l]) : 0.0f;
    }
    note_voiced(model);
    phase_log2_amplitudes(mp, log2_amplitudes);
    for (int l = 1; l <= mp->L; l++) {
        envelope[l] = (float)log2_amplitudes[l];
    }
    mbe_regenerate_phases_log2(envelope, model->L, model->phase);
}

/* log2 of each band's magnitude with the unvoiced factor taken out. */
static void
common_log2_magnitudes(const mbe_parms* mp, double out[57]) {
    const double unvoiced = unvoiced_log2_factor(mp->w0);
    for (int l = 1; l <= mp->L; l++) {
        if (!positive_normal(&mp->Ml[l])) {
            out[l] = LOG2_SILENT;
        } else {
            out[l] = log2((double)mp->Ml[l]) - ((mp->Vl[l] == 0) ? unvoiced : 0.0);
        }
    }
}

/* The harmonic at or below a position among a frame's L harmonics: the whole
 * part of a position from 1 up to L, with *within set; else the first
 * harmonic below them and the last at or past it. Decided on the bit pattern,
 * so that the conversion only ever sees a value in range: a position that is
 * not a number (fast-math lets float comparisons pass one) takes an end. */
static int
harmonic_below(float position, int L, int* within) {
    const float last = (float)L;
    uint32_t bits, last_bits;
    memcpy(&bits, &position, sizeof(bits));
    memcpy(&last_bits, &last, sizeof(last_bits));
    /* Positive floats order as their bit patterns do; 1.0f is 0x3F800000. */
    *within = (bits >= UINT32_C(0x3F800000)) && (bits < last_bits);
    if (*within) {
        return (int)position;
    }
    /* Up to +infinity (0x7F800000) from L on: the last. */
    return ((bits >= last_bits) && (bits <= UINT32_C(0x7F800000))) ? L : 1;
}

/* A frame's harmonic nearest angular frequency w, 1..L. */
static int
harmonic_at(const mbe_parms* mp, float w) {
    int within;
    return harmonic_below((w / mp->w0) + 0.5f, mp->L, &within);
}

/* A frame's log2 magnitude at angular frequency w: linear between the two
 * harmonics around it, the end harmonic's beyond either end. */
static double
log2_magnitude_at(const mbe_parms* mp, const double log2_magnitude[57], float w) {
    const float position = w / mp->w0;
    int within;
    const int below = harmonic_below(position, mp->L, &within);
    if (!within) {
        return log2_magnitude[below];
    }
    const double t = (double)position - (double)below;
    return log2_magnitude[below] + (t * (log2_magnitude[below + 1] - log2_magnitude[below]));
}

/*
 * The AMBE renderings' reading of a frame for the mid-frame model's harmonic l
 * of mid_L (docs/dvsi-parity.md, "Synthesis in subframes"): the frame's log2
 * magnitude at the same position among its L harmonics, l L / mid_L, linear
 * between the two harmonics around it, the first harmonic's under 1 and the
 * last's from L on. The harmonic below the position and the weight of the one
 * above are decided in integers: l L (at most 56 x 56) divided by mid_L, the
 * quotient the harmonic below and the remainder r the upper harmonic's weight
 * r / mid_L. A quotient under 1 (a position under 1) reads harmonic 1, one of
 * L or more (a position at or past L) harmonic L, and a remainder of 0 (a
 * whole position) that harmonic's value itself, with no neighbour blended in at
 * weight 0 (the neighbour may not exist, or may hold a value that is not
 * finite). The index, the end cases and the whole positions are exact in
 * every build. The weight is one division of two small whole numbers; the
 * divisor is read through a volatile, which keeps a build from reusing one
 * rounded reciprocal across divisions, but does not make the weight alike in
 * every build: the fast-math builds divide directly, the 32-bit Debug build
 * stores the quotient as a double, and the 32-bit Release build carries the
 * extended-precision quotient into the multiply and add that follow, so a
 * fractional weight, and the blend, may differ there in their last bits (the
 * readings through the frequency, log2_magnitude_at(), keep their float
 * quotient). DVSI's D-STAR and rate-33 decoders read so,
 * measured on their decodes; P25's reads by frequency (it measured worse by
 * position), and ProVoice, which has no DVSI material, keeps P25's.
 */
static double
log2_magnitude_by_position(const mbe_parms* mp, const double log2_magnitude[57], int l, int mid_L) {
    if (mid_L < 1 || mp->L < 1) {
        return log2_magnitude[1];
    }
    const int scaled = l * mp->L;
    const int below = scaled / mid_L;
    const int rest = scaled % mid_L;
    if (below < 1) {
        return log2_magnitude[1];
    }
    if (below >= mp->L) {
        return log2_magnitude[mp->L];
    }
    if (rest == 0) {
        return log2_magnitude[below];
    }
    const volatile double divisor = (double)mid_L;
    const double t = (double)rest / divisor;
    return log2_magnitude[below] + (t * (log2_magnitude[below + 1] - log2_magnitude[below]));
}

static int
model_has_voiced_band(const mbe_parms* mp) {
    for (int l = 1; l <= mp->L; l++) {
        if (mp->Vl[l] == 1) {
            return 1;
        }
    }
    return 0;
}

/* Whether two pitches are the same, read from their bit patterns. */
static int
same_pitch(const float* a, const float* b) {
    uint32_t a_bits, b_bits;
    memcpy(&a_bits, a, sizeof(a_bits));
    memcpy(&b_bits, b, sizeof(b_bits));
    return a_bits == b_bits;
}

/*
 * Rate 33's mid-frame pitch between two voiced frames of different pitch, a
 * and b (each positive and normal; docs/dvsi-parity.md, "Rate 33: mid-frame
 * pitch"): not their geometric mean but a quadratic for its square root,
 * floored to the grid of 2^-19 cycle per sample the codes' own fundamentals
 * lie on (rate 33's table, ambe3600x2450.c). With fa fb = y 2^e the product of
 * the two fundamentals in cycles per sample, y in [1, 2), and q(y) the
 * parabola through sqrt(y) at y = 1, 1.5 and 2,
 *   q(y) = sqrt(1.5) + (sqrt(2) - 1) (y - 1.5)
 *          + 2 (sqrt(2) + 1 - 2 sqrt(1.5)) (y - 1.5)^2,
 * the mid-frame fundamental is floor(2^19 sqrt(fa fb) q(y) / sqrt(y)) / 2^19:
 * the geometric mean times q(y) / sqrt(y), which is 1 at the octave's ends and
 * at y = 1.5 and reaches 1 - 1.20351e-3 at y = 1.18693 and 1 + 7.71036e-4 at
 * y = 1.77007 between them, then floored. Read on DVSI's rate-33 pulse-train
 * vectors from the cumulative advance of DVSI's pulse train along files that
 * change code often, the codes' own fundamentals in (the floor told from
 * rounding, from none and from a 2^-20 grid). P25's decoder plays the same
 * quadratic with a small excess, and floors each subframe's mean rate too;
 * rate 33's has no excess and its subframes' mean rates are not floored. What
 * the decoder computes is not known beyond that output.
 * Formed in double from the stored floats: their product is exact in double,
 * divided by (2 pi)^2 for the fundamentals' product, its mantissa by frexp(),
 * the square roots from libm in double, the floor in double, and the pitch, 2
 * pi times the whole number of steps over 2^19, rounded to float once. Over
 * every ordered pair of different rate-33 codes (14,280 pairs) the unfloored
 * number of steps lies at least 9.26e-5 of a step from a whole number (b0 90
 * and 98, 6225.000093 steps; the least relative margin, 9.52e-9, at b0 6 and
 * 32), and decimal arithmetic with 60 significant digits (its rounding far
 * under that margin) floors every pair as the library's double arithmetic
 * does, so no build's double arithmetic (x87's extended one, fast-math's
 * reordering) floors a pair of codes otherwise; the floored counts are 4282 to
 * 25971 steps, where 2 pi N / 2^19 in double lies at least 4.1e-11 of itself
 * from a float rounding edge, so every build rounds it alike and the pitch
 * stored lies within 1.3e-3 of a step of the grid.
 * A caller's pitches are not bound so. Their unfloored count can lie as near
 * a whole number as their floats allow, and a build whose double arithmetic
 * differs there can floor it one step otherwise. The narrowing to float keeps
 * the pitch within half a step of the floored grid value only while it is
 * under 128 (half a float ulp is 0.32 step from 64 to 128, 0.64 from 128 to
 * 256, and doubles with each octave above); at the top of the range below
 * half an ulp is 1024, about 8.5e7 steps, so there the pitch is the float
 * nearest the floored grid value and may lie millions of steps from it (about
 * 8.48e7 at the top), though within half a step of some other grid point.
 * Its range. The two pitches are positive normal floats (the caller checks,
 * mbe_subframe_mid_model()); the product of the two fundamentals, P = a b /
 * (2 pi)^2 in cycles per sample squared (the codes' lie below 1/4), is
 * accepted up to AMBE2450_MID_PRODUCT_MAX = 2^64, and a larger one gives no
 * pitch (0, which the caller rejects as every pitch that is not positive and
 * normal): two models whose pitches' geometric mean exceeds 2 pi 2^32
 * (about 2.70e10) play no mid-frame pitch and no voiced band, while pitches
 * of 2^34 or near it are accepted (2^34 and 2^34 + 2048 give 17188605952). Within it every intermediate is the one described: a b is exact
 * in double (two 24-bit mantissas), at least 2^-252 and at most 2^64 (2 pi)^2,
 * so P is a normal double, from about 2^-258 to 2^64; frexp() splits it
 * exactly into y in [1, 2) and an exponent; the square roots are of normal
 * positive doubles; q(y) / sqrt(y) lies within 1 - 1.21e-3 .. 1 + 7.72e-4, so
 * the step count before the floor is below 2^32 2^19 (1 + 7.72e-4) < 2^52,
 * where a double holds every half step and floor() returns a whole number
 * exactly; a count under 1 (P below about 2^-38, a mean under 2^-19 cycle)
 * floors to 0, no pitch; and the pitch, 2 pi times fewer than 2^52 steps over
 * 2^19, is either 0 (a count floored to 0: no normal float, and the caller
 * gives the frame no pitch) or a normal float from 2 pi 2^-19 to below 5.5e10.
 * The largest pair of neighbouring floats accepted, 0x50C90FDA and 0x50C90FDB
 * (in either order), lies 2.0e-8 of the bound below it and the next pair up
 * 1.3e-7 above, so no build's arithmetic accepts them otherwise.
 */
#define AMBE2450_MID_PRODUCT_MAX 18446744073709551616.0 /* 2^64 */

static float
ambe2450_mid_pitch(float a, float b) {
    const double turn = 2.0 * M_PI;
    const double product = ((double)a * (double)b) / (turn * turn);
    if (!(product <= AMBE2450_MID_PRODUCT_MAX)) {
        return 0.0f;
    }
    int exponent;
    const double y = 2.0 * frexp(product, &exponent);
    const double d = y - 1.5;
    const double root2 = sqrt(2.0);
    const double root15 = sqrt(1.5);
    const double q = root15 + ((root2 - 1.0) * d) + (2.0 * (root2 + 1.0 - (2.0 * root15)) * d * d);
    const double steps = floor(sqrt(product) * (q / sqrt(y)) * 524288.0);
    return (float)((turn * steps) / 524288.0);
}

/*
 * P25's mid-frame pitch between two models that both have a voiced band, a
 * and b (each positive and normal; docs/dvsi-parity.md, "P25 pitch"): not
 * their geometric mean but a quadratic for its square root, floored to the
 * grid of 2^-19 cycle per sample its frames' own pitches lie on. With
 * fa fb = y 2^e the product of the two fundamentals in cycles per sample, y
 * in [1, 2), q(y) the parabola through sqrt(y) at y = 1, 1.5 and 2,
 *   q(y) = sqrt(1.5) + (sqrt(2) - 1) (y - 1.5)
 *          + 2 (sqrt(2) + 1 - 2 sqrt(1.5)) (y - 1.5)^2,
 * and e(y) = (1 + 2 (y - 1)) 2^-15 the excess (MID_PITCH_EXCESS_0 and _1),
 * the mid-frame fundamental is
 *   floor(2^19 sqrt(fa fb) (q(y) + e(y)) / sqrt(y)) / 2^19:
 * the geometric mean times (q(y) + e(y)) / sqrt(y), which lies within 1 -
 * 1.17e-3 .. 1 + 8.30e-4 (q(y) / sqrt(y) - 1 alone is 0 at the octave's ends
 * and at y = 1.5 and reaches -1.2035e-3 at y = 1.1869 and +7.7104e-4 at
 * y = 1.7701 between them; the ratio itself stays near 1), then floored. The interpolant was found on
 * DVSI's decodes of its own P25 encodings, from the change over a frame of
 * the lag between DVSI's decode and ours read at the frame's two boundaries,
 * which the mid-frame pitch alone sets (one curve in the fractional part of
 * log2 of the two periods' product, the same at an unchanged pitch code as at
 * a step); the floor was told from rounding and from none once the phase
 * kernel read unvoiced bands as DVSI's decoder does. The excess is a fit: on
 * DVSI's pulse-train vectors, with each subframe's advance floored
 * (p25_advance_interval()), 30 of the 37 codes held long enough to read come
 * out exact with q alone and 7 need the mid-frame value a step higher, which
 * this excess (two constants, one and two units of 2^-15) gives while every
 * bound the other codes set holds; other forms are exact there too (a
 * relative excess of (30 + 35 (y - 1)) 1e-6), and the decoder's fixed-point
 * form was not found. What the decoder computes is not known beyond that
 * output.
 * Formed in double from the stored floats: their product is exact in double,
 * divided by (2 pi)^2 for the fundamentals' product, its mantissa by frexp(),
 * the square roots from libm in double, the floor in double, and the pitch, 2
 * pi times the whole number of steps over 2^19, rounded to float once. Over
 * every ordered pair of the 208 P25 codes (equal codes included) the
 * unfloored number of steps lies at least 4.93e-5 of a step from a whole
 * number (b0 17 and 192, 9157.99995), 5.39e-9 of itself, and exact
 * arithmetic (decimal, 60 digits) floors every pair as the library's double
 * arithmetic does, so no build's double arithmetic (x87's extended one,
 * fast-math's reordering) floors it otherwise; no product of two codes'
 * fundamentals is an exact power of two (where q's ends meet and the excess
 * jumps, from 3 2^-15 to 2^-15); and 2 pi times any whole number of steps
 * from 3,000 to 27,000 lies at least 7.57e-13 of itself from a float's
 * rounding edge. A caller's pitches can put the unfloored count anywhere
 * within the range below, within a double's rounding of a whole number too:
 * each build then floors as its arithmetic gives, the counts at most a step
 * apart. The pitch is that count times 2 pi 2^-19 rounded to float, which
 * keeps the count exactly (the float nearer it than any other count's) while
 * the count is below 2^23, a fundamental under 16 cycles per sample, far
 * above any codec's; past that the rounding moves the result by up to 2^-24
 * of itself (both pitches 0x1.921fb4p+34: about 8.7 million steps).
 * Its range. The two pitches are positive normal floats (the caller checks,
 * mbe_subframe_mid_model()); the product of the two fundamentals, P = a b /
 * (2 pi)^2 in cycles per sample squared (the codecs' lie below 1/4), is
 * accepted up to MID_PITCH_PRODUCT_MAX = 2^64, and a larger one gives no
 * pitch (0, which the caller rejects as every pitch that is not positive and
 * normal): two models at w0 = 2^70 (P about 3.5e40) play no mid-frame pitch
 * and no voiced band. Within it every intermediate is the one described: a b
 * is exact in double (two 24-bit mantissas), at least 2^-252 and at most
 * 2^64 (2 pi)^2, so P is a normal double, from about 2^-258 to 2^64; frexp()
 * splits it exactly into y in [1, 2) and an exponent from about -257 to 65;
 * the square roots are of normal positive doubles; (q(y) + e(y)) / sqrt(y)
 * lies within 1 - 1.17e-3 .. 1 + 8.30e-4, so the step count before the floor
 * is below 2^32 2^19 (1 + 8.30e-4) < 2^52, where a double holds every half step and
 * floor() returns a whole number exactly; a count under 1 (P below about
 * 2^-38, a mean under 2^-19 cycle) floors to 0 and returns 0, no pitch; and
 * any other pitch, 2 pi times 1 to fewer than 2^52 steps over 2^19, is at
 * least 2 pi 2^-19 and below 5.5e10, a normal float.
 */
#define MID_PITCH_PRODUCT_MAX 18446744073709551616.0 /* 2^64 */
/* The excess of DVSI's mid-frame quadratic over the interpolating one,
 * (1 + 2 (y - 1)) 2^-15 added to q(y): a fit with two constants to the pulse
 * trains held on one code (docs/dvsi-parity.md, "P25 pitch"), not a known
 * coefficient of DVSI's decoder. */
#define MID_PITCH_EXCESS_0    3.0517578125e-05 /* 2^-15 */
#define MID_PITCH_EXCESS_1    6.103515625e-05  /* 2 2^-15 */

static float
imbe_mid_pitch(float a, float b) {
    const double turn = 2.0 * M_PI;
    const double product = ((double)a * (double)b) / (turn * turn);
    if (!(product <= MID_PITCH_PRODUCT_MAX)) {
        return 0.0f;
    }
    int exponent;
    const double y = 2.0 * frexp(product, &exponent);
    const double d = y - 1.5;
    const double root2 = sqrt(2.0);
    const double root15 = sqrt(1.5);
    const double q = root15 + ((root2 - 1.0) * d) + (2.0 * (root2 + 1.0 - (2.0 * root15)) * d * d);
    const double excess = MID_PITCH_EXCESS_0 + (MID_PITCH_EXCESS_1 * (y - 1.0));
    const double steps = floor(sqrt(product) * ((q + excess) / sqrt(y)) * 524288.0);
    return (float)((turn * steps) / 524288.0);
}

/* ---- the pulsed state of D-STAR and P25 ---- */

/*
 * DVSI's P25 and D-STAR decoders play a voice frame with no voiced band at one
 * of 56 reserved pitch codes (P25 b0 128..183, D-STAR b0 64..119, mbe_pulsed.h)
 * in a third voicing state (docs/dvsi-parity.md, "D-STAR and P25: the pulsed
 * state"): each code names, for the frame's own subframe and for its mid-frame
 * subframe, which of eight 500 Hz channels are pulsed, and a band there plays
 * no noise but the response to one pulse. The patterns are Table 2 of US
 * 7,970,606 (its P25 pitch values 128 to 183), indexed b0 - 128 for P25 and
 * b0 - 64 for D-STAR: [code][0] the own subframe's, [code][1] the mid-frame
 * subframe's, channel k (k = 0..7, 500 k to 500 (k + 1) Hz, the last open
 * above) lowest first, 'P' pulsed. That D-STAR's codes carry the same
 * patterns, and that DVSI's decoders play them so, are measurements on DVSI's
 * decodes of its own encodings (a DVMEGA DVstick 30's full-band curves corroborate them at one
 * D-STAR code, no more); the codes whose own subframe has a
 * pulsed channel (0..7, 24..39, 48..55) are those of D-STAR's
 * MBE_FRAME_MARK_PITCH_CARRIES.
 */
static const char pulsed_patterns[MBE_PULSED_CODES][2][9] = {
    {"UUUUUUUP", "UUUUUUUU"}, {"UUUUUUPU", "UUUUUUUU"}, {"UUUUUUPP", "UUUUUUUU"}, {"UUUUUPUU", "UUUUUUUU"}, /*  0 */
    {"UUUUUPPP", "UUUUUUUU"}, {"UUUUPPPP", "UUUUUUUU"}, {"UUUPUUUU", "UUUUUUUU"}, {"UUUPPUUU", "UUUUUUUU"}, /*  4 */
    {"UUUUUUUU", "PUUUUUUU"}, {"UUUUUUUU", "UUUPPUUU"}, {"UUUUUUUU", "UUUPUUUU"}, {"UUUUUUUU", "UUPPPPPU"}, /*  8 */
    {"UUUUUUUU", "UUPUUUUU"}, {"UUUUUUUU", "UUPPUUUU"}, {"UUUUUUUU", "UUPPPUUU"}, {"UUUUUUUU", "UUUPPPUU"}, /* 12 */
    {"UUUUUUUU", "UUUUUUUP"}, {"UUUUUUUU", "UUUUUPPP"}, {"UUUUUUUU", "UUUUUUPU"}, {"UUUUUUUU", "UUUUUPUU"}, /* 16 */
    {"UUUUUUUU", "UUUUUUPP"}, {"UUUUUUUU", "UUUUPPPP"}, {"UUUUUUUU", "UUUUPUUU"}, {"UUUUUUUU", "UUUUPPUU"}, /* 20 */
    {"PUUUUUUU", "UUUUUUUU"}, {"UUPPPUUU", "UUUUUUUU"}, {"PPPUUUUU", "UUUUUUUU"}, {"UUUPPPUU", "UUUUUUUU"}, /* 24 */
    {"PPUUUUUU", "UUUUUUUU"}, {"PPPPUUUU", "UUUUUUUU"}, {"UUUPPPPP", "UUUUUUUU"}, {"UUPPUUUU", "UUUUUUUU"}, /* 28 */
    {"PPPPPPPP", "UUUUUUUU"}, {"UUUUPUUU", "UUUUUUUU"}, {"UUPPPPPP", "UUUUUUUU"}, {"PPPPPUUU", "UUUUUUUU"}, /* 32 */
    {"UUPUUUUU", "UUUUUUUU"}, {"PPPPPPUU", "UUUUUUUU"}, {"UPPPPPPP", "UUUUUUUU"}, {"PPPPPPPU", "UUUUUUUU"}, /* 36 */
    {"UUUUUUUU", "PPPPPPPP"}, {"UUUUUUUU", "PPPPPUUU"}, {"UUUUUUUU", "PPPUUUUU"}, {"UUUUUUUU", "UPPPPPPP"}, /* 40 */
    {"UUUUUUUU", "PPUUUUUU"}, {"UUUUUUUU", "UUUPPPPP"}, {"UUUUUUUU", "UUPPPPPP"}, {"UUUUUUUU", "PPPPPPUU"}, /* 44 */
    {"PPPPPPPP", "PPPPPPPP"}, {"PPPPPPPP", "UUPPPPPP"}, {"PPPUUUUU", "PPPUUUUU"}, {"UUUPPPPP", "UUUPPPPP"}, /* 48 */
    {"UUPPPPPP", "UUPPPPPP"}, {"PPPPPPPP", "PPPUUUUU"}, {"PPUUUUUU", "PPUUUUUU"}, {"UUPUUUUU", "UUPUUUUU"}, /* 52 */
};

/* Which of a code's two patterns applies: the own subframe's, to a frame's own
 * model (at its end, and as the next frame's first model), or the mid-frame
 * subframe's, to its mid-frame model. */
#define PULSED_OWN      0
#define PULSED_MID      1
/* The second channel a band is read in lies this far above it. */
#define PULSED_REACH_HZ 250.0

/* The IMBE renderings: P25's, and ProVoice's, which is P25's without the
 * pulsed state. */
static int
imbe_rendering(enum mbe_voiced_synthesis rendering) {
    return rendering == MBE_VOICED_SYNTHESIS_DVSI_IMBE || rendering == MBE_VOICED_SYNTHESIS_DVSI_PROVOICE;
}

/* The reserved code (0..55) a model has in `rendering`, or -1: one with no
 * voiced band, as the synthesis renders it (after adaptive smoothing, which
 * in P25's rendering can voice a band of a frame decoded with none: it then
 * has no code), whose
 * pitch is the one the codec's decoder stores for a reserved code, by its bit
 * pattern (mbe_imbe4400_pulsed_code() for P25, mbe_ambe2400_pulsed_code() for
 * D-STAR, each with its decoder's own pitch function). Nothing but the model's
 * voicing and pitch selects a pattern: no frame mark is read, so a caller's
 * model at a reserved pitch with no voiced band is a frame with that code (it
 * holds nothing that could be forged). Only D-STAR's rendering
 * (MBE_VOICED_SYNTHESIS_DVSI) and P25's (MBE_VOICED_SYNTHESIS_DVSI_IMBE) have
 * reserved codes; every other value (rate 33's, ProVoice's, the TIA
 * rendering's, any other) has none. Whether P25's rendering reads a code a
 * model has is the validity counter's to say (read_code()). The harmonic
 * count is 1..56 here. */
static int
pulsed_code(const mbe_parms* mp, enum mbe_voiced_synthesis rendering) {
    if ((rendering != MBE_VOICED_SYNTHESIS_DVSI && rendering != MBE_VOICED_SYNTHESIS_DVSI_IMBE)
        || !positive_normal(&mp->w0) || model_has_voiced_band(mp)) {
        return -1;
    }
    return (rendering == MBE_VOICED_SYNTHESIS_DVSI_IMBE) ? mbe_imbe4400_pulsed_code(mp->w0)
                                                         : mbe_ambe2400_pulsed_code(mp->w0);
}

/* Whether a state with the subframe renderings' mark (MBE_SUBFRAME_STATE_MARK,
 * which every subframe rendering writes alike) holds exactly `value` in
 * noiseOverlap[slot], by its bit pattern: anything else a caller's state holds
 * there (not a number, an infinity, a subnormal, a negative zero, a near
 * value), and any value in a state without that mark (one the TIA-102.BABA
 * rendering wrote, or a fresh one), is not it. The mark does not say which
 * subframe rendering wrote the state: D-STAR's and P25's both write a marked
 * 1.0f in PULSED_SLOT, and the other subframe renderings 0 in all three
 * slots. */
static int
stored_exactly(const mbe_parms* mp, int slot, float value) {
    uint32_t bits, want;
    if (!mbe_subframe_state_is_marked(mp)) {
        return 0;
    }
    memcpy(&bits, &mp->noiseOverlap[slot], sizeof(bits));
    memcpy(&want, &value, sizeof(want));
    return bits == want;
}

/*
 * P25's validity counter as the frame before left it (PULSED_COUNT_SLOT):
 * one of the whole numbers MBE_PULSED_COUNT_MIN..MBE_PULSED_COUNT_MAX stored
 * as a float, by its bit pattern; anything else, and a state without this
 * rendering's mark (a fresh stream), is 0.
 */
static int
stored_count(const mbe_parms* prev_mp) {
    for (int count = MBE_PULSED_COUNT_MIN; count <= MBE_PULSED_COUNT_MAX; count++) {
        if (stored_exactly(prev_mp, PULSED_COUNT_SLOT, (float)count)) {
            return count;
        }
    }
    return 0;
}

/*
 * The reserved code of this frame's model that the rendering reads, or -1.
 * D-STAR's reads every code a model has (pulsed_code()). P25's reads it only
 * while the validity counter the frame before left stands at 0 or more
 * (stored_count()), as US 7,970,606 describes its decoder (FIG. 8, steps 815
 * to 850: the table is read only while ValidCount is 0 or more), a guard
 * against a stream from an encoder that does not use the codes. The counter is
 * the document's, not a measurement: on DVSI's own P25 encodings it never
 * falls below 0 (docs/dvsi-parity.md, "D-STAR and P25: the pulsed state").
 */
static int
read_code(const mbe_parms* cur_mp, const mbe_parms* prev_mp, enum mbe_voiced_synthesis rendering) {
    const int code = pulsed_code(cur_mp, rendering);
    if (rendering == MBE_VOICED_SYNTHESIS_DVSI_IMBE && stored_count(prev_mp) < 0) {
        return -1;
    }
    return code;
}

/* The reserved code of the last frame's model that its frame read, or -1: in
 * P25's rendering only where that frame's state says its code was read
 * (PULSED_READ_SLOT), in D-STAR's every code it has. */
static int
last_read_code(const mbe_parms* prev_mp, enum mbe_voiced_synthesis rendering) {
    const int code = pulsed_code(prev_mp, rendering);
    if (rendering == MBE_VOICED_SYNTHESIS_DVSI_IMBE && !stored_exactly(prev_mp, PULSED_READ_SLOT, PULSED_READ)) {
        return -1;
    }
    return code;
}

/*
 * The validity counter this frame leaves in P25's rendering (0 in every other,
 * where none is kept), from the one the frame before left. The document
 * counts received frames: the counter moves for a model at the pitch some P25
 * pitch code decodes to (b0 0..207, mbe_imbe4400_pitch_code()) and no other.
 * A model with a voiced band (a tone model included) leaves it; one with no
 * voiced band at the pitch of a code of the table, one of the 56 or the
 * default code b0 25 (whose table entry is unvoiced in both subframes:
 * nothing is read for it), raises it by one, to MBE_PULSED_COUNT_MAX at most;
 * one with no voiced band at another code's pitch lowers it by one, to
 * MBE_PULSED_COUNT_MIN at least; one at a pitch no code decodes to (the repeat
 * limit's reset model and the initial state, at eq 46's nominal pitch of b0
 * 134, or a model a caller built) leaves it. The bounds and the steps are the
 * document's; that the counter starts at 0, counts the model as rendered
 * (after adaptive smoothing; a muted or repeated frame by the model it renders
 * or advances: a repeat within the limit replays a decoded model, and so
 * counts by its code again) and lets a model at no code's pitch leave it are
 * this library's choices.
 */
static int
next_count(const mbe_parms* cur_mp, const mbe_parms* prev_mp, enum mbe_voiced_synthesis rendering) {
    if (rendering != MBE_VOICED_SYNTHESIS_DVSI_IMBE) {
        return 0;
    }
    const int count = stored_count(prev_mp);
    if (model_has_voiced_band(cur_mp) || !positive_normal(&cur_mp->w0)) {
        return count;
    }
    const int b0 = mbe_imbe4400_pitch_code(cur_mp->w0);
    if (b0 < 0) {
        return count;
    }
    if (b0 == MBE_PULSED_P25_DEFAULT || (b0 >= MBE_PULSED_P25_FIRST && b0 < MBE_PULSED_P25_FIRST + MBE_PULSED_CODES)) {
        return (count < MBE_PULSED_COUNT_MAX) ? count + 1 : MBE_PULSED_COUNT_MAX;
    }
    return (count > MBE_PULSED_COUNT_MIN) ? count - 1 : MBE_PULSED_COUNT_MIN;
}

/* A code's pattern (PULSED_OWN or PULSED_MID) as a mask of eight channels,
 * or NULL for no code (-1). */
static const char*
code_mask(int code, int pattern) {
    return (code < 0) ? NULL : pulsed_patterns[code][pattern];
}

/* Whether a mask of eight channels (NULL: none) has a pulsed channel. */
static int
mask_pulses(const char* mask) {
    if (mask == NULL) {
        return 0;
    }
    for (int k = 0; k < 8; k++) {
        if (mask[k] == 'P') {
            return 1;
        }
    }
    return 0;
}

/* Whether a code's pattern (PULSED_OWN or PULSED_MID) has a pulsed channel;
 * none for no code (-1). */
static int
pattern_pulses(int code, int pattern) {
    return mask_pulses(code_mask(code, pattern));
}

/* The channel (0..7) of a frequency in Hz (finite, not negative): its 500 Hz
 * column, at most 7. Decided on the bit pattern, positive doubles ordering as
 * their patterns do, so that the conversion only ever sees a value under 7. */
static int
pulsed_channel(double hz) {
    const double position = hz / 500.0;
    const double top = 7.0;
    uint64_t bits, top_bits;
    memcpy(&bits, &position, sizeof(bits));
    memcpy(&top_bits, &top, sizeof(top_bits));
    return (bits >= top_bits) ? 7 : (int)position;
}

/* The unvoiced factor MBE_UNVOICED_MAGNITUDE_FACTOR / sqrt(w0) of a model's
 * pitch (positive and normal) as a float, also under x87 excess precision. */
static float
unvoiced_factor(float w0) {
    return mbe_round_to_float(MBE_UNVOICED_MAGNITUDE_FACTOR / sqrtf(w0));
}

/* A band's magnitude moved across the unvoiced factor (unvoiced_factor()):
 * divided by it to the voiced domain (`to_voiced`), multiplied by it to the
 * unvoiced one, in double, limited before it narrows (a caller's pitch can
 * make the factor tiny). The pulsed state's bands and the column reading of
 * P25's own models move a magnitude so. */
static float
magnitude_across(float magnitude, float factor, int to_voiced) {
    const double moved = to_voiced ? (double)magnitude / (double)factor : (double)magnitude * (double)factor;
    return (moved < (double)MAGNITUDE_LIMIT) ? (float)moved : MAGNITUDE_LIMIT;
}

/*
 * A model's pulsed bands under a mask of eight channels (a code's pattern,
 * code_mask(), or a rate-33 row's, row_mask(); NULL for none): in a model with
 * no voiced band, each unvoiced harmonic l, at f = l w0 4000 / pi Hz, whose
 * channel, or the channel of f + 250 Hz, is pulsed. A pulsed band takes its magnitude as a
 * voiced one (the unvoiced factor MBE_UNVOICED_MAGNITUDE_FACTOR / sqrt(w0) of
 * that model taken out: the pulse is the voiced pulse response) and plays no
 * noise (unvoiced_subframe()). A band with no state keeps none. The channels
 * of 500 Hz from 0 Hz are the table's. The 250 Hz reach was first fitted on
 * the study's numerical model of P25 frames deep inside runs with no voiced
 * band (against 0, 125 and 375 Hz) and measured again, on DVSI's decodes, by
 * scratch builds of the library after the gate sets were declared (against 0,
 * 125, 375 and 500 Hz). The frequency is formed in double from the float
 * pitch: a harmonic just under a channel's edge stays under it (in float it
 * could round onto it). A model with a voiced band (a
 * mid-frame model a caller's MBE_FRAME_MARK_PITCH_ABSENT held, say) takes no
 * pulsed band, so that the two excitations never meet in one model.
 */
static void
pulse_bands(struct mbe_subframe_model* model, const char* channels) {
    if (!mask_pulses(channels) || model->any_voiced || !positive_normal(&model->w0)) {
        return;
    }
    const float factor = unvoiced_factor(model->w0);
    for (int l = 1; l <= model->L; l++) {
        const double hz = (double)l * (double)model->w0 * (4000.0 / M_PI);
        if (model->voiced[l] != BAND_UNVOICED
            || (channels[pulsed_channel(hz)] != 'P' && channels[pulsed_channel(hz + PULSED_REACH_HZ)] != 'P')) {
            continue;
        }
        model->voiced[l] = BAND_PULSED;
        model->magnitude[l] = magnitude_across(model->magnitude[l], factor, 1);
        model->any_pulsed = 1;
    }
}

/*
 * The mid-frame pitch between two frames with no voiced band of which at least
 * one has a code that is read (read_code(), last_read_code()): in P25 this
 * frame's; in D-STAR the frame before's, unless this frame's own-subframe
 * pattern has a pulsed channel, and then this frame's, or the geometric mean of
 * the two if the frame before's own-subframe pattern has one too. Measured on
 * DVSI's decodes of the development and validation vectors (DVSI's own
 * encodings, on which P25's counter never falls below 0, so that every code is
 * read) against the geometric mean everywhere and against each codec's rule in
 * the other; that a code which is not read takes no part is this library's
 * reading of the published description of the counter, not a measurement. Returns
 * 0, and leaves *w0, where neither frame has a code that is read: between two
 * frames with no voiced band and no such code the geometric mean stays (DVSI's
 * default-code frames all share one pitch, so nothing there was measured).
 */
static int
pulsed_mid_pitch(const mbe_parms* prev_mp, const mbe_parms* cur_mp, enum mbe_voiced_synthesis rendering, float* w0) {
    const int cur = read_code(cur_mp, prev_mp, rendering);
    const int prev = last_read_code(prev_mp, rendering);
    if (cur < 0 && prev < 0) {
        return 0;
    }
    if (imbe_rendering(rendering)) {
        *w0 = cur_mp->w0;
    } else if (!pattern_pulses(cur, PULSED_OWN)) {
        *w0 = prev_mp->w0;
    } else {
        *w0 = pattern_pulses(prev, PULSED_OWN) ? sqrtf(prev_mp->w0 * cur_mp->w0) : cur_mp->w0;
    }
    return 1;
}

/* D-STAR's mid-frame pitch between two voiced frames of different pitch a and
 * b (each positive and normal; docs/dvsi-parity.md, "D-STAR: mid-frame
 * pitch"): their geometric mean times 1 + MBE_DSTAR_MID_PITCH_EXCESS
 * (mbe_subframe.h), formed in double from the stored floats and rounded to
 * float once. Its range: the product of two floats is exact in double and the
 * mean lies between a and b, so it is finite, positive and normal as they are;
 * times 1 + the excess it stays above FLT_MIN, and a mean so near FLT_MAX that
 * the product passes it gives 0, no pitch, which the caller rejects
 * (positive_normal()) as it rejects every pitch that is not positive and
 * normal (the conversion of a double past the float range is not defined).
 * The largest pair of neighbouring floats accepted, 0x7F7FFCB7 and 0x7F7FFCB8
 * (in either order), gives 4.0e-8 of FLT_MAX below it (0x7F7FFFFE), the next
 * pair up 1.9e-8 above it (0); no build's arithmetic moves either across.
 * Between the pitches of two codes (15,252 ordered pairs of different pitch)
 * the exact value lies at least 2.4e-12 of itself from a float rounding edge,
 * and the double formed here rounds to the float the exact value does. */
static float
dstar_mid_pitch(float a, float b) {
    const double pitch = sqrt((double)a * (double)b) * (1.0 + MBE_DSTAR_MID_PITCH_EXCESS);
    return (pitch <= (double)FLT_MAX) ? (float)pitch : 0.0f;
}

/* The mid-frame pitch: between the two frames' when both are pitched speech
 * or neither is, the voiced frame's when only one has a voiced band, unless
 * the unvoiced frame before a voiced one is marked as carrying its pitch
 * (MBE_FRAME_MARK_PITCH_CARRIES); between two frames with no voiced band of
 * which one has a reserved code that is read, in D-STAR's and P25's
 * renderings, as pulsed_mid_pitch() says.
 * Between two voiced frames of different pitch, the rate-33 rendering plays
 * the floored parabola for the geometric mean (ambe2450_mid_pitch();
 * docs/dvsi-parity.md, "Rate 33: mid-frame pitch"), read on DVSI's rate-33
 * pulse-train vectors, and between two voiced frames of one pitch that pitch;
 * D-STAR's rendering (and every rendering that is neither rate 33's nor one of
 * the IMBE renderings) the geometric mean times one constant
 * (dstar_mid_pitch()), and between two voiced
 * frames of one pitch that pitch. Between two models with a voiced band
 * P25's rendering plays the floored parabola of imbe_mid_pitch(), at an
 * unchanged pitch as at a step; ProVoice's keeps the geometric mean. Both
 * pitches are positive and normal here (mbe_subframe_mid_model()). */
static float
mid_pitch(const mbe_parms* prev_mp, const mbe_parms* cur_mp, enum mbe_voiced_synthesis rendering) {
    const int prev_voiced = model_has_voiced_band(prev_mp);
    const int cur_voiced = model_has_voiced_band(cur_mp);
    if (prev_voiced && !cur_voiced) {
        return prev_mp->w0;
    }
    if (cur_voiced && !prev_voiced && mbe_frame_mark(prev_mp) != MBE_FRAME_MARK_PITCH_CARRIES) {
        return cur_mp->w0;
    }
    float pulsed;
    if (!prev_voiced && !cur_voiced && pulsed_mid_pitch(prev_mp, cur_mp, rendering, &pulsed)) {
        return pulsed;
    }
    if (prev_voiced && cur_voiced) {
        if (rendering == MBE_VOICED_SYNTHESIS_DVSI_IMBE) {
            return imbe_mid_pitch(prev_mp->w0, cur_mp->w0);
        }
        /* D-STAR's and rate 33's renderings, and every one that is not an IMBE
         * rendering; ProVoice's falls through to the geometric mean. */
        if (!imbe_rendering(rendering)) {
            if (same_pitch(&prev_mp->w0, &cur_mp->w0)) {
                return cur_mp->w0;
            }
            return (rendering == MBE_VOICED_SYNTHESIS_DVSI_AMBE2450) ? ambe2450_mid_pitch(prev_mp->w0, cur_mp->w0)
                                                                     : dstar_mid_pitch(prev_mp->w0, cur_mp->w0);
        }
    }
    return sqrtf(prev_mp->w0 * cur_mp->w0);
}

/* ---- the mid-frame voicing of D-STAR and P25: 500 Hz columns ---- */

/*
 * The mid-frame model of D-STAR's and P25's renderings is voiced by one rule
 * (docs/dvsi-parity.md, "D-STAR and P25: mid-frame voicing by columns"). It
 * was fitted to per-harmonic labels of DVSI's decodes of its development and
 * validation vectors (each label says which of two test decodes is nearer
 * DVSI's in a harmonic's band), and the DVMEGA DVstick 30's single-band step
 * curves of #157 come closer with it; it is not taken from a document, and what
 * DVSI's decoders compute is not known. A band in the same state in both
 * frames (each read at its harmonic nearest the band, nearest_harmonic())
 * keeps it; in P25's rendering, whose frames' own models are voiced by the
 * columns (p25_column_voicing()), each state is the one that frame's own model
 * plays there, by the columns, so that two own models that read alike play
 * that reading at mid-frame (the clause on the decoded states, and no clause,
 * measured worse on DVSI's decodes: docs/dvsi-parity.md). One whose state differs is voiced at mid-frame if and only if M(k)
 * or M(k') holds, k the 500 Hz column of the band's frequency and k' the
 * column of the frequency 250 Hz higher:
 *
 *     M(k) = (Sp(k) and Sc(k)) or (Sp(k) != Sc(k) and Sp(k + 1) != Sc(k + 1))
 *
 * with Sp and Sc the two frames' voicing sampled at the columns (the samples,
 * not the bands' states), the sample past the last column unvoiced in both. A
 * frame with no voiced band is unvoiced in every band and sample; a band that
 * plays nothing in either frame (BAND_NONE, a caller's state) plays nothing
 * (column_band_state()). At an onset M(k) reduces to Sc(k) and Sc(k + 1); at a
 * frame marked MBE_FRAME_MARK_PITCH_ABSENT with no voiced band, to Sp(k) and
 * Sp(k + 1).
 */

/* Columns 0..7, and the sample past the last, always unvoiced. */
#define COLUMNS          8
/* P25's columns: column 0 from 0 Hz to MBE_VOICING_REACH_HZ, each next one
 * P25_COLUMN_HZ wide, column 7 above 3505 Hz. */
#define P25_COLUMN_HZ    500.0
/* The second column the rule reads lies this far above the band. */
#define COLUMN_REACH_HZ  250.0
/* P25's last band, harmonics 34 to L of a frame with more than 36 (12 bands). */
#define P25_FULL_BANDS_L 36
#define P25_LAST_BAND    34

/* A frame's voicing sampled at the columns: [COLUMNS] is past the last. */
struct column_samples {
    int voiced[COLUMNS + 1];
};

/* Whether a frame is voiced at its harmonic at or next above `position` (in
 * harmonics of its pitch, positive and finite), harmonics past `last` (at most
 * L) reading unvoiced. Decided on the bit pattern, positive doubles ordering
 * as their patterns do, so that the conversion only ever sees a value from 0
 * to `last`. */
static int
voiced_from(const mbe_parms* mp, double position, int last) {
    const double end = (double)last;
    uint64_t bits, end_bits;
    memcpy(&bits, &position, sizeof(bits));
    memcpy(&end_bits, &end, sizeof(end_bits));
    if (bits > end_bits) {
        return 0;
    }
    const int l = (int)ceil(position);
    return mp->Vl[(l < 1) ? 1 : l] == 1;
}

/* P25's samples (the reading of PR #198's onset columns): S(0) at harmonic 1,
 * S(k) for k = 1..7 at the harmonic at or next above MBE_VOICING_REACH_HZ +
 * P25_COLUMN_HZ (k - 1), unvoiced past L. The last band of a frame with more
 * than P25_FULL_BANDS_L harmonics, voiced while harmonic P25_LAST_BAND - 1 is
 * not, reads as unvoiced (a fit to the labels of DVSI's decodes, which mostly
 * do not sound such a band at mid-frame where a column it covers would:
 * docs/dvsi-parity.md). In P25's rendering the frame's own model is voiced
 * by these samples too (p25_column_voicing()), so it plays that band unvoiced
 * as well, and a model voiced there alone plays with no voiced band; the
 * decoded voicing, and ProVoice's own model, keep it. The edges' positions
 * among the frame's harmonics are quotients formed in double from its stored
 * pitch, positive and normal: for every P25 pitch code each lies at least
 * 5.97e-5 of a harmonic from a whole number (b0 152 at 2005 Hz, 23.99994
 * harmonics), and at ProVoice's nominal pitch at least 1.58e-4 (b0 160 at
 * 2005 Hz; test_p25_onset_edges in test_subframe_synthesis.c), far past any
 * difference the arithmetic of a build (x87 excess precision, fast-math's
 * reordering) can make. */
static void
p25_samples(const mbe_parms* mp, struct column_samples* samples) {
    const double harmonics_per_hz = M_PI / (4000.0 * (double)mp->w0);
    const int isolated_last =
        (mp->L > P25_FULL_BANDS_L) && (mp->Vl[P25_LAST_BAND] == 1) && (mp->Vl[P25_LAST_BAND - 1] != 1);
    const int last = isolated_last ? P25_LAST_BAND - 1 : mp->L;
    samples->voiced[0] = mp->Vl[1] == 1;
    for (int k = 1; k < COLUMNS; k++) {
        const double hz = (double)MBE_VOICING_REACH_HZ + (P25_COLUMN_HZ * (double)(k - 1));
        samples->voiced[k] = voiced_from(mp, hz * harmonics_per_hz, last);
    }
    samples->voiced[COLUMNS] = 0;
}

/* P25's column (0..7) of a frequency in Hz (finite, not negative). */
static int
p25_column(double hz) {
    int k = 0;
    while (k < COLUMNS - 1 && hz >= (double)MBE_VOICING_REACH_HZ + (P25_COLUMN_HZ * (double)k)) {
        k++;
    }
    return k;
}

/*
 * A P25 own model's voicing by the 500 Hz columns (docs/dvsi-parity.md, "P25:
 * the bands that start with the frame"): DVSI's P25 decoder voices a frame's
 * own model, as it voices the mid-frame model, by the columns of its bands,
 * not by the bands of three harmonics: the frame's samples (p25_samples(),
 * the mid-frame rule's, the isolated last band read as unvoiced) and harmonic
 * l, at l w0 4000 / pi Hz in double, voiced if the column of that frequency or
 * of 250 Hz more (COLUMN_REACH_HZ, p25_column()) is. A band that turns voiced
 * takes its magnitude with the unvoiced factor taken out, one that turns
 * unvoiced with it put in (magnitude_across()). Not for a model with no voiced
 * band (it keeps its bands and its pulsed state), nor a tone model
 * (p25_tone_model()); a band with no state keeps none. A model whose voiced
 * bands all lie off the samples (a voiced band between two sample harmonics,
 * or only the isolated last band) reads with none. The decoded model, its
 * voicing and the prediction history are not touched: this is the rendering.
 * Measured on DVSI's decodes of its own P25 encodings: the unvoiced harmonics
 * just above the voiced region of a steady mixed frame are not DVSI's noise
 * (its decode is incoherent with ours there), and the column reading agrees
 * with per-harmonic labels of DVSI's decodes where the bands disagree.
 * What reads which voicing: the models' bands, so the voiced train and its
 * pulses, the unvoiced synthesis's bands and the pulse train's carrying
 * (train_runs_on(): the last frame's own model as rendered), read the column
 * reading; the decoded (smoothed) voicing of the parameter sets still decides
 * the mark of the model rendered (mark_rendered_model()), the mid-frame pitch's
 * cases, whether the mid-frame rule applies (column_rule()), the reserved
 * codes of the pulsed state (pulsed_code(): a model with no voiced band, which
 * this leaves alone) and the low band's tracker (low_cut_moves(): a column
 * reading there measured no better on DVSI's decodes, so the low band's rule
 * stands). A model emptied by the columns (no DVSI encoding has one; channel
 * errors' smoothing makes a few) plays with no voiced band: kept decoded, it
 * measured farther from DVSI's decodes of the channel-error vectors.
 */
/* Whether P25's column reading voices harmonic l of a frame of pitch w0
 * (positive and normal) whose samples are `samples` (p25_samples()): the
 * column of its frequency, l w0 4000 / pi Hz in double, or of 250 Hz more. */
static int
p25_column_reads(const struct column_samples* samples, float w0, int l) {
    const double hz = ((double)w0 * (double)l * 4000.0) / M_PI;
    return samples->voiced[p25_column(hz)] || samples->voiced[p25_column(hz + COLUMN_REACH_HZ)];
}

/* Whether P25's rendering reads a model's own voicing by the columns: a model
 * with a voiced band (as the synthesis renders it) that is no tone model. */
static int
p25_reads_by_columns(const mbe_parms* mp) {
    return model_has_voiced_band(mp) && !p25_tone_model(mp);
}

static void
p25_column_voicing(const mbe_parms* mp, struct mbe_subframe_model* model) {
    if (!model->any_voiced || !p25_reads_by_columns(mp)) {
        return;
    }
    struct column_samples samples;
    p25_samples(mp, &samples);
    const float factor = unvoiced_factor(model->w0);
    for (int l = 1; l <= model->L; l++) {
        const int state = model->voiced[l];
        if (state != BAND_VOICED && state != BAND_UNVOICED) {
            continue;
        }
        const int voiced = p25_column_reads(&samples, model->w0, l);
        if (voiced != (state == BAND_VOICED)) {
            model->voiced[l] = (unsigned char)(voiced ? BAND_VOICED : BAND_UNVOICED);
            model->magnitude[l] = magnitude_across(model->magnitude[l], factor, voiced);
        }
    }
    note_voiced(model);
}

/* mbe_subframe_own_model() in P25's rendering: the phases from
 * p25_phase_log2_inputs() (decided by the voicing the frame holds, before the
 * columns), the voicing by the columns (p25_column_voicing()). A body of its
 * own, so that the other renderings' code stays as it was. */
static void
p25_own_model(const mbe_parms* mp, struct mbe_subframe_model* model) {
    double log2_amplitudes[57] = {0};
    float envelope[57] = {0};

    memset(model, 0, sizeof(*model));
    if (!mbe_harmonic_count_is_valid(mp->L)) {
        return;
    }
    model->L = mp->L;
    if (!positive_normal(&mp->w0)) {
        for (int l = 1; l <= model->L; l++) {
            model->voiced[l] = BAND_NONE;
        }
        return;
    }
    model->w0 = mp->w0;
    for (int l = 1; l <= mp->L; l++) {
        model->voiced[l] = (unsigned char)band_state(mp, l);
        model->magnitude[l] = positive_normal(&mp->Ml[l]) ? limited_magnitude(mp->Ml[l]) : 0.0f;
    }
    note_voiced(model);
    p25_phase_log2_inputs(mp, log2_amplitudes);
    for (int l = 1; l <= mp->L; l++) {
        envelope[l] = (float)log2_amplitudes[l];
    }
    mbe_regenerate_phases_log2(envelope, model->L, model->phase);
    p25_column_voicing(mp, model);
}

void
mbe_subframe_rendered_own_model(const mbe_parms* mp, enum mbe_voiced_synthesis rendering,
                                struct mbe_subframe_model* model) {
    if (rendering == MBE_VOICED_SYNTHESIS_DVSI_IMBE) {
        p25_own_model(mp, model);
    } else {
        mbe_subframe_own_model(mp, model);
    }
}

/* A D-STAR position among the 500 Hz columns as the decoder forms it to voice
 * harmonic l (mbe_ambe2400_harmonic_voiced(): l 16 f0, rounded to float, also
 * under x87 excess precision). */
static float
dstar_position(int l, float f0) {
    return mbe_round_to_float((float)l * 16.0f * f0);
}

/* The D-STAR column holding a position (positive, or zero, or infinite), at
 * most 7, as the decoder takes it: its whole part. Decided on the bit pattern,
 * so that the conversion only ever sees a value under 7: a caller's pitch can
 * put a position past any int. */
static int
dstar_column(float position) {
    const float top = 7.0f;
    uint32_t bits, top_bits;
    memcpy(&bits, &position, sizeof(bits));
    memcpy(&top_bits, &top, sizeof(top_bits));
    return (bits >= top_bits) ? 7 : (int)position;
}

/* A frame's fundamental in cycles per sample, rounded to float (x87). */
static float
dstar_f0(float w0) {
    return mbe_round_to_float(w0 / (2.0f * (float)M_PI));
}

/* D-STAR's samples: both columns of 1 kHz band j (b1's bit for it) take the
 * frame's voicing at the band's lowest harmonic, the first whose column (by
 * the decoder's arithmetic) lies in the band; a band that holds no harmonic (a
 * caller's state) reads as unvoiced. The pitch is the stored one, positive and
 * normal; at the ordinary D-STAR pitch codes, 0 to 123, the columns it gives
 * are the decoder's, each position at least 6.5e-5 of a column from a whole
 * number and 1.8e-5 from a half in every build measured
 * (test_dstar_column_edges in test_subframe_synthesis.c). Code 124, the
 * silence model (L 14, 250 Hz), puts its harmonics exactly on positions 0.5
 * and 1.0, a margin of zero; it decodes with no voiced band, and an exact edge
 * lies in the upper column (test_dstar_exact_column_edge). */
static void
dstar_samples(const mbe_parms* mp, struct column_samples* samples) {
    const float f0 = dstar_f0(mp->w0);
    int band = 0;
    memset(samples, 0, sizeof(*samples));
    for (int l = 1; l <= mp->L && band < COLUMNS / 2; l++) {
        const int own = dstar_column(dstar_position(l, f0)) / 2;
        if (own >= band) {
            const int column = own + own;
            samples->voiced[column] = mp->Vl[l] == 1;
            samples->voiced[column + 1] = mp->Vl[l] == 1;
            band = own + 1;
        }
    }
}

/* The two frames' samples and how the rendering finds a band's columns. */
struct column_rule {
    struct column_samples prev, cur;
    int dstar; /* D-STAR's columns, else P25's */
};

/* Whether the mid-frame model's bands are voiced by the columns: in D-STAR's
 * and P25's renderings, for a frame with a voiced band, or with none when it is
 * marked MBE_FRAME_MARK_PITCH_ABSENT. No mark of the previous model is read
 * (that model is caller state: a P25 tone model before this frame is read in
 * the columns as any model is). Sets the samples. */
static int
column_rule(const mbe_parms* prev_mp, const mbe_parms* cur_mp, enum mbe_voiced_synthesis rendering,
            struct column_rule* rule) {
    if (rendering == MBE_VOICED_SYNTHESIS_DVSI_AMBE2450) {
        return 0;
    }
    if (!model_has_voiced_band(cur_mp) && mbe_frame_mark(cur_mp) != MBE_FRAME_MARK_PITCH_ABSENT) {
        return 0;
    }
    rule->dstar = !imbe_rendering(rendering);
    if (rule->dstar) {
        dstar_samples(prev_mp, &rule->prev);
        dstar_samples(cur_mp, &rule->cur);
    } else {
        p25_samples(prev_mp, &rule->prev);
        p25_samples(cur_mp, &rule->cur);
    }
    return 1;
}

/* M(k): column k (0..7) voiced at mid-frame. */
static int
column_voiced(const struct column_rule* rule, int k) {
    const int* p = rule->prev.voiced;
    const int* c = rule->cur.voiced;
    return (p[k] && c[k]) || ((p[k] != c[k]) && (p[k + 1] != c[k + 1]));
}

/* Whether harmonic l of the mid-frame model, of pitch w0 (positive and
 * normal), lies in a column voiced at mid-frame, or 250 Hz below one. Where
 * the mid-frame pitch is a frame's own (an onset after a frame whose pitch does
 * not carry, a frame lacking a pitch, two frames of one pitch code) the
 * harmonics lie as far from the columns' edges as the frames' do
 * (test_p25_onset_edges, test_dstar_column_edges, for the ordinary codes);
 * between two frames of different pitch, an onset after a pitch-carrying code
 * among them, their geometric mean can put a harmonic anywhere. */
static int
columns_voice(const struct column_rule* rule, float w0, int l) {
    if (rule->dstar) {
        const float position = dstar_position(l, dstar_f0(w0));
        const int above = dstar_column(mbe_round_to_float(position + 0.5f));
        return column_voiced(rule, dstar_column(position)) || column_voiced(rule, above);
    }
    const double hz = ((double)w0 * (double)l * 4000.0) / M_PI;
    return column_voiced(rule, p25_column(hz)) || column_voiced(rule, p25_column(hz + COLUMN_REACH_HZ));
}

/* A frame's harmonic nearest harmonic l of the mid-frame model of pitch w0
 * (both pitches positive and normal), 1..L, for the columns' rule: the
 * position l w0 / mp->w0 formed in double from the stored pitches, a half
 * added and its whole part taken, so that a position exactly halfway between
 * two harmonics (a tie) takes the upper one. In double because the float
 * quotient harmonic_at() forms rounds a position just under a half to the
 * half itself, and so to the wrong neighbour: a band voiced in both frames was
 * taken for one that changes (found at 33.4999986 of a P25 frame's harmonics
 * at the pitch the decoder then played for b0 134, its mid-frame harmonic 36
 * after a frame at b0 161; at the grid pitches and the floored quadratic, b0
 * 109 then 163, harmonic 3 at 3.49999997 of the second frame's harmonics, and
 * over the ordered pairs of different codes 50 harmonic and frame
 * observations on 36 pairs where the two quotients take different
 * neighbours). The index is made on the bit pattern, positive doubles ordering
 * as their patterns do. */
static int
nearest_harmonic(const mbe_parms* mp, float w0, int l) {
    const double position = (((double)w0 * (double)l) / (double)mp->w0) + 0.5;
    const double first = 1.0;
    const double last = (double)mp->L;
    uint64_t bits, first_bits, last_bits;
    memcpy(&bits, &position, sizeof(bits));
    memcpy(&first_bits, &first, sizeof(first_bits));
    memcpy(&last_bits, &last, sizeof(last_bits));
    if (bits < first_bits) {
        return 1;
    }
    return (bits >= last_bits) ? mp->L : (int)position;
}

/* The state of the mid-frame model's band l by the columns: each frame's state
 * at its harmonic nearest the band (nearest_harmonic()); a band that plays
 * nothing in either frame (BAND_NONE: a caller's voicing that is neither 0 nor
 * 1) plays nothing; one in the same state in both keeps it; else the columns
 * decide. */
static int
column_band_state(const mbe_parms* prev_mp, const mbe_parms* cur_mp, const struct column_rule* rule,
                  const struct mbe_subframe_model* model, int l) {
    const int before = band_state(prev_mp, nearest_harmonic(prev_mp, model->w0, l));
    const int now = band_state(cur_mp, nearest_harmonic(cur_mp, model->w0, l));
    if (before == BAND_NONE || now == BAND_NONE) {
        return BAND_NONE;
    }
    if (before == now) {
        return now;
    }
    return columns_voice(rule, model->w0, l) ? BAND_VOICED : BAND_UNVOICED;
}

/* columns_voice() for P25's columns, in P25's rendering: a copy, so that the
 * other renderings' code keeps its inlining (p25_fill_mid_bands()). */
static int
p25_columns_voice(const struct column_rule* rule, float w0, int l) {
    const double hz = ((double)w0 * (double)l * 4000.0) / M_PI;
    return column_voiced(rule, p25_column(hz)) || column_voiced(rule, p25_column(hz + COLUMN_REACH_HZ));
}

/* column_band_state() in P25's rendering (p25_fill_mid_bands()): each frame's
 * state is the one its own model plays, by the columns (p25_column_voicing()),
 * for a frame whose own model is read so (p25_reads_by_columns()). */
static int
p25_column_band_state(const mbe_parms* prev_mp, const mbe_parms* cur_mp, const struct column_rule* rule,
                      const struct mbe_subframe_model* model, int l) {
    const int at_prev = nearest_harmonic(prev_mp, model->w0, l);
    const int at_cur = nearest_harmonic(cur_mp, model->w0, l);
    int before = band_state(prev_mp, at_prev);
    int now = band_state(cur_mp, at_cur);
    if (before == BAND_NONE || now == BAND_NONE) {
        return BAND_NONE;
    }
    /* Each frame's state as its own model plays it (p25_column_voicing()). */
    if (p25_reads_by_columns(prev_mp)) {
        before = p25_column_reads(&rule->prev, prev_mp->w0, at_prev) ? BAND_VOICED : BAND_UNVOICED;
    }
    if (p25_reads_by_columns(cur_mp)) {
        now = p25_column_reads(&rule->cur, cur_mp->w0, at_cur) ? BAND_VOICED : BAND_UNVOICED;
    }
    if (before == now) {
        return now;
    }
    return p25_columns_voice(rule, model->w0, l) ? BAND_VOICED : BAND_UNVOICED;
}

/* Whether the rate-33 rendering's mid-frame model keeps the previous frame's
 * voicing instead of taking this frame's: a frame with no voiced band marked
 * MBE_FRAME_MARK_PITCH_ABSENT, after a frame voiced at its harmonic at or next
 * above MBE_VOICING_REACH_HZ. No rate-33 decoder writes that mark (a caller's
 * state can hold it); this is the hold every rendering applied before the
 * columns' rule replaced it in D-STAR's and P25's, kept so that rate 33's
 * rendering stays exactly as it was. */
static int
rate33_voicing_holds(const mbe_parms* prev_mp, const mbe_parms* cur_mp) {
    if (mbe_frame_mark(cur_mp) != MBE_FRAME_MARK_PITCH_ABSENT || model_has_voiced_band(cur_mp)) {
        return 0;
    }
    const float position = ceilf((MBE_VOICING_REACH_HZ * ((2.0f * (float)M_PI) / 8000.0f)) / prev_mp->w0);
    int within;
    return prev_mp->Vl[harmonic_below(position, prev_mp->L, &within)] == 1;
}

/* ---- the mid-frame voicing of rate 33's rows 13 and 17 ---- */

/* The 500 Hz columns the mid-frame model of a frame so marked voices, as V/UV
 * rows (mbe_ambe2450_harmonic_voiced()). */
static const int mid_column_0[8] = {1, 0, 0, 0, 0, 0, 0, 0};
static const int mid_columns_0_1[8] = {1, 1, 0, 0, 0, 0, 0, 0};

/* The mid-frame row of the current frame in the rate-33 rendering
 * (MBE_FRAME_MARK_MID_COLUMN_0, MBE_FRAME_MARK_MID_COLUMNS_0_1), or NULL for a
 * frame that takes its voicing at mid-frame from the frames around it. */
static const int*
mid_row(const mbe_parms* cur_mp, enum mbe_voiced_synthesis rendering) {
    if (rendering != MBE_VOICED_SYNTHESIS_DVSI_AMBE2450) {
        return NULL;
    }
    switch (mbe_frame_mark(cur_mp)) {
        case MBE_FRAME_MARK_MID_COLUMN_0: return mid_column_0;
        case MBE_FRAME_MARK_MID_COLUMNS_0_1: return mid_columns_0_1;
        default: return NULL;
    }
}

/* Whether a row voices harmonic l of the mid-frame model, at its own pitch,
 * by the rate-33 decoder's rule. A harmonic at or above Nyquist (a caller's
 * pitch can put one there, and its column past any index) lies in the top
 * column, which neither row voices; the test is on the bit pattern of the
 * positive (or infinite) frequency, so that fast-math cannot pass one by. */
static int
row_voices(const int row[8], const struct mbe_subframe_model* model, int l) {
    const float w = model->w0 * (float)l;
    const float nyquist = (float)M_PI;
    uint32_t bits, nyquist_bits;
    memcpy(&bits, &w, sizeof(bits));
    memcpy(&nyquist_bits, &nyquist, sizeof(nyquist_bits));
    if (bits >= nyquist_bits) {
        return 0;
    }
    return mbe_ambe2450_harmonic_voiced(row, l, model->w0 / (2.0f * (float)M_PI));
}

/* The mid-frame model's voicing, magnitudes and phases (D-STAR's and rate
 * 33's renderings then read the magnitudes and phases again by position:
 * read_mid_bands_by_position()), its pitch
 * and harmonic count being set: each band's state by the columns (`columns`, column_rule())
 * or, where they do not apply, that of the frame whose voicing stands at
 * mid-frame (`voicing`) at the band's frequency, and the
 * two frames' magnitudes at the band's frequency, met in the log domain. A late
 * onset (`late_onset`) voices no band; a frame with a mid-frame row (`row`,
 * mid_row()) takes each band's voicing from the row (a band with no state
 * keeps none). Its phases come from the mean of the two frames' decoded
 * log2 amplitudes (phase_log2_amplitudes()), each read at the band's
 * frequency as the magnitudes are and used as the decoder stored it: where
 * common_log2_magnitudes() takes the unvoiced factor out of an unvoiced band's
 * Ml, nothing is taken out of or put into its log2Ml, which carries no such
 * factor (an AMBE decoder builds an ordinary voice frame's unvoiced band as
 * Ml = MBE_UNVOICED_MAGNITUDE_FACTOR / sqrt(w0) times 2^log2Ml; Ml then also
 * carries what log2Ml does not, such as rate 33's further silence scale and
 * spectral enhancement). P25's rendering has its own copy,
 * p25_fill_mid_bands(), whose decoded log2Ml of an unvoiced band is the IMBE
 * magnitude itself. It regenerates the phases only where `phases` is set:
 * ProVoice's rendering passes 1, the AMBE renderings 0, their second pass
 * (read_mid_bands_by_position()) regenerating them from its own reading. */
static void
fill_mid_bands(const mbe_parms* prev_mp, const mbe_parms* cur_mp, const mbe_parms* voicing, int late_onset,
               const struct column_rule* columns, const int* row, int phases, struct mbe_subframe_model* model) {
    const double unvoiced = unvoiced_log2_factor(model->w0);
    double prev_log2[57], cur_log2[57], prev_phase_log2[57], cur_phase_log2[57];
    float envelope[57] = {0};

    common_log2_magnitudes(prev_mp, prev_log2);
    common_log2_magnitudes(cur_mp, cur_log2);
    phase_log2_amplitudes(prev_mp, prev_phase_log2);
    phase_log2_amplitudes(cur_mp, cur_phase_log2);
    for (int l = 1; l <= model->L; l++) {
        const float w = model->w0 * (float)l;
        int state = (columns != NULL) ? column_band_state(prev_mp, cur_mp, columns, model, l)
                                      : band_state(voicing, harmonic_at(voicing, w));
        if (late_onset && state == BAND_VOICED) {
            state = BAND_UNVOICED;
        }
        if (row != NULL && state != BAND_NONE) {
            state = row_voices(row, model, l) ? BAND_VOICED : BAND_UNVOICED;
        }
        const double mean = 0.5 * (log2_magnitude_at(prev_mp, prev_log2, w) + log2_magnitude_at(cur_mp, cur_log2, w));
        model->voiced[l] = (unsigned char)state;
        if (mean > LOG2_FLOOR) {
            /* Limited before it narrows: a caller's state can put it past what a float holds. */
            const double magnitude = exp2(mean + ((state == BAND_UNVOICED) ? unvoiced : 0.0));
            model->magnitude[l] = (magnitude < (double)MAGNITUDE_LIMIT) ? (float)magnitude : MAGNITUDE_LIMIT;
        }
        envelope[l] =
            (float)(0.5
                    * (log2_magnitude_at(prev_mp, prev_phase_log2, w) + log2_magnitude_at(cur_mp, cur_phase_log2, w)));
    }
    note_voiced(model);
    if (phases) {
        mbe_regenerate_phases_log2(envelope, model->L, model->phase);
    }
}

/* The mid-frame model's magnitudes and phases as D-STAR's and rate 33's
 * renderings read the two frames, its band states set (fill_mid_bands()):
 * each frame's magnitude and phase source for band l at its position among the
 * frame's harmonics (log2_magnitude_by_position()), met in the log domain as
 * fill_mid_bands() meets the frequency readings, which they replace. A second
 * pass, not a second copy of fill_mid_bands(), and not inlined: with that loop
 * in two bodies GCC's code for the 32-bit Release build (x87 excess precision)
 * outlined the band states' functions and moved P25's and ProVoice's samples,
 * which this change set leaves byte for byte. */
static MBE_NOINLINE void
read_mid_bands_by_position(const mbe_parms* prev_mp, const mbe_parms* cur_mp, const double* previous_shift,
                           struct mbe_subframe_model* model) {
    const double unvoiced = log2((double)MBE_UNVOICED_MAGNITUDE_FACTOR / sqrt((double)model->w0));
    double prev_log2[57], cur_log2[57], prev_phase_log2[57], cur_phase_log2[57];
    float envelope[57] = {0};

    common_log2_magnitudes(prev_mp, prev_log2);
    common_log2_magnitudes(cur_mp, cur_log2);
    phase_log2_amplitudes(prev_mp, prev_phase_log2);
    phase_log2_amplitudes(cur_mp, cur_phase_log2);
    if (previous_shift != NULL) {
        /* The previous model read at another gain (silence_mean_shift()): both
         * of its readings, over its own harmonics, which every position of the
         * mid-frame model reads, as the model's magnitudes times 2^shift and its
         * log2Ml plus shift would read. The shift comes only with a model every
         * band of which lies where a decode puts it, its magnitudes positive and
         * normal before and after the shift and its log2Ml far inside the phase
         * reading's bounds (mbe_ambe2450_silence_mean_shift()), so no band is
         * read as silent, at the phase floor or clamped, before or after. */
        for (int l = 1; l <= prev_mp->L; l++) {
            prev_log2[l] += *previous_shift;
            prev_phase_log2[l] += *previous_shift;
        }
    }
    for (int l = 1; l <= model->L; l++) {
        const double mean = 0.5
                            * (log2_magnitude_by_position(prev_mp, prev_log2, l, model->L)
                               + log2_magnitude_by_position(cur_mp, cur_log2, l, model->L));
        model->magnitude[l] = 0.0f;
        if (mean > LOG2_FLOOR) {
            /* Limited before it narrows: a caller's state can put it past what a float holds. */
            const double magnitude = exp2(mean + ((model->voiced[l] == BAND_UNVOICED) ? unvoiced : 0.0));
            model->magnitude[l] = (magnitude < (double)MAGNITUDE_LIMIT) ? (float)magnitude : MAGNITUDE_LIMIT;
        }
        envelope[l] = (float)(0.5
                              * (log2_magnitude_by_position(prev_mp, prev_phase_log2, l, model->L)
                                 + log2_magnitude_by_position(cur_mp, cur_phase_log2, l, model->L)));
    }
    mbe_regenerate_phases_log2(envelope, model->L, model->phase);
}

/* fill_mid_bands() in P25's rendering, a body of its own: each frame's phase
 * inputs are p25_phase_log2_inputs() (its unvoiced bands with the unvoiced
 * factor taken out at its own pitch, before the two are read at the band's
 * frequency), and the columns are P25's (p25_column_band_state()). Kept apart,
 * with its own copies of the column helpers, so that the other renderings'
 * code is the code it was: one body serving both moved D-STAR's and rate 33's
 * samples in the 32-bit Release build (x87), where a helper with a second
 * caller is no longer inlined and the protected arithmetic spills otherwise. */
static void
p25_fill_mid_bands(const mbe_parms* prev_mp, const mbe_parms* cur_mp, const mbe_parms* voicing, int late_onset,
                   const struct column_rule* columns, const int* row, struct mbe_subframe_model* model) {
    const double unvoiced = unvoiced_log2_factor(model->w0);
    double prev_log2[57], cur_log2[57], prev_phase_log2[57], cur_phase_log2[57];
    float envelope[57] = {0};

    /* The caller has checked them (mbe_subframe_mid_model()); stated again
     * here, where the arrays are indexed by them. */
    if (!mbe_harmonic_count_is_valid(prev_mp->L) || !mbe_harmonic_count_is_valid(cur_mp->L)
        || !mbe_harmonic_count_is_valid(model->L)) {
        return;
    }
    common_log2_magnitudes(prev_mp, prev_log2);
    common_log2_magnitudes(cur_mp, cur_log2);
    p25_phase_log2_inputs(prev_mp, prev_phase_log2);
    p25_phase_log2_inputs(cur_mp, cur_phase_log2);
    for (int l = 1; l <= model->L; l++) {
        const float w = model->w0 * (float)l;
        int state = (columns != NULL) ? p25_column_band_state(prev_mp, cur_mp, columns, model, l)
                                      : band_state(voicing, harmonic_at(voicing, w));
        if (late_onset && state == BAND_VOICED) {
            state = BAND_UNVOICED;
        }
        if (row != NULL && state != BAND_NONE) {
            state = row_voices(row, model, l) ? BAND_VOICED : BAND_UNVOICED;
        }
        const double mean = 0.5 * (log2_magnitude_at(prev_mp, prev_log2, w) + log2_magnitude_at(cur_mp, cur_log2, w));
        model->voiced[l] = (unsigned char)state;
        if (mean > LOG2_FLOOR) {
            /* Limited before it narrows: a caller's state can put it past what a float holds. */
            const double magnitude = exp2(mean + ((state == BAND_UNVOICED) ? unvoiced : 0.0));
            model->magnitude[l] = (magnitude < (double)MAGNITUDE_LIMIT) ? (float)magnitude : MAGNITUDE_LIMIT;
        }
        envelope[l] =
            (float)(0.5
                    * (log2_magnitude_at(prev_mp, prev_phase_log2, w) + log2_magnitude_at(cur_mp, cur_phase_log2, w)));
    }
    note_voiced(model);
    mbe_regenerate_phases_log2(envelope, model->L, model->phase);
}

/*
 * The shift of the previous model's two log2 readings in the mid-frame mean of
 * the frame after a heard rate-33 silence frame (MBE_SYNTHESIS_AFTER_SILENCE_FRAME):
 * the silence model enters it as if decoded at the gain
 * mbe_ambe2450_silence_mean_shift() names (docs/dvsi-parity.md, "Rate 33: the
 * frame after a silence frame"). Only in the rate-33 rendering, and only for a
 * previous model that is the silence model as the decode leaves it, checked
 * there, where its gain is read; NULL (no shift) otherwise.
 */
static const double*
silence_mean_shift(const mbe_parms* prev_mp, enum mbe_synthesis_start start, enum mbe_voiced_synthesis rendering,
                   double* shift) {
    if (start != MBE_SYNTHESIS_AFTER_SILENCE_FRAME || rendering != MBE_VOICED_SYNTHESIS_DVSI_AMBE2450) {
        return NULL;
    }
    return mbe_ambe2450_silence_mean_shift(prev_mp, shift) ? shift : NULL;
}

/* The mid-frame model's bands (fill_mid_bands()), its pitch and harmonic count
 * being set: by the columns where they apply (column_rule()), else by the
 * voicing of the frame that stands at mid-frame, this frame's but in the
 * rate-33 rendering's hold (rate33_voicing_holds()). */
static void
voice_mid_model(const mbe_parms* prev_mp, const mbe_parms* cur_mp, int late_onset, enum mbe_synthesis_start start,
                enum mbe_voiced_synthesis rendering, struct mbe_subframe_model* model) {
    struct column_rule columns;
    memset(&columns, 0, sizeof(columns));
    const int by_columns = column_rule(prev_mp, cur_mp, rendering, &columns);
    const int held = (rendering == MBE_VOICED_SYNTHESIS_DVSI_AMBE2450) && rate33_voicing_holds(prev_mp, cur_mp);
    if (rendering == MBE_VOICED_SYNTHESIS_DVSI_IMBE) {
        p25_fill_mid_bands(prev_mp, cur_mp, held ? prev_mp : cur_mp, late_onset, by_columns ? &columns : NULL,
                           mid_row(cur_mp, rendering), model);
    } else {
        fill_mid_bands(prev_mp, cur_mp, held ? prev_mp : cur_mp, late_onset, by_columns ? &columns : NULL,
                       mid_row(cur_mp, rendering), imbe_rendering(rendering), model);
    }
    if (!imbe_rendering(rendering)) {
        double shift;
        read_mid_bands_by_position(prev_mp, cur_mp, silence_mean_shift(prev_mp, start, rendering, &shift), model);
    }
}

void
mbe_subframe_mid_model(const mbe_parms* prev_mp, const mbe_parms* cur_mp, int late_onset,
                       enum mbe_synthesis_start start, enum mbe_voiced_synthesis rendering,
                       struct mbe_subframe_model* model) {
    memset(model, 0, sizeof(*model));
    if (!mbe_harmonic_count_is_valid(prev_mp->L) || !mbe_harmonic_count_is_valid(cur_mp->L)) {
        return;
    }
    if (rendering == MBE_VOICED_SYNTHESIS_DVSI_IMBE && p25_tone_model(prev_mp)) {
        /* The frame after a P25 tone model, in P25's rendering: its own model
         * stands at mid-frame too, whatever it is (docs/dvsi-parity.md, "P25
         * tones sent as voice frames"). DVSI's decoder plays that frame's own
         * model from mid-frame on, the tone fading out under it over the first
         * subframe, where the ordinary mid-frame model (the pitch between the
         * tone's and the frame's, the voicing by the columns, the log mean of
         * the magnitudes) runs the pulse train at another rate through the
         * frame and leaves the voiced run after it out of line. The previous
         * model is caller state: it counts only by the decoder's own test of a
         * tone model (p25_tone_model()), never by its mark alone. Tested
         * before the current model's marks: a caller's MBE_FRAME_MARK_PREVIOUS_HELD
         * there does not hold the tone model at mid-frame (the marks of the
         * current model still act elsewhere: the pulsed state's mid-frame
         * pattern, the low cut's tracker, the next frame's train). */
        mbe_subframe_rendered_own_model(cur_mp, rendering, model);
        return;
    }
    if (mbe_frame_mark(cur_mp) == MBE_FRAME_MARK_PREVIOUS_HELD) {
        /* The previous frame's model stands at mid-frame unchanged. */
        mbe_subframe_rendered_own_model(prev_mp, rendering, model);
        return;
    }
    if (mbe_frame_mark(cur_mp) == MBE_FRAME_MARK_TONE) {
        /* A P25 tone frame's own model stands at mid-frame: DVSI's decoder
         * brings a tone's amplitude from the last frame's to its own over the
         * first subframe and holds it over the second (a first tone frame is at
         * full level from sample 80; the frame after the last holds the tone
         * fading out over its first 80 samples). */
        mbe_subframe_rendered_own_model(cur_mp, rendering, model);
        return;
    }
    const int shorter = (prev_mp->L < cur_mp->L) ? prev_mp->L : cur_mp->L;
    const int longer = (prev_mp->L < cur_mp->L) ? cur_mp->L : prev_mp->L;
    model->L = shorter;
    for (int l = 1; l <= shorter; l++) {
        model->voiced[l] = BAND_NONE;
    }
    if (!positive_normal(&prev_mp->w0) || !positive_normal(&cur_mp->w0)) {
        return;
    }
    const float w0 = mid_pitch(prev_mp, cur_mp, rendering);
    if (!positive_normal(&w0)) {
        return;
    }
    const float harmonics = floorf((0.9254f * (float)M_PI) / w0);
    model->w0 = w0;
    model->L = (harmonics < (float)shorter) ? shorter : ((harmonics > (float)longer) ? longer : (int)harmonics);
    voice_mid_model(prev_mp, cur_mp, late_onset, start, rendering, model);
}

/* ---- the pulse train ---- */

struct pulse_train {
    double phase;             /* cycles since the last pulse, at the point reached */
    int count;                /* pulses that can still sound */
    float time[TRAIN_PULSES]; /* in samples from the frame's start (negative: before it) */
};

/* Whether the train runs on from the last frame (`prev_mp`, the frame as it
 * was synthesized, whose rendered model is `prev`) in `rendering`: from a frame
 * whose rendered model has a voiced band; from one marked
 * MBE_FRAME_MARK_PITCH_ABSENT or MBE_FRAME_MARK_PREVIOUS_HELD, through whose
 * first half the voicing before it may have lasted (every rendering); and, in
 * the rate-33 rendering only, from one marked MBE_FRAME_MARK_MID_COLUMN_0 (V/UV
 * row 17), whose mid-frame model voices column 0 (mid_row()), so that the
 * train ran through its first half and out of the mid-frame model over its
 * second (advance_interval()). That is the train store_pulse_train() left.
 * The new case is a row-17 frame rendered with no voiced band: one whose end
 * has a voiced band (a caller's model: rate 33's adaptive smoothing, which
 * voiced such frames under channel errors, voices no band since "Rate 33 and
 * D-STAR: adaptive smoothing voices no band") carried the train before the row-17
 * train change as after. Whether the carried pulses sound depends
 * on the frame after: they do when its mid-frame model is voiced (a frame with
 * a voiced band of its own there, or another row-17 frame), and a frame whose
 * first subframe has no voiced band at either end starts afresh. From the
 * mid-frame voicing change, which left row 17's own model with no voiced
 * band, to the row-17 train change, a frame voiced at mid-frame after it
 * started a new train at its first sample. Of the 12 row-17 voice frames of
 * DVSI's development vectors (searched for on development and validation;
 * validation holds none) rendered with no voiced band between two frames with
 * a voiced band, frames 2 to n - 5 of each file, the voiced run after the
 * frame (its first 12 frames at most) comes nearer DVSI's decode by more than
 * 0.02 of correlation with the train running on in 6 and farther in none
 * (docs/dvsi-parity.md, "Rate 33: rows 13, 15 and 17"). A lost-frame repeat
 * does not carry the mark (ambe2450_load_repeat()). These marks of the
 * previous model are read as the caller's state holds them, with no check of
 * where they came from; each decides only whether the train that state stored
 * is loaded, and load_pulse_train() bounds what is loaded. (No mark of the
 * previous model chooses which bands are voiced: column_rule().) In D-STAR's
 * and P25's renderings MBE_FRAME_MARK_MID_COLUMN_0 on the previous model plays
 * as no mark does: the samples are those of the same state with no mark. */
static int
train_runs_on(const mbe_parms* prev_mp, const struct mbe_subframe_model* prev, enum mbe_voiced_synthesis rendering) {
    if (prev->any_voiced) {
        return 1;
    }
    const enum mbe_frame_mark mark = mbe_frame_mark(prev_mp);
    if (mark == MBE_FRAME_MARK_PITCH_ABSENT || mark == MBE_FRAME_MARK_PREVIOUS_HELD) {
        return 1;
    }
    return rendering == MBE_VOICED_SYNTHESIS_DVSI_AMBE2450 && mark == MBE_FRAME_MARK_MID_COLUMN_0;
}

/* The train a stream carries into a frame: the pulse phase reached at the last
 * frame's end and the pulses it kept, when it runs on from that frame
 * (train_runs_on()); after any other frame it starts afresh, whatever a codec
 * path left in the state.
 * What is read is bounded, not checked to be what a frame stores: a state
 * without this rendering's subframe mark (another rendering's noise overlap)
 * loads nothing; a pulse count whose bit pattern lies above 32.0f's (a
 * negative or not-a-number one included) loads nothing, and a count inside the
 * range is truncated to a whole number (a caller's 1.5 plays as 1); a phase
 * outside [0, 1) by its bit pattern reads as 0; a pulse time that is not
 * finite, is positive, or lies more than a frame back is skipped. A state no
 * frame was seen to leave can still play: a caller's pulse at time 0 with a
 * phase of 0 plays that pulse twice, once kept and once launched at the next
 * frame's start. */
static void
load_pulse_train(const mbe_parms* prev_mp, const struct mbe_subframe_model* prev, enum mbe_voiced_synthesis rendering,
                 struct pulse_train* train) {
    const float stored = prev_mp->noiseOverlap[0];
    const float phase = prev_mp->noiseOverlap[PHASE_SLOT];
    uint32_t bits;

    train->phase = 0.0;
    train->count = 0;
    if (!mbe_subframe_state_is_marked(prev_mp) || !train_runs_on(prev_mp, prev, rendering)) {
        return;
    }
    memcpy(&bits, &stored, sizeof(bits));
    /* 32.0f is 0x42000000: a count of 0..MBE_PULSE_HISTORY. */
    if (bits > UINT32_C(0x42000000)) {
        return;
    }
    memcpy(&bits, &phase, sizeof(bits));
    /* 1.0f is 0x3F800000: a phase of 0 up to, not including, one cycle. */
    if (bits < UINT32_C(0x3F800000)) {
        train->phase = (double)phase;
    }
    const int count = (int)stored;
    for (int i = 0; i < count; i++) {
        const float before_end = prev_mp->noiseOverlap[1 + i];
        if (any_finite(&before_end) && before_end <= 0.0f && before_end >= -(float)FRAME) {
            train->time[train->count++] = before_end;
        }
    }
}

/* Pulses of one interval starting at `start`: the pitch moves linearly from
 * `from` to `to` cycles per sample across it, so the pulse phase at t into the
 * interval is phase + from t + (to - from) t^2 / (2 SUBFRAME), and a pulse
 * falls wherever that reaches a whole number. */
static void
interval_pulses(struct pulse_train* train, float start, double from, double to) {
    const double slope = (to - from) / (double)SUBFRAME;
    int cycle = (train->phase > 0.0) ? 1 : 0;

    for (int pulses = 0; pulses < INTERVAL_PULSES; pulses++, cycle++) {
        const double target = (double)cycle - train->phase;
        double t;
        if (fabs(slope) * (double)SUBFRAME < 1.0e-9 * from) {
            t = target / from;
        } else {
            /* Negative once the phase asked for lies past what a falling
             * pitch reaches: no further pulse in this interval. */
            const double radicand = (from * from) + (2.0 * slope * target);
            if (radicand < 0.0) {
                break;
            }
            t = (sqrt(radicand) - from) / slope;
        }
        if (t >= (double)SUBFRAME) {
            break;
        }
        if (train->count < TRAIN_PULSES) {
            train->time[train->count++] = start + (float)t;
        }
    }
    const double reached = train->phase + (0.5 * (double)SUBFRAME * (from + to));
    train->phase = reached - floor(reached);
}

/* Where a step between two voiced models counts as about an octave: the new
 * pitch period within 20% of twice the old one, or of half of it. */
#define OCTAVE_DOWN_LOW  1.6
#define OCTAVE_DOWN_HIGH 2.4
#define OCTAVE_UP_LOW    0.4
#define OCTAVE_UP_HIGH   0.6

/* About an octave apart the pulse train does not glide: DVSI's decoders first
 * take the old train an octave down (its phase and rate halved) when the new
 * period is 1.6 to 2.4 times the old, or up (its phase doubled, modulo a
 * cycle, and its rate doubled) at 0.4 to 0.6 times, and then cross linearly to
 * the new pitch as at any step. Measured on the tone-to-tone changes of DVSI's
 * rate-33 and D-STAR tone vectors (129 of 134 classified, each within 0.0012
 * cycle of its prediction; 5 cannot be told) and on the speech frames with
 * such steps. The inner edges are bracketed, not measured: 1.534 glides and
 * 1.618 halves; 0.611 glides and 0.584 doubles. Nothing brackets the outer
 * ones: 2.475 glides, but no step was observed between the largest halved
 * (1.72) and it, and the smallest observed to double is 0.528; 0.4 and 2.4 are
 * this library's choice, by symmetry. The train keeps its pulses' launch
 * times, not their models: a pulse launched before the step is rendered
 * through both end models of each later interval it reaches, as before; only
 * the phase and the rate the interval starts from change. */
static void
octave_step(struct pulse_train* train, double* from, double to) {
    const double ratio = *from / to; /* the new period over the old */
    if (ratio > OCTAVE_DOWN_LOW && ratio < OCTAVE_DOWN_HIGH) {
        train->phase *= 0.5;
        *from *= 0.5;
    } else if (ratio > OCTAVE_UP_LOW && ratio < OCTAVE_UP_HIGH) {
        const double doubled = 2.0 * train->phase;
        train->phase = doubled - floor(doubled);
        *from *= 2.0;
    }
}

/* One interval of the train, from model `a` to model `b`: through voiced
 * speech the pulses follow the pitch from one to the other (after an octave
 * step, octave_step()); into or out of it they keep the voiced model's; with
 * neither voiced the train starts afresh. */
static void
advance_interval(struct pulse_train* train, float start, const struct mbe_subframe_model* a,
                 const struct mbe_subframe_model* b) {
    double from = (double)a->w0 / (2.0 * M_PI);
    const double to = (double)b->w0 / (2.0 * M_PI);
    if (a->any_voiced && b->any_voiced) {
        octave_step(train, &from, to);
        interval_pulses(train, start, from, to);
    } else if (a->any_voiced) {
        interval_pulses(train, start, from, from);
    } else if (b->any_voiced) {
        interval_pulses(train, start, to, to);
    } else {
        /* A new train: the old one's pulses do not sound through the models after it. */
        train->phase = 0.0;
        train->count = 0;
    }
}

/* The steps of 2^-19 cycle per sample from 0 to Nyquist, P25's grid. */
#define P25_GRID_STEPS   524288L
#define P25_GRID_NYQUIST 262144L

/* Whether a pitch (positive and normal) lies on P25's grid of 2^-19 cycle per
 * sample, up to Nyquist: the float 2 pi n / 2^19 formed in double and rounded
 * to float once, as the decoder forms a code's pitch (imbe_grid_fundamental())
 * and the mid-frame pitch is formed (imbe_mid_pitch()), equal by its bits for
 * the whole number n nearest w0 2^19 / (2 pi), n from 1 to 2^18 (Nyquist
 * included: the float nearest pi lies above it, so n is bounded, not the
 * position); sets *steps to n. */
static int
p25_grid_steps(float w0, long* steps) {
    const double position = ((double)w0 * 524288.0) / (2.0 * M_PI);
    if (!(position >= 0.5 && position < (double)P25_GRID_NYQUIST + 0.5)) {
        return 0;
    }
    const long n = (long)floor(position + 0.5);
    if (n < 1 || n > P25_GRID_NYQUIST) {
        return 0;
    }
    const float grid = mbe_round_to_float((float)(2.0 * M_PI * (double)n / 524288.0));
    uint32_t want, have;
    memcpy(&want, &grid, sizeof(want));
    memcpy(&have, &w0, sizeof(have));
    *steps = n;
    return want == have;
}

/* Whether a step between two ends on the grid, n_a then n_b steps, takes the
 * train an octave (octave_step()'s brackets, decided on the whole numbers): R =
 * n_a / n_b, the new period over the old, strictly inside (1.6, 2.4) (down) or
 * (0.4, 0.6) (up). An exact 8/5 (8736 then 5460) is no octave step in any
 * build. A pair inside a bracket by whole numbers is inside it by at least
 * 1 / (5 n_b), at least 7.6e-7 for n_b up to 2^18, while octave_step()'s float
 * quotient of the stored pitches (each a float rounded once, a relative 6e-8)
 * lies within about 3e-7 of R: advance_interval(), which then takes the step,
 * sees it inside too. */
static int
p25_octave_steps(long na, long nb) {
    return (8 * nb < 5 * na && 5 * na < 12 * nb) || (2 * nb < 5 * na && 5 * na < 3 * nb);
}

/* The pulses of a floored interval from `start`: cycles `first` to `last` of
 * the train (the whole numbers its exact phase crosses, decided by the caller
 * in integers), each at the time the linear sweep from `from` to `to` cycles
 * per sample gives, in the expressions interval_pulses() uses (so that, for
 * the same entering phase, every pulse that is not at the interval's end gets
 * the time the form before gave it, bit for bit; across a chain the phase an
 * interval leaves can differ in its last place from that form's where the
 * entering phase is finer than the grid, and a later time with it), a
 * negative radicand read as 0 and the time kept within [0, SUBFRAME]; at most
 * INTERVAL_PULSES (16) of them, as there (only a caller's pitch reaches the
 * cap: the codes' highest pitch, b0 0, advances 4.05 cycles an interval, so 5
 * pulses at most; 131072 steps crosses 20, the grid's Nyquist point 40). A loop of P25's own: the shared function
 * keeps its callers as they were. */
static void
p25_floored_pulses(struct pulse_train* train, float start, double from, double to, long first, long last) {
    const double slope = (to - from) / (double)SUBFRAME;
    long cycle = first;
    for (int pulses = 0; pulses < INTERVAL_PULSES && cycle <= last; pulses++, cycle++) {
        const double target = (double)cycle - train->phase;
        double t;
        if (fabs(slope) * (double)SUBFRAME < 1.0e-9 * from) {
            t = target / from;
        } else {
            double radicand = (from * from) + (2.0 * slope * target);
            if (!(radicand > 0.0)) {
                radicand = 0.0;
            }
            t = (sqrt(radicand) - from) / slope;
        }
        if (!(t > 0.0)) {
            t = 0.0;
        } else if (t > (double)SUBFRAME) {
            t = (double)SUBFRAME;
        }
        if (train->count < TRAIN_PULSES) {
            train->time[train->count++] = start + (float)t;
        }
    }
}

/*
 * One interval of the train in P25's rendering (docs/dvsi-parity.md, "P25
 * pitch"): between two voiced models whose fundamentals both lie on the 2^-19
 * grid, n_a and n_b steps, with no octave step between them (decided on the
 * whole numbers, p25_octave_steps()), the train advances by exactly 80
 * floor((n_a + n_b) / 2) steps over the interval, the two ends' mean
 * fundamental floored to the grid (where the sum is odd half a step a sample
 * is lost): a rule read from DVSI's decodes of its pulse-train vectors, where
 * the 37 codes held long enough drift against DVSI's train by a mean that
 * rounds to 0 steps a frame (within 0.038 at the 15 held 20 frames or more,
 * 0.137 at the 22 shorter runs) and the four vectors that jitter between
 * neighbouring codes keep the cumulative advance along each file (in which
 * opposite errors of single transitions could cancel); not a known part of
 * DVSI's decoder. Of the two forms the
 * measurement cannot tell apart within an interval, the library keeps the
 * linear sweep of the pulse rate and lowers its end by one step where the sum
 * is odd (a constant rate at the floored mean gives the same total; a
 * choice).
 * Which pulses the interval launches is decided from the exact count, in
 * integers, before any time is solved for, for the phase presented to the
 * interval: with S the incoming phase in steps
 * (exact: a power of two), the interval owns the whole numbers c from 1 (from 0
 * when the phase is 0) with c 2^19 < S + 80 floor((n_a + n_b) / 2) strictly, so
 * that a pulse falling exactly at the interval's end is the next interval's
 * first (it starts at phase 0 and launches cycle 0); each owned pulse's time is
 * then solved for (p25_floored_pulses()). The phase left is the remainder of
 * the whole steps reached plus the incoming fraction of a step, over 2^19: the
 * advance is a whole number of steps in every build; the phase it is added to
 * is a double within a frame and a float between frames, so the result is
 * exact wherever the incoming phase holds no bit below 2^-53 of a cycle (a
 * train that started on the grid never does) and is rounded once, by less than
 * 2^-53 of a cycle, where it does (a phase left by an interval off the grid,
 * an onset or a caller's; under x87 that one rounding can differ in its last
 * place between builds); a sum rounded up to a whole cycle leaves 0, the
 * crossing it stands for lying after the end, not counted here, and launched
 * by the next interval. So over a chain a fraction of a step finer than the
 * carried phase holds (a double within a frame, a float between frames) is
 * rounded away, and a crossing that lies within that rounding of an
 * interval's end is launched at the next interval's start instead (a caller's
 * phase of 2^-30 on b0 176 for 64 frames stores 94 launches and ends at phase
 * 0, the 95th pending): no crossing is launched twice or dropped by it, and a
 * count taken at a fixed sample can differ by the one pulse on that sample. Every other interval (an onset, an offset, no voiced
 * model, an octave step, a pitch off the grid, a caller's) is
 * advance_interval()'s, as before, where the rates are the stored floats over 2
 * pi: the measurement says nothing of them.
 */
static void
p25_advance_interval(struct pulse_train* train, float start, const struct mbe_subframe_model* a,
                     const struct mbe_subframe_model* b) {
    long na = 0, nb = 0;
    if (!a->any_voiced || !b->any_voiced || !p25_grid_steps(a->w0, &na) || !p25_grid_steps(b->w0, &nb)
        || p25_octave_steps(na, nb)) {
        advance_interval(train, start, a, b);
        return;
    }
    const long mean = (na + nb) / 2;  /* both positive: the floor */
    const long end = (2 * mean) - na; /* n_b, or n_b - 1 where the sum is odd */
    const long total = (long)SUBFRAME * mean;
    const double steps = train->phase * 524288.0; /* exact: a power of two */
    const double whole = floor(steps);
    const long reach = (long)whole + total;
    const long first = (train->phase > 0.0) ? 1 : 0;
    const long last = (steps > whole) ? reach / P25_GRID_STEPS : (reach - 1) / P25_GRID_STEPS;
    p25_floored_pulses(train, start, (double)na / 524288.0, (double)end / 524288.0, first, last);
    /* Rounded to the double it is stored as before it is tested: under x87 a
     * value just under 1 held in an 80-bit register passes the test and then
     * stores as 1.0, which an octave step after it halves into a lost pulse
     * (IEEE builds store 0 and launch it). interval_pulses() keeps the same
     * shape (reached - floor(reached)), the branch below's, unexamined here
     * and left alone for the other renderings' inlining. */
    const double left = mbe_round_to_double(((double)(reach % P25_GRID_STEPS) + (steps - whole)) / 524288.0);
    train->phase = (left < 1.0) ? left : 0.0;
}

/* An interval of the train in `rendering`: P25's own form (p25_advance_interval()),
 * the others' as before. */
static void
train_interval(struct pulse_train* train, float start, const struct mbe_subframe_model* a,
               const struct mbe_subframe_model* b, enum mbe_voiced_synthesis rendering) {
    if (rendering == MBE_VOICED_SYNTHESIS_DVSI_IMBE) {
        p25_advance_interval(train, start, a, b);
    } else {
        advance_interval(train, start, a, b);
    }
}

/* ---- DVSI's low band ---- */

/*
 * The low band of a frame's three models (mbe_low_band.h; docs/dvsi-parity.md,
 * "DVSI's low band"): which fixed high-pass they render, and the adaptive low
 * cut's corner for each (0 for none). D-STAR's, P25's and rate 33's renderings
 * render DVSI's third-order filter and the cut; every other value (ProVoice's,
 * and any other) the second-order filter at 100 Hz and no cut. The last
 * frame's own model takes the corner that frame applied (MBE_LOW_CUT_CORNER_SLOT),
 * the mid-frame model and this frame's own the corner of the tracker the frame
 * before left (min of it and MBE_LOW_CUT_CEILING_HZ); the tracker this frame
 * leaves (`track`) has then moved toward this frame's fundamental if its
 * rendered model is fully voiced (low_cut_moves()). So the corner a frame
 * applies is read before the frame's own step, and a model at a frame's end
 * plays at one corner on both sides of it.
 */
struct low_band {
    int dvsi;        /* DVSI's fixed filter and the cut: MBE_LOW_BAND_DVSI, or MBE_LOW_BAND_DVSI_RATIO in the rate-33
                        rendering, whose bands take the filter's ratio to the filter over time that runs on its output
                        (mbe_unvoiced_fft.h); 0 for neither */
    float corner[3]; /* the cut's corner for each model, Hz; 0 for none */
    float track;     /* the tracker this frame leaves, Hz (0 where there is none) */
    float applied;   /* the corner this frame applies to its own model, Hz (0 where there is none) */
};

/* The renderings measured against DVSI's decoders: D-STAR's, P25's and rate 33's. */
static int
dvsi_low_band(enum mbe_voiced_synthesis rendering) {
    return rendering == MBE_VOICED_SYNTHESIS_DVSI || rendering == MBE_VOICED_SYNTHESIS_DVSI_IMBE
           || rendering == MBE_VOICED_SYNTHESIS_DVSI_AMBE2450;
}

/* Whether a state with the subframe renderings' mark holds in
 * noiseOverlap[slot] a value from `low` to `high` (positive and normal), by
 * its bit pattern: positive floats order as their patterns do, and a negative
 * value, a NaN or an infinity lies outside any such range. Sets *value. */
static int
stored_within(const mbe_parms* mp, int slot, float low, float high, float* value) {
    uint32_t bits, low_bits, high_bits;
    if (!mbe_subframe_state_is_marked(mp)) {
        return 0;
    }
    memcpy(&bits, &mp->noiseOverlap[slot], sizeof(bits));
    memcpy(&low_bits, &low, sizeof(low_bits));
    memcpy(&high_bits, &high, sizeof(high_bits));
    if (bits < low_bits || bits > high_bits) {
        return 0;
    }
    *value = mp->noiseOverlap[slot];
    return 1;
}

/* Whether a model is the AMBE silence model of its rendering: the pitch both
 * AMBE decoders give a silence frame, 2 pi / 32 (MBE_AMBE_SILENCE_W0), by bit
 * pattern, with D-STAR's 14 harmonics (b0 124, which carries a silence frame's
 * mark only through a synthesis that holds the frame before,
 * mbe_ambe2400_null_frame_holds()) in D-STAR's rendering and rate 33's 15 in
 * rate 33's. No voice code of either codec, the pulsed rows' band grid
 * included, decodes to that pitch (test_low_cut_range in
 * test_subframe_synthesis.c), so on the decoders' own
 * streams this is the silence frame, a repeat of it, or the fade's silent copy
 * of it; a caller's model of that pitch and count is taken for one too. */
static int
ambe_silence_model(const mbe_parms* mp, enum mbe_voiced_synthesis rendering) {
    int silence_l;
    if (rendering == MBE_VOICED_SYNTHESIS_DVSI) {
        silence_l = MBE_AMBE_SILENCE_L;
    } else if (rendering == MBE_VOICED_SYNTHESIS_DVSI_AMBE2450) {
        silence_l = MBE_AMBE2450_SILENCE_L;
    } else {
        return 0;
    }
    return mp->L == silence_l && mbe_ambe_is_silence_w0(mp);
}

/* Whether a rendered model moves the tracker: speech with every band 1..L
 * voiced (a state of exactly 1: as the synthesis renders it, after adaptive
 * smoothing, so that a frame decoded at a reserved code that P25's smoothing
 * voices throughout moves it; D-STAR's and rate 33's voice no band), a positive
 * normal pitch, no
 * tone model (a P25 tone sent as voice frames, MBE_FRAME_MARK_TONE), no
 * silence frame (rate 33's carry MBE_FRAME_MARK_PREVIOUS_HELD, as does a
 * D-STAR b0 124 frame through a synthesis that holds the frame before; the
 * mark holds the tracker in every rendering, a caller's included; P25's
 * rendering has replaced the mark of a voiced model before this is read,
 * mark_rendered_model()) and no AMBE silence model (ambe_silence_model()).
 * Its harmonic count is 1..56 here. */
static int
low_cut_moves(const mbe_parms* mp, enum mbe_voiced_synthesis rendering) {
    const enum mbe_frame_mark mark = mbe_frame_mark(mp);
    if (!positive_normal(&mp->w0) || mark == MBE_FRAME_MARK_TONE || mark == MBE_FRAME_MARK_PREVIOUS_HELD
        || ambe_silence_model(mp, rendering)) {
        return 0;
    }
    for (int l = 1; l <= mp->L; l++) {
        if (mp->Vl[l] != 1) {
            return 0;
        }
    }
    return 1;
}

/* The tracker one frame on: T + MBE_LOW_CUT_RATE (f0 - T) toward a fully
 * voiced frame's fundamental f0 = w0 8000 / (2 pi) Hz, in double from the
 * stored floats, kept within MBE_LOW_CUT_TRACK_MIN_HZ..MBE_LOW_CUT_TRACK_MAX_HZ
 * (which only a caller's pitch outside the codecs' reaches: w0 is positive,
 * normal and finite here, so f0 is finite, up to about 4.3e41 Hz for FLT_MAX)
 * and rounded to float once; any other frame leaves it. */
static float
low_cut_step(float track, const mbe_parms* mp, enum mbe_voiced_synthesis rendering) {
    if (!low_cut_moves(mp, rendering)) {
        return track;
    }
    const double f0 = (double)mp->w0 * (8000.0 / (2.0 * M_PI));
    double next = (double)track + (MBE_LOW_CUT_RATE * (f0 - (double)track));
    if (next < (double)MBE_LOW_CUT_TRACK_MIN_HZ) {
        next = (double)MBE_LOW_CUT_TRACK_MIN_HZ;
    } else if (next > (double)MBE_LOW_CUT_TRACK_MAX_HZ) {
        next = (double)MBE_LOW_CUT_TRACK_MAX_HZ;
    }
    return mbe_round_to_float((float)next);
}

/* The low band of this frame (struct low_band), from the state the frame
 * before left (prev_mp, read before cur_mp is written: a caller may pass one
 * state as both) and this frame's rendered model. A stored tracker or corner
 * outside what a frame stores reads as a fresh stream's (mbe_subframe.h,
 * MBE_LOW_CUT_TRACK_SLOT). A frame from silence plays nothing of the last
 * frame's own model; the tracker, which is no part of the pulse train, goes on. */
static void
prepare_low_band(const mbe_parms* cur_mp, const mbe_parms* prev_mp, enum mbe_voiced_synthesis rendering,
                 struct low_band* low) {
    memset(low, 0, sizeof(*low));
    if (!dvsi_low_band(rendering)) {
        return;
    }
    float track = MBE_LOW_CUT_START_HZ;
    float last;
    (void)stored_within(prev_mp, MBE_LOW_CUT_TRACK_SLOT, MBE_LOW_CUT_TRACK_MIN_HZ, MBE_LOW_CUT_TRACK_MAX_HZ, &track);
    const float corner = (track < MBE_LOW_CUT_CEILING_HZ) ? track : MBE_LOW_CUT_CEILING_HZ;
    if (!stored_within(prev_mp, MBE_LOW_CUT_CORNER_SLOT, MBE_LOW_CUT_TRACK_MIN_HZ, MBE_LOW_CUT_CEILING_HZ, &last)) {
        last = corner;
    }
    low->dvsi = (rendering == MBE_VOICED_SYNTHESIS_DVSI_AMBE2450) ? MBE_LOW_BAND_DVSI_RATIO : MBE_LOW_BAND_DVSI;
    low->corner[0] = last;
    low->corner[1] = corner;
    low->corner[2] = corner;
    low->applied = corner;
    low->track = low_cut_step(track, cur_mp, rendering);
}

/* What a frame's pulsed state plays and leaves the next (pulsed_frame()):
 * which of the first two models emit, and in D-STAR's rendering alone whether
 * the frame is a repeat whose emitted pulses play through the next model
 * alone (`repeat`) and in which of its two intervals a pulse from before the
 * interval plays on (`tails`); whether this frame's code was read, and P25's
 * validity counter (0 in the other renderings); and, in the rate-33 rendering
 * alone (pulsed_rows()), which of the three models emit a pulse of rate 33's
 * pulsed rows, when (in samples from the frame's start), and the word the
 * frame leaves the next (MBE_PULSED_ROW_SLOT; 0 for none). */
struct pulsed_reading {
    int emits[2];
    int repeat;
    int tails[2];
    int read;
    int count;
    int row_emits[3];
    float row_time[3];
    float row_slot;
};

/* What the frame leaves the next: the pulse phase and the pulses of the last
 * frame's length, most recent first, in noiseOverlap, with its pulsed state
 * (`pulsed`, pulsed_frame()): whether its mid-frame model emitted a pulse
 * (PULSED_SLOT) and, in P25's rendering, whether its code was read
 * (PULSED_READ_SLOT) and the validity counter (PULSED_COUNT_SLOT), and, in
 * rate 33's, the pulsed-row word of a frame whose own model had a pulsed band
 * (MBE_PULSED_ROW_SLOT, pulsed_rows(); 0 in every other case); and, as
 * the TIA-102.BABA rendering leaves
 * them, harmonic l's phase at the frame's end before the regenerated phase
 * (PSIl) and with it (PHIl). Element 0 of PSIl and PHIl is not touched (the
 * frame's mark lives there). */
static void
store_pulse_train(mbe_parms* cur_mp, const struct mbe_subframe_model* own, const struct pulse_train* train,
                  const struct pulsed_reading* pulsed, const struct low_band* low) {
    /* Under 20 pi for a pitch below Nyquist; a pitch no codec gives (a caller's
     * state) must not leave phases a float cannot hold. */
    const double advance = (2.0 * M_PI * train->phase) - ((double)PEAK * (double)own->w0);
    const float linear = (fabs(advance) < 1.0e6) ? (float)advance : 0.0f;
    /* Rounded to float before it is compared with 1: under x87 excess
     * precision the comparison could otherwise see the unrounded value, just
     * under 1, and store 1.0f (mbe_round_to_float(), mbe_math.h). */
    const float phase = mbe_round_to_float((float)train->phase);
    int kept = 0;

    for (int l = 1; l <= 56; l++) {
        cur_mp->PSIl[l] = (float)l * linear;
        cur_mp->PHIl[l] = cur_mp->PSIl[l] + own->phase[l];
    }
    memset(cur_mp->noiseOverlap, 0, sizeof(cur_mp->noiseOverlap));
    for (int i = train->count - 1; i >= 0 && kept < MBE_PULSE_HISTORY; i--) {
        if (train->time[i] >= 0.0f) {
            cur_mp->noiseOverlap[1 + kept++] = train->time[i] - (float)FRAME;
        }
    }
    cur_mp->noiseOverlap[0] = (float)kept;
    /* A phase that rounds up to a whole cycle is the start of the next one:
     * the stored phase lies in [0, 1). */
    cur_mp->noiseOverlap[PHASE_SLOT] = (phase < 1.0f) ? phase : 0.0f;
    cur_mp->noiseOverlap[PULSED_SLOT] = pulsed->emits[1] ? PULSED_EMITTED : 0.0f;
    cur_mp->noiseOverlap[PULSED_READ_SLOT] = pulsed->read ? PULSED_READ : 0.0f;
    cur_mp->noiseOverlap[PULSED_COUNT_SLOT] = (float)pulsed->count;
    cur_mp->noiseOverlap[MBE_PULSED_ROW_SLOT] = pulsed->row_slot;
    cur_mp->noiseOverlap[MBE_LOW_CUT_TRACK_SLOT] = low->track;
    cur_mp->noiseOverlap[MBE_LOW_CUT_CORNER_SLOT] = low->applied;
    mbe_subframe_state_mark(cur_mp);
}

/* ---- rendering the voiced part ---- */

/* A model's voiced bands, or its pulsed ones, ready to render. */
struct rendered_model {
    int count;        /* bands */
    float w0;         /* radians per sample */
    float period;     /* samples */
    float real[56];   /* amplitude times the cosine of the band's phase */
    float imag[56];   /* amplitude times its sine */
    float step_c[56]; /* cosine of the band's advance per sample */
    float step_s[56]; /* sine of it */
    short harmonic[56];
};

/* A model's bands in `state` (BAND_VOICED, played by the voiced pulse train,
 * or BAND_PULSED, played by the pulse of the pulsed state), at the voiced
 * render gain: the same response for both. The second-order filter at 100 Hz
 * (mbe_low_band_gain(), mbe_low_band_phase()) and no cut: ProVoice's
 * rendering, as before the low-band change; prepare_render_dvsi() is D-STAR's,
 * P25's and rate 33's. Kept apart from it, the body as it was, so that
 * ProVoice's code is the code it was: the unvoiced shaping, written at first as
 * one body for both filters, moved ProVoice's samples in GCC's fast-math LTO
 * build (shape_subframe(), mbe_unvoiced_fft.c); one body here did not, in the
 * configurations tried, and nothing binds a compiler to that. */
static void
prepare_render(const struct mbe_subframe_model* model, float voiced_gain, int state, struct rendered_model* render) {
    const float hz_per_harmonic = model->w0 * (8000.0f / (2.0f * (float)M_PI));
    const int any = (state == BAND_PULSED) ? model->any_pulsed : model->any_voiced;

    render->count = 0;
    render->w0 = model->w0;
    render->period = any ? (2.0f * (float)M_PI) / model->w0 : 0.0f;
    for (int l = 1; l <= model->L && any; l++) {
        const float w = model->w0 * (float)l;
        /* A harmonic at or above Nyquist would alias back into the band. */
        if (model->voiced[l] != state || !(w < (float)M_PI)) {
            continue;
        }
        const float hz = hz_per_harmonic * (float)l;
        const float amplitude = 2.0f * model->magnitude[l] * voiced_gain * mbe_low_band_gain(hz);
        const int k = render->count++;
        float s, c;
        mbe_sincosf(model->phase[l] + mbe_low_band_phase(hz), &s, &c);
        render->real[k] = amplitude * c;
        render->imag[k] = amplitude * s;
        mbe_sincosf(w, &render->step_s[k], &render->step_c[k]);
        render->harmonic[k] = (short)l;
    }
}

/* A harmonic's frequency in Hz as DVSI's low band reads it: w0 8000 / (2 pi)
 * in float, rounded to float, times l, rounded to float again, so that the
 * fixed filter's gain and phase and the cut's comparison with its corner see
 * one value, also under x87 excess precision (mbe_round_to_float()). */
static float
low_band_hz(float w0, int l) {
    const float per_harmonic = mbe_round_to_float(w0 * (8000.0f / (2.0f * (float)M_PI)));
    return mbe_round_to_float(per_harmonic * (float)l);
}

/* prepare_render() under DVSI's low band (D-STAR's, P25's and rate 33's
 * renderings): each band renders DVSI's fixed high-pass
 * (mbe_low_band_dvsi_gain(), mbe_low_band_dvsi_phase()) and the cut's scale at
 * the model's corner (mbe_low_cut_gain(): (f / corner)^2 under it, 1 at or
 * above it; a corner of 0, none), each at the one frequency low_band_hz()
 * gives. The cut reaches the pulsed state's bands as it reaches voiced ones
 * (docs/dvsi-parity.md, "DVSI's low band"). */
static void
prepare_render_dvsi(const struct mbe_subframe_model* model, float voiced_gain, int state, float corner,
                    struct rendered_model* render) {
    const int any = (state == BAND_PULSED) ? model->any_pulsed : model->any_voiced;

    render->count = 0;
    render->w0 = model->w0;
    render->period = any ? (2.0f * (float)M_PI) / model->w0 : 0.0f;
    for (int l = 1; l <= model->L && any; l++) {
        const float w = model->w0 * (float)l;
        /* A harmonic at or above Nyquist would alias back into the band. */
        if (model->voiced[l] != state || !(w < (float)M_PI)) {
            continue;
        }
        const float hz = low_band_hz(model->w0, l);
        const float cut = (corner > 0.0f) ? mbe_low_cut_gain(hz, corner) : 1.0f;
        const float amplitude = 2.0f * model->magnitude[l] * voiced_gain * mbe_low_band_dvsi_gain(hz) * cut;
        const int k = render->count++;
        float s, c;
        mbe_sincosf(model->phase[l] + mbe_low_band_dvsi_phase(hz), &s, &c);
        render->real[k] = amplitude * c;
        render->imag[k] = amplitude * s;
        mbe_sincosf(w, &render->step_s[k], &render->step_c[k]);
        render->harmonic[k] = (short)l;
    }
}

/* prepare_render_dvsi() in the rate-33 rendering, whose output runs through
 * DVSI's filter over time (ambe3600x2450.c): each band takes the analog
 * filter's response over that filter's (mbe_low_band_dvsi_ratio(): magnitude
 * and phase, at the one frequency low_band_hz() gives) in place of the analog
 * response, so that the two in cascade give the analog response, and the cut
 * as there. Kept apart from prepare_render_dvsi(), the body as it was, as that
 * one is from prepare_render(). */
static void
prepare_render_ratio(const struct mbe_subframe_model* model, float voiced_gain, int state, float corner,
                     struct rendered_model* render) {
    const int any = (state == BAND_PULSED) ? model->any_pulsed : model->any_voiced;

    render->count = 0;
    render->w0 = model->w0;
    render->period = any ? (2.0f * (float)M_PI) / model->w0 : 0.0f;
    for (int l = 1; l <= model->L && any; l++) {
        const float w = model->w0 * (float)l;
        /* A harmonic at or above Nyquist would alias back into the band. */
        if (model->voiced[l] != state || !(w < (float)M_PI)) {
            continue;
        }
        const float hz = low_band_hz(model->w0, l);
        const float cut = (corner > 0.0f) ? mbe_low_cut_gain(hz, corner) : 1.0f;
        float ratio_gain, ratio_phase;
        mbe_low_band_dvsi_ratio(hz, &ratio_gain, &ratio_phase);
        const float amplitude = 2.0f * model->magnitude[l] * voiced_gain * ratio_gain * cut;
        const int k = render->count++;
        float s, c;
        mbe_sincosf(model->phase[l] + ratio_phase, &s, &c);
        render->real[k] = amplitude * c;
        render->imag[k] = amplitude * s;
        mbe_sincosf(w, &render->step_s[k], &render->step_c[k]);
        render->harmonic[k] = (short)l;
    }
}

/* A model's bands in `state` under the frame's low band (`low`). */
static void
prepare_band_render(const struct mbe_subframe_model* model, float voiced_gain, int state, const struct low_band* low,
                    float corner, struct rendered_model* render) {
    if (low->dvsi == MBE_LOW_BAND_DVSI_RATIO) {
        prepare_render_ratio(model, voiced_gain, state, corner, render);
    } else if (low->dvsi) {
        prepare_render_dvsi(model, voiced_gain, state, corner, render);
    } else {
        prepare_render(model, voiced_gain, state, render);
    }
}

/* The window of a response at t samples after its pulse: rising over PEAK
 * samples, whole until one pitch period after the pulse, falling over PEAK
 * more. A response lasts a period and PEAK samples, and where two of a steady
 * train overlap their windows add up to one, so the train adds up to its
 * harmonics. */
static float
response_window(float t, float period) {
    float s, c;
    if (t < (float)PEAK) {
        mbe_sincosf((float)M_PI * (t / (float)PEAK), &s, &c);
        return 0.5f * (1.0f - c);
    }
    if (t < period) {
        return 1.0f;
    }
    mbe_sincosf((float)M_PI * ((t - period) / (float)PEAK), &s, &c);
    return 0.5f * (1.0f + c);
}

/* Each band's oscillator at the response's first rendered sample: its phase
 * there is l w0 (t - PEAK) plus the band's own, t samples after the pulse. */
static void
start_oscillators(const struct rendered_model* render, float t, float* real, float* imag) {
    float turn_s, turn_c, s = 0.0f, c = 1.0f;
    int harmonic = 0;

    mbe_sincosf(render->w0 * (t - (float)PEAK), &turn_s, &turn_c);
    for (int k = 0; k < render->count; k++) {
        for (; harmonic < render->harmonic[k]; harmonic++) {
            const float next = (c * turn_c) - (s * turn_s);
            s = (s * turn_c) + (c * turn_s);
            c = next;
        }
        real[k] = (render->real[k] * c) - (render->imag[k] * s);
        imag[k] = (render->imag[k] * c) + (render->real[k] * s);
    }
}

/* Add to one interval the response a model plays for a pulse `pulse` samples
 * after the interval's start (negative: before it), under the crossfade that
 * brings the model in (`rising`) or takes it out. */
static void
render_pulse(float* out, const struct rendered_model* render, float pulse, int rising) {
    const float last = pulse + render->period + (float)PEAK;
    float real[56], imag[56];
    int first = (pulse > 0.0f) ? (int)ceilf(pulse) : 0;

    if (render->count == 0 || !(last > 0.0f) || first >= SUBFRAME) {
        return;
    }
    start_oscillators(render, (float)first - pulse, real, imag);
    for (int n = first; n < SUBFRAME && (float)n < last; n++) {
        const float fade = (float)n * (1.0f / (float)SUBFRAME);
        float sum = 0.0f;
        for (int k = 0; k < render->count; k++) {
            sum += real[k];
            const float next = (real[k] * render->step_c[k]) - (imag[k] * render->step_s[k]);
            imag[k] = (imag[k] * render->step_c[k]) + (real[k] * render->step_s[k]);
            real[k] = next;
        }
        out[n] += response_window((float)n - pulse, render->period) * (rising ? fade : (1.0f - fade)) * sum;
    }
}

/* One interval of the voiced pulse train: every pulse plays the voiced bands
 * of the model at the interval's start going out and of the one at its end
 * coming in. */
static void
render_interval(float* out, float start, const struct pulse_train* train, const struct rendered_model* from,
                const struct rendered_model* to) {
    for (int i = 0; i < train->count; i++) {
        const float pulse = train->time[i] - start;
        render_pulse(out, from, pulse, 0);
        render_pulse(out, to, pulse, 1);
    }
}

/* The pulse a model of the pulsed state emits, MBE_PULSED_DELAY samples into
 * the interval it starts (pulsed_frame()): through its own pulsed bands under
 * its falling crossfade and through the next model's pulsed bands under its
 * rising one, the voiced pulse response (render_pulse()), over this interval.
 * In P25's rendering it does not ring on past the next model's point; in
 * D-STAR's it does (render_late_pulses()). The voiced train's pulses play no
 * pulsed band and this pulse no voiced band. */
static void
render_emitted_pulse(float* out, const struct rendered_model* from, const struct rendered_model* to) {
    render_pulse(out, from, (float)MBE_PULSED_DELAY, 0);
    render_pulse(out, to, (float)MBE_PULSED_DELAY, 1);
}

/* The pulses of rate 33's pulsed rows in interval k (pulsed_rows()): each is
 * played by its own model alone, the voiced pulse response (render_pulse())
 * through that model's pulsed bands under that model's crossfade weight,
 * falling in the interval that starts at its point (model k) and rising in the
 * one that ends there (model k + 1), from the pulse's time (or the interval's
 * start, where it falls before it, its response already running) until its
 * response or the interval ends. So a pulse sounds within its model's window and
 * no further, and no pulse plays through a neighbouring model or a voiced band. */
/* render_pulse() reached through a pointer the compiler must load (a const
 * volatile object): the rows' two calls, and D-STAR's late pulses
 * (render_late_pulses()), are then no direct calls, and GCC's
 * inlining and cloning of render_pulse() into the voiced train and the pulsed
 * state's pulse stay as they were before the rows. With direct calls GCC
 * stopped inlining it into the train (cloning it instead), and in the 32-bit
 * Release build (x87, -std=gnu99, so excess precision kept as the registers
 * allow) the voiced frames of every path moved, D-STAR's, P25's and ProVoice's
 * included: on a scratch harness's random streams most frames, by 1 to tens of
 * thousands of ulps of the sample (samples near zero) and at most 3 ulps of
 * the frame's peak, and so, rarely, a 16-bit sample by one unit (five on those
 * streams through the int16 entry points: one each of D-STAR, rate 33 and
 * ProVoice, two of P25). The C arithmetic is the same either way, but the
 * rows' own samples are not: against direct calls, the pointer moves them by
 * up to 3 ulps of the peak of their 160-sample frame (2.04e-7 and 2.23e-7 of
 * it) in the 32-bit Release build and in the native GCC fast-math LTO Release
 * build, no 16-bit sample on the 1,680 pairs of row and code. That was checked
 * in ten configurations of one x86-64 host with GCC and Clang (nothing moved in
 * Debug, the 32-bit Debug build included, or with Clang); MSVC and macOS were
 * not, and nothing here binds a compiler. */
static void (*const volatile indirect_render_pulse)(float*, const struct rendered_model*, float, int) = render_pulse;

static void
render_row_pulses(float* out, int k, const struct pulsed_reading* reading, const struct rendered_model pulsed[3]) {
    const float start = (float)(k * SUBFRAME);
    if (reading->row_emits[k]) {
        indirect_render_pulse(out, &pulsed[k], reading->row_time[k] - start, 0);
    }
    if (reading->row_emits[k + 1]) {
        indirect_render_pulse(out, &pulsed[k + 1], reading->row_time[k + 1] - start, 1);
    }
}

/* D-STAR's pulses of the pulsed state in interval k beyond the emitted pulse
 * render_emitted_pulse() plays (pulsed_frame(); docs/dvsi-parity.md, "D-STAR
 * and P25: the pulsed state", clauses 9 and 11): in a repeat, the pulse model
 * k emits, MBE_PULSED_DELAY samples into the interval, through model k + 1's
 * pulsed bands alone under its rising crossfade; and a pulse emitted
 * MBE_PULSED_DELAY samples after the point of the model before model k (the
 * last frame's mid-frame model for k = 0, the last frame's own model for k =
 * 1), which plays on into this interval through model k's pulsed bands under
 * its falling crossfade, within render_pulse()'s bound. Through
 * indirect_render_pulse(), as the rows' pulses. */
static void
render_late_pulses(float* out, int k, const struct pulsed_reading* reading, const struct rendered_model pulsed[3]) {
    if (reading->emits[k] && reading->repeat) {
        indirect_render_pulse(out, &pulsed[k + 1], (float)MBE_PULSED_DELAY, 1);
    }
    if (reading->tails[k]) {
        indirect_render_pulse(out, &pulsed[k], (float)(MBE_PULSED_DELAY - SUBFRAME), 0);
    }
}

/* ---- the unvoiced part ---- */

static void
unvoiced_subframe(const struct mbe_subframe_model* model, const struct low_band* low, float corner,
                  struct mbe_unvoiced_subframe* sub) {
    memset(sub, 0, sizeof(*sub));
    sub->w0 = model->w0;
    sub->L = model->L;
    sub->dvsi_low_band = low->dvsi;
    sub->cut_hz = corner;
    for (int l = 1; l <= model->L; l++) {
        if (model->voiced[l] == BAND_UNVOICED) {
            sub->amplitude[l] = MBE_UNVOICED_SUBFRAME_SCALE * model->magnitude[l];
        }
    }
}

/* Whether the frame's voiced bands start in its own subframe: a frame so
 * marked (mbe_set_voicing_onset_delay()), in the rate-33 rendering whatever
 * the frame before (V/UV row 15), in the others only after a frame with no
 * voiced band (the mark's meaning there before the rate-33 rows' reading; in
 * P25's rendering a voiced model never reaches here with the mark, which
 * mark_rendered_model() replaces). */
static int
starts_late(const mbe_parms* cur_mp, const mbe_parms* prev_mp, enum mbe_voiced_synthesis rendering) {
    if (mbe_voicing_onset_delay(cur_mp) == 0) {
        return 0;
    }
    return rendering == MBE_VOICED_SYNTHESIS_DVSI_AMBE2450 || !model_has_voiced_band(prev_mp);
}

/* A state with no overlap of this rendering's: what a frame that starts from
 * silence overlaps. */
static const mbe_parms no_overlap = {0};

/* A model that plays nothing and has no voiced band. */
static void
silence_model(struct mbe_subframe_model* model) {
    model->any_voiced = 0;
    for (int l = 1; l <= model->L; l++) {
        model->voiced[l] = BAND_NONE;
        model->magnitude[l] = 0.0f;
    }
}

/* Whether the synthesis takes the frame: both harmonic counts 1..56. A frame
 * it does not take renders nothing and leaves the state as it is. */
static int
frame_accepted(const mbe_parms* cur_mp, const mbe_parms* prev_mp) {
    return mbe_harmonic_count_is_valid(cur_mp->L) && mbe_harmonic_count_is_valid(prev_mp->L);
}

/* Whether the mid-frame model of the frame a state holds emitted its pulse of
 * the pulsed state (PULSED_SLOT): only a state with the subframe renderings'
 * mark holding exactly PULSED_EMITTED there, by its bit pattern (0x3F800000);
 * anything else a caller's state holds (not a number, an infinity, a
 * subnormal, a negative value, 0.5, 2.0) is "not emitted", and so is a state
 * without the mark (one the TIA-102.BABA rendering wrote). */
static int
mid_model_emitted(const mbe_parms* prev_mp) {
    return stored_exactly(prev_mp, PULSED_SLOT, PULSED_EMITTED);
}

/*
 * Whether D-STAR's repeat rule plays a frame (issue #231; docs/dvsi-parity.md,
 * "D-STAR and P25: the pulsed state", clause 11): D-STAR's rendering alone, a
 * model rendered with a repeat count of 1 to MBE_MAX_FRAME_REPEATS - 1 (a
 * repeat within the limit; every other value, the repeat limit's silent copy
 * at 0 and a caller's negative or oversized count included, is no repeat),
 * whose code (`code`, read_code(); none, -1, included) is not one whose own
 * pattern alone pulses. Measured on hardware for codes whose mid-frame
 * pattern pulses and on DVSI's channel-error vectors; a repeat of a code whose
 * own pattern alone pulses, which neither supports, plays as before.
 */
static int
repeat_rule(const mbe_parms* cur_mp, int code, enum mbe_voiced_synthesis rendering) {
    const int own_only = pattern_pulses(code, PULSED_OWN) && !pattern_pulses(code, PULSED_MID);
    return rendering == MBE_VOICED_SYNTHESIS_DVSI && cur_mp->repeatCount >= 1
           && cur_mp->repeatCount < MBE_MAX_FRAME_REPEATS && !own_only;
}

/*
 * The follower's mid-frame model in D-STAR's rendering (issue #231;
 * docs/dvsi-parity.md, "D-STAR and P25: the pulsed state", clause 10), for a
 * frame with no code of its own and no mark that puts another model at
 * mid-frame (pulsed_frame() asks both): where the last frame's own model
 * (models[0]) has a pulsed band, neither the mid-frame model nor this frame's
 * own has a voiced band, and this frame's model is at the pitch of b0 34 or
 * b0 120 (mbe_ambe2400_code_pitch_is(), the decoder's own pitch function, by
 * bit pattern: the two followers the rule was measured on, b0 34 on the
 * AMBE-3000R's streams and DVSI's speech vectors, b0 120 on DVSI's DTX
 * vectors; a follower at any other pitch keeps its mid-frame model as before),
 * the mid-frame model takes the pair channels
 * of the last frame's code's own pattern, channel k (0..6) where that pattern
 * pulses channels k and k + 1, channel 7 never, through pulse_bands() (the
 * 250 Hz reach as for any pattern). Those bands play no noise; the model emits
 * where it then has a pulsed band and the model before it did not.
 */
static void
pair_bands(const mbe_parms* cur_mp, struct mbe_subframe_model models[3], int last_code) {
    const char* own = code_mask(last_code, PULSED_OWN);
    char pair[9] = "UUUUUUUU";
    if (own == NULL || !models[0].any_pulsed || models[1].any_voiced || models[2].any_voiced
        || !positive_normal(&cur_mp->w0)
        || !(mbe_ambe2400_code_pitch_is(MBE_PULSED_DSTAR_DEFAULT, cur_mp->w0)
             || mbe_ambe2400_code_pitch_is(MBE_PULSED_DSTAR_B0_120, cur_mp->w0))) {
        return;
    }
    for (int k = 0; k < 7; k++) {
        pair[k] = (own[k] == 'P' && own[k + 1] == 'P') ? 'P' : 'U';
    }
    pulse_bands(&models[1], pair);
}

/*
 * The pulsed state of a frame's three models (docs/dvsi-parity.md, "D-STAR and
 * P25: the pulsed state"), in D-STAR's and P25's renderings: the last frame's
 * own model under its code's own-subframe pattern, the mid-frame model under
 * this frame's mid-frame pattern and this frame's own model under its
 * own-subframe pattern (pulse_bands(); the codes from the models themselves,
 * pulsed_code(), where the rendering reads them: in P25's only while the
 * validity counter allows, read_code(), and the last frame's code only where
 * that frame read it, last_read_code(); a code that is not read is no code,
 * and the frame renders at its own pitch as at the branch point, in every state
 * a stream reaches). The counter's step for the next frame is computed here too
 * (next_count()); the mid-frame model's pitch, built before, consulted the read
 * state through pulsed_mid_pitch(). The
 * mid-frame model that a frame marked
 * MBE_FRAME_MARK_PREVIOUS_HELD or MBE_FRAME_MARK_TONE puts in place (the
 * previous model held, or a tone frame's own model) takes no pattern. A model
 * with a pulsed band emits one pulse MBE_PULSED_DELAY samples after its point
 * unless the model before it emitted one: emits[0] for the last frame's own
 * model (the one before it is that frame's mid-frame model, whose emission the
 * state carries, mid_model_emitted()), emits[1] for the mid-frame model; this
 * frame's own model emits, if at all, in the next frame. A voiced model never
 * counts as having emitted (it has no pulsed band), nor does one with no
 * pulsed band. Starting from silence, the last frame's own model plays
 * nothing, so it has no pulsed band and emits nothing. Measured on DVSI's
 * decodes by a scratch build of the library: the alternation, against a model
 * before a voiced one emitting nothing and against a voiced model counting as
 * having emitted. The 24 samples were first fitted on the study's numerical
 * model of P25 frames deep inside runs with no voiced band (against 23 and 25)
 * and measured again, on DVSI's decodes, by scratch builds of the library
 * after the gate sets were declared (against 22, 23, 25 and 26).
 *
 * D-STAR's rendering alone (MBE_VOICED_SYNTHESIS_DVSI, by equality: not P25's,
 * where nothing was measured) adds three rules (issue #231; docs/dvsi-parity.md,
 * clauses 9 to 11), in this order: a repeat the repeat rule plays
 * (repeat_rule()) gives its mid-frame model the code's own pattern in place of
 * its mid-frame pattern; then the follower's pair channels (pair_bands()); then
 * the emissions, in such a repeat every model with a pulsed band emitting (no
 * alternation), each pulse through the next model alone (render_late_pulses()).
 * A pulse plays on past its interval (`tails`): the last frame's mid-frame
 * pulse through the last frame's own model where that model has a pulsed band
 * and the stored slot says the mid-frame model emitted (mid_model_emitted(),
 * by its bit pattern), and the last frame's own model's pulse, where it
 * emitted, through the mid-frame model. The slot stored is still whether the
 * mid-frame model emitted, in a repeat too.
 */
static void
pulsed_frame(const mbe_parms* cur_mp, const mbe_parms* prev_mp, enum mbe_voiced_synthesis rendering,
             struct mbe_subframe_model models[3], struct pulsed_reading* pulsed) {
    const int code = read_code(cur_mp, prev_mp, rendering);
    const int last_code = last_read_code(prev_mp, rendering);
    const enum mbe_frame_mark mark = mbe_frame_mark(cur_mp);
    const int replaced = mark == MBE_FRAME_MARK_PREVIOUS_HELD || mark == MBE_FRAME_MARK_TONE;
    const int emitted = mid_model_emitted(prev_mp);
    const int dstar = rendering == MBE_VOICED_SYNTHESIS_DVSI;
    pulsed->repeat = repeat_rule(cur_mp, code, rendering);
    pulse_bands(&models[0], code_mask(last_code, PULSED_OWN));
    if (!replaced) {
        pulse_bands(&models[1], code_mask(code, pulsed->repeat ? PULSED_OWN : PULSED_MID));
    }
    pulse_bands(&models[2], code_mask(code, PULSED_OWN));
    if (dstar && code < 0 && !replaced) {
        pair_bands(cur_mp, models, last_code);
    }
    pulsed->emits[0] = models[0].any_pulsed && (pulsed->repeat || !emitted);
    pulsed->emits[1] = models[1].any_pulsed && (pulsed->repeat || !pulsed->emits[0]);
    pulsed->tails[0] = dstar && models[0].any_pulsed && emitted;
    pulsed->tails[1] = dstar && pulsed->emits[0];
    pulsed->read = (rendering == MBE_VOICED_SYNTHESIS_DVSI_IMBE) && code >= 0;
    pulsed->count = next_count(cur_mp, prev_mp, rendering);
}

/* ---- rate 33's pulsed rows ---- */

/*
 * Rate 33's form of the pulsed state (docs/dvsi-parity.md, "Rate 33: the
 * pulsed rows"): a voice frame of V/UV rows 18 to 31 (Annex B: no band voiced)
 * carries a word of its row and pitch code (mbe_adaptive.h), and the row names
 * the pulsed 500 Hz channels of the frame's own subframe ([row - 18][0]) and
 * of its mid-frame subframe ([row - 18][1]), channel k from 500 k to
 * 500 (k + 1) Hz (the last open above 3500 Hz), lowest first, 'P' pulsed. The
 * fourteen pairs are measurements of DVSI's rate-33 decodes of the
 * development and validation vectors. Checked afterwards, as an observation
 * and not as their source: each pair equals one entry of pulsed_patterns[]
 * (Table 2 of US 7,970,606), those at indices 24, 28, 32, 36, 0, 4, 48, 52, 8,
 * 12, 40, 44, 16 and 20 for rows 18 to 31.
 */
static const char row_masks[MBE_PULSED_ROW_LAST - MBE_PULSED_ROW_FIRST + 1][2][9] = {
    {"PUUUUUUU", "UUUUUUUU"}, {"PPUUUUUU", "UUUUUUUU"}, {"PPPPPPPP", "UUUUUUUU"}, /* 18 */
    {"UUPUUUUU", "UUUUUUUU"}, {"UUUUUUUP", "UUUUUUUU"}, {"UUUUUPPP", "UUUUUUUU"}, /* 21 */
    {"PPPPPPPP", "PPPPPPPP"}, {"UUPPPPPP", "UUPPPPPP"},                           /* 24 */
    {"UUUUUUUU", "PUUUUUUU"}, {"UUUUUUUU", "UUPUUUUU"}, {"UUUUUUUU", "PPPPPPPP"}, /* 26 */
    {"UUUUUUUU", "PPUUUUUU"}, {"UUUUUUUU", "UUUUUUUP"}, {"UUUUUUUU", "UUUUUUPP"}, /* 29 */
};

/* The two rows that pulse both subframes and code two pulse positions. */
#define ROW_GRID_FIRST 24
#define ROW_GRID_LAST  25

/* A row's mask (PULSED_OWN or PULSED_MID). */
static const char*
row_mask(const struct mbe_pulsed_row* word, int pattern) {
    return row_masks[word->row - MBE_PULSED_ROW_FIRST][pattern];
}

/* Whether a model is a frame of `word`'s row and code: no voiced band (as the
 * synthesis renders it: a caller's model can have one, and then it is not;
 * rate 33's adaptive smoothing voices no band), a pitch that is positive and normal, and the band-grid
 * model of the word's code by the decoder's own grid function
 * (mbe_ambe2450_pulsed_row_model(), mbe_pulsed.h): the harmonic count equal
 * and the pitch equal by bit pattern (56 bands, one model for every code). A
 * word on any other model (an earlier release's grid of fewer than 56 bands,
 * a voiced model, a pitch a unit in the last place off) plays as no word. */
static int
row_model(const mbe_parms* mp, const struct mbe_pulsed_row* word) {
    return !model_has_voiced_band(mp) && positive_normal(&mp->w0)
           && mbe_ambe2450_pulsed_row_model(mp->w0, mp->L, word->b0);
}

/* The current frame's pulsed row, read in one place: in the rate-33 rendering
 * alone, a word in its PHIl[0] (mbe_pulsed_row_word()) on the model it is the
 * word of (row_model()). In every other rendering the word plays as no mark
 * does (mbe_frame_mark() reads it as none). */
static int
current_row(const mbe_parms* cur_mp, enum mbe_voiced_synthesis rendering, struct mbe_pulsed_row* word) {
    return rendering == MBE_VOICED_SYNTHESIS_DVSI_AMBE2450 && mbe_pulsed_row_word(cur_mp, word)
           && row_model(cur_mp, word);
}

/* The last frame's pulsed row, from the state it stored (MBE_PULSED_ROW_SLOT):
 * in the rate-33 rendering alone, only in a state with the subframe mark, a
 * word as a frame stores it (not held, rows 18 to 25, whose own mask pulses),
 * by its bit pattern, and only when the last frame's model (prev_mp, as it was
 * synthesized) is the model of that word (row_model()). No mark of the
 * previous model is read. Anything else, a word another rendering's state could
 * never hold included, is none. */
static int
last_row(const mbe_parms* prev_mp, enum mbe_voiced_synthesis rendering, struct mbe_pulsed_row* word) {
    return rendering == MBE_VOICED_SYNTHESIS_DVSI_AMBE2450 && mbe_subframe_state_is_marked(prev_mp)
           && mbe_pulsed_row_read(&prev_mp->noiseOverlap[MBE_PULSED_ROW_SLOT], word) && !word->held
           && word->row <= MBE_PULSED_ROW_OWN_LAST && row_model(prev_mp, word);
}

/*
 * The time of the pulse of model `index` (0: the last frame's own model, at
 * sample 0; 1: the mid-frame model, at 80; 2: this frame's own model, at 160),
 * in samples from the frame's start: point + MBE_AMBE2450_PULSE_SLOPE b0 -
 * MBE_AMBE2450_PULSE_OFFSET for rows 18 to 23 and 26 to 31; for rows 24 and 25
 * point - MBE_AMBE2450_PULSE_GRID_ORIGIN + MBE_AMBE2450_PULSE_GRID_STEP i, i
 * being b0 mod MBE_AMBE2450_PULSE_GRID for the mid-frame model and b0 div
 * MBE_AMBE2450_PULSE_GRID for an own model. A repeat (the held word) plays the
 * own position at both points, so its mid-frame model takes b0 div 11 too. The
 * last frame's own model takes its pulse at its time in that frame less 160
 * (its point 0 plus the same offset). Formed in double from the integers and
 * the constants and rounded to float once: each exact time is n / 1000 samples
 * for a whole number n, never 0 and never halfway between two floats (a multiple
 * of 1/8 is a float; any other n / 1000 lies at least 2e-10 of its own
 * magnitude from such a halfway point), far beyond what double arithmetic (or
 * x87's, or fast-math's reordering) can move it, so every build rounds it
 * alike.
 */
static float
row_pulse_time(const struct mbe_pulsed_row* word, int index) {
    const double point = (double)(SUBFRAME * index);
    double time;
    if (word->row >= ROW_GRID_FIRST && word->row <= ROW_GRID_LAST) {
        const int grid =
            (index == 1 && !word->held) ? (word->b0 % MBE_AMBE2450_PULSE_GRID) : (word->b0 / MBE_AMBE2450_PULSE_GRID);
        time = point - MBE_AMBE2450_PULSE_GRID_ORIGIN + (MBE_AMBE2450_PULSE_GRID_STEP * (double)grid);
    } else {
        time = point + (MBE_AMBE2450_PULSE_SLOPE * (double)word->b0) - MBE_AMBE2450_PULSE_OFFSET;
    }
    return mbe_round_to_float((float)time);
}

/* Model `index`'s pulse, where it has a pulsed band (pulse_bands()). */
static void
row_emits(const struct mbe_subframe_model models[3], const struct mbe_pulsed_row* word, int index,
          struct pulsed_reading* pulsed) {
    if (models[index].any_pulsed) {
        pulsed->row_emits[index] = 1;
        pulsed->row_time[index] = row_pulse_time(word, index);
    }
}

/*
 * The pulsed rows of a frame's three models, in the rate-33 rendering
 * (docs/dvsi-parity.md, "Rate 33: the pulsed rows"; nothing in any other): the
 * last frame's own model under the own mask of the row its frame stored
 * (last_row()); for a pulsed-row frame (current_row()) the mid-frame model under
 * the row's mid-frame mask (the own mask for a repeat's held word: a lost
 * frame's repeat plays the state of the last subframe again) and this frame's
 * own model under its own mask (pulse_bands(): no band of a model with a voiced
 * band, so the two excitations never meet). Each model with a pulsed band
 * emits exactly one pulse, at row_pulse_time(): there is no alternation between
 * neighbouring models, and its own model alone plays it (render_row_pulses()).
 * Starting from silence the last frame's own model plays nothing, so it has no
 * pulsed band and no pulse. A frame whose own model has a pulsed band leaves
 * its word (not held) for the next; any other leaves none. A silence frame
 * carries no word, so the model its mark holds at mid-frame takes no pulsed
 * band, while the last frame's own model keeps its own.
 */
static void
pulsed_rows(const mbe_parms* cur_mp, const mbe_parms* prev_mp, int from_silence, enum mbe_voiced_synthesis rendering,
            struct mbe_subframe_model models[3], struct pulsed_reading* pulsed) {
    struct mbe_pulsed_row last, cur;
    for (int i = 0; i < 3; i++) {
        pulsed->row_emits[i] = 0;
        pulsed->row_time[i] = 0.0f;
    }
    pulsed->row_slot = 0.0f;
    if (!from_silence && last_row(prev_mp, rendering, &last)) {
        pulse_bands(&models[0], row_mask(&last, PULSED_OWN));
        row_emits(models, &last, 0, pulsed);
    }
    if (!current_row(cur_mp, rendering, &cur)) {
        return;
    }
    pulse_bands(&models[1], row_mask(&cur, cur.held ? PULSED_OWN : PULSED_MID));
    pulse_bands(&models[2], row_mask(&cur, PULSED_OWN));
    row_emits(models, &cur, 1, pulsed);
    row_emits(models, &cur, 2, pulsed);
    if (models[2].any_pulsed) {
        const struct mbe_pulsed_row stored = {cur.row, cur.b0, 0};
        pulsed->row_slot = mbe_pulsed_row_value(&stored);
    }
}

/* A frame's three models (the last frame's own, mid-frame, this frame's own),
 * their pulsed state (pulsed_frame(): which of the first two emit, what the
 * frame leaves the next) and the
 * pulse train it starts from, for rendering and advancing alike.
 * Starting from silence, the last frame's own model plays nothing and counts
 * as having no voiced band, and the train it carried is dropped: a new one
 * starts at the frame's start, at phase 0. The mid-frame model is the
 * ordinary one, except for a frame marked MBE_FRAME_MARK_PREVIOUS_HELD. That
 * hold continues what was heard: a silence frame plays on the model the
 * listener heard last through its first 10 ms. A model that was not heard
 * (the one a decoder kept through a mute or a tone) is not held, so such a
 * frame from silence takes its own model at mid-frame: it rises from silence
 * to it over the first subframe and plays it over the second. DVSI's vectors
 * hold no silence frame right after a mute or a tone; this is the reading that
 * plays no speech from before them. Returns 0 when a harmonic count is not
 * 1..56. */
static int
prepare_frame(const mbe_parms* cur_mp, const mbe_parms* prev_mp, enum mbe_synthesis_start start,
              enum mbe_voiced_synthesis rendering, struct mbe_subframe_model models[3], struct pulse_train* train,
              struct pulsed_reading* pulsed) {
    const int from_silence = (start == MBE_SYNTHESIS_FROM_SILENCE);
    if (!frame_accepted(cur_mp, prev_mp)) {
        return 0;
    }
    mbe_subframe_rendered_own_model(prev_mp, rendering, &models[0]);
    mbe_subframe_mid_model(prev_mp, cur_mp, starts_late(cur_mp, prev_mp, rendering), start, rendering, &models[1]);
    mbe_subframe_rendered_own_model(cur_mp, rendering, &models[2]);
    if (from_silence) {
        silence_model(&models[0]);
        if (mbe_frame_mark(cur_mp) == MBE_FRAME_MARK_PREVIOUS_HELD) {
            models[1] = models[2];
        }
        train->phase = 0.0;
        train->count = 0;
    } else {
        load_pulse_train(prev_mp, &models[0], rendering, train);
    }
    pulsed_frame(cur_mp, prev_mp, rendering, models, pulsed);
    pulsed_rows(cur_mp, prev_mp, from_silence, rendering, models, pulsed);
    return 1;
}

/* In P25's rendering, the mark of the model rendered, as it stands after
 * adaptive smoothing (which can voice harmonics of a frame decoded with none):
 * MBE_FRAME_MARK_ONSET_COLUMNS when it has a voiced band and is not a tone
 * model (MBE_FRAME_MARK_TONE), whatever mark it was decoded or repeated with,
 * so that a caller's MBE_FRAME_MARK_LATE_ONSET or MBE_FRAME_MARK_PREVIOUS_HELD
 * there is overwritten and has no effect; with no voiced band, not that mark
 * (none instead), any other mark kept. The rendering reads its voiced models'
 * bands in the 500 Hz columns whatever their mark (column_rule()), so
 * MBE_FRAME_MARK_ONSET_COLUMNS no longer chooses bands; this function still
 * reads it (to clear it from a model with no voiced band) and writes it, and
 * the marking still decides that no other mark acts on a voiced model. The prediction history the data path
 * committed before keeps the decoded model and its mark. Other renderings
 * leave the mark as it is. Called only on a frame the synthesis accepts
 * (frame_accepted()), so that a rejected call leaves the state untouched. */
static void
mark_rendered_model(mbe_parms* cur_mp, enum mbe_voiced_synthesis rendering) {
    if (!imbe_rendering(rendering)) {
        return;
    }
    const enum mbe_frame_mark mark = mbe_frame_mark(cur_mp);
    if (mark == MBE_FRAME_MARK_TONE) {
        return;
    }
    if (model_has_voiced_band(cur_mp)) {
        mbe_set_frame_mark(cur_mp, MBE_FRAME_MARK_ONSET_COLUMNS);
    } else if (mark == MBE_FRAME_MARK_ONSET_COLUMNS) {
        mbe_set_frame_mark(cur_mp, MBE_FRAME_MARK_NONE);
    }
}

#ifndef DISABLE_AMBE_TONES
/* Whether the frame takes the start handed over (mbe_synthesize_subframes_from()):
 * only a frame that continues, with a voiced mid-frame model and a voiced own
 * model; it then sets the train's phase and drops the pulses carried over. */
static int
take_train_start(struct pulse_train* train, const struct mbe_train_start* begin, enum mbe_synthesis_start how,
                 const struct mbe_subframe_model models[3]) {
    if (how == MBE_SYNTHESIS_FROM_SILENCE || !models[1].any_voiced || !models[2].any_voiced) {
        return 0;
    }
    train->phase = begin->phase;
    train->count = 0;
    return 1;
}
#endif

void
mbe_synthesize_subframes_from(float* aout_buf, mbe_parms* cur_mp, const mbe_parms* prev_mp, mbe_fft_plan* plan,
                              float voiced_gain, enum mbe_synthesis_start how, enum mbe_voiced_synthesis rendering,
                              const struct mbe_train_start* begin) {
    struct mbe_subframe_model models[3]; /* the last frame's own, mid-frame, this frame's own */
    struct rendered_model renders[3], pulsed[3];
    struct mbe_unvoiced_subframe noise[2];
    struct pulse_train train;
    struct pulsed_reading reading;
    struct low_band low;

    if (!frame_accepted(cur_mp, prev_mp)) {
        return;
    }
    mark_rendered_model(cur_mp, rendering);
    if (!prepare_frame(cur_mp, prev_mp, how, rendering, models, &train, &reading)) {
        return;
    }
    prepare_low_band(cur_mp, prev_mp, rendering, &low);
    for (int i = 0; i < 3; i++) {
        prepare_band_render(&models[i], voiced_gain, BAND_VOICED, &low, low.corner[i], &renders[i]);
        prepare_band_render(&models[i], voiced_gain, BAND_PULSED, &low, low.corner[i], &pulsed[i]);
    }
    for (int k = 0; k < 2; k++) {
        const float start = (float)(k * SUBFRAME);
#ifndef DISABLE_AMBE_TONES
        if (MBE_UNLIKELY(begin != NULL) && k == 0 && take_train_start(&train, begin, how, models)) {
            /* The first interval from the tone's rate to the mid-frame
             * model's; the octave was decided by the caller. */
            interval_pulses(&train, start, begin->from, (double)models[1].w0 / (2.0 * M_PI));
        } else
#endif
        {
            train_interval(&train, start, &models[k], &models[k + 1], rendering);
        }
        render_interval(&aout_buf[(size_t)k * SUBFRAME], start, &train, &renders[k], &renders[k + 1]);
        if (reading.emits[k] && !reading.repeat) {
            render_emitted_pulse(&aout_buf[(size_t)k * SUBFRAME], &pulsed[k], &pulsed[k + 1]);
        }
        render_late_pulses(&aout_buf[(size_t)k * SUBFRAME], k, &reading, pulsed);
        render_row_pulses(&aout_buf[(size_t)k * SUBFRAME], k, &reading, pulsed);
    }
    unvoiced_subframe(&models[1], &low, low.corner[1], &noise[0]);
    unvoiced_subframe(&models[2], &low, low.corner[2], &noise[1]);
    /* Reads prev_mp's overlap and noise state before cur_mp's are written. */
    if (plan != NULL) {
        mbe_synthesizeUnvoicedSubframes(aout_buf, cur_mp, (how == MBE_SYNTHESIS_FROM_SILENCE) ? &no_overlap : prev_mp,
                                        plan, &noise[0], &noise[1]);
    } else {
        mbe_dvsi_noise_skip_frame(cur_mp);
    }
    store_pulse_train(cur_mp, &models[2], &train, &reading, &low);
#ifdef DISABLE_AMBE_TONES
    (void)begin;
#endif
}

void
mbe_advance_subframes(mbe_parms* cur_mp, const mbe_parms* prev_mp, enum mbe_synthesis_start start,
                      enum mbe_voiced_synthesis rendering) {
    struct mbe_subframe_model models[3];
    struct pulse_train train;
    struct pulsed_reading reading;
    struct low_band low;

    if (!frame_accepted(cur_mp, prev_mp)) {
        return;
    }
    mark_rendered_model(cur_mp, rendering);
    if (!prepare_frame(cur_mp, prev_mp, start, rendering, models, &train, &reading)) {
        return;
    }
    prepare_low_band(cur_mp, prev_mp, rendering, &low);
    train_interval(&train, 0.0f, &models[0], &models[1], rendering);
    train_interval(&train, (float)SUBFRAME, &models[1], &models[2], rendering);
    mbe_dvsi_noise_skip_frame(cur_mp);
    /* Where rendering the frame leaves it, the pulsed state too (the emission,
     * the code read, P25's validity counter) and the low cut's tracker. */
    store_pulse_train(cur_mp, &models[2], &train, &reading, &low);
}
