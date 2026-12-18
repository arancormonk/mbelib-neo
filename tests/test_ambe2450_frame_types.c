// SPDX-License-Identifier: GPL-2.0-or-later
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 */

/**
 * @file
 * @brief AMBE 3600x2450 frame-type handling per TIA-102.BABA-1.
 *
 * Covers the Half-Rate Vocoder Addendum rules for silence frames (4.1, 4.3),
 * frame repeats (5.6), muting (5.7), erasures (4.1) and tone frames (7.3),
 * and the triplet
 * semantics they rely on: prev_mp is the last valid voice frame (prediction
 * history), prev_mp_enhanced is the last synthesized frame (repeat source),
 * and, where the spec is silent, what DVSI's decoder does: a mute or a tone
 * silences the output, not the decoder's model, which prev_mp_enhanced keeps.
 * Fades are checked against renderings of the same starting state (twin
 * streams, or the synthesis helpers called directly).
 */

#include <assert.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "ambe3600x2450_internal.h"
#include "ambe_common.h"
#include "mbe_adaptive.h"
#include "mbe_pcm_convert.h"
#include "mbe_subframe.h"
#include "mbe_tone.h"
#include "mbe_unvoiced_fft.h"
#include "mbelib-neo/mbelib.h"
#include "running_extrema.h"

/* Bit positions of quantizer values b0..b8 in the 49-bit parameter vector. */
static const int k_b0_bits[] = {0, 1, 2, 3, 37, 38, 39};
static const int k_b1_bits[] = {4, 5, 6, 7, 35};
static const int k_b2_bits[] = {8, 9, 10, 11, 36};
static const int k_b3_bits[] = {12, 13, 14, 15, 16, 17, 18, 19, 40};
static const int k_b4_bits[] = {20, 21, 22, 23, 41, 42, 43};
static const int k_b5_bits[] = {24, 25, 26, 27, 44};
static const int k_b6_bits[] = {28, 29, 30, 45};
static const int k_b7_bits[] = {31, 32, 33, 46};
static const int k_b8_bits[] = {34, 47, 48};

struct bfield {
    const int* bits;
    int count;
};

static const struct bfield k_fields[9] = {
    {k_b0_bits, 7}, {k_b1_bits, 5}, {k_b2_bits, 5}, {k_b3_bits, 9}, {k_b4_bits, 7},
    {k_b5_bits, 5}, {k_b6_bits, 4}, {k_b7_bits, 4}, {k_b8_bits, 3},
};

/** Pack quantizer values b0..b8 (MSB first) into a 49-bit parameter vector. */
static void
pack_b(char d[49], const int b[9]) {
    memset(d, 0, 49);
    for (int q = 0; q < 9; ++q) {
        for (int i = 0; i < k_fields[q].count; ++i) {
            int shift = k_fields[q].count - 1 - i;
            d[k_fields[q].bits[i]] = (char)((b[q] >> shift) & 1);
        }
    }
}

/* Loud voice frame (large gain delta), a second voice frame, and an erasure
 * whose u0 top six bits are not 63, so it cannot be classified as a tone. */
static const int k_voice_loud[9] = {40, 3, 31, 100, 40, 9, 5, 7, 2};
static const int k_voice_next[9] = {60, 5, 20, 200, 90, 17, 11, 3, 6};
static const int k_erasure[9] = {121, 0, 0, 0, 0, 0, 0, 0, 0};

/* Standard DVSI AMBE+2 silence vector 0xF801A99F8CE080 and its quantizer values. */
static const unsigned char k_dvsi_silence_bytes[7] = {0xF8, 0x01, 0xA9, 0x9F, 0x8C, 0xE0, 0x80};
static const int k_dvsi_silence[9] = {124, 16, 1, 53, 78, 18, 14, 12, 1};
static const float k_dg_b2_1 = -0.67f; /* Annex D gain level for b2 = 1 */

/* Voice frames at one pitch (b0 60, a period of 50 samples) and one set of
 * amplitude codes: voiced in every 500 Hz column (row 0), voiced only below
 * 500 Hz (row 14), and unvoiced (row 16). */
static const int k_voice_reach[9] = {60, 0, 20, 200, 90, 17, 11, 3, 6};
static const int k_voice_low[9] = {60, 14, 20, 200, 90, 17, 11, 3, 6};
static const int k_voice_unvoiced[9] = {60, 16, 20, 200, 90, 17, 11, 3, 6};
#define K_VOICE_PERIOD 50

/* The decoder's mark of a silence frame, in the otherwise unused PHIl[0]: the
 * previous frame's model stands at mid-frame (stored as 3.0f). */
static const float k_mark_previous_held = 3.0f;

static void
unpack_bytes(char d[49], const unsigned char bytes[7]) {
    for (int i = 0; i < 49; ++i) {
        d[i] = (char)((bytes[i / 8] >> (7 - (i % 8))) & 1);
    }
}

/** Write the @p n low bits of @p value MSB first at d[pos..pos+n-1]. */
static void
put_bits(char d[49], int pos, int value, int n) {
    for (int i = 0; i < n; ++i) {
        d[pos + i] = (char)((value >> (n - 1 - i)) & 1);
    }
}

/**
 * Tone frame in the TIA-102.BABA-1 7.2 Table 10 layout at amplitude field AD:
 * u0 = 63 then AD(6..1); u1 = ID(7..0), ID(7..4); u2 = ID(3..0), ID(7..1);
 * u3 = ID(0), ID(7..0), AD(0), 0000. Parameter bits 0-11 carry u0, 12-23 u1,
 * 24-34 u2 and 35-48 u3.
 */
static void
pack_tone_ad(char d[49], int tone_id, int ad) {
    put_bits(d, 0, 63, 6);
    put_bits(d, 6, ad >> 1, 6);
    put_bits(d, 12, tone_id, 8);
    put_bits(d, 20, tone_id >> 4, 4);
    put_bits(d, 24, tone_id, 4);
    put_bits(d, 28, tone_id >> 1, 7);
    put_bits(d, 35, tone_id, 1);
    put_bits(d, 36, tone_id, 8);
    put_bits(d, 44, ad, 1);
    put_bits(d, 45, 0, 4);
}

/** A tone frame at full amplitude (AD = 127). */
static void
pack_tone(char d[49], int tone_id) {
    pack_tone_ad(d, tone_id, 127);
}

static int
float_bits_equal(float a, float b) {
    uint32_t ab;
    uint32_t bb;
    memcpy(&ab, &a, sizeof(ab));
    memcpy(&bb, &b, sizeof(bb));
    return ab == bb;
}

/*
 * Whether the library computes its floats as written. With
 * MBELIB_ENABLE_FAST_MATH, CMake builds the library with fast-math and defines
 * MBELIB_TEST_LIBRARY_FAST_MATH for this test (the compilers' own macros cover
 * a test compiled that way itself). The compiler may then reorder or contract
 * an expression, or compile a function inlined into one caller otherwise than
 * where this test calls it (MSVC's link-time code generation inlined the noise
 * generator into the mute), so the library's samples or state and a reference
 * this test renders through the library or computes itself can differ by a
 * few units in the last place of the magnitudes involved. Such comparisons are
 * exact in an IEEE build (or keep their tolerance there, close_to() and
 * close_mix()). Under fast-math, state against a reference allows 1e-5 of
 * the magnitudes involved; samples allow a few units in the last place of
 * the frame's largest magnitude (K_FAST_MATH_ULPS) beyond their IEEE
 * tolerance: far below what a wrong fade, a missing tail, noise in the wrong
 * place or the parts limited before the mix change.
 * Comparisons between two streams the library runs the same way stay exact.
 */
#if defined(MBELIB_TEST_LIBRARY_FAST_MATH) || defined(__FAST_MATH__) || defined(_M_FP_FAST)
#define K_LIBRARY_FAST_MATH 1
#else
#define K_LIBRARY_FAST_MATH 0
#endif
#define K_FAST_MATH_TOLERANCE 1e-5
#define K_FAST_MATH_ULPS      (8.0 * (double)FLT_EPSILON)

static double
peak_of(const float* x, int n) {
    double m = 0.0;
    for (int i = 0; i < n; ++i) {
        m = running_max(m, fabs((double)x[i]));
    }
    return m;
}

/* Whether two floats agree: bit for bit, or, where `tolerant`, within
 * `bound`. The build mode is passed in (K_LIBRARY_FAST_MATH) rather than
 * tested where the bound is computed, so that every bound is computed, and its
 * inputs used, in both modes. */
static int
floats_agree(float out, float want, double bound, int tolerant) {
    return float_bits_equal(out, want) || (tolerant && fabs((double)out - (double)want) <= bound);
}

/** A library float against a reference one: bit for bit in an IEEE build;
 * under fast-math within 1e-5 of `scale` and the reference's magnitude. */
static int
float_matches(float out, float want, double scale) {
    const double bound = K_FAST_MATH_TOLERANCE * (1.0 + scale + fabs((double)want));
    return floats_agree(out, want, bound, K_LIBRARY_FAST_MATH);
}

/** Samples or state from the library against a reference this test renders:
 * bit for bit in an IEEE build; under fast-math within 1e-5 of the largest
 * magnitude the reference holds. */
static int
matches_reference(const float* out, const float* want, int n) {
    const double scale = peak_of(want, n);
    for (int i = 0; i < n; ++i) {
        if (!float_matches(out[i], want[i], scale)) {
            return 0;
        }
    }
    return 1;
}

/*
 * The pulse state a frame leaves in noiseOverlap against a reference's: the
 * pulse count (element 0) and the tag saying which rendering wrote the state
 * (MBE_SUBFRAME_STATE_SLOT) are discrete values stored as floats, compared
 * bit for bit in every build; the pulse times (elements 1 to
 * MBE_PULSE_HISTORY) and the pulse phase after them as matches_reference()
 * compares them. The elements between are compared bit for bit, but for the
 * rate-33 filter's delays (MBE_HIGHPASS_SLOT), which the processor stores
 * after the frame and its own tests check.
 */
static int
pulse_state_matches(const float* out, const float* want) {
    const int phase_slot = 1 + MBE_PULSE_HISTORY;
    if (!float_bits_equal(out[0], want[0])
        || !float_bits_equal(out[MBE_SUBFRAME_STATE_SLOT], want[MBE_SUBFRAME_STATE_SLOT])) {
        return 0;
    }
    if (!matches_reference(out + 1, want + 1, MBE_PULSE_HISTORY)
        || !matches_reference(out + phase_slot, want + phase_slot, 1)) {
        return 0;
    }
    for (int i = phase_slot + 1; i < MBE_SUBFRAME_STATE_SLOT; ++i) {
        if ((i < MBE_HIGHPASS_SLOT || i >= MBE_HIGHPASS_SLOT + MBE_HIGHPASS_SLOTS)
            && !float_bits_equal(out[i], want[i])) {
            return 0;
        }
    }
    return 1;
}

/** Prediction history equality (fields, not bytes: decode writes the eq 44-45
 * edge values); under fast-math within the tolerance above, the voicing and
 * band count exactly. */
static int
history_equal(const mbe_parms* a, const mbe_parms* b) {
    if (a->L != b->L || !float_matches(a->gamma, b->gamma, 0.0) || !float_matches(a->w0, b->w0, 0.0)) {
        return 0;
    }
    const double log2_scale = peak_of(&b->log2Ml[1], b->L);
    const double scale = peak_of(&b->Ml[1], b->L);
    for (int l = 1; l <= a->L; ++l) {
        if (a->Vl[l] != b->Vl[l] || !float_matches(a->log2Ml[l], b->log2Ml[l], log2_scale)
            || !float_matches(a->Ml[l], b->Ml[l], scale)) {
            return 0;
        }
    }
    return 1;
}

static int
float_array_bits_equal(const float* a, const float* b, int n) {
    for (int i = 0; i < n; ++i) {
        if (!float_bits_equal(a[i], b[i])) {
            return 0;
        }
    }
    return 1;
}

/* Two noiseOverlap arrays bit for bit but for the rate-33 filter's delays
 * (MBE_HIGHPASS_SLOT), for a reference that does not run the filter (the
 * filter's own tests are in test_r33_highpass.c). */
static int
overlap_bits_equal_but_filter(const float* a, const float* b) {
    return float_array_bits_equal(a, b, MBE_HIGHPASS_SLOT)
           && float_array_bits_equal(a + MBE_HIGHPASS_SLOT + MBE_HIGHPASS_SLOTS,
                                     b + MBE_HIGHPASS_SLOT + MBE_HIGHPASS_SLOTS,
                                     96 - MBE_HIGHPASS_SLOT - MBE_HIGHPASS_SLOTS);
}

/** Whole parameter-set equality, compared per field (float bits, no padding
 * bytes); `filter` 0 leaves out the rate-33 filter's delays, for a reference
 * that does not run the filter (parms_equal_but_filter()). */
static int
parms_fields_equal(const mbe_parms* a, const mbe_parms* b, int filter) {
    int ints_equal = a->L == b->L && a->K == b->K && a->swn == b->swn && a->tonePhase == b->tonePhase
                     && a->amplitudeThreshold == b->amplitudeThreshold && a->errorCountTotal == b->errorCountTotal
                     && a->errorCount4 == b->errorCount4 && a->repeatCount == b->repeatCount
                     && memcmp(a->Vl, b->Vl, sizeof(a->Vl)) == 0;
    int floats_equal =
        float_bits_equal(a->w0, b->w0) && float_bits_equal(a->gamma, b->gamma)
        && float_bits_equal(a->localEnergy, b->localEnergy) && float_bits_equal(a->errorRate, b->errorRate)
        && float_bits_equal(a->mutingThreshold, b->mutingThreshold) && float_bits_equal(a->noiseSeed, b->noiseSeed);
    int arrays_equal = float_array_bits_equal(a->Ml, b->Ml, 57) && float_array_bits_equal(a->log2Ml, b->log2Ml, 57)
                       && float_array_bits_equal(a->PHIl, b->PHIl, 57) && float_array_bits_equal(a->PSIl, b->PSIl, 57)
                       && float_array_bits_equal(a->previousUw, b->previousUw, 256)
                       && (filter ? float_array_bits_equal(a->noiseOverlap, b->noiseOverlap, 96)
                                  : overlap_bits_equal_but_filter(a->noiseOverlap, b->noiseOverlap));
    return ints_equal && floats_equal && arrays_equal;
}

/** Whole parameter-set equality, all 96 elements of noiseOverlap included. */
static int
parms_equal(const mbe_parms* a, const mbe_parms* b) {
    return parms_fields_equal(a, b, 1);
}

/** parms_equal() but for the rate-33 filter's delays: against a reference
 * state the test builds without running the filter. */
static int
parms_equal_but_filter(const mbe_parms* a, const mbe_parms* b) {
    return parms_fields_equal(a, b, 0);
}

/* What the last frame left, in the otherwise unused Vl[0] of the last
 * synthesized frame: a tone sounding (with its AD and ID), and the next frame
 * synthesized starting from silence. */
#define W_TONE_HELD (1 << 16)
#define W_AFRESH    (1 << 17)

/* The word a played full-level tone (AD 127) of this ID leaves. */
static int
tone_word(int tone_id) {
    return W_TONE_HELD | W_AFRESH | (127 << 8) | tone_id;
}

/** After a tone, the last synthesized frame keeps its model and state: only
 * its unvoiced overlap is cleared, element 0 of Vl holds the word, and the
 * filter's delays are those the tone frame left (the reference runs no
 * filter). */
static int
kept_through_tone(const mbe_parms* after, const mbe_parms* before, int word) {
    mbe_parms expected = *before;
    memset(expected.previousUw, 0, sizeof(expected.previousUw));
    expected.Vl[0] = word;
    return parms_equal_but_filter(after, &expected);
}

/** Gain of the incoming signal at sample n of a tone transition (80 samples, linear). */
static float
fade_in_gain(int n) {
    return (n >= 80) ? 1.0f : (float)n / 80.0f;
}

/** DVSI's unvoiced noise generator (x <- 173 x + 13849 mod 2^16, from 0 for a
 * fresh stream) `frames` frames on from `from`. */
static float
generator_after(float from, int frames) {
    uint32_t state = (from < 0.0f) ? 0u : (uint32_t)from;
    for (int i = 0; i < frames * 160; ++i) {
        state = (173u * state + 13849u) & 0xFFFFu;
    }
    return (float)state;
}

struct stream {
    mbe_parms cur;
    mbe_parms prev;
    mbe_parms prev_enh;
    mbe_process_result result;
    float out[160];
};

/* Every frame starts the thread's comfort-noise generator from this seed, so
 * that a muted frame's noise is mute_noise_reference(). DVSI's unvoiced noise
 * generator, which lives in the stream's state, does not depend on it. */
#define K_NOISE_SEED 0x5EEDu

static void
stream_init(struct stream* s) {
    mbe_setThreadRngSeed(K_NOISE_SEED);
    mbe_initMbeParms(&s->cur, &s->prev, &s->prev_enh);
}

/** Process one frame with C0-valid error context (c0 + protected = total). */
static void
stream_frame(struct stream* s, const char d[49], int c0_errors, int protected_errors) {
    mbe_initProcessResult(&s->result);
    s->result.flags = MBE_PROCESS_FLAG_C0_VALID;
    s->result.c0_errors = c0_errors;
    s->result.protected_errors = protected_errors;
    s->result.total_errors = c0_errors + protected_errors;
    mbe_setThreadRngSeed(K_NOISE_SEED);
    int rc = mbe_processAmbe2450Dataf(s->out, &s->result, d, &s->cur, &s->prev, &s->prev_enh);
    assert(rc >= 0);
    (void)rc;
}

static void
stream_frame_b(struct stream* s, const int b[9], int c0_errors, int protected_errors) {
    char d[49];
    pack_b(d, b);
    stream_frame(s, d, c0_errors, protected_errors);
}

static int
has_flag(const struct stream* s, unsigned flag) {
    return (s->result.flags & flag) != 0u;
}

static float
peak_abs(const float* x) {
    float m = 0.0f;
    for (int i = 0; i < 160; ++i) {
        m = running_maxf(m, fabsf(x[i]));
    }
    return m;
}

static double
rms(const float* x) {
    double acc = 0.0;
    for (int i = 0; i < 160; ++i) {
        acc += (double)x[i] * (double)x[i];
    }
    return sqrt(acc / 160.0);
}

/** The noise a muted frame plays: DVSI's mute level, uniform in
 * [-MBE_AMBE_MUTE_NOISE_AMPLITUDE, MBE_AMBE_MUTE_NOISE_AMPLITUDE] on the 16-bit
 * output scale (float samples times 7), the level of D-STAR's. */
static void
mute_noise_reference(float noise[160]) {
    mbe_setThreadRngSeed(K_NOISE_SEED);
    mbe_synthesizeUniformNoisef(noise, MBE_AMBE_MUTE_NOISE_AMPLITUDE * MBE_SPEECH_OUTPUT_GAIN);
}

/* The rate-33 path's float output limit, int16 full scale on the float scale
 * (32767 / 7, and the float nearest -32768 / 7, whose product with 7 rounds to
 * -32768), where DVSI's decoders clip. */
#define K_OUTPUT_UPPER 4681.0f
#define K_OUTPUT_LOWER (-4681.14306640625f)
/* The library's headroom (95% of full scale), which the public tone
 * synthesizer mbe_synthesizeTonef() keeps: (32767 * 0.95) / 7 with each step
 * rounded to float, as the float it is (0x458af79a, test_output_clip derives
 * it), not the expression, which a build that evaluates float constants
 * wider leaves a wider value. */
#define K_HEADROOM     4446.9501953125f

/** The rate-33 path's float output limit, applied to a sum. */
static void
limit_sum(float* x, int n) {
    for (int i = 0; i < n; ++i) {
        x[i] = (x[i] > K_OUTPUT_UPPER) ? K_OUTPUT_UPPER : ((x[i] < K_OUTPUT_LOWER) ? K_OUTPUT_LOWER : x[i]);
    }
}

/** The library's headroom, applied to a sum. */
static void
limit_headroom(float* x, int n) {
    for (int i = 0; i < n; ++i) {
        x[i] = (x[i] > K_HEADROOM) ? K_HEADROOM : ((x[i] < -K_HEADROOM) ? -K_HEADROOM : x[i]);
    }
}

/* Whether `out` is `want` within 1e-5 of each sample's magnitude; under
 * fast-math also within a few units in the last place of the frame's largest
 * magnitude (see K_LIBRARY_FAST_MATH). */
static int
close_to(const float* out, const float* want, int from, int to) {
    const double frame = K_LIBRARY_FAST_MATH ? K_FAST_MATH_ULPS * peak_of(want + from, to - from) : 0.0;
    for (int n = from; n < to; ++n) {
        if (!(fabs((double)out[n] - (double)want[n]) <= (1e-5 * (1.0 + fabs((double)want[n]))) + frame)) {
            return 0;
        }
    }
    return 1;
}

/*
 * Whether `out` is `want` within a tolerance relative to the two parts that
 * were mixed (`a` and `b`, before the mix and its limit), not to the result.
 * Where loud parts nearly cancel, the library and this test may evaluate the
 * mix in a different order, or contract it into a fused multiply-add, as a
 * fast-math build does: they then differ by about 1e-7 of the largest part,
 * which can be far more than 1e-5 of a small result. Over these tests' parts
 * (below 30000) the tolerance stays under 0.31. Under fast-math the library's
 * rendering of a part may also round apart from the reference's by a few
 * units in the last place of the part's largest magnitude over the frame
 * (see K_LIBRARY_FAST_MATH): under 0.03 for these parts. Where the order of
 * the limit must be told apart under loud parts, the tests check those
 * samples on their own (limited_once_at()).
 */
static int
close_mix(const float* out, const float* want, const float* a, const float* b, int from, int to) {
    const double frame =
        K_LIBRARY_FAST_MATH ? K_FAST_MATH_ULPS * (peak_of(a + from, to - from) + peak_of(b + from, to - from)) : 0.0;
    for (int n = from; n < to; ++n) {
        const double bound = (1e-5 * (1.0 + fabs((double)a[n]) + fabs((double)b[n]))) + frame;
        if (!(fabs((double)out[n] - (double)want[n]) <= bound)) {
            return 0;
        }
    }
    return 1;
}

/**
 * The first muted frame after a heard one, rendered independently of the
 * decoder from the last synthesized frame alone: a repeat of it toward a
 * silent copy of itself (its amplitudes zeroed, no frame mark), which fades it
 * out over the first subframe, as D-STAR's repeat-limit mute renders. `faded`
 * receives the state the rendering leaves (pulse state, phases, noise
 * generator). The fade is unlimited: the mute limits it with its noise.
 */
static void
fade_reference(float out[160], const mbe_parms* last_synthesized, mbe_parms* faded) {
    mbe_parms last = *last_synthesized;
    *faded = *last_synthesized;
    memset(faded->Ml, 0, sizeof(faded->Ml));
    mbe_set_frame_mark(faded, MBE_FRAME_MARK_NONE);
    faded->repeatCount = 0;
    mbe_synthesizeRepeatedSpeechStartf(out, faded, &last, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450, MBE_SYNTHESIS_CONTINUES,
                                       MBE_OUTPUT_UNLIMITED);
}

/** Whether this build plays tones: one built with NOTONES renders them as
 * silence, and so do the references, which render through the library. */
static int
tones_sound(void) {
    char tone[49];
    float out[160];
    mbe_parms phases;
    memset(&phases, 0, sizeof(phases));
    pack_tone(tone, 7);
    mbe_synthesizeTonef(out, tone, &phases);
    return peak_abs(out) > 1000.0f;
}

/* A tone frame's ID (u1's first eight bits) and amplitude field (u0's low six
 * bits, then bit 4 of u3), read from its parameter bits. */
static int
tone_id_of(const char tone[49]) {
    int id = 0;
    for (int i = 12; i < 20; ++i) {
        id = (id << 1) | tone[i];
    }
    return id;
}

static int
tone_ad_of(const char tone[49]) {
    int ad = 0;
    for (int i = 6; i < 12; ++i) {
        ad = (ad << 1) | tone[i];
    }
    return (ad << 1) | tone[44];
}

/*
 * What the rate-33 processor does last, as the library does it
 * (mbe_ambe2450_highpass_read(), mbe_ambe2450_highpass_run(); docs/dvsi-parity.md,
 * "Rate 33: the high-pass over time"): the frame's speech part (synthesized
 * speech, fades, mute noise; NULL for none) through DVSI's filter over time
 * from the state the last synthesized frame stored (`enh_before`, the stream's
 * prev_mp_enhanced before the frame), the tone part (NULL for none) added
 * after it, and the sum limited once. Tests of the filter itself are in
 * test_r33_highpass.c, against an oracle of their own.
 */
static void
r33_output(float out[160], const float* speech, const float* tone, const mbe_parms* enh_before) {
    struct mbe_ambe2450_highpass state;
    mbe_ambe2450_highpass_read(enh_before, &state);
    for (int n = 0; n < 160; ++n) {
        out[n] = (speech != NULL) ? speech[n] : 0.0f;
    }
    mbe_ambe2450_highpass_run(out, 160, &state);
    for (int n = 0; tone != NULL && n < 160; ++n) {
        out[n] += tone[n];
    }
    limit_sum(out, 160);
}

/* A part through the filter over time alone, unlimited: from the state
 * `enh_before` stored, or from rest (NULL). */
static void
r33_filtered(float out[160], const float* x, const mbe_parms* enh_before) {
    struct mbe_ambe2450_highpass state = {0.0, 0.0, 0.0};
    if (enh_before != NULL) {
        mbe_ambe2450_highpass_read(enh_before, &state);
    }
    if (out != x) {
        memcpy(out, x, 160 * sizeof(float));
    }
    mbe_ambe2450_highpass_run(out, 160, &state);
}

/* r33_output() of a mix of two speech parts, a + b. */
static void
r33_output_sum(float out[160], const float* a, const float* b, const mbe_parms* enh_before) {
    float sum[160];
    for (int n = 0; n < 160; ++n) {
        sum[n] = a[n] + b[n];
    }
    r33_output(out, sum, NULL, enh_before);
}

/* The tone of a tone frame's bits as the rate-33 path plays it once it sounds
 * on its own: the library's renderer unlimited, from the phases `phases`
 * holds (updated), then the path's limit, applied here (limit_sum()). The
 * public mbe_synthesizeTonef() limits at the library's headroom instead. */
static void
r33_tone(float out[160], const char tone[49], mbe_parms* phases) {
    mbe_renderToneAmbe2450f(out, phases, tone_id_of(tone), tone_ad_of(tone), MBE_OUTPUT_UNLIMITED);
    limit_sum(out, 160);
}

/* A tone frame that plays the tone alone as the rate-33 path plays it: the
 * tone (unlimited, from `phases`, updated) added after the filter, which runs
 * on through zeros from the state `enh_before` stored, the sum limited
 * (r33_output()). */
static void
r33_tone_after(float out[160], const char tone[49], mbe_parms* phases, const mbe_parms* enh_before) {
    float unlimited[160];
    mbe_renderToneAmbe2450f(unlimited, phases, tone_id_of(tone), tone_ad_of(tone), MBE_OUTPUT_UNLIMITED);
    r33_output(out, NULL, unlimited, enh_before);
}

/* A tone's first frame as the rate-33 path plays it: the `outgoing` speech
 * fading out over the first 80 samples through the filter, the `tone`
 * (unlimited) fading in after it, the sum limited, into `want`. */
static void
r33_tone_onset(float want[160], const float* tone, const float* outgoing, const mbe_parms* enh_before) {
    float fading[160], rising[160];
    for (int n = 0; n < 160; ++n) {
        const float gain = fade_in_gain(n);
        fading[n] = (n < 80) ? (1.0f - gain) * outgoing[n] : 0.0f;
        rising[n] = (n < 80) ? gain * tone[n] : tone[n];
    }
    r33_output(want, fading, rising, enh_before);
}

/*
 * A tone as the decoder's oscillators play it, before any limit, computed
 * here in double: each component's 32-bit phase accumulator, starting from
 * the phases `phases` holds (swn, tonePhase), moves by m 2^13 a sample for a
 * component of m 2^-19 cycle per sample (the frequency DVSI's decoders play,
 * mbe_tone_played_steps(), which test_tone_played_steps() checks against
 * values of its own), and plays the sine of its phase a quarter turn back at the level
 * law's amplitude sqrt(2) * 32768 * 10^(dB / 20) / 7, dB = -2.523 +
 * (3.17 + 87.13) / 127 * (AD - 127) (docs/dvsi-parity.md). A build without
 * tones renders none. `envelope` receives the
 * sum of the components' amplitudes.
 */
static void
tone_oscillator(double out[160], const mbe_parms* phases, int id, int ad, double* envelope) {
    unsigned m1 = 0u, m2 = 0u;
    uint32_t p1, p2 = phases->tonePhase;
    memcpy(&p1, &phases->swn, sizeof(p1));
    memset(out, 0, 160 * sizeof(double));
    *envelope = 0.0;
    if (!tones_sound() || !mbe_tone_played_steps(id, &m1, &m2)) {
        return;
    }
    const double db = -2.523 + (((3.17 + 87.13) / 127.0) * (double)(ad - 127));
    const double amplitude = sqrt(2.0) * 32768.0 * pow(10.0, db / 20.0) / 7.0;
    const int dual = m1 != m2;
    const uint32_t s1 = (uint32_t)(m1 << 13);
    const uint32_t s2 = dual ? (uint32_t)(m2 << 13) : 0u;
    *envelope = dual ? 2.0 * amplitude : amplitude;
    for (int n = 0; n < 160; ++n) {
        p1 += s1;
        out[n] = amplitude * sin(((double)p1 * (2.0 * M_PI / 4294967296.0)) - (M_PI / 2.0));
        if (dual) {
            p2 += s2;
            out[n] += amplitude * sin(((double)p2 * (2.0 * M_PI / 4294967296.0)) - (M_PI / 2.0));
        }
    }
}

/** A held tone's tail as a mute or the frame after the tone adds it: the tone
 * going on from the phases `phases` holds, unlimited (the library's unlimited
 * rendering, which test_unlimited_tone_rendering() checks against
 * tone_oscillator()), times (1 - n / 80) for n < 80. */
static void
tail_reference(float tail[160], const char tone[49], const mbe_parms* phases) {
    mbe_parms state = *phases;
    mbe_renderToneAmbe2450f(tail, &state, tone_id_of(tone), tone_ad_of(tone), MBE_OUTPUT_UNLIMITED);
    for (int n = 0; n < 160; ++n) {
        tail[n] = (n < 80) ? (1.0f - ((float)n / 80.0f)) * tail[n] : 0.0f;
    }
}

/** The model fields of a parameter set (pitch, bands, voicing, amplitudes): bit
 * for bit in an IEEE build, within float_matches() under fast-math. */
static int
model_equal(const mbe_parms* a, const mbe_parms* b) {
    if (a->L != b->L || !float_matches(a->w0, b->w0, 0.0)) {
        return 0;
    }
    const double scale = peak_of(&b->Ml[1], b->L);
    for (int l = 1; l <= a->L; ++l) {
        if (a->Vl[l] != b->Vl[l] || !float_matches(a->Ml[l], b->Ml[l], scale)) {
            return 0;
        }
    }
    return 1;
}

static int
overlap_cleared(const mbe_parms* mp) {
    for (int i = 0; i < 256; ++i) {
        if (!float_bits_equal(mp->previousUw[i], 0.0f)) {
            return 0;
        }
    }
    return 1;
}

/**
 * The state a muted frame leaves: the kept model (`model`), its unvoiced
 * overlap cleared, the next frame to start from silence, the noise generator
 * one frame on, nothing in cur_mp's word.
 */
static void
assert_muted_state(const struct stream* s, const mbe_parms* model, float generator_before) {
    assert(has_flag(s, MBE_PROCESS_FLAG_MUTE));
    assert(model_equal(&s->prev_enh, model));
    assert(overlap_cleared(&s->prev_enh));
    assert(s->prev_enh.Vl[0] == W_AFRESH);
    assert(s->cur.Vl[0] == 0);
    assert(float_bits_equal(s->prev_enh.noiseSeed, generator_after(generator_before, 1)));
    assert(float_bits_equal(s->cur.noiseSeed, s->prev_enh.noiseSeed));
}

/*
 * 4.1, 5.6, 5.7: erasures are frame repeats of the last synthesized frame;
 * the 4th consecutive invalid frame mutes instead of repeating. The prediction
 * history is never touched, so the next voice frame decodes as if the
 * erasures were absent. As DVSI's decoder plays it, the 4th plays the last
 * frame fading out over its first 80 samples under the mute noise and keeps
 * that model; the 5th is the noise alone.
 */
static void
test_erasure_run_repeats_then_mutes(void) {
    struct stream s;
    char erasure[49];
    float noise[160];
    pack_b(erasure, k_erasure);
    mute_noise_reference(noise);

    stream_init(&s);
    stream_frame_b(&s, k_voice_loud, 0, 0);
    const mbe_parms history = s.prev;

    for (int i = 1; i <= 5; ++i) {
        const mbe_parms enh_before = s.prev_enh;
        float fade[160];
        mbe_parms faded;
        fade_reference(fade, &enh_before, &faded);
        stream_frame(&s, erasure, 0, 0);
        const int muted = (i >= 4);
        assert(has_flag(&s, MBE_PROCESS_FLAG_ERASURE));
        assert(has_flag(&s, MBE_PROCESS_FLAG_REPEAT));
        assert(has_flag(&s, MBE_PROCESS_FLAG_MUTE) == muted);
        assert(s.cur.repeatCount == (muted ? MBE_MAX_FRAME_REPEATS : i));
        assert(s.prev.repeatCount == s.cur.repeatCount);
        assert(history_equal(&s.prev, &history));
        assert(s.cur.Vl[0] == 0);
        if (i == 4) {
            float want[160];
            r33_output_sum(want, fade, noise, &enh_before);
            assert(peak_abs(fade) > 5.0f);
            assert(close_to(s.out, want, 0, 160));
            /* The repeated model is kept, with the pulses and phases the fade left. */
            assert_muted_state(&s, &enh_before, enh_before.noiseSeed);
            assert(pulse_state_matches(s.prev_enh.noiseOverlap, faded.noiseOverlap));
            assert(matches_reference(s.prev_enh.PSIl + 1, faded.PSIl + 1, 56));
            assert(matches_reference(s.prev_enh.PHIl + 1, faded.PHIl + 1, 56));
        } else if (i == 5) {
            /* A mute right after a mute is the noise alone (through the
             * filter, which rings out what the fade left). */
            float want[160];
            r33_output(want, noise, NULL, &enh_before);
            assert(matches_reference(s.out, want, 160));
            assert_muted_state(&s, &enh_before, enh_before.noiseSeed);
            assert(overlap_bits_equal_but_filter(s.prev_enh.noiseOverlap, enh_before.noiseOverlap));
        } else {
            /* A repeat replays the loud voice model, not comfort noise. */
            assert(peak_abs(s.out) > 5.0f);
            assert(s.cur.L == enh_before.L);
            assert(float_bits_equal(s.cur.w0, enh_before.w0));
            assert(s.prev_enh.Vl[0] == 0);
        }
    }

    stream_frame_b(&s, k_voice_next, 0, 0);
    assert(s.result.flags == MBE_PROCESS_FLAG_C0_VALID);
    assert(s.cur.repeatCount == 0);

    struct stream ref;
    stream_init(&ref);
    stream_frame_b(&ref, k_voice_loud, 0, 0);
    stream_frame_b(&ref, k_voice_next, 0, 0);
    assert(history_equal(&s.prev, &ref.prev));
}

/*
 * 5.6: a repeat must advance this frame's error-rate recursion. The old path
 * copied the stale previous parameter set over it, freezing errorRate.
 */
static void
test_repeat_advances_error_rate(void) {
    struct stream s;
    stream_init(&s);
    stream_frame_b(&s, k_voice_loud, 0, 0);
    const float before = s.prev.errorRate;

    stream_frame_b(&s, k_voice_next, 4, 3);
    assert(has_flag(&s, MBE_PROCESS_FLAG_REPEAT));
    assert(!has_flag(&s, MBE_PROCESS_FLAG_ERASURE));
    const float expected = (0.95f * before) + (0.001064f * 7.0f);
    assert(fabsf(s.prev.errorRate - expected) < 1e-7f);
    assert(float_bits_equal(s.cur.errorRate, s.prev.errorRate));
    assert(s.cur.errorCountTotal == 7);
    (void)expected;
}

/**
 * A valid frame `d` as the decoder synthesizes it from the state `before`:
 * decoded against the history, enhanced, smoothed with the frame's error
 * accounting (read from `after`, the stream once it took the frame) and
 * rendered as `start` says over the last synthesized frame, its output
 * limited or not as `output` says. `model` receives the state the synthesis
 * leaves.
 */
static void
frame_reference_out(float out[160], mbe_parms* model, const struct stream* before, const char d[49],
                    const struct stream* after, enum mbe_synthesis_start start, enum mbe_output_limit output) {
    mbe_parms prev = before->prev;
    mbe_parms enh = before->prev_enh;
    *model = before->cur;
    model->mutingThreshold = MBE_MUTING_THRESHOLD_AMBE;
    model->errorRate = after->cur.errorRate;
    model->errorCountTotal = after->cur.errorCountTotal;
    model->errorCount4 = 0;
    model->repeatCount = 0;
    model->Vl[0] = 0;
    const int kind = mbe_decodeAmbe2450Parms(d, model, &prev);
    assert(kind == MBE_AMBE2450_FRAME_VOICE);
    (void)kind;
    const float rm0 = mbe_spectralAmpEnhanceWithRm0(model, MBE_HIGH_BAND_GAIN_AMBE2450);
    enh.Vl[0] = 0;
    mbe_synthesizeSpeechWithPreEnhRm0Startf(out, model, &enh, rm0, MBE_MUTE_NOISE_SPEC,
                                            MBE_VOICED_SYNTHESIS_DVSI_AMBE2450, MBE_AMPLITUDE_LIMIT_NONE, start,
                                            output);
}

/** frame_reference_out() as the processor plays a frame that mixes nothing:
 * rendered unlimited, then through the filter over time from the stream's
 * state and limited (r33_output()). */
static void
frame_reference(float out[160], mbe_parms* model, const struct stream* before, const char d[49],
                const struct stream* after, enum mbe_synthesis_start start) {
    float speech[160];
    frame_reference_out(speech, model, before, d, after, start, MBE_OUTPUT_UNLIMITED);
    r33_output(out, speech, NULL, &before->prev_enh);
}

/* How the decoder starts the next frame it synthesizes from this state. */
static enum mbe_synthesis_start
start_of(const struct stream* s) {
    return ((s->prev_enh.Vl[0] & W_AFRESH) != 0) ? MBE_SYNTHESIS_FROM_SILENCE : MBE_SYNTHESIS_CONTINUES;
}

/** A valid frame's own model as an unheard synthesis of it leaves it. */
static void
own_model_reference(mbe_parms* model, const struct stream* before, const char d[49], const struct stream* after) {
    float scratch[160];
    frame_reference(scratch, model, before, d, after, start_of(before));
}

/** The kept model repeated from the state `before`, starting as `start` says,
 * its output limited or not as `output` says. */
static void
repeat_reference_out(float out[160], const struct stream* before, enum mbe_synthesis_start start,
                     enum mbe_output_limit output) {
    mbe_parms repeated = before->prev_enh;
    mbe_parms last = before->prev_enh;
    repeated.Vl[0] = 0;
    last.Vl[0] = 0;
    repeated.repeatCount = 0;
    mbe_synthesizeRepeatedSpeechStartf(out, &repeated, &last, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450, start, output);
}

/* repeat_reference_out() as the processor plays it (r33_output()). */
static void
repeat_reference(float out[160], const struct stream* before, enum mbe_synthesis_start start) {
    float speech[160];
    repeat_reference_out(speech, before, start, MBE_OUTPUT_UNLIMITED);
    r33_output(out, speech, NULL, &before->prev_enh);
}

/*
 * 5.7: mute when the error rate exceeds 0.096. With 7 errors per frame the
 * recursion crosses the threshold on frame 21. A muted valid voice frame
 * still commits its prediction history (the encoder updated its predictor),
 * and, as DVSI's decoder goes on, becomes the kept model, as an unheard
 * synthesis of it leaves it; the frame plays the last one fading out under
 * the mute noise.
 */
static void
test_error_rate_mute_boundary(void) {
    struct stream s;
    char voice[49];
    float noise[160];
    pack_b(voice, k_voice_loud);
    mute_noise_reference(noise);
    stream_init(&s);

    for (int n = 1; n <= 21; ++n) {
        mbe_parms dec_cur = s.cur;
        mbe_parms dec_prev = s.prev;
        const struct stream before = s;
        const int kind = mbe_decodeAmbe2450Parms(voice, &dec_cur, &dec_prev);
        assert(kind == 0);
        (void)kind;

        stream_frame(&s, voice, 1, 6);
        assert(!has_flag(&s, MBE_PROCESS_FLAG_REPEAT));
        assert(has_flag(&s, MBE_PROCESS_FLAG_MUTE) == (n == 21));
        assert(history_equal(&s.prev, &dec_cur));
        if (n == 21) {
            float fade[160], want[160];
            mbe_parms faded, own;
            fade_reference(fade, &before.prev_enh, &faded);
            r33_output_sum(want, fade, noise, &before.prev_enh);
            assert(close_to(s.out, want, 0, 160));
            own_model_reference(&own, &before, voice, &s);
            assert_muted_state(&s, &own, before.prev_enh.noiseSeed);
            assert(s.cur.repeatCount == 0);
            assert(float_matches(s.prev_enh.localEnergy, own.localEnergy, 0.0));
            assert(pulse_state_matches(s.prev_enh.noiseOverlap, own.noiseOverlap));
        }
    }
}

/*
 * 7.3: valid tones leave the prediction history untouched (4.3). Not in the
 * spec: the last synthesized frame is kept, save its unvoiced overlap, and the
 * frame after the tone starts from silence, as after a mute.
 */
static void
test_valid_tone_keeps_state(void) {
    struct stream s;
    char tone[49];
    stream_init(&s);
    stream_frame_b(&s, k_voice_loud, 0, 0);
    const mbe_parms history = s.prev;
    const mbe_parms enh_before = s.prev_enh;

    /* The library's renderers are the references in ordinary and NOTONES
     * builds alike: the limited one for the tone alone, the unlimited one
     * (test_unlimited_tone_rendering()) for the tone in the crossfade. */
    pack_tone(tone, 7);
    assert(mbe_classifyAmbe2450Frame(tone) == MBE_AMBE2450_FRAME_TONE);
    mbe_parms tone_state = s.cur;
    mbe_parms unlimited_state = s.cur;
    float expected[160], unlimited[160], speech[160], want[160];
    /* After a voice frame the tone starts afresh, from the phases
     * mbe_startToneAmbe2450() gives it (test_tone_start_phase()). */
    mbe_startToneAmbe2450(&tone_state, 7);
    mbe_startToneAmbe2450(&unlimited_state, 7);
    r33_tone(expected, tone, &tone_state);
    mbe_renderToneAmbe2450f(unlimited, &unlimited_state, 7, 127, MBE_OUTPUT_UNLIMITED);
    /* What a lost frame would repeat: the last frame, which fades out under
     * the tone's first 80 samples while the tone fades in; the crossfade is
     * limited once. */
    repeat_reference_out(speech, &s, MBE_SYNTHESIS_CONTINUES, MBE_OUTPUT_UNLIMITED);
    assert(peak_abs(speech) > 0.0f);
    r33_tone_onset(want, unlimited, speech, &enh_before);
    (void)expected;
    stream_frame(&s, tone, 0, 0);
    assert(has_flag(&s, MBE_PROCESS_FLAG_TONE));
    assert(!has_flag(&s, MBE_PROCESS_FLAG_REPEAT));
    assert(close_mix(s.out, want, unlimited, speech, 0, 160));
    assert(history_equal(&s.prev, &history));
    assert(kept_through_tone(&s.prev_enh, &enh_before, tone_word(7)));
    assert(s.cur.Vl[0] == 0);

    /* The tone goes on at once: its second frame is the tone alone, over
     * which the filter rings out the speech before it. */
    mbe_parms enh_tone = s.prev_enh;
    r33_tone_after(expected, tone, &tone_state, &enh_tone);
    stream_frame(&s, tone, 0, 0);
    assert(matches_reference(s.out, expected, 160));

    /* The zero-amplitude ID 255 is a lost frame: the tone repeats, at once. */
    enh_tone = s.prev_enh;
    r33_tone_after(expected, tone, &tone_state, &enh_tone);
    pack_tone(tone, 255);
    stream_frame(&s, tone, 0, 0);
    assert(has_flag(&s, MBE_PROCESS_FLAG_TONE));
    assert(has_flag(&s, MBE_PROCESS_FLAG_ERASURE) && has_flag(&s, MBE_PROCESS_FLAG_REPEAT));
    assert(s.cur.repeatCount == 1);
    assert(matches_reference(s.out, expected, 160));
    assert(s.prev_enh.Vl[0] == tone_word(7));
}

/* 7.3: an invalid tone index is an erasure; at the 4th invalid frame it mutes without a reset. */
static void
test_invalid_tone_is_erasure(void) {
    struct stream s;
    char tone[49];
    stream_init(&s);
    stream_frame_b(&s, k_voice_loud, 0, 0);
    const mbe_parms history = s.prev;

    pack_tone(tone, 4);
    mbe_parms dec_cur = s.cur;
    mbe_parms dec_prev = s.prev;
    assert(mbe_classifyAmbe2450Frame(tone) == MBE_AMBE2450_FRAME_ERASURE);
    const int kind = mbe_decodeAmbe2450Parms(tone, &dec_cur, &dec_prev);
    assert(kind == MBE_AMBE2450_FRAME_ERASURE);
    (void)kind;
    stream_frame(&s, tone, 0, 0);
    assert(has_flag(&s, MBE_PROCESS_FLAG_TONE));
    assert(has_flag(&s, MBE_PROCESS_FLAG_ERASURE));
    assert(has_flag(&s, MBE_PROCESS_FLAG_REPEAT));
    assert(!has_flag(&s, MBE_PROCESS_FLAG_MUTE));
    assert(s.cur.repeatCount == 1);

    s.prev.repeatCount = MBE_MAX_FRAME_REPEATS - 1;
    const mbe_parms enh_before = s.prev_enh;
    float fade[160], noise[160], want[160];
    mbe_parms faded;
    fade_reference(fade, &enh_before, &faded);
    mute_noise_reference(noise);
    stream_frame(&s, tone, 0, 0);
    assert(has_flag(&s, MBE_PROCESS_FLAG_MUTE));
    assert(s.cur.repeatCount == MBE_MAX_FRAME_REPEATS);
    /* The repeat it would have played fades out under the mute noise. */
    r33_output_sum(want, fade, noise, &enh_before);
    assert(close_to(s.out, want, 0, 160));
    assert_muted_state(&s, &enh_before, enh_before.noiseSeed);
    assert(history_equal(&s.prev, &history));
}

/*
 * 7: the u0 tone identifier makes a tone frame whatever b0 would read as. A
 * single tone with ID(6..4) = 5 reads as silence b0 125 (Tables 4 and 10), so
 * a tone frame failing the redundancy check is an erasure (7.3), not decoded
 * as silence.
 */
static void
test_unverified_tone_is_erasure(void) {
    struct stream s;
    char tone[49];
    mbe_parms cur;
    mbe_parms prev;
    mbe_parms enh;

    pack_tone(tone, 80);
    assert(mbe_classifyAmbe2450Frame(tone) == MBE_AMBE2450_FRAME_TONE);
    tone[20] ^= 1; /* u1's copy of ID(7..4) disagrees */
    tone[48] = 1;  /* and the last four bits of u3 are not 0 */
    assert(mbe_classifyAmbe2450Frame(tone) == MBE_AMBE2450_FRAME_ERASURE);
    mbe_initMbeParms(&cur, &prev, &enh);
    const int kind = mbe_decodeAmbe2450Parms(tone, &cur, &prev);
    assert(kind == MBE_AMBE2450_FRAME_ERASURE);
    (void)kind;

    stream_init(&s);
    stream_frame_b(&s, k_voice_loud, 0, 0);
    const mbe_parms history = s.prev;
    stream_frame(&s, tone, 0, 0);
    assert(s.result.flags
           == (MBE_PROCESS_FLAG_C0_VALID | MBE_PROCESS_FLAG_TONE | MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_REPEAT));
    assert(history_equal(&s.prev, &history));
}

/* The frame classifier and the staged decode report the same frame types. */
static void
test_classify_matches_decode(void) {
    char d[49];
    mbe_parms cur;
    mbe_parms prev;
    mbe_parms enh;

    pack_b(d, k_voice_next);
    assert(mbe_classifyAmbe2450Frame(d) == MBE_AMBE2450_FRAME_VOICE);
    unpack_bytes(d, k_dvsi_silence_bytes);
    assert(mbe_classifyAmbe2450Frame(d) == MBE_AMBE2450_FRAME_SILENCE);
    pack_b(d, k_erasure);
    assert(mbe_classifyAmbe2450Frame(d) == MBE_AMBE2450_FRAME_ERASURE);
    mbe_initMbeParms(&cur, &prev, &enh);
    const int kind = mbe_decodeAmbe2450Parms(d, &cur, &prev);
    assert(kind == MBE_AMBE2450_FRAME_ERASURE);
    (void)kind;
    pack_tone(d, 255);
    assert(mbe_classifyAmbe2450Frame(d) == MBE_AMBE2450_FRAME_ERASURE);
    const int kind2 = mbe_decodeAmbe2450Parms(d, &cur, &prev);
    assert(kind2 == MBE_AMBE2450_FRAME_ERASURE);
    (void)kind2;
    pack_tone(d, 7);
    assert(mbe_classifyAmbe2450Frame(d) == MBE_AMBE2450_FRAME_TONE);
    const int kind3 = mbe_decodeAmbe2450Parms(d, &cur, &prev);
    assert(kind3 == MBE_AMBE2450_FRAME_TONE);
    (void)kind3;

    d[0] = 2;
    assert(mbe_classifyAmbe2450Frame(d) == MBE_STATUS_INVALID_BITS);
    assert(mbe_classifyAmbe2450Frame(NULL) == MBE_STATUS_INVALID_ARGUMENT);
}

/* 5.6 criteria apply before tone classification; 5.7 muting applies to tones too. */
static void
test_tone_repeat_and_mute_order(void) {
    struct stream s;
    char tone[49];
    pack_tone(tone, 7);

    stream_init(&s);
    stream_frame_b(&s, k_voice_loud, 0, 0);
    stream_frame(&s, tone, 4, 0);
    assert(has_flag(&s, MBE_PROCESS_FLAG_REPEAT));
    assert(!has_flag(&s, MBE_PROCESS_FLAG_TONE));

    /* A tone muted by the error rate: the voice before it fades out under the
     * noise, the tone does not sound (its phases stand), the voice model is
     * kept and the noise generator runs. */
    stream_init(&s);
    stream_frame_b(&s, k_voice_loud, 0, 0);
    s.prev.errorRate = 0.2f;
    const struct stream before = s;
    float fade[160], noise[160], want[160];
    mbe_parms faded;
    fade_reference(fade, &before.prev_enh, &faded);
    mute_noise_reference(noise);
    stream_frame(&s, tone, 0, 0);
    assert(has_flag(&s, MBE_PROCESS_FLAG_TONE));
    assert(has_flag(&s, MBE_PROCESS_FLAG_MUTE));
    r33_output_sum(want, fade, noise, &before.prev_enh);
    assert(close_to(s.out, want, 0, 160));
    assert_muted_state(&s, &before.prev_enh, before.prev_enh.noiseSeed);
    assert(s.cur.repeatCount == 0);
    assert(s.cur.swn == before.cur.swn && s.cur.tonePhase == before.cur.tonePhase);
}

/* The consecutive-invalid count is caller-owned; clamp it instead of overflowing. */
static void
test_repeat_count_is_clamped(void) {
    struct stream s;
    char erasure[49];
    pack_b(erasure, k_erasure);

    stream_init(&s);
    stream_frame_b(&s, k_voice_loud, 0, 0);
    s.prev.repeatCount = INT_MAX;
    stream_frame(&s, erasure, 0, 0);
    assert(s.cur.repeatCount == MBE_MAX_FRAME_REPEATS);
    assert(has_flag(&s, MBE_PROCESS_FLAG_MUTE));

    stream_init(&s);
    stream_frame_b(&s, k_voice_loud, 0, 0);
    s.prev.repeatCount = -5;
    stream_frame(&s, erasure, 0, 0);
    assert(s.cur.repeatCount == 1);
    assert(!has_flag(&s, MBE_PROCESS_FLAG_MUTE));
}

/* Erasure handling does not depend on a result context. */
static void
test_null_result(void) {
    struct stream s;
    char d[49];
    stream_init(&s);
    pack_b(d, k_voice_loud);
    const int rc = mbe_processAmbe2450Dataf(s.out, NULL, d, &s.cur, &s.prev, &s.prev_enh);
    assert(rc >= 0);
    (void)rc;
    pack_b(d, k_erasure);
    const int rc2 = mbe_processAmbe2450Dataf(s.out, NULL, d, &s.cur, &s.prev, &s.prev_enh);
    assert(rc2 >= 0);
    (void)rc2;
    assert(s.cur.repeatCount == 1);
}

/* The three parameter sets must be distinct; aliasing is rejected before any state changes. */
static void
test_aliased_parms_rejected(void) {
    struct stream s;
    char d[49];
    stream_init(&s);
    pack_b(d, k_voice_loud);
    stream_frame(&s, d, 0, 0);
    const struct stream before = s;
    mbe_parms* const aliases[3][3] = {
        {&s.cur, &s.cur, &s.prev_enh},
        {&s.cur, &s.prev, &s.cur},
        {&s.cur, &s.prev, &s.prev},
    };
    for (int i = 0; i < 3; ++i) {
        const int rc = mbe_processAmbe2450Dataf(s.out, NULL, d, aliases[i][0], aliases[i][1], aliases[i][2]);
        assert(rc == MBE_STATUS_INVALID_ARGUMENT);
        (void)rc;
    }
    assert(parms_equal(&s.cur, &before.cur));
    assert(parms_equal(&s.prev, &before.prev));
    assert(parms_equal(&s.prev_enh, &before.prev_enh));
}

/*
 * A silence frame's decoded amplitudes: every band unvoiced, Ml the voice law's
 * unvoiced amplitude 0.2046 / sqrt(w0) * 2^log2Ml a further 0.2046 down
 * (DVSI's decoder; TIA-102.BABA-1 4.1 gives no extra factor).
 */
static int
silence_amplitudes_ok(const mbe_parms* cur) {
    const float unvc = 0.2046f / sqrtf(cur->w0);
    for (int l = 1; l <= cur->L; ++l) {
        const double expected = 0.2046 * (double)unvc * exp2((double)cur->log2Ml[l]);
        if (cur->Vl[l] != 0 || !(fabs((double)cur->Ml[l] - expected) <= 1e-5 * expected)) {
            return 0;
        }
    }
    return 1;
}

/* The standard DVSI silence vector: w0 = 2*pi/32 (4.1 eq 1), and, as DVSI's
 * decoder plays it, 15 unvoiced bands 13.8 dB below the voice law. */
static void
test_dvsi_silence_vector(void) {
    char d[49];
    char packed[49];
    mbe_parms cur;
    mbe_parms prev;
    mbe_parms enh;

    unpack_bytes(d, k_dvsi_silence_bytes);
    pack_b(packed, k_dvsi_silence);
    assert(memcmp(d, packed, sizeof(d)) == 0);

    mbe_initMbeParms(&cur, &prev, &enh);
    assert(mbe_classifyAmbe2450Frame(d) == MBE_AMBE2450_FRAME_SILENCE);
    /* As in 2.1, the staged decode reports any decoded model as voice. */
    const int kind = mbe_decodeAmbe2450Parms(d, &cur, &prev);
    assert(kind == MBE_AMBE2450_FRAME_VOICE);
    (void)kind;
    assert(cur.L == 15);
    assert(fabsf(cur.w0 - (float)(2.0 * M_PI / 32.0)) < 1e-6f);
    assert(silence_amplitudes_ok(&cur));
    assert(float_bits_equal(cur.PHIl[0], k_mark_previous_held));
}

/*
 * 4.3, eq 26, eqs 43-44: silence frames are decoded against the last voice
 * frame's history and never replace it. A voice frame after a silence run
 * decodes exactly as if the silence frames were absent.
 */
static void
test_silence_freezes_history(void) {
    struct stream s;
    char silence[49];
    unpack_bytes(silence, k_dvsi_silence_bytes);

    stream_init(&s);
    stream_frame_b(&s, k_voice_loud, 0, 0);
    const mbe_parms history = s.prev;
    const float silence_gamma = k_dg_b2_1 + (0.5f * history.gamma);

    for (int i = 0; i < 3; ++i) {
        stream_frame(&s, silence, 0, 0);
        assert(s.result.flags == (MBE_PROCESS_FLAG_C0_VALID | MBE_PROCESS_FLAG_SILENCE));
        assert(fabsf(s.cur.gamma - silence_gamma) < 1e-5f);
        assert(history_equal(&s.prev, &history));
        assert(s.prev_enh.L == 15);
        assert(peak_abs(s.out) > 0.0f);
    }
    stream_frame_b(&s, k_voice_next, 0, 0);
    assert(s.result.flags == MBE_PROCESS_FLAG_C0_VALID);

    struct stream ref;
    stream_init(&ref);
    stream_frame_b(&ref, k_voice_loud, 0, 0);
    stream_frame_b(&ref, k_voice_next, 0, 0);
    assert(history_equal(&s.prev, &ref.prev));
    (void)silence_gamma;
}

/* Silence frames b0 124 and 125, from the initial state and after a voice
 * frame: L 15 at w0 = 2*pi/32, unvoiced, 13.8 dB below the voice law, marked;
 * the staged decode reports them as voice and leaves the history as it was. */
static void
test_silence_model_both_codes(void) {
    char d[49];
    unpack_bytes(d, k_dvsi_silence_bytes);
    for (int b0 = 124; b0 <= 125; ++b0) {
        for (int after_voice = 0; after_voice <= 1; ++after_voice) {
            mbe_parms cur, prev, enh;
            mbe_initMbeParms(&cur, &prev, &enh);
            if (after_voice) {
                char voice[49];
                pack_b(voice, k_voice_loud);
                const int voice_kind = mbe_decodeAmbe2450Parms(voice, &cur, &prev);
                assert(voice_kind == MBE_AMBE2450_FRAME_VOICE);
                (void)voice_kind;
                prev = cur;
            }
            const mbe_parms history = prev;
            put_bits(d, 0, b0 >> 3, 4);
            put_bits(d, 37, b0, 3);
            assert(mbe_classifyAmbe2450Frame(d) == MBE_AMBE2450_FRAME_SILENCE);
            const int kind = mbe_decodeAmbe2450Parms(d, &cur, &prev);
            assert(kind == MBE_AMBE2450_FRAME_VOICE);
            (void)kind;
            assert(cur.L == 15);
            assert(float_bits_equal(cur.w0, (float)(2.0 * M_PI / 32.0)));
            assert(silence_amplitudes_ok(&cur));
            assert(float_bits_equal(cur.PHIl[0], k_mark_previous_held));
            assert(history_equal(&prev, &history));
        }
    }
}

/** Quantizer value b<q> of a 49-bit parameter vector, as pack_b() places it. */
static int
read_field(const char d[49], int q) {
    int value = 0;
    for (int i = 0; i < k_fields[q].count; ++i) {
        value = (value << 1) | (d[k_fields[q].bits[i]] & 1);
    }
    return value;
}

/* The six process functions (data, hard frame, soft frame; float and 16-bit). */
enum r33_path { R33_DATAF, R33_DATA, R33_FRAMEF, R33_FRAME, R33_SOFTF, R33_SOFT, R33_PATHS };

/*
 * One frame of `bits` through a path (the frame paths encode it first, with no
 * bit error); the output as float (16-bit samples converted). Returns the
 * result's flags. The thread's comfort-noise generator is seeded once per
 * stream (run_path()), so that a mute that draws more or fewer values than
 * another shows in the mutes after it.
 */
static unsigned
path_frame(enum r33_path p, const char bits[49], mbe_parms s[3], float out[160]) {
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
        case R33_DATAF: rc = mbe_processAmbe2450Dataf(out, &r, bits, &s[0], &s[1], &s[2]); break;
        case R33_DATA: rc = mbe_processAmbe2450Data(pcm, &r, bits, &s[0], &s[1], &s[2]); break;
        case R33_FRAMEF:
            rc = mbe_processAmbe3600x2450Framef(out, &r, (const char (*)[24])fr, ad, &s[0], &s[1], &s[2]);
            break;
        case R33_FRAME:
            rc = mbe_processAmbe3600x2450Frame(pcm, &r, (const char (*)[24])fr, ad, &s[0], &s[1], &s[2]);
            break;
        case R33_SOFTF:
            rc = mbe_processAmbe3600x2450SoftFramef(out, &r, (const mbe_soft_bit(*)[24])soft, ad, &s[0], &s[1], &s[2]);
            break;
        case R33_SOFT:
            rc = mbe_processAmbe3600x2450SoftFrame(pcm, &r, (const mbe_soft_bit(*)[24])soft, ad, &s[0], &s[1], &s[2]);
            break;
        default: break;
    }
    assert(rc >= 0);
    (void)rc;
    if (p == R33_DATA || p == R33_FRAME || p == R33_SOFT) {
        for (int i = 0; i < 160; ++i) {
            out[i] = (float)pcm[i];
        }
    }
    return r.flags;
}

/* A stream through one path: constructed speech, then `n` frames of `bits`,
 * then a voice frame. Per frame its flags, output and three states. */
#define K_ROW_FRAMES 7

struct path_run {
    unsigned flags[K_ROW_FRAMES];
    float out[K_ROW_FRAMES][160];
    mbe_parms s[K_ROW_FRAMES][3];
};

static void
run_path(enum r33_path p, const char bits[49], int n, struct path_run* run) {
    static const int* const lead[4] = {k_voice_next, k_voice_loud, k_voice_reach, k_voice_next};
    mbe_parms s[3];
    float out[160];
    char d[49];
    mbe_setThreadRngSeed(K_NOISE_SEED);
    mbe_initMbeParms(&s[0], &s[1], &s[2]);
    for (int i = 0; i < 4; ++i) {
        pack_b(d, lead[i]);
        (void)path_frame(p, d, s, out);
    }
    const int last = (n < K_ROW_FRAMES - 1) ? n : K_ROW_FRAMES - 1;
    assert(last == n);
    for (int f = 0; f <= last; ++f) {
        if (f < last) {
            memcpy(d, bits, sizeof(d));
        } else {
            pack_b(d, k_voice_next);
        }
        run->flags[f] = path_frame(p, d, s, run->out[f]);
        memcpy(run->s[f], s, sizeof(s));
    }
}

/* Two runs of `frames` frames play alike: flags, samples and states, exactly. */
static int
runs_alike(const struct path_run* a, const struct path_run* b, int frames) {
    for (int f = 0; f < frames; ++f) {
        if (a->flags[f] != b->flags[f]) {
            return 0;
        }
        for (int n = 0; n < 160; ++n) {
            if (!float_bits_equal(a->out[f][n], b->out[f][n])) {
                return 0;
            }
        }
        for (int i = 0; i < 3; ++i) {
            if (!parms_equal(&a->s[f][i], &b->s[f][i])) {
                return 0;
            }
        }
    }
    return 1;
}

/* Whether two frames' samples differ anywhere, by bits. */
static int
samples_differ(const float* a, const float* b) {
    for (int n = 0; n < 160; ++n) {
        if (!float_bits_equal(a[n], b[n])) {
            return 1;
        }
    }
    return 0;
}

/* A 16-bit sample against the reference's: equal, or, where `tolerant`
 * (fast-math), one unit apart (the float reference a few ulps off can round
 * to the next integer). */
static int
pcm_agrees(float out, short want, int tolerant) {
    return float_bits_equal(out, (float)want) || (tolerant && fabs((double)out - (double)want) <= 1.0);
}

/* A path's output of a tone frame that goes on (no crossfade) against the
 * library's tone renderer from the phases the test gives: float paths as
 * matches_reference() compares, 16-bit paths through the rounding the 16-bit
 * entry points apply. */
static int
tone_frame_matches(enum r33_path p, const float* out, const float want[160], int tolerant) {
    if (p == R33_DATAF || p == R33_FRAMEF || p == R33_SOFTF) {
        return matches_reference(out, want, 160);
    }
    short pcm[160];
    mbe_floattoshort_nearest(want, pcm);
    for (int n = 0; n < 160; ++n) {
        if (!pcm_agrees(out[n], pcm[n], tolerant)) {
            return 0;
        }
    }
    return 1;
}

/*
 * Rate 33's b0 124 and 125 by V/UV row b1, every one of the 64 pairs
 * (docs/dvsi-parity.md, "Rate 33 silence frames"). TIA-102.BABA-1 Table 4
 * types the frame by b0 alone and 4.2 sends b1 = 0 with a silence frame;
 * DVSI's decoder plays b0 124 as silence only with b1 16 to 23 and as a lost
 * frame otherwise, and the library takes b0 125 to play as 124 does:
 *  - b1 0..15: an erasure. The classifier and the parameter decode say so and
 *    the decode writes neither state; the staged hard and soft frame decodes
 *    still return the parameter bits (written over a sentinel) and no error,
 *    with their result flags (C0 valid; soft input on the soft one); each
 *    stream seeds the comfort-noise generator once; on each of the six process
 *    paths five such frames and a voice frame play exactly as five lost frames
 *    (b0 121) and the voice frame do: three repeats, the repeat limit's fade,
 *    a mute, and the history the voice frame reads, flags and states included.
 *  - b1 16..23: a silence frame, the silence model (15 bands at 2 pi / 32,
 *    unvoiced, marked), the history untouched; each path plays two of them and
 *    a voice frame exactly as with b1 16, flagged silence, its first frame's
 *    samples other than a lost frame's.
 *  - b1 24..31: the first six bits of u0 are the tone identifier (7), read
 *    before b0: a tone frame whose b0 and b1 read as the pair (IDs 64, 65, 80
 *    and 81, AD's top two bits setting b1) plays the tone (flagged tone alone,
 *    the history untouched, the held tone's word in the last synthesized
 *    frame, its first frame's samples other than a lost frame's and its second
 *    frame the library's tone renderer from a fresh start, in ordinary and
 *    NOTONES builds alike); the same frame with its redundant fields disagreeing is a
 *    rejected tone, played exactly as lost frames are but for the tone flag.
 */
static void
test_silence_codes_by_row(void) {
    static struct path_run run, lost, ref;
    char erasure[49];
    pack_b(erasure, k_erasure);
    for (int b0 = 124; b0 <= 125; ++b0) {
        for (int b1 = 0; b1 < 32; ++b1) {
            for (int rejected = 0; rejected <= (b1 >= 24); ++rejected) {
                char d[49], row16[49];
                const int fields[9] = {b0, b1, 10, 100, 40, 9, 5, 7, 2};
                const int fields16[9] = {b0, 16, 10, 100, 40, 9, 5, 7, 2};
                const int tone_id = ((b0 - 120) << 4) | (b1 & 1);
                const int ad = (((b1 >> 2) & 1) << 6) | (((b1 >> 1) & 1) << 5) | 0x1F;
                if (b1 < 24) {
                    pack_b(d, fields);
                } else {
                    pack_tone_ad(d, tone_id, ad);
                    if (rejected) {
                        d[20] ^= 1; /* u1's copy of ID(7..4) disagrees */
                        d[48] = 1;  /* and the last four bits of u3 are not 0 */
                    }
                }
                pack_b(row16, fields16);
                assert(read_field(d, 0) == b0 && read_field(d, 1) == b1);
                const int erased = b1 < 16 || rejected;
                const int silent = b1 >= 16 && b1 < 24;
                const int kind = mbe_classifyAmbe2450Frame(d);
                assert(kind
                       == (erased ? MBE_AMBE2450_FRAME_ERASURE
                                  : (silent ? MBE_AMBE2450_FRAME_SILENCE : MBE_AMBE2450_FRAME_TONE)));
                (void)kind;

                /* The parameter decode, after a voice frame. */
                mbe_parms cur, prev, enh;
                char voice[49];
                mbe_initMbeParms(&cur, &prev, &enh);
                pack_b(voice, k_voice_loud);
                const int voice_kind = mbe_decodeAmbe2450Parms(voice, &cur, &prev);
                assert(voice_kind == MBE_AMBE2450_FRAME_VOICE);
                (void)voice_kind;
                prev = cur;
                /* A current model other than the history (another voice
                 * frame decoded from a copy of it), so that a decode that
                 * wrote one over the other shows. */
                {
                    char next[49];
                    mbe_parms scratch = prev;
                    pack_b(next, k_voice_next);
                    const int next_kind = mbe_decodeAmbe2450Parms(next, &cur, &scratch);
                    assert(next_kind == MBE_AMBE2450_FRAME_VOICE && cur.L != prev.L);
                    (void)next_kind;
                }
                const mbe_parms cur_before = cur, prev_before = prev;
                const int decoded = mbe_decodeAmbe2450Parms(d, &cur, &prev);
                assert(decoded
                       == (erased ? MBE_AMBE2450_FRAME_ERASURE
                                  : (silent ? MBE_AMBE2450_FRAME_VOICE : MBE_AMBE2450_FRAME_TONE)));
                (void)decoded;
                if (silent) {
                    assert(cur.L == 15 && float_bits_equal(cur.w0, (float)(2.0 * M_PI / 32.0)));
                    assert(silence_amplitudes_ok(&cur));
                    assert(float_bits_equal(cur.PHIl[0], k_mark_previous_held));
                    assert(history_equal(&prev, &prev_before));
                } else {
                    assert(parms_equal(&cur, &cur_before) && parms_equal(&prev, &prev_before));
                }

                /* The staged frame decodes return the bits, with no error. */
                char fr[4][24] = {{0}}, got[49];
                mbe_soft_bit soft[4][24];
                mbe_process_result r;
                const int enc = mbe_encodeAmbe3600x2450Frame(d, fr);
                assert(enc == 0);
                (void)enc;
                for (int i = 0; i < 4; ++i) {
                    for (int j = 0; j < 24; ++j) {
                        soft[i][j].bit = (uint8_t)fr[i][j];
                        soft[i][j].reliability = 200;
                    }
                }
                mbe_initProcessResult(&r);
                memset(got, 0x5A, sizeof(got));
                const int hard_errors = mbe_decodeAmbe3600x2450Frame((const char (*)[24])fr, got, &r);
                assert(hard_errors == 0 && memcmp(got, d, sizeof(got)) == 0);
                assert(r.flags == MBE_PROCESS_FLAG_C0_VALID);
                mbe_initProcessResult(&r);
                memset(got, 0x5A, sizeof(got));
                const int soft_errors = mbe_decodeAmbe3600x2450SoftFrame((const mbe_soft_bit(*)[24])soft, got, &r);
                assert(soft_errors == 0 && memcmp(got, d, sizeof(got)) == 0);
                assert(r.flags == (MBE_PROCESS_FLAG_C0_VALID | MBE_PROCESS_FLAG_SOFT_INPUT));
                (void)hard_errors;
                (void)soft_errors;

                for (int p = 0; p < R33_PATHS; ++p) {
                    const int frames = erased ? 5 : 2;
                    run_path((enum r33_path)p, d, frames, &run);
                    run_path((enum r33_path)p, erasure, frames, &lost);
                    if (erased) {
                        const unsigned tone_flag = rejected ? MBE_PROCESS_FLAG_TONE : 0u;
                        for (int f = 0; f < frames; ++f) {
                            assert((run.flags[f] & MBE_PROCESS_FLAG_ERASURE) != 0u);
                            assert((run.flags[f] & MBE_PROCESS_FLAG_SILENCE) == 0u);
                            assert(run.flags[f] == (lost.flags[f] | tone_flag));
                            lost.flags[f] = run.flags[f];
                        }
                        assert((run.flags[0] & MBE_PROCESS_FLAG_REPEAT) != 0u);
                        assert((run.flags[3] & MBE_PROCESS_FLAG_MUTE) != 0u);
                        assert(runs_alike(&run, &lost, frames + 1));
                    } else if (silent) {
                        run_path((enum r33_path)p, row16, frames, &ref);
                        assert((run.flags[0] & MBE_PROCESS_FLAG_SILENCE) != 0u);
                        assert((run.flags[0] & (MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_TONE)) == 0u);
                        assert(runs_alike(&run, &ref, frames + 1));
                        assert(samples_differ(run.out[0], lost.out[0]));
                    } else {
                        assert((run.flags[0] & MBE_PROCESS_FLAG_TONE) != 0u);
                        assert((run.flags[0]
                                & (MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_SILENCE | MBE_PROCESS_FLAG_REPEAT))
                               == 0u);
                        assert(run.s[0][2].Vl[0] == (W_TONE_HELD | W_AFRESH | (ad << 8) | tone_id));
                        assert(history_equal(&run.s[0][1], &lost.s[0][1]));
                        assert(samples_differ(run.out[0], lost.out[0]));
                        /* The tone's second frame is the tone alone, from the
                         * phases a fresh start and one frame give it, over the
                         * filter ringing out what the first frame left. */
                        mbe_parms phases;
                        float want[160];
                        mbe_initMbeParms(&phases, &cur, &enh);
                        mbe_startToneAmbe2450(&phases, tone_id);
                        r33_tone(want, d, &phases);
                        r33_tone_after(want, d, &phases, &run.s[0][2]);
                        assert(tone_frame_matches((enum r33_path)p, run.out[1], want, K_LIBRARY_FAST_MATH));
                    }
                }
            }
        }
    }
    puts("rate 33 b0 124/125: rows 0-15 erasures, 16-23 silence, 24-31 tone frames (valid or rejected), every path");
}

/* A Dataf stream from reset: the comfort-noise generator seeded once, then the
 * frames given, each frame's flags, samples and three states kept. */
static void
dataf_stream(const char frames[][49], int n, const float* error_rates, struct path_run* run) {
    mbe_parms s[3];
    mbe_setThreadRngSeed(K_NOISE_SEED);
    mbe_initMbeParms(&s[0], &s[1], &s[2]);
    const int last = (n < K_ROW_FRAMES) ? n : K_ROW_FRAMES;
    assert(last == n);
    for (int f = 0; f < last; ++f) {
        mbe_process_result r;
        mbe_initProcessResult(&r);
        if (error_rates[f] > 0.0f) {
            s[1].errorRate = error_rates[f];
        }
        const int rc = mbe_processAmbe2450Dataf(run->out[f], &r, frames[f], &s[0], &s[1], &s[2]);
        assert(rc >= 0);
        (void)rc;
        run->flags[f] = r.flags;
        memcpy(run->s[f], s, sizeof(s));
    }
}

/*
 * b0 124 and 125 under row 16 arriving where a lost frame does something other
 * than repeat speech: while a tone is held (a lost frame repeats the tone) and
 * while the error rate already mutes (the frame is muted, the decoder's model
 * going on). In each case, after three voice frames, the frame and the voice
 * frame after it play exactly as with b0 121 in its place: flags, samples and
 * the three states, frame by frame (b1 0, 7 and 15 at both codes).
 */
static void
test_silence_rows_after_tone_and_mute(void) {
    static struct path_run run, lost;
    static const int rows[3] = {0, 7, 15};
    for (int b0 = 124; b0 <= 125; ++b0) {
        for (int k = 0; k < 3; ++k) {
            const int fields[9] = {b0, rows[k], 10, 100, 40, 9, 5, 7, 2};
            for (int held_tone = 0; held_tone <= 1; ++held_tone) {
                char a[6][49], b[6][49];
                float rates[6] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
                pack_b(a[0], k_voice_next);
                pack_b(a[1], k_voice_loud);
                pack_b(a[2], k_voice_reach);
                if (held_tone) {
                    pack_tone(a[3], 7);
                } else {
                    pack_b(a[3], k_voice_next);
                    rates[4] = 0.2f; /* above 0.096 by the frame under test */
                    rates[5] = 0.2f;
                }
                pack_b(a[4], fields);
                pack_b(a[5], k_voice_next);
                memcpy(b, a, sizeof(b));
                pack_b(b[4], k_erasure);
                dataf_stream((const char (*)[49])a, 6, rates, &run);
                dataf_stream((const char (*)[49])b, 6, rates, &lost);
                if (held_tone) {
                    /* the held tone repeats */
                    assert((run.flags[4] & (MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_REPEAT))
                           == (MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_REPEAT));
                    assert((run.flags[3] & MBE_PROCESS_FLAG_TONE) != 0u && run.s[3][2].Vl[0] != 0);
                } else {
                    assert((run.flags[4] & (MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_MUTE))
                           == (MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_MUTE));
                }
                assert((run.flags[4] & MBE_PROCESS_FLAG_SILENCE) == 0u);
                assert(runs_alike(&run, &lost, 6));
            }
        }
    }
    puts("rate 33 b0 124/125 under row 16: as b0 121 under a held tone and under the error-rate mute");
}

static double
span_energy(const float* x, int from, int to) {
    double acc = 0.0;
    for (int n = from; n < to; ++n) {
        acc += (double)x[n] * (double)x[n];
    }
    return acc;
}

/* A settled stream, then `before`, then `silences` silence frames. */
static void
stream_into_silence(struct stream* s, const int before[9], int silences) {
    char silence[49];
    unpack_bytes(silence, k_dvsi_silence_bytes);
    stream_init(s);
    for (int i = 0; i < 8; ++i) {
        stream_frame_b(s, k_voice_next, 0, 0);
    }
    stream_frame_b(s, before, 0, 0);
    for (int i = 0; i < silences; ++i) {
        stream_frame(s, silence, 0, 0);
        assert(has_flag(s, MBE_PROCESS_FLAG_SILENCE));
    }
}

/*
 * As DVSI's decoder plays a silence frame, the previous frame's model stands
 * at mid-frame: the first 10 ms play that model held steady, and the second
 * crossfade from it to the silence model. A twin stream whose next frame is
 * an erasure plays the same model held through the whole frame (a repeat),
 * from the same pulse train and noise generator state:
 *  - samples 0-79 of the silence frame equal the repeat's, whatever the voicing
 *    of the frame before (every column, below 500 Hz only, none), within a
 *    float tolerance (the repeat's mid-frame model passes through the log
 *    domain; the silence frame's is the previous model itself);
 *  - after a fully voiced frame, which leaves no unvoiced band, samples 80-159
 *    are the repeat's faded out linearly, plus the silence model's own noise
 *    rising, far below them.
 * Both before the filter over time, which both frames pass through from one
 * state: the repeat's samples are its rendering (repeat_reference_out())
 * through the filter, and the silence frame's those of the same rendering
 * held, then faded, through it.
 */
static void
test_silence_holds_previous_model(void) {
    const int* before[3] = {k_voice_reach, k_voice_low, k_voice_unvoiced};
    char silence[49], erasure[49];
    unpack_bytes(silence, k_dvsi_silence_bytes);
    pack_b(erasure, k_erasure);

    for (int k = 0; k < 3; ++k) {
        struct stream s;
        stream_into_silence(&s, before[k], 0);
        struct stream held = s;
        const struct stream start = s;
        float repeat[160], want[160], faded[160];
        repeat_reference_out(repeat, &start, MBE_SYNTHESIS_CONTINUES, MBE_OUTPUT_UNLIMITED);
        stream_frame(&s, silence, 0, 0);
        stream_frame(&held, erasure, 0, 0);
        assert(has_flag(&s, MBE_PROCESS_FLAG_SILENCE));
        assert(has_flag(&held, MBE_PROCESS_FLAG_REPEAT) && !has_flag(&held, MBE_PROCESS_FLAG_MUTE));
        r33_output(want, repeat, NULL, &start.prev_enh);
        assert(close_to(held.out, want, 0, 160));

        assert(span_energy(held.out, 0, 80) > 80.0 * 50.0 * 50.0);
        for (int n = 0; n < 80; ++n) {
            assert(fabs((double)s.out[n] - (double)held.out[n]) <= 1e-3 * (1.0 + fabs((double)held.out[n])));
        }
        if (k == 0) {
            for (int n = 0; n < 160; ++n) {
                faded[n] = (n < 80) ? repeat[n] : (float)(1.0 - ((double)(n - 80) / 80.0)) * repeat[n];
            }
            r33_output(want, faded, NULL, &start.prev_enh);
            double residual = 0.0;
            for (int n = 80; n < 160; ++n) {
                const double r = (double)s.out[n] - (double)want[n];
                residual += r * r;
            }
            assert(residual < 1e-4 * span_energy(held.out, 80, 160));
            (void)residual;
        }
    }
}

/*
 * The voiced frame after ONE silence frame continues the pulse train that ran
 * through it (the silence frame's mark carries it): it plays otherwise than a
 * twin whose silence frame lost its mark, which starts the train afresh. That
 * holds whether the frame before the silence frame was voiced in every column
 * or only below 500 Hz. After TWO silence frames the train has stopped (the
 * second has no voiced band at either end of either half), and the voiced
 * frame plays exactly as the twin that starts afresh; after an unvoiced frame
 * no train ran at all. The mark also makes the voiced frame the frame after a
 * heard silence frame, whose mid-frame mean reads the silence model at a fixed
 * gain (test_frame_after_heard_silence()); both streams are kept out of that
 * rule by a repeat count of 1 on the last frame (which nothing else in the
 * voiced frame reads), so that the train alone tells them apart.
 */
static double
voiced_after_silence(const int before[9], int silences, float* out, float* afresh) {
    struct stream s;
    stream_into_silence(&s, before, silences);
    s.prev_enh.repeatCount = 1;
    struct stream twin = s;
    twin.prev_enh.PHIl[0] = 0.0f;
    stream_frame_b(&s, k_voice_next, 0, 0);
    stream_frame_b(&twin, k_voice_next, 0, 0);
    memcpy(out, s.out, sizeof(s.out));
    memcpy(afresh, twin.out, sizeof(twin.out));
    double diff = 0.0;
    for (int n = 0; n < 160; ++n) {
        diff += ((double)out[n] - (double)afresh[n]) * ((double)out[n] - (double)afresh[n]);
    }
    return diff;
}

static void
test_pulse_train_through_one_silence_frame(void) {
    float out[160], afresh[160];
    const int* voiced[2] = {k_voice_reach, k_voice_low};
    for (int k = 0; k < 2; ++k) {
        /* The pulses the silence frames leave (their count in noiseOverlap[0]). */
        struct stream s;
        stream_into_silence(&s, voiced[k], 1);
        assert(s.prev_enh.noiseOverlap[0] >= 1.0f);
        stream_into_silence(&s, voiced[k], 2);
        assert(float_bits_equal(s.prev_enh.noiseOverlap[0], 0.0f));
        const double one = voiced_after_silence(voiced[k], 1, out, afresh);
        assert(one > 0.1 * span_energy(out, 0, 160));
        (void)one;
        (void)voiced_after_silence(voiced[k], 2, out, afresh);
        assert(float_array_bits_equal(out, afresh, 160));
    }
    (void)voiced_after_silence(k_voice_unvoiced, 1, out, afresh);
    assert(float_array_bits_equal(out, afresh, 160));
}

/*
 * The voice frame after a heard silence frame (docs/dvsi-parity.md, "Rate 33:
 * the frame after a silence frame"; issue #219): its mid-frame mean reads the
 * silence model at a fixed gain, 3.5, in place of the model's own, in its
 * magnitudes and its phase source. Constructed frames only: a silence frame
 * of this test's own quantizer values at b2 1 and b2 31, after loud speech.
 *
 * Each case is played twice from the same incoming states before the voice
 * frame: as the stream left them, and as a twin whose last synthesized model
 * carries a NaN gain, which no silence model the decode leaves holds and which
 * nothing else in a voice frame reads (the history is prev_mp's), so the
 * twin never takes the rule. The rule fires exactly where the two differ.
 */
enum silence_case {
    SILENCE_HEARD,      /* voice, silence, voice: the rule */
    SILENCE_REPEATED,   /* voice, silence, lost frame (repeat of it), voice */
    SILENCE_MUTED,      /* voice, silence muted on the error rate, voice */
    SILENCE_THEN_TONE,  /* voice, silence, tone, voice */
    SILENCE_AFTER_TONE, /* voice, tone, silence (heard, from silence), voice: the rule */
    SILENCE_AFTER_MUTE, /* voice, four lost frames (the 4th mutes), silence (heard), voice: the rule */
    SILENCE_CASES
};

static void
own_silence_frame(char d[49], int b2) {
    const int b[9] = {124, 17, b2, 40, 70, 9, 6, 5, 3};
    pack_b(d, b);
}

/* The stream up to (not including) the voice frame of case `c`. */
static void
lead_to_silence_case(struct stream* s, enum silence_case c, int b2) {
    char silence[49], tone[49];
    own_silence_frame(silence, b2);
    pack_tone(tone, 50);
    stream_init(s);
    const int errors = (c == SILENCE_MUTED) ? 4 : 0;
    for (int i = 0; i < 12; ++i) {
        stream_frame_b(s, k_voice_loud, 0, errors);
        assert(!has_flag(s, MBE_PROCESS_FLAG_MUTE));
    }
    if (c == SILENCE_AFTER_TONE) {
        stream_frame(s, tone, 0, 0);
        assert(has_flag(s, MBE_PROCESS_FLAG_TONE));
    } else if (c == SILENCE_AFTER_MUTE) {
        for (int i = 0; i < 4; ++i) {
            stream_frame_b(s, k_erasure, 0, 0);
        }
        assert(has_flag(s, MBE_PROCESS_FLAG_MUTE));
    }
    /* An error count that takes the rate (0.95 r + 0.001064 n) to about
     * 0.0985 on the silence frame, over the 0.096 that mutes, from which the
     * voice frame's own count of 0 brings it back under (0.0936). */
    const int muting = (int)lround((0.0985 - (0.95 * (double)s->prev.errorRate)) / 0.001064);
    stream_frame(s, silence, 0, (c == SILENCE_MUTED) ? muting : 0);
    assert(has_flag(s, MBE_PROCESS_FLAG_SILENCE));
    assert(has_flag(s, MBE_PROCESS_FLAG_MUTE) == (c == SILENCE_MUTED));
    if (c == SILENCE_REPEATED) {
        stream_frame_b(s, k_erasure, 0, 0);
        assert(has_flag(s, MBE_PROCESS_FLAG_REPEAT) && !has_flag(s, MBE_PROCESS_FLAG_MUTE));
    } else if (c == SILENCE_THEN_TONE) {
        stream_frame(s, tone, 0, 0);
        assert(has_flag(s, MBE_PROCESS_FLAG_TONE));
    }
}

/* The voice frame from `s` and from its NaN-gain twin; returns whether the two
 * outputs differ. */
static int
voice_after_silence_case(const struct stream* before, const int voice[9], struct stream* s, struct stream* twin) {
    const float nan = nanf("");
    *s = *before;
    *twin = *before;
    twin->prev_enh.gamma = nan;
    stream_frame_b(s, voice, 0, 0);
    stream_frame_b(twin, voice, 0, 0);
    assert((s->result.flags & ~MBE_PROCESS_FLAG_C0_VALID) == 0u);
    assert(s->result.flags == twin->result.flags);
    return !float_array_bits_equal(s->out, twin->out, 160);
}

/* A voice frame of V/UV row 20, a band-grid row, whose model carries its
 * pulsed-row word in PHIl[0] (this test's own quantizer values). */
static const int k_voice_grid[9] = {60, 20, 20, 200, 90, 17, 11, 3, 6};
/* A voice frame loud enough after a heard silence frame to reach the rail. */
static const int k_voice_rail[9] = {40, 0, 31, 100, 40, 9, 5, 7, 2};

/* Whether every sample is finite, by its stored bit pattern (so under
 * fast-math too). */
static int
samples_finite(const float* x, int n) {
    for (int i = 0; i < n; ++i) {
        uint32_t bits;
        memcpy(&bits, &x[i], sizeof(bits));
        if ((bits & UINT32_C(0x7FFFFFFF)) >= UINT32_C(0x7F800000)) {
            return 0;
        }
    }
    return 1;
}

/*
 * The voice frame `voice` rendered, unlimited and continuing, from the state
 * `before` with `last` as the last synthesized model: decoded against the
 * history, enhanced and smoothed with the frame's error accounting (read from
 * `after`). With `silent_own` the frame's own magnitudes are set to 0 after the
 * enhancement and the smoothing (its smoothed voicing kept), so its own model and the mid-frame model
 * (the log mean with a silent frame lies under the floor) play nothing: what is
 * left is the last frame's own model and the unvoiced overlap from before.
 */
static void
render_continuing(float out[160], const struct stream* before, const mbe_parms* last, const char voice[49],
                  const struct stream* after, int silent_own) {
    mbe_parms prev = before->prev;
    mbe_parms enh = *last;
    mbe_parms model = before->cur;
    model.mutingThreshold = MBE_MUTING_THRESHOLD_AMBE;
    model.errorRate = after->cur.errorRate;
    model.errorCountTotal = after->cur.errorCountTotal;
    model.errorCount4 = 0;
    model.repeatCount = 0;
    model.Vl[0] = 0;
    const int kind = mbe_decodeAmbe2450Parms(voice, &model, &prev);
    assert(kind == MBE_AMBE2450_FRAME_VOICE);
    (void)kind;
    const float rm0 = mbe_spectralAmpEnhanceWithRm0(&model, MBE_HIGH_BAND_GAIN_AMBE2450);
    /* Smoothed as the frame is (it reads the last model's energy and
     * threshold, not its magnitudes), then rendered without smoothing again, so
     * that the silent-own renders keep the smoothed voicing and pulse times. */
    mbe_applyAdaptiveSmoothingKeepingVoicing(&model, &before->prev_enh, rm0, MBE_AMPLITUDE_LIMIT_NONE);
    if (silent_own) {
        for (int l = 1; l <= model.L; ++l) {
            model.Ml[l] = 0.0f;
        }
    }
    enh.Vl[0] = 0;
    mbe_synthesizeRepeatedSpeechStartf(out, &model, &enh, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450, MBE_SYNTHESIS_CONTINUES,
                                       MBE_OUTPUT_UNLIMITED);
}

/*
 * The whole frame against a render that knows nothing of the rule. The rule
 * moves the last synthesized model's two log2 readings in the mid-frame mean
 * alone, by s = 3.5 - gamma; the last model's own model plays as synthesized.
 * A continuing render from that model with its magnitudes times 2^s and its
 * log2Ml plus s over its 15 harmonics (finite ones; a band read as silent or
 * at the phase floor stays so) has the mid-frame model the rule builds, and
 * the last model's own model moved too, which plays only where that model has
 * a voiced band (only a caller's state voices a silence model: rate 33's
 * adaptive smoothing voices none). The render is
 * linear in the last model's own magnitudes, the pulse train set by the
 * pitches and voicing alone, so that part is taken out and put back as
 * synthesized: the same frame with its own magnitudes silent, from the moved
 * model and from the model as it is (unvoiced overlap and noise alike in
 * both). The sum runs through the filter over time from the stream's state
 * and is limited at the rate-33 path's full scale, as the frame is
 * (r33_output()).
 * Every sample of both must be finite (by bit pattern), and they agree within
 * 1e-4 of the frame's peak: the moved model is rounded to float where the rule
 * moves the readings in binary64.
 */
static int
matches_hand_shifted(const float* out, const struct stream* before, const char voice[49], const struct stream* after) {
    mbe_parms moved = before->prev_enh;
    const double s = 3.5 - (double)before->prev_enh.gamma;
    for (int l = 1; l <= moved.L; ++l) {
        moved.Ml[l] = (float)((double)before->prev_enh.Ml[l] * exp2(s));
        uint32_t bits;
        memcpy(&bits, &before->prev_enh.log2Ml[l], sizeof(bits));
        if ((bits & UINT32_C(0x7FFFFFFF)) < UINT32_C(0x7F800000)) {
            moved.log2Ml[l] = (float)((double)before->prev_enh.log2Ml[l] + s);
        }
    }
    float whole[160], moved_own[160], own[160], sum[160], want[160];
    render_continuing(whole, before, &moved, voice, after, 0);
    render_continuing(moved_own, before, &moved, voice, after, 1);
    render_continuing(own, before, &before->prev_enh, voice, after, 1);
    for (int n = 0; n < 160; ++n) {
        sum[n] = (float)(((double)whole[n] - (double)moved_own[n]) + (double)own[n]);
    }
    r33_output(want, sum, NULL, &before->prev_enh);
    if (!samples_finite(out, 160) || !samples_finite(want, 160)) {
        return 0;
    }
    const double bound = 1e-4 * (1.0 + peak_of(want, 160));
    for (int n = 0; n < 160; ++n) {
        if (fabs((double)out[n] - (double)want[n]) > bound) {
            return 0;
        }
    }
    return 1;
}

/* A stream into a heard silence frame of fields `pause`, after twelve frames
 * of `speech`, every frame with `errors` protected-bit errors. */
static void
lead_into_silence(struct stream* s, const int speech[9], const int pause[9], int errors) {
    stream_init(s);
    for (int i = 0; i < 12; ++i) {
        stream_frame_b(s, speech, 0, errors);
    }
    stream_frame_b(s, pause, 0, errors);
    assert(has_flag(s, MBE_PROCESS_FLAG_SILENCE) && !has_flag(s, MBE_PROCESS_FLAG_MUTE));
}

/* The rule's checks on the voice frame `voice` after the state `before`, a
 * heard silence frame's. */
static void
check_after_heard_silence(const struct stream* before, const int voice_b[9]) {
    struct stream s, twin;
    const int fires = voice_after_silence_case(before, voice_b, &s, &twin);
    assert(fires);
    (void)fires;
    char voice[49];
    float want[160], plain[160];
    mbe_parms model, plain_model;
    pack_b(voice, voice_b);
    /* The rule renders as a synthesis told the frame follows a heard silence
     * frame, and as the render above that knows nothing of it; the twin as an
     * ordinary continuing one, each through the filter over time as the
     * processor plays it; and the states either leaves are the same (the
     * mean moves no state) but for the filter's delays, which follow the
     * output. */
    frame_reference(want, &model, before, voice, &s, MBE_SYNTHESIS_AFTER_SILENCE_FRAME);
    frame_reference(plain, &plain_model, before, voice, &s, MBE_SYNTHESIS_CONTINUES);
    const int by_hand = matches_hand_shifted(s.out, before, voice, &s);
    assert(by_hand);
    (void)by_hand;
    assert(matches_reference(s.out, want, 160));
    assert(matches_reference(twin.out, plain, 160));
    assert(parms_equal_but_filter(&s.prev_enh, &twin.prev_enh) && parms_equal(&s.cur, &twin.cur)
           && parms_equal(&s.prev, &twin.prev));
    /* A triplet copied right after the silence frame plays as the original. */
    struct stream copy = *before;
    stream_frame_b(&copy, voice_b, 0, 0);
    assert(float_array_bits_equal(copy.out, s.out, 160));
}

/* Whether the voice frame shifts from `forged`, the state before it. */
static int
forged_shifts(const struct stream* forged) {
    struct stream s, twin;
    return voice_after_silence_case(forged, k_voice_next, &s, &twin);
}

static void
test_frame_after_heard_silence(void) {
    const int levels[2] = {1, 31};
    const int* voices[3] = {k_voice_next, k_voice_grid, k_voice_rail};
    for (int v = 0; v < 3; ++v) {
        for (int k = 0; k < 2; ++k) {
            for (int c = 0; c < SILENCE_CASES; ++c) {
                struct stream before, s, twin;
                lead_to_silence_case(&before, (enum silence_case)c, levels[k]);
                const int expected = (c == SILENCE_HEARD) || (c == SILENCE_AFTER_TONE) || (c == SILENCE_AFTER_MUTE);
                if (expected) {
                    check_after_heard_silence(&before, voices[v]);
                } else {
                    const int fires = voice_after_silence_case(&before, voices[v], &s, &twin);
                    assert(!fires);
                    (void)fires;
                }
            }
        }
    }
    /* The rail: the loud successor after the b2-31 silence frame reaches it. */
    {
        struct stream before, s, twin;
        lead_to_silence_case(&before, SILENCE_HEARD, 31);
        (void)voice_after_silence_case(&before, k_voice_rail, &s, &twin);
        assert(peak_abs(s.out) >= K_OUTPUT_UPPER);
    }
    /* A quiet silence model (gamma under 3.5: the rule raises it), after
     * ordinary speech at b2 0. */
    {
        struct stream before;
        const int quiet_pause[9] = {124, 17, 0, 40, 70, 9, 6, 5, 3};
        lead_into_silence(&before, k_voice_next, quiet_pause, 0);
        assert(before.prev_enh.gamma < 3.5f && before.prev_enh.gamma > 0.0f);
        for (int v = 0; v < 3; ++v) {
            check_after_heard_silence(&before, voices[v]);
        }
    }
    /* A silence model with a voiced band: its own model plays it, which the
     * rule leaves as synthesized. Rate 33's adaptive smoothing voices no band
     * (test_smoothing_voices_no_band()), so a silence model heard under
     * protected-bit errors (two on every frame) keeps the decode's voicing,
     * none; the voicing is set here, as a caller's saved state may carry it
     * (the rule reads no voicing). */
    {
        struct stream before;
        const int smoothed_pause[9] = {124, 17, 31, 399, 121, 5, 10, 5, 7};
        lead_into_silence(&before, k_voice_loud, smoothed_pause, 2);
        int voiced = 0;
        for (int l = 1; l <= before.prev_enh.L; ++l) {
            voiced += before.prev_enh.Vl[l] == 1;
        }
        assert(voiced == 0);
        (void)voiced;
        for (int l = 1; l <= 4; ++l) {
            before.prev_enh.Vl[l] = 1;
        }
        for (int v = 0; v < 3; ++v) {
            check_after_heard_silence(&before, voices[v]);
        }
    }
    /* The silence model as a decode leaves it, band by band (log2Ml within
     * [-110, 116], Ml within [2^-116, 2^120]): at each bound the rule holds by
     * the oracle; one float past it, or any value no decode writes, there is
     * no shift at all, the frame plays the ordinary mean (as its NaN-gain twin
     * does). */
    const float inside_log2[2] = {116.0f, -110.0f};
    for (int f = 0; f < 3; ++f) {
        struct stream before;
        lead_to_silence_case(&before, SILENCE_HEARD, 31);
        if (f < 2) {
            before.prev_enh.log2Ml[3] = inside_log2[f];
        } else {
            before.prev_enh.Ml[5] = 0x1p-116f;
        }
        check_after_heard_silence(&before, k_voice_next);
    }
    const float inf = INFINITY;
    const float past_log2[7] = {
        nextafterf(116.0f, inf), nextafterf(-110.0f, -inf), 1024.0f, 1200.0f, nanf(""), inf, -inf};
    const float past_ml[9] = {0.0f,    -0.0f,    -1.0f, FLT_MIN, nextafterf(0x1p-116f, 0.0f), nextafterf(0x1p120f, inf),
                              FLT_MAX, nanf(""), inf};
    for (int f = 0; f < 16; ++f) {
        struct stream before;
        lead_to_silence_case(&before, SILENCE_HEARD, 31);
        if (f < 7) {
            before.prev_enh.log2Ml[3] = past_log2[f];
        } else {
            before.prev_enh.Ml[5] = past_ml[f - 7];
        }
        const int shifts = forged_shifts(&before);
        assert(!shifts);
        (void)shifts;
    }
    /* After the smoothed-voiced silence model, a successor whose smoothing
     * moves its voicing: the oracle keeps the successor as smoothed. */
    {
        struct stream before;
        const int smoothed_pause[9] = {124, 17, 31, 399, 121, 5, 10, 5, 7};
        const int successor[9] = {0, 16, 30, 100, 40, 9, 5, 7, 2};
        lead_into_silence(&before, k_voice_loud, smoothed_pause, 2);
        check_after_heard_silence(&before, successor);
    }
}

/*
 * What the rule reads is caller state: the last synthesized model counts as a
 * heard silence frame only with no held tone (a valid ID) and no start-afresh
 * bit in its word, the held mark, a repeat count of 0, 15 bands at the silence
 * pitch by bit pattern and a gain by bit pattern within what a silence frame
 * decodes to ([-4.0, 13.374496]). Each forgery of the state a heard silence
 * frame leaves plays as its own NaN-gain twin (no shift); each gain within the
 * bounds, the ends included, shifts (but 3.5 itself, a shift of zero, which
 * plays as the twin bit for bit). The word is read as the frame's start reads
 * it (ambe2450_take_snapshot()): a held bit with an ID rate 33 does not play
 * (255) is no held tone, and other bits are not read, so a word of either kind
 * without the start-afresh bit leaves the frame as it plays with no word.
 */
static void
test_frame_after_forged_silence(void) {
    struct stream before, s, twin;
    lead_to_silence_case(&before, SILENCE_HEARD, 31);
    const int heard = voice_after_silence_case(&before, k_voice_next, &s, &twin);
    assert(heard);
    (void)heard;
    const float inf = INFINITY;
    const float out_of_bounds[] = {nanf(""), -nanf(""), inf, -inf, nextafterf(13.374496f, inf), nextafterf(-4.0f, -inf),
                                   1e30f,    -FLT_MAX};
    for (size_t i = 0; i < sizeof(out_of_bounds) / sizeof(out_of_bounds[0]); ++i) {
        struct stream forged = before;
        forged.prev_enh.gamma = out_of_bounds[i];
        const int shifts = forged_shifts(&forged);
        assert(!shifts);
        (void)shifts;
    }
    const float within[] = {13.374496f, -4.0f, 0.0f, -0.0f, nextafterf(3.5f, inf), FLT_MIN};
    for (size_t i = 0; i < sizeof(within) / sizeof(within[0]); ++i) {
        struct stream forged = before;
        forged.prev_enh.gamma = within[i];
        const int shifts = forged_shifts(&forged);
        assert(shifts);
        (void)shifts;
    }
    struct stream zero = before;
    zero.prev_enh.gamma = 3.5f;
    const int zero_shifts = forged_shifts(&zero);
    assert(!zero_shifts);
    (void)zero_shifts;
    for (int f = 0; f < 8; ++f) {
        struct stream forged = before;
        switch (f) {
            case 0: forged.prev_enh.L = 14; break;
            case 1: forged.prev_enh.L = 16; break;
            case 2: forged.prev_enh.w0 = nextafterf(forged.prev_enh.w0, inf); break;
            case 3: forged.prev_enh.repeatCount = 1; break;
            case 4: forged.prev_enh.repeatCount = -1; break;
            case 5: forged.prev_enh.PHIl[0] = 0.0f; break;
            case 6: forged.prev_enh.Vl[0] = W_AFRESH; break;
            default: forged.prev_enh.Vl[0] = tone_word(50); break;
        }
        const int shifts = forged_shifts(&forged);
        assert(!shifts);
        (void)shifts;
    }
    /* Words that are no held tone and carry no start-afresh bit: the frame
     * plays as with no word, shift included. */
    const int ignored[2] = {W_TONE_HELD | (127 << 8) | 255, 1};
    for (int w = 0; w < 2; ++w) {
        struct stream forged = before, f_out, f_twin;
        forged.prev_enh.Vl[0] = ignored[w];
        const int shifts = voice_after_silence_case(&forged, k_voice_next, &f_out, &f_twin);
        assert(shifts && float_array_bits_equal(f_out.out, s.out, 160));
        (void)shifts;
    }
}

/* Two mid-frame models alike in every field, bit for bit. */
static int
mid_models_equal(const struct mbe_subframe_model* a, const struct mbe_subframe_model* b) {
    if (a->L != b->L || !float_bits_equal(a->w0, b->w0) || a->any_voiced != b->any_voiced
        || a->any_pulsed != b->any_pulsed) {
        return 0;
    }
    for (int l = 0; l < 57; ++l) {
        if (a->voiced[l] != b->voiced[l] || !float_bits_equal(a->magnitude[l], b->magnitude[l])
            || !float_bits_equal(a->phase[l], b->phase[l])) {
            return 0;
        }
    }
    return 1;
}

/*
 * The rule's mid-frame model against an oracle, through the private
 * interface: the previous model (a heard silence frame's, b2 31, after loud
 * speech) shifted by hand, its magnitudes times 2^s and its log2Ml plus s over
 * its 15 harmonics, s = 3.5 - gamma, and read as an ordinary previous model,
 * gives the same mid-frame model as the rule within rounding (the hand-shifted
 * model is rounded to float where the rule shifts in binary64). Only the
 * rate-33 rendering honours the start: under D-STAR's, P25's and ProVoice's
 * selectors the model and a whole rendered frame (samples and state; the
 * renderer adds to its buffer, zeroed first) are those of
 * MBE_SYNTHESIS_CONTINUES, bit for bit.
 */
static void
test_silence_mean_oracle(void) {
    struct stream before;
    lead_to_silence_case(&before, SILENCE_HEARD, 31);
    mbe_parms prev = before.prev_enh;
    mbe_parms cur = before.cur;
    mbe_parms history = before.prev;
    char voice[49];
    pack_b(voice, k_voice_next);
    prev.Vl[0] = 0;
    const int kind = mbe_decodeAmbe2450Parms(voice, &cur, &history);
    assert(kind == MBE_AMBE2450_FRAME_VOICE);
    (void)kind;
    (void)mbe_spectralAmpEnhanceWithRm0(&cur, MBE_HIGH_BAND_GAIN_AMBE2450);

    double shift = 0.0;
    const int counts = mbe_ambe2450_silence_mean_shift(&prev, &shift);
    assert(counts);
    (void)counts;
    const double expected = 3.5 - (double)prev.gamma;
    uint64_t shift_bits, expected_bits;
    memcpy(&shift_bits, &shift, sizeof(shift_bits));
    memcpy(&expected_bits, &expected, sizeof(expected_bits));
    assert(shift_bits == expected_bits && shift < -5.0);
    (void)shift_bits;
    (void)expected_bits;

    struct mbe_subframe_model rule, plain, oracle;
    mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_AFTER_SILENCE_FRAME, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450,
                           &rule);
    mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450, &plain);
    mbe_parms shifted = prev;
    for (int l = 1; l <= prev.L; ++l) {
        shifted.Ml[l] = (float)((double)prev.Ml[l] * exp2(shift));
        shifted.log2Ml[l] = (float)((double)prev.log2Ml[l] + shift);
    }
    mbe_subframe_mid_model(&shifted, &cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450, &oracle);
    assert(rule.L == oracle.L && float_bits_equal(rule.w0, oracle.w0) && rule.L == plain.L);
    int moved = 0;
    for (int l = 1; l <= rule.L; ++l) {
        assert(rule.voiced[l] == oracle.voiced[l]);
        assert(fabs((double)rule.magnitude[l] - (double)oracle.magnitude[l])
               <= 1e-5 * (1.0 + fabs((double)oracle.magnitude[l])));
        const double turn = remainder((double)rule.phase[l] - (double)oracle.phase[l], 2.0 * M_PI);
        assert(fabs(turn) <= 1e-4);
        (void)turn;
        moved += !float_bits_equal(rule.magnitude[l], plain.magnitude[l]);
    }
    assert(moved == rule.L);
    (void)moved;

    const enum mbe_voiced_synthesis others[3] = {MBE_VOICED_SYNTHESIS_DVSI, MBE_VOICED_SYNTHESIS_DVSI_IMBE,
                                                 MBE_VOICED_SYNTHESIS_DVSI_PROVOICE};

    for (int r = 0; r < 3; ++r) {
        struct mbe_subframe_model a, b;
        mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_AFTER_SILENCE_FRAME, others[r], &a);
        mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, others[r], &b);
        assert(mid_models_equal(&a, &b));
        float out_a[160] = {0}, out_b[160] = {0};
        mbe_parms cur_a = cur, cur_b = cur;
        mbe_synthesize_subframes(out_a, &cur_a, &prev, NULL, 1.0f, MBE_SYNTHESIS_AFTER_SILENCE_FRAME, others[r]);
        mbe_synthesize_subframes(out_b, &cur_b, &prev, NULL, 1.0f, MBE_SYNTHESIS_CONTINUES, others[r]);
        assert(float_array_bits_equal(out_a, out_b, 160) && parms_equal(&cur_a, &cur_b));
    }
    /* In the rate-33 rendering the frame plays otherwise and leaves the same state. */
    float out_a[160] = {0}, out_b[160] = {0};
    mbe_parms cur_a = cur, cur_b = cur;
    mbe_synthesize_subframes(out_a, &cur_a, &prev, NULL, 1.0f, MBE_SYNTHESIS_AFTER_SILENCE_FRAME,
                             MBE_VOICED_SYNTHESIS_DVSI_AMBE2450);
    mbe_synthesize_subframes(out_b, &cur_b, &prev, NULL, 1.0f, MBE_SYNTHESIS_CONTINUES,
                             MBE_VOICED_SYNTHESIS_DVSI_AMBE2450);
    assert(!float_array_bits_equal(out_a, out_b, 160) && parms_equal(&cur_a, &cur_b));
    mbe_parms adv_a = cur, adv_b = cur;
    mbe_advance_subframes(&adv_a, &prev, MBE_SYNTHESIS_AFTER_SILENCE_FRAME, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450);
    mbe_advance_subframes(&adv_b, &prev, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450);
    assert(parms_equal(&adv_a, &adv_b));

    /* A silence frame after a heard silence frame holds the previous model at mid-frame
     * (MBE_FRAME_MARK_PREVIOUS_HELD), so the start cannot move it: the processor's test that the frame is a
     * voice frame changes no output, and the mid-frame model is the same either way. */
    {
        struct mbe_subframe_model a, b;
        mbe_subframe_mid_model(&prev, &prev, 0, MBE_SYNTHESIS_AFTER_SILENCE_FRAME, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450,
                               &a);
        mbe_subframe_mid_model(&prev, &prev, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450, &b);
        assert(mid_models_equal(&a, &b));
    }

    /* The silence model as the decode leaves it, and nothing else. */
    const float inf = INFINITY;
    for (int f = 0; f < 6; ++f) {
        mbe_parms forged = prev;
        switch (f) {
            case 0: forged.L = MBE_AMBE_SILENCE_L; break;
            case 1: forged.w0 = nextafterf(prev.w0, 0.0f); break;
            case 2: forged.gamma = nanf(""); break;
            case 3: forged.gamma = inf; break;
            case 4: forged.gamma = nextafterf(13.374496f, inf); break;
            default: forged.gamma = nextafterf(-4.0f, -inf); break;
        }
        double unused = 0.0;
        const int forged_counts = mbe_ambe2450_silence_mean_shift(&forged, &unused);
        assert(!forged_counts);
        (void)forged_counts;
        struct mbe_subframe_model a, b;
        mbe_subframe_mid_model(&forged, &cur, 0, MBE_SYNTHESIS_AFTER_SILENCE_FRAME, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450,
                               &a);
        mbe_subframe_mid_model(&forged, &cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450, &b);
        assert(mid_models_equal(&a, &b));
    }
}

/*
 * The rule's mid-frame model at the bounds of what a decode writes into a
 * silence model's band, read where it counts most: the current frame has the
 * lowest pitch (b0 119, 56 harmonics), so that the mid-frame model has more
 * bands than the silence model's 15 and reads its bands between two of them.
 * At a bound (log2Ml 116 or -110, Ml 2^-116 or 2^120) the rule's model equals
 * the hand-shifted one (magnitudes relatively, 1e-5 of the oracle's, phases
 * within 1e-4); one float past a bound, and at any value no decode writes, the
 * rule takes no shift and its model is the ordinary one, bit for bit.
 */
static void
test_silence_mean_oracle_silent_bands(void) {
    const int low[9] = {119, 5, 20, 200, 90, 17, 11, 3, 6};
    const float inf = INFINITY;
    const float log2_cases[11] = {
        116.0f, -110.0f, nextafterf(116.0f, inf), nextafterf(-110.0f, -inf), 1024.0f, 1200.0f, nanf(""), -inf, 0.0f,
        0.0f,   0.0f};
    const float ml_cases[11] = {0, 0, 0, 0, 0, 0, 0, 0, 0x1p-116f, 0x1p120f, FLT_MIN};
    for (int f = 0; f < 19; ++f) {
        struct stream before;
        lead_to_silence_case(&before, SILENCE_HEARD, 31);
        mbe_parms prev = before.prev_enh;
        mbe_parms cur = before.cur;
        mbe_parms history = before.prev;
        char voice[49];
        pack_b(voice, low);
        prev.Vl[0] = 0;
        int inside;
        if (f < 8) {
            prev.log2Ml[3] = log2_cases[f];
            inside = f < 2;
        } else if (f < 11) {
            prev.Ml[5] = ml_cases[f];
            inside = f < 10;
        } else {
            const float past_ml[8] = {0.0f,    -0.0f,    -1.0f, nextafterf(0x1p-116f, 0.0f), nextafterf(0x1p120f, inf),
                                      FLT_MAX, nanf(""), inf};
            prev.Ml[5] = past_ml[f - 11];
            inside = 0;
        }
        const int kind = mbe_decodeAmbe2450Parms(voice, &cur, &history);
        assert(kind == MBE_AMBE2450_FRAME_VOICE);
        (void)kind;
        (void)mbe_spectralAmpEnhanceWithRm0(&cur, MBE_HIGH_BAND_GAIN_AMBE2450);
        double shift = 0.0;
        const int counts = mbe_ambe2450_silence_mean_shift(&prev, &shift);
        assert(counts == inside);
        (void)counts;
        struct mbe_subframe_model rule, oracle;
        mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_AFTER_SILENCE_FRAME, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450,
                               &rule);
        if (!inside) {
            mbe_subframe_mid_model(&prev, &cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450,
                                   &oracle);
            assert(mid_models_equal(&rule, &oracle));
            continue;
        }
        mbe_parms shifted = prev;
        for (int l = 1; l <= prev.L; ++l) {
            shifted.Ml[l] = (float)((double)prev.Ml[l] * exp2(shift));
            shifted.log2Ml[l] = (float)((double)prev.log2Ml[l] + shift);
        }
        mbe_subframe_mid_model(&shifted, &cur, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450, &oracle);
        assert(rule.L == oracle.L && rule.L > prev.L);
        for (int l = 1; l <= rule.L; ++l) {
            assert(rule.voiced[l] == oracle.voiced[l]);
            assert(fabs((double)rule.magnitude[l] - (double)oracle.magnitude[l])
                   <= 1e-5 * fabs((double)oracle.magnitude[l]) + 1e-35);
            const double turn = remainder((double)rule.phase[l] - (double)oracle.phase[l], 2.0 * M_PI);
            assert(fabs(turn) <= 1e-4);
            (void)turn;
        }
    }
}

/*
 * The bounds of the gain mbe_ambe2450_silence_mean_shift() accepts are the
 * ends of what the decoder gives a silence frame: b2 31 over the capped
 * history of 13 (13.374496f) and b2 0 over a history of b2-0 frames at their
 * floor, -4 (from which a silence frame at b2 0 decodes -4.0f itself).
 */
static void
test_silence_gain_bounds_are_the_decoders(void) {
    char loud[49], quiet[49], top[49], bottom[49];
    const int b_loud[9] = {40, 3, 31, 100, 40, 9, 5, 7, 2};
    const int b_quiet[9] = {40, 3, 0, 100, 40, 9, 5, 7, 2};
    pack_b(loud, b_loud);
    pack_b(quiet, b_quiet);
    own_silence_frame(top, 31);
    own_silence_frame(bottom, 0);
    mbe_parms cur, prev, enh;
    mbe_initMbeParms(&cur, &prev, &enh);
    for (int i = 0; i < 40; ++i) {
        const int kind = mbe_decodeAmbe2450Parms(loud, &cur, &prev);
        assert(kind == MBE_AMBE2450_FRAME_VOICE);
        (void)kind;
        prev = cur;
    }
    assert(float_bits_equal(prev.gamma, 13.0f));
    const int top_kind = mbe_decodeAmbe2450Parms(top, &cur, &prev);
    assert(top_kind == MBE_AMBE2450_FRAME_VOICE);
    (void)top_kind;
    assert(float_bits_equal(cur.gamma, 13.374496f));
    double shift = 0.0;
    const int top_counts = mbe_ambe2450_silence_mean_shift(&cur, &shift);
    assert(top_counts);
    (void)top_counts;
    for (int i = 0; i < 200; ++i) {
        const int kind = mbe_decodeAmbe2450Parms(quiet, &cur, &prev);
        assert(kind == MBE_AMBE2450_FRAME_VOICE);
        (void)kind;
        prev = cur;
    }
    assert(float_bits_equal(prev.gamma, -4.0f));
    const int bottom_kind = mbe_decodeAmbe2450Parms(bottom, &cur, &prev);
    assert(bottom_kind == MBE_AMBE2450_FRAME_VOICE);
    (void)bottom_kind;
    assert(float_bits_equal(cur.gamma, -4.0f));
    const int bottom_counts = mbe_ambe2450_silence_mean_shift(&cur, &shift);
    assert(bottom_counts);
    (void)bottom_counts;
    (void)shift;
}

/* Consecutive silence frames: each plays the 15-band model at its level and
 * the history stays the last voice frame's. */
static void
test_consecutive_silence_frames(void) {
    struct stream s;
    stream_into_silence(&s, k_voice_reach, 0);
    const mbe_parms history = s.prev;
    char silence[49];
    unpack_bytes(silence, k_dvsi_silence_bytes);
    double level[4];
    for (int i = 0; i < 4; ++i) {
        stream_frame(&s, silence, 0, 0);
        assert(s.result.flags == (MBE_PROCESS_FLAG_C0_VALID | MBE_PROCESS_FLAG_SILENCE));
        assert(s.prev_enh.L == 15);
        assert(float_bits_equal(s.prev_enh.PHIl[0], k_mark_previous_held));
        assert(history_equal(&s.prev, &history));
        /* From the second on, its second half: the filter over time has rung
         * out the fade of the first by then. */
        level[i] = (i == 0) ? rms(s.out) : sqrt(span_energy(s.out, 80, 160) / 80.0);
        /* From the second on, nothing voiced is left to run on. */
        assert(i == 0 || float_bits_equal(s.prev_enh.noiseOverlap[0], 0.0f));
    }
    (void)history;
    /* The first fades the voice frame out; the others hold the silence level. */
    assert(level[1] < 0.05 * level[0]);
    for (int i = 2; i < 4; ++i) {
        assert(level[i] > 0.5 * level[1] && level[i] < 2.0 * level[1]);
    }
    (void)level;
}

/* A silence frame right after init leaves the spec initial history (L = 15, gamma = 0). */
static void
test_silence_first_after_init(void) {
    struct stream s;
    char silence[49];
    unpack_bytes(silence, k_dvsi_silence_bytes);

    stream_init(&s);
    stream_frame(&s, silence, 0, 0);
    assert(has_flag(&s, MBE_PROCESS_FLAG_SILENCE));
    assert(s.prev.L == 15);
    assert(float_bits_equal(s.prev.gamma, 0.0f));
    for (int l = 1; l <= s.prev.L; ++l) {
        assert(float_bits_equal(s.prev.log2Ml[l], 0.0f));
    }
    assert(fabsf(s.cur.gamma - k_dg_b2_1) < 1e-6f);
}

/* 5.6: a repeat or erasure after silence repeats the 15-band silence model, not the last voice frame. */
static void
test_repeat_after_silence_repeats_silence(void) {
    struct stream s;
    char silence[49];
    char erasure[49];
    unpack_bytes(silence, k_dvsi_silence_bytes);
    pack_b(erasure, k_erasure);

    stream_init(&s);
    stream_frame_b(&s, k_voice_loud, 0, 0);
    const mbe_parms history = s.prev;
    stream_frame(&s, silence, 0, 0);
    const mbe_parms silent = s.prev_enh;

    stream_frame_b(&s, k_voice_next, 4, 0);
    assert(has_flag(&s, MBE_PROCESS_FLAG_REPEAT));
    assert(!has_flag(&s, MBE_PROCESS_FLAG_SILENCE));
    assert(s.cur.L == 15);
    assert(fabsf(s.cur.w0 - (float)(2.0 * M_PI / 32.0)) < 1e-6f);
    assert(history_equal(&s.prev, &history));
    for (int l = 1; l <= 15; ++l) {
        assert(s.cur.Vl[l] == 0);
        assert(float_bits_equal(s.cur.Ml[l], silent.Ml[l]));
    }

    stream_frame(&s, erasure, 0, 0);
    assert(has_flag(&s, MBE_PROCESS_FLAG_ERASURE));
    assert(s.cur.L == 15);
    assert(history_equal(&s.prev, &history));
}

/* A result carrying the new SILENCE flag is accepted when passed back in. */
static void
test_silence_flag_round_trip(void) {
    struct stream s;
    char silence[49];
    char with_flag[64];
    char without_flag[64];
    unpack_bytes(silence, k_dvsi_silence_bytes);

    stream_init(&s);
    stream_frame(&s, silence, 0, 0);
    assert(has_flag(&s, MBE_PROCESS_FLAG_SILENCE));
    mbe_formatProcessResult(with_flag, sizeof(with_flag), &s.result);
    mbe_process_result plain = s.result;
    plain.flags &= ~MBE_PROCESS_FLAG_SILENCE;
    mbe_formatProcessResult(without_flag, sizeof(without_flag), &plain);
    assert(strcmp(with_flag, without_flag) == 0);

    const int rc = mbe_processAmbe2450Dataf(s.out, &s.result, silence, &s.cur, &s.prev, &s.prev_enh);
    assert(rc >= 0);
    (void)rc;
    assert(has_flag(&s, MBE_PROCESS_FLAG_SILENCE));
}

/*
 * 5.6 step 3: a repeat synthesizes the copied model unchanged. Smoothing it
 * again changed its voicing on this sequence before the fix; this frame's
 * error accounting and noise state must still advance.
 */
static void
test_repeat_preserves_model(void) {
    static const int voice[9] = {60, 6, 20, 200, 90, 17, 11, 3, 6};
    struct stream s;
    stream_init(&s);
    for (int i = 0; i < 8; ++i) {
        stream_frame_b(&s, voice, 0, 0);
    }
    const mbe_parms model = s.prev_enh;

    for (int r = 0; r < 2; ++r) {
        const float seed_before = s.prev_enh.noiseSeed;
        const float er_before = s.prev.errorRate;
        stream_frame_b(&s, voice, 4, 3);
        assert(has_flag(&s, MBE_PROCESS_FLAG_REPEAT));
        assert(!has_flag(&s, MBE_PROCESS_FLAG_MUTE));
        assert(s.cur.L == model.L);
        assert(float_bits_equal(s.cur.w0, model.w0));
        for (int l = 1; l <= model.L; ++l) {
            assert(s.cur.Vl[l] == model.Vl[l]);
            assert(float_bits_equal(s.cur.Ml[l], model.Ml[l]));
        }
        assert(fabsf(s.prev.errorRate - ((0.95f * er_before) + (0.001064f * 7.0f))) < 1e-7f);
        assert(!float_bits_equal(s.prev_enh.noiseSeed, seed_before));
        (void)er_before;
        (void)seed_before;
    }
}

/*
 * The frame after a tone starts from silence (not in TIA-102.BABA-1): it is
 * synthesized from the speech model kept through the tone, as the frame after
 * a mute is, and the tone goes on from its phases, fading out over the first
 * 80 samples, added on top; the sum is limited. This holds with or without a
 * mute before the tone, and after lost frames that repeated the tone (whose
 * phases the tail continues from). The frame after it continues as any does.
 */
static void
test_frame_after_tone(void) {
    char erasure[49];
    char voice[49];
    char tone[49];
    pack_b(erasure, k_erasure);
    pack_b(voice, k_voice_next);
    pack_tone(tone, 7);

    for (int k = 0; k < 4; ++k) {
        const int lost_after = k & 1;
        const int mute_before = (k >> 1) & 1;
        struct stream s, released;
        stream_init(&s);
        for (int i = 0; i < 8; ++i) {
            stream_frame(&s, voice, 0, 0);
        }
        for (int i = 0; mute_before && i < 4; ++i) {
            stream_frame(&s, erasure, 0, 0);
        }
        assert(has_flag(&s, MBE_PROCESS_FLAG_MUTE) == mute_before);
        const mbe_parms kept = s.prev_enh;
        stream_frame(&s, tone, 0, 0);
        assert(has_flag(&s, MBE_PROCESS_FLAG_TONE));
        assert(!has_flag(&s, MBE_PROCESS_FLAG_MUTE));
        assert(model_equal(&s.prev_enh, &kept));
        for (int i = 0; lost_after && i < 2; ++i) {
            stream_frame(&s, erasure, 0, 0);
            assert(has_flag(&s, MBE_PROCESS_FLAG_REPEAT) && s.prev_enh.Vl[0] == tone_word(7));
        }
        float tail[160], speech[160], want[160];
        mbe_parms model;
        tail_reference(tail, tone, &s.cur);
        const struct stream before = s;
        stream_frame(&s, voice, 0, 0);
        assert(s.result.flags == MBE_PROCESS_FLAG_C0_VALID);
        frame_reference_out(speech, &model, &before, voice, &s, MBE_SYNTHESIS_FROM_SILENCE, MBE_OUTPUT_UNLIMITED);
        r33_output(want, speech, tail, &before.prev_enh);
        assert(close_mix(s.out, want, speech, tail, 0, 160));
        assert(!tones_sound() || peak_abs(tail) > 1000.0f);
        assert(model_equal(&s.prev_enh, &model));
        assert(s.prev_enh.Vl[0] == 0 && s.cur.Vl[0] == 0);
        assert(s.cur.repeatCount == 0);
        released = s;
        stream_frame(&s, voice, 0, 0);
        frame_reference_out(speech, &model, &released, voice, &s, MBE_SYNTHESIS_CONTINUES, MBE_OUTPUT_UNLIMITED);
        r33_output(want, speech, NULL, &released.prev_enh);
        assert(close_to(s.out, want, 0, 160));
    }
}

/* ---- Mutes, as DVSI's decoder plays them ---- */

/* A settled stream ending with a frame of `last`. */
static void
stream_settled(struct stream* s, const int last[9]) {
    stream_init(s);
    for (int i = 0; i < 8; ++i) {
        stream_frame_b(s, k_voice_next, 0, 0);
    }
    stream_frame_b(s, last, 0, 0);
}

/* The pulse phase a synthesized frame leaves (noiseOverlap after the pulse
 * count and the pulses kept; mbe_subframe.c). */
static double
pulse_phase_of(const mbe_parms* mp) {
    return (double)mp->noiseOverlap[1 + MBE_PULSE_HISTORY];
}

/* a - b in cycles, wrapped to [-0.5, 0.5). */
static double
cycles_between(double a, double b) {
    const double d = a - b;
    return d - floor(d + 0.5);
}

/* Cycles of pitch w0 (radians per sample) over n samples. */
static double
cycles_over(float w0, double n) {
    return (double)w0 * n / (2.0 * M_PI);
}

/* The rows whose halves DVSI's decoder voices apart, as pitch code 60 frames. */
static const int k_vuv_row13[9] = {60, 13, 20, 200, 90, 17, 11, 3, 6};
static const int k_vuv_row15[9] = {60, 15, 20, 200, 90, 17, 11, 3, 6};
static const int k_vuv_row17[9] = {60, 17, 20, 200, 90, 17, 11, 3, 6};

/*
 * V/UV rows 13, 15 and 17 through the decoder: the frame's own voicing is
 * row 13's and 15's columns 0-2 and row 17's none (Annex B), and its
 * mid-frame model voices columns 0-1 (row 13), none (row 15) and column 0
 * (row 17), at the mid-frame model's own harmonics (a harmonic voiced when its
 * frequency, or 250 Hz above it, lies in a voiced column), after a voiced
 * frame and after an unvoiced one alike; every other row takes its voicing
 * at mid-frame from the frames around it (row 10, row 13's own pattern, voices
 * columns 0-2 there).
 */
static void
test_rows_13_15_17_mid_voicing(void) {
    static const int rows[4] = {13, 15, 17, 10};
    static const int before_rows[2] = {3, 16};
    for (int r = 0; r < 4; ++r) {
        for (int k = 0; k < 2; ++k) {
            mbe_parms prev, cur, history, enhanced;
            int b[9] = {60, before_rows[k], 20, 200, 90, 17, 11, 3, 6};
            char d[49];
            mbe_initMbeParms(&prev, &history, &enhanced);
            pack_b(d, b);
            const int before_kind = mbe_decodeAmbe2450Parms(d, &prev, &history);
            assert(before_kind == MBE_AMBE2450_FRAME_VOICE);
            (void)before_kind;
            b[0] = 56;
            b[1] = rows[r];
            pack_b(d, b);
            cur = prev;
            const int kind = mbe_decodeAmbe2450Parms(d, &cur, &history);
            assert(kind == MBE_AMBE2450_FRAME_VOICE);
            (void)kind;
            const double f0 = (double)cur.w0 * 8000.0 / (2.0 * M_PI);
            for (int l = 1; l <= cur.L; ++l) {
                const int own = (rows[r] != 17) && ((double)l * f0 < 1500.0);
                assert(cur.Vl[l] == own);
            }
            struct mbe_subframe_model mid;
            mbe_subframe_mid_model(&prev, &cur, mbe_voicing_onset_delay(&cur) != 0, MBE_SYNTHESIS_CONTINUES,
                                   MBE_VOICED_SYNTHESIS_DVSI_AMBE2450, &mid);
            const double mid_f0 = (double)mid.w0 * 8000.0 / (2.0 * M_PI);
            const double top = (rows[r] == 13) ? 1000.0 : ((rows[r] == 17) ? 500.0 : 0.0);
            for (int l = 1; l <= mid.L; ++l) {
                const double hz = (double)l * mid_f0;
                assert(fabs(hz - 500.0) > 2.0 && fabs(hz - 1000.0) > 2.0 && fabs(hz - 1500.0) > 2.0);
                if (rows[r] == 10) {
                    /* From this frame's voicing (or, after a voiced frame, its nearest harmonic's). */
                    const int nearest = (int)floor((hz / f0) + 0.5);
                    assert(mid.voiced[l] == ((nearest <= cur.L) ? cur.Vl[nearest < 1 ? 1 : nearest] : cur.Vl[cur.L]));
                } else {
                    assert(mid.voiced[l] == (hz < top));
                }
            }
        }
    }
}

/*
 * Row 15 after a voiced frame: the pulse train is not restarted; with no
 * voiced band at mid-frame it runs through the first subframe at the previous
 * frame's pitch and through the second at this frame's. After a row-17 frame
 * (no voiced band of its own) a row-15 frame starts a new train at mid-frame.
 */
static void
test_row15_keeps_the_train(void) {
    struct stream s;
    stream_settled(&s, k_voice_loud);
    const double before = pulse_phase_of(&s.prev_enh);
    const float last = s.prev_enh.w0;
    stream_frame_b(&s, k_vuv_row15, 0, 0);
    assert(mbe_frame_mark(&s.prev_enh) == MBE_FRAME_MARK_LATE_ONSET);
    const double want = before + cycles_over(last, 80.0) + cycles_over(s.prev_enh.w0, 80.0);
    assert(fabs(cycles_between(pulse_phase_of(&s.prev_enh), want)) < 1e-4);

    stream_settled(&s, k_voice_loud);
    stream_frame_b(&s, k_vuv_row17, 0, 0);
    assert(mbe_frame_mark(&s.prev_enh) == MBE_FRAME_MARK_MID_COLUMN_0);
    stream_frame_b(&s, k_vuv_row15, 0, 0);
    assert(fabs(cycles_between(pulse_phase_of(&s.prev_enh), cycles_over(s.prev_enh.w0, 80.0))) < 1e-4);
}

/*
 * A lost frame after a frame of row 13, 15 or 17 repeats its model with the
 * model's own voicing through the frame: the repeat plays as the same model
 * without the row's mark, which the repeat does not keep, and not as the
 * row's first half would play it.
 */
static void
test_repeat_of_rows_13_15_17(void) {
    const int* rows[3] = {k_vuv_row13, k_vuv_row15, k_vuv_row17};
    char erasure[49];
    pack_b(erasure, k_erasure);
    for (int r = 0; r < 3; ++r) {
        struct stream s;
        float want[160], marked[160];
        stream_settled(&s, k_voice_loud);
        stream_frame_b(&s, rows[r], 0, 0);
        assert(mbe_frame_mark(&s.prev_enh) != MBE_FRAME_MARK_NONE);
        struct stream before = s;
        repeat_reference(marked, &before, MBE_SYNTHESIS_CONTINUES);
        mbe_set_frame_mark(&before.prev_enh, MBE_FRAME_MARK_NONE);
        repeat_reference(want, &before, MBE_SYNTHESIS_CONTINUES);
        stream_frame(&s, erasure, 0, 0);
        assert(has_flag(&s, MBE_PROCESS_FLAG_REPEAT) && !has_flag(&s, MBE_PROCESS_FLAG_MUTE));
        assert(close_to(s.out, want, 0, 160));
        assert(!close_to(s.out, marked, 0, 160));
        assert(mbe_frame_mark(&s.prev_enh) == MBE_FRAME_MARK_NONE);
    }
}

/*
 * A tone frame right after a frame of row 13, 15 or 17: the speech that the
 * tone's first 80 samples fade out is the last frame repeated, as a lost frame
 * repeats it, with the repeated model's own voicing through the frame, not the
 * row's mid-frame voicing (the row's mark does not go with the repeat): the
 * tone's first frame plays exactly as after the same frame without the mark,
 * and the repeat with the mark kept would play otherwise.
 */
static void
test_tone_after_rows_13_15_17(void) {
    const int* rows[3] = {k_vuv_row13, k_vuv_row15, k_vuv_row17};
    char tone[49];
    pack_tone(tone, 7);
    for (int r = 0; r < 3; ++r) {
        struct stream s, unmarked;
        float marked[160], plain[160];
        stream_settled(&s, k_voice_loud);
        stream_frame_b(&s, rows[r], 0, 0);
        assert(mbe_frame_mark(&s.prev_enh) != MBE_FRAME_MARK_NONE);
        unmarked = s;
        mbe_set_frame_mark(&unmarked.prev_enh, MBE_FRAME_MARK_NONE);
        repeat_reference_out(marked, &s, MBE_SYNTHESIS_CONTINUES, MBE_OUTPUT_UNLIMITED);
        repeat_reference_out(plain, &unmarked, MBE_SYNTHESIS_CONTINUES, MBE_OUTPUT_UNLIMITED);
        assert(!close_to(marked, plain, 0, 80));
        stream_frame(&s, tone, 0, 0);
        stream_frame(&unmarked, tone, 0, 0);
        assert(has_flag(&s, MBE_PROCESS_FLAG_TONE) && has_flag(&unmarked, MBE_PROCESS_FLAG_TONE));
        assert(float_array_bits_equal(s.out, unmarked.out, 160));
    }
}

/*
 * Row 17 then row 16: row 17 has no voiced band of its own, so the row-16
 * frame after it (no voiced band, no mark) starts no pulse and keeps none.
 */
static void
test_row17_then_row16(void) {
    static const int row16[9] = {60, 16, 20, 200, 90, 17, 11, 3, 6};
    struct stream s;
    stream_settled(&s, k_voice_loud);
    stream_frame_b(&s, k_vuv_row17, 0, 0);
    assert(s.prev_enh.noiseOverlap[0] > 0.0f);
    stream_frame_b(&s, row16, 0, 0);
    assert(float_bits_equal(s.prev_enh.noiseOverlap[0], 0.0f));
    assert(float_bits_equal((float)pulse_phase_of(&s.prev_enh), 0.0f));
}

/*
 * A caller's state can hold any frame mark, and rate 33 plays P25's
 * (MBE_FRAME_MARK_ONSET_COLUMNS) as none: settled speech, the last frame
 * played or the history or both so marked, then a lost frame or a tone's first
 * frame (each repeats the last frame played) and a voice frame play as the
 * same stream with no mark there.
 */
static void
test_p25_mark_in_state(void) {
    char erasure[49], tone[49], voice[49];
    pack_b(erasure, k_erasure);
    pack_tone(tone, 7);
    pack_b(voice, k_voice_next);
    const char* nexts[2] = {erasure, tone};
    for (int n = 0; n < 2; ++n) {
        for (int target = 0; target < 3; ++target) {
            struct stream s[2];
            float out[2][320];
            stream_settled(&s[0], k_voice_loud);
            s[1] = s[0];
            for (int k = 0; k < 2; ++k) {
                const enum mbe_frame_mark mark = (k == 0) ? MBE_FRAME_MARK_NONE : MBE_FRAME_MARK_ONSET_COLUMNS;
                if (target != 1) {
                    mbe_set_frame_mark(&s[k].prev_enh, mark);
                }
                if (target != 0) {
                    mbe_set_frame_mark(&s[k].prev, mark);
                }
                stream_frame(&s[k], nexts[n], 0, 0);
                memcpy(out[k], s[k].out, sizeof(s[k].out));
                stream_frame(&s[k], voice, 0, 0);
                memcpy(out[k] + 160, s[k].out, sizeof(s[k].out));
            }
            assert(float_array_bits_equal(out[0], out[1], 320));
        }
    }
}

/* The output a first muted frame plays over the last synthesized frame
 * `last`: its fade plus the mute noise, through the filter over time from the
 * state `last` stored, limited (r33_output()). */
static void
faded_mute_reference(float want[160], const mbe_parms* last, mbe_parms* faded) {
    float noise[160], fade[160];
    fade_reference(fade, last, faded);
    mute_noise_reference(noise);
    r33_output_sum(want, fade, noise, last);
}

/*
 * The fade, against a twin stream that repeats the last frame instead: the
 * last frame here is voiced in every band and leaves no unvoiced overlap, so
 * its repeat is its harmonics held, and the first muted frame is that repeat
 * times (1 - n / 80) over the first 80 samples, plus the noise, and the noise
 * alone after them, both through the filter over time from the same state (the
 * twin's repeat is its rendering, repeat_reference_out(), through it); at the
 * repeat limit and at an error-rate mute.
 */
static void
test_mute_fades_the_last_frame(void) {
    char erasure[49];
    float noise[160];
    pack_b(erasure, k_erasure);
    mute_noise_reference(noise);

    for (int by_rate = 0; by_rate < 2; ++by_rate) {
        struct stream s;
        stream_settled(&s, k_voice_reach);
        if (by_rate) {
            s.prev.errorRate = 0.2f;
        } else {
            s.prev.repeatCount = MBE_MAX_FRAME_REPEATS - 1;
        }
        struct stream twin = s;
        const struct stream start = s;
        twin.prev.errorRate = 0.0f;
        twin.prev.repeatCount = 0;
        float repeat[160], want[160];
        repeat_reference_out(repeat, &start, MBE_SYNTHESIS_CONTINUES, MBE_OUTPUT_UNLIMITED);
        stream_frame(&twin, erasure, 0, 0);
        assert(!has_flag(&twin, MBE_PROCESS_FLAG_MUTE));
        r33_output(want, repeat, NULL, &start.prev_enh);
        assert(close_to(twin.out, want, 0, 160));
        stream_frame(&s, erasure, 0, 0);
        assert(has_flag(&s, MBE_PROCESS_FLAG_MUTE));

        for (int n = 0; n < 160; ++n) {
            const float gain = (n < 80) ? 1.0f - ((float)n / 80.0f) : 0.0f;
            repeat[n] = noise[n] + (gain * repeat[n]);
        }
        r33_output(want, repeat, NULL, &start.prev_enh);
        double residual = 0.0, energy = 0.0;
        for (int n = 0; n < 160; ++n) {
            const double r = (double)s.out[n] - (double)want[n];
            residual += r * r;
            energy += (n < 80) ? (double)twin.out[n] * (double)twin.out[n] : 0.0;
        }
        assert(energy > 80.0 * 50.0 * 50.0);
        assert(residual < 1e-4 * energy);
        (void)residual;
        (void)energy;
    }
}

/*
 * The first muted frame plays the last synthesized frame fading out, whatever
 * that frame was and whatever mutes: a voice frame muted by the error rate, a
 * silence frame muted by it, an invalid frame muted by it after a repeat, and
 * the 4th invalid frame after three repeats. A valid voice or silence frame
 * becomes the kept model as its unheard synthesis leaves it; an invalid frame
 * keeps the repeated model. Either way the noise generator runs one frame.
 */
static void
test_mute_onsets(void) {
    char voice[49], silence[49], erasure[49];
    pack_b(voice, k_voice_next);
    unpack_bytes(silence, k_dvsi_silence_bytes);
    pack_b(erasure, k_erasure);

    for (int kind = 0; kind < 4; ++kind) {
        struct stream s;
        float want[160];
        mbe_parms faded, own;
        stream_settled(&s, k_voice_loud);
        if (kind >= 2) {
            stream_frame(&s, erasure, 0, 0);
            assert(has_flag(&s, MBE_PROCESS_FLAG_REPEAT) && !has_flag(&s, MBE_PROCESS_FLAG_MUTE));
        }
        if (kind == 3) {
            stream_frame(&s, erasure, 0, 0);
            stream_frame(&s, erasure, 0, 0);
        } else {
            s.prev.errorRate = 0.2f;
        }
        const struct stream before = s;
        const char* frame = (kind == 0) ? voice : ((kind == 1) ? silence : erasure);
        float noise[160];
        faded_mute_reference(want, &before.prev_enh, &faded);
        mute_noise_reference(noise);
        stream_frame(&s, frame, 0, 0);
        assert(close_to(s.out, want, 0, 160));
        (void)noise;
        assert(peak_abs(want) > 5.0f);
        assert(has_flag(&s, MBE_PROCESS_FLAG_SILENCE) == (kind == 1));
        assert(has_flag(&s, MBE_PROCESS_FLAG_REPEAT) == (kind >= 2));
        if (kind < 2) {
            own_model_reference(&own, &before, frame, &s);
            assert_muted_state(&s, &own, before.prev_enh.noiseSeed);
            assert(s.cur.repeatCount == 0);
        } else {
            assert_muted_state(&s, &before.prev_enh, before.prev_enh.noiseSeed);
            assert(pulse_state_matches(s.prev_enh.noiseOverlap, faded.noiseOverlap));
            assert(s.cur.repeatCount == ((kind == 3) ? MBE_MAX_FRAME_REPEATS : 2));
        }
        assert(s.prev.repeatCount == s.cur.repeatCount);
        if (kind != 0) {
            assert(history_equal(&s.prev, &before.prev));
        }
    }
}

/*
 * A mute after a silence frame fades the silence model out over the first
 * 80 samples, as after any frame: voice, a silence frame, three erasures
 * repeating it, then the 4th; and voice, a silence frame, then a voice frame
 * the error rate mutes. The faded copy carries no frame mark, so the silence
 * frame's mark (hold the model before to mid-frame) cannot carry the model at
 * full level into the second half: there the filter over time rings the fade
 * out under the mute noise, under a hundredth of the first half's energy, and
 * the frame is the fade against the reference plus the noise, through the
 * filter. The same after a V/UV row-15 frame, whose
 * late-onset mark the fade does not depend on either. The kept model keeps a
 * silence frame's mark; a row-15 frame's goes with no repeat of it (a repeat
 * plays the repeated model's own voicing through), so after the erasures the
 * kept model carries none.
 */
static void
test_mute_after_silence_frame(void) {
    char silence[49], erasure[49], voice[49];
    unpack_bytes(silence, k_dvsi_silence_bytes);
    pack_b(erasure, k_erasure);
    pack_b(voice, k_voice_next);
    static const int k_row15[9] = {60, 15, 20, 200, 90, 17, 11, 3, 6};
    for (int k = 0; k < 4; ++k) {
        const int by_rate = k & 1;
        const int row15 = k >> 1;
        struct stream s;
        float want[160];
        mbe_parms faded;
        float repeat_peak = 0.0f;
        stream_settled(&s, k_voice_loud);
        if (row15) {
            stream_frame_b(&s, k_row15, 0, 0);
        } else {
            stream_frame(&s, silence, 0, 0);
            assert(has_flag(&s, MBE_PROCESS_FLAG_SILENCE));
        }
        const float mark = s.prev_enh.PHIl[0];
        if (by_rate) {
            repeat_peak = peak_abs(s.out);
            s.prev.errorRate = 0.2f;
        } else {
            for (int i = 0; i < 3; ++i) {
                stream_frame(&s, erasure, 0, 0);
                assert(has_flag(&s, MBE_PROCESS_FLAG_REPEAT) && !has_flag(&s, MBE_PROCESS_FLAG_MUTE));
                repeat_peak = peak_abs(s.out);
            }
        }
        const struct stream before = s;
        float noise[160];
        faded_mute_reference(want, &before.prev_enh, &faded);
        mute_noise_reference(noise);
        stream_frame(&s, by_rate ? voice : erasure, 0, 0);
        assert(has_flag(&s, MBE_PROCESS_FLAG_MUTE));
        assert(close_to(s.out, want, 0, 160));
        (void)noise;
        assert(span_energy(s.out, 80, 160) < 0.01 * span_energy(s.out, 0, 80));
        assert(peak_abs(s.out) <= 1.5f * repeat_peak);
        assert(peak_abs(s.out) * 7.0f > 2.0f * MBE_AMBE_MUTE_NOISE_AMPLITUDE);
        /* The kept model keeps a silence frame's mark, not a row's. */
        if (!by_rate) {
            assert(float_bits_equal(mark, row15 ? 80.0f : k_mark_previous_held));
            assert(float_bits_equal(s.prev_enh.PHIl[0], row15 ? 0.0f : mark));
        }
    }
}

/*
 * A mute while a tone sounds: the tone goes on from its phases and fades out
 * over the first 80 samples, added to the mute noise, which does not fade.
 * The tone is no longer held; the voice frame muted here becomes the kept
 * model, and the noise generator runs one frame.
 */
static void
test_mute_fades_a_held_tone(void) {
    struct stream s;
    char tone[49], voice[49];
    float tail[160], noise[160];
    pack_tone(tone, 7);
    pack_b(voice, k_voice_next);
    stream_settled(&s, k_voice_loud);
    stream_frame(&s, tone, 0, 0);
    assert(s.prev_enh.Vl[0] == tone_word(7));
    s.prev.errorRate = 0.2f;
    const struct stream before = s;
    tail_reference(tail, tone, &before.cur);
    mute_noise_reference(noise);
    stream_frame(&s, voice, 0, 0);
    assert(has_flag(&s, MBE_PROCESS_FLAG_MUTE) && !has_flag(&s, MBE_PROCESS_FLAG_TONE));
    float want[160];
    r33_output(want, noise, tail, &before.prev_enh);
    assert(close_mix(s.out, want, tail, noise, 0, 160));
    assert(!tones_sound() || peak_abs(tail) > 100.0f);
    mbe_parms own;
    own_model_reference(&own, &before, voice, &s);
    assert_muted_state(&s, &own, before.prev_enh.noiseSeed);
}

/* A mute as the very first frame plays the noise alone: nothing was played to
 * fade. The noise generator still runs one frame, from its start. */
static void
test_mute_first_frame(void) {
    char voice[49], erasure[49];
    float noise[160];
    pack_b(voice, k_voice_next);
    pack_b(erasure, k_erasure);
    mute_noise_reference(noise);
    for (int invalid = 0; invalid < 2; ++invalid) {
        struct stream s;
        stream_init(&s);
        /* AMBE state from the start, so that the error state below holds. */
        s.prev.mutingThreshold = MBE_MUTING_THRESHOLD_AMBE;
        if (invalid) {
            s.prev.repeatCount = MBE_MAX_FRAME_REPEATS - 1;
        } else {
            s.prev.errorRate = 0.2f;
        }
        const mbe_parms enh_before = s.prev_enh;
        float want[160];
        r33_output(want, noise, NULL, &enh_before);
        stream_frame(&s, invalid ? erasure : voice, 0, 0);
        assert(has_flag(&s, MBE_PROCESS_FLAG_MUTE));
        assert(matches_reference(s.out, want, 160));
        assert(s.prev_enh.Vl[0] == W_AFRESH && s.cur.Vl[0] == 0);
        assert(overlap_cleared(&s.prev_enh));
        assert(float_bits_equal(s.prev_enh.noiseSeed, generator_after(-1.0f, 1)));
        if (invalid) {
            assert(model_equal(&s.prev_enh, &enh_before));
        } else {
            /* The voice frame's own model, which also became the history. */
            assert(s.prev_enh.L == s.prev.L && float_bits_equal(s.prev_enh.w0, s.prev.w0));
            assert(s.prev_enh.L != enh_before.L);
        }
    }
}

/* ---- The frame after a mute or a tone starts from silence ---- */

static double
span_difference(const float* a, const float* b, int from, int to) {
    double acc = 0.0;
    for (int n = from; n < to; ++n) {
        acc += ((double)a[n] - (double)b[n]) * ((double)a[n] - (double)b[n]);
    }
    return acc;
}

/*
 * The frame `d` released after the stream's mute, and the frame after it:
 * the first is synthesized from the kept model, starting from silence (its
 * rendering's sample 0 is 0, before the filter over time, which rings out
 * the mute's noise over it), and consumes the request; the second continues
 * from it as any frame does. Both against renderings from the same state.
 * `released` receives the stream after the first.
 */
static void
assert_release(struct stream* s, const char d[49], struct stream* released) {
    const struct stream before = *s;
    float want[160], next_want[160], rendering[160];
    mbe_parms model, next_model;
    assert(start_of(&before) == MBE_SYNTHESIS_FROM_SILENCE);
    stream_frame(s, d, 0, 0);
    assert(!has_flag(s, MBE_PROCESS_FLAG_MUTE) && !has_flag(s, MBE_PROCESS_FLAG_REPEAT));
    frame_reference(want, &model, &before, d, s, MBE_SYNTHESIS_FROM_SILENCE);
    frame_reference_out(rendering, &next_model, &before, d, s, MBE_SYNTHESIS_FROM_SILENCE, MBE_OUTPUT_UNLIMITED);
    assert(close_to(s->out, want, 0, 160));
    assert(fabsf(rendering[0]) < 1e-6f);
    assert(span_energy(want, 0, 160) > 160.0);
    assert(model_equal(&s->prev_enh, &model));
    assert(pulse_state_matches(s->prev_enh.noiseOverlap, model.noiseOverlap));
    assert(s->prev_enh.Vl[0] == 0 && s->cur.Vl[0] == 0);
    assert(float_bits_equal(s->prev_enh.noiseSeed, generator_after(before.prev_enh.noiseSeed, 1)));

    *released = *s;
    stream_frame(s, d, 0, 0);
    frame_reference(next_want, &next_model, released, d, s, MBE_SYNTHESIS_CONTINUES);
    assert(close_to(s->out, next_want, 0, 160));
    assert(s->prev_enh.Vl[0] == 0);
}

/* Frames to release into: voiced in every column, all unvoiced, a silence
 * frame (which, the kept model not having been heard, holds nothing: it rises
 * from silence to its own model), and a V/UV row-15 frame (a late onset after
 * an unvoiced kept model). */
static void
release_frame(char d[49], int kind) {
    static const int k_row15[9] = {60, 15, 20, 200, 90, 17, 11, 3, 6};
    if (kind == 2) {
        unpack_bytes(d, k_dvsi_silence_bytes);
    } else {
        pack_b(d, (kind == 0) ? k_voice_reach : ((kind == 1) ? k_voice_unvoiced : k_row15));
    }
}

/*
 * After the repeat limit's mute: the kept model is the repeated one, and the
 * frame heard again starts from silence with it, whatever the frame is. A
 * second muted frame changes nothing of that.
 */
static void
test_release_after_repeat_mute(void) {
    char erasure[49], d[49];
    pack_b(erasure, k_erasure);
    for (int kind = 0; kind < 4; ++kind) {
        for (int mutes = 1; mutes <= 2; ++mutes) {
            struct stream s, released;
            stream_settled(&s, (kind == 3) ? k_voice_unvoiced : k_voice_loud);
            const mbe_parms repeated = s.prev_enh;
            for (int i = 0; i < 3 + mutes; ++i) {
                stream_frame(&s, erasure, 0, 0);
            }
            assert(has_flag(&s, MBE_PROCESS_FLAG_MUTE));
            assert(model_equal(&s.prev_enh, &repeated));
            release_frame(d, kind);
            assert_release(&s, d, &released);
        }
    }
}

/*
 * After an error-rate mute the kept model is the last muted valid frame's own
 * model, not the one heard before the mute: the muted frames here differ from
 * the frames before them in pitch and level, and the frame heard again plays
 * the rendering from the muted frame's model, which differs from the one from
 * the model heard before the mute in its first half already. A silence frame
 * plays the same from either: it holds no model that was not heard.
 */
static void
test_release_after_error_rate_mute(void) {
    char muted_voice[49], d[49];
    pack_b(muted_voice, k_voice_loud);
    for (int kind = 0; kind < 4; ++kind) {
        struct stream s, released;
        stream_settled(&s, k_voice_next);
        const mbe_parms heard = s.prev_enh;
        for (int i = 0; i < 2; ++i) {
            mbe_parms own;
            s.prev.errorRate = 0.2f;
            const struct stream before = s;
            stream_frame(&s, muted_voice, 0, 0);
            own_model_reference(&own, &before, muted_voice, &s);
            assert_muted_state(&s, &own, before.prev_enh.noiseSeed);
        }
        assert(s.prev_enh.L != heard.L);
        s.prev.errorRate = 0.0f;
        release_frame(d, kind);
        struct stream other = s;
        other.prev_enh = heard;
        other.prev_enh.noiseSeed = s.prev_enh.noiseSeed;
        other.prev_enh.Vl[0] = s.prev_enh.Vl[0];
        memset(other.prev_enh.previousUw, 0, sizeof(other.prev_enh.previousUw));
        /* The filter's delays the stream carries: those of the frames heard. */
        memcpy(&other.prev_enh.noiseOverlap[MBE_HIGHPASS_SLOT], &s.prev_enh.noiseOverlap[MBE_HIGHPASS_SLOT],
               MBE_HIGHPASS_SLOTS * sizeof(float));
        const struct stream at_release = s;
        assert_release(&s, d, &released);

        float from_kept[160], from_heard[160];
        mbe_parms scratch;
        frame_reference(from_kept, &scratch, &at_release, d, &released, MBE_SYNTHESIS_FROM_SILENCE);
        frame_reference(from_heard, &scratch, &other, d, &released, MBE_SYNTHESIS_FROM_SILENCE);
        if (kind == 2) {
            assert(close_to(from_kept, from_heard, 0, 160));
        } else {
            assert(span_difference(from_kept, from_heard, 0, 80) > 0.05 * span_energy(from_kept, 0, 80));
        }
    }
}

/*
 * A silence frame right after a mute or a tone: a silence frame holds the
 * model heard before it to mid-frame, but the kept model was not heard, so
 * from silence the frame rises to its own (quiet) model instead of playing the
 * loud speech from before the mute or the tone. After loud voiced speech and
 * a repeat-limit mute, an error-rate mute or a tone, the silence frame is the
 * from-silence rendering (plus the tone's tail after a tone) and stays within
 * a small multiple of a steady silence frame's peak.
 */
static void
test_silence_frame_after_mute_or_tone(void) {
    char silence[49], erasure[49], voice[49], tone[49];
    unpack_bytes(silence, k_dvsi_silence_bytes);
    pack_b(erasure, k_erasure);
    pack_b(voice, k_voice_loud);
    pack_tone(tone, 7);

    /* A steady silence frame after the same speech: the third in a row. */
    struct stream steady;
    stream_settled(&steady, k_voice_loud);
    const float loud_peak = peak_abs(steady.out);
    for (int i = 0; i < 3; ++i) {
        stream_frame(&steady, silence, 0, 0);
    }
    const float silence_peak = peak_abs(steady.out);
    assert(silence_peak > 0.0f && 30.0f * silence_peak < loud_peak);

    for (int kind = 0; kind < 3; ++kind) {
        struct stream s;
        float want[160], tail[160] = {0};
        mbe_parms model;
        stream_settled(&s, k_voice_loud);
        if (kind == 0) {
            for (int i = 0; i < 4; ++i) {
                stream_frame(&s, erasure, 0, 0);
            }
        } else if (kind == 1) {
            s.prev.errorRate = 0.2f;
            stream_frame(&s, voice, 0, 0);
            s.prev.errorRate = 0.0f;
        } else {
            stream_frame(&s, tone, 0, 0);
            tail_reference(tail, tone, &s.cur);
        }
        assert(has_flag(&s, (kind == 2) ? MBE_PROCESS_FLAG_TONE : MBE_PROCESS_FLAG_MUTE));
        const struct stream before = s;
        stream_frame(&s, silence, 0, 0);
        assert(s.result.flags == (MBE_PROCESS_FLAG_C0_VALID | MBE_PROCESS_FLAG_SILENCE));
        /* After a tone the frame mixes the tone's tail in after the filter,
         * and is limited after the sum. */
        float speech[160], limited_tail[160], filtered[160];
        frame_reference_out(speech, &model, &before, silence, &s, MBE_SYNTHESIS_FROM_SILENCE, MBE_OUTPUT_UNLIMITED);
        for (int n = 0; n < 160; ++n) {
            assert(fabsf(speech[n]) <= 3.0f * silence_peak);
            limited_tail[n] = tail[n];
        }
        r33_output(want, speech, tail, &before.prev_enh);
        r33_output(filtered, speech, NULL, &before.prev_enh);
        limit_sum(limited_tail, 160);
        assert(close_mix(s.out, want, speech, tail, 0, 160));
        /* Besides the tail (as the limit leaves it), only the quiet silence
         * model, through the filter (which also rings out what the mute or
         * the tone frame left). */
        const double rest = peak_of(filtered, 160);
        assert(rest <= 6.0 * (double)silence_peak);
        for (int n = 0; n < 160; ++n) {
            assert(fabs((double)s.out[n] - (double)limited_tail[n]) <= rest + 1e-3);
        }
        assert(s.prev_enh.Vl[0] == 0 && s.cur.Vl[0] == 0);
    }
}

/*
 * An invalid frame that is not muted while the request stands repeats the
 * kept model from silence and consumes the request: the frame after it
 * continues from the repeat.
 */
static void
test_repeat_after_mute_starts_from_silence(void) {
    char erasure[49], voice[49];
    pack_b(erasure, k_erasure);
    pack_b(voice, k_voice_next);
    struct stream s;
    stream_settled(&s, k_voice_loud);
    s.prev.errorRate = 0.2f;
    stream_frame(&s, voice, 0, 0);
    assert(has_flag(&s, MBE_PROCESS_FLAG_MUTE));
    s.prev.errorRate = 0.0f;
    const struct stream before = s;
    float want[160], next_want[160], rendering[160];
    mbe_parms model;
    repeat_reference(want, &before, MBE_SYNTHESIS_FROM_SILENCE);
    repeat_reference_out(rendering, &before, MBE_SYNTHESIS_FROM_SILENCE, MBE_OUTPUT_UNLIMITED);
    stream_frame(&s, erasure, 0, 0);
    assert(has_flag(&s, MBE_PROCESS_FLAG_REPEAT) && !has_flag(&s, MBE_PROCESS_FLAG_MUTE));
    assert(close_to(s.out, want, 0, 160));
    assert(fabsf(rendering[0]) < 1e-6f && span_energy(want, 0, 160) > 160.0);
    assert(model_equal(&s.prev_enh, &before.prev_enh));
    assert(s.prev_enh.Vl[0] == 0 && s.cur.Vl[0] == 0);
    assert(s.cur.repeatCount == 1);
    assert(float_bits_equal(s.prev_enh.noiseSeed, generator_after(before.prev_enh.noiseSeed, 1)));
    const struct stream repeated = s;
    stream_frame(&s, voice, 0, 0);
    frame_reference(next_want, &model, &repeated, voice, &s, MBE_SYNTHESIS_CONTINUES);
    assert(close_to(s.out, next_want, 0, 160));
}

/* ---- Lost frames and tones ---- */

/*
 * Table 9 lists ID 255 as a tone of zero amplitude; DVSI's decoder plays it as
 * a lost frame, as it does any unusable index. It classifies and decodes as an
 * erasure, and processes as an erasure flagged as a tone frame, a repeat of
 * the last frame: from parameter bits without C0 context at total errors 3,
 * 4 and 5, and from the hard and soft frame entry points (soft with
 * reliabilities that differ from bit to bit). The repeat criteria still come
 * first: without C0 context the 2.1 heuristic rejects the frame at 6 errors,
 * flagged a repeat alone, and it repeats the same way.
 */
static void
test_tone_255_is_erasure(void) {
    static const unsigned erasure = MBE_PROCESS_FLAG_TONE | MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_REPEAT;
    char d[49], ambe_d[49], fr[4][24];
    mbe_soft_bit soft[4][24];
    mbe_parms cur, prev, enh;
    pack_tone(d, 255);
    assert(mbe_classifyAmbe2450Frame(d) == MBE_AMBE2450_FRAME_ERASURE);
    mbe_initMbeParms(&cur, &prev, &enh);
    const int kind = mbe_decodeAmbe2450Parms(d, &cur, &prev);
    assert(kind == MBE_AMBE2450_FRAME_ERASURE);
    (void)kind;

    for (int total = 3; total <= 6; ++total) {
        struct stream s;
        float want[160];
        mbe_process_result result;
        stream_settled(&s, k_voice_loud);
        repeat_reference(want, &s, MBE_SYNTHESIS_CONTINUES);
        mbe_initProcessResult(&result);
        result.total_errors = total;
        const int rc = mbe_processAmbe2450Dataf(s.out, &result, d, &s.cur, &s.prev, &s.prev_enh);
        assert(rc == total);
        (void)rc;
        assert(result.flags == ((total >= 6) ? MBE_PROCESS_FLAG_REPEAT : erasure));
        assert(close_to(s.out, want, 0, 160));
        assert(s.cur.repeatCount == 1 && s.prev_enh.Vl[0] == 0);
    }

    const int encoded = mbe_encodeAmbe3600x2450Frame(d, fr);
    assert(encoded == 0);
    (void)encoded;
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 24; ++j) {
            soft[i][j].bit = (uint8_t)fr[i][j];
            soft[i][j].reliability = (uint8_t)(40 + ((37 * ((i * 24) + j)) % 216));
        }
    }
    for (int soft_input = 0; soft_input < 2; ++soft_input) {
        struct stream s;
        float want[160];
        mbe_process_result result;
        stream_settled(&s, k_voice_loud);
        repeat_reference(want, &s, MBE_SYNTHESIS_CONTINUES);
        const int rc = soft_input ? mbe_processAmbe3600x2450SoftFramef(s.out, &result, (const mbe_soft_bit(*)[24])soft,
                                                                       ambe_d, &s.cur, &s.prev, &s.prev_enh)
                                  : mbe_processAmbe3600x2450Framef(s.out, &result, (const char (*)[24])fr, ambe_d,
                                                                   &s.cur, &s.prev, &s.prev_enh);
        assert(rc == 0);
        (void)rc;
        assert(memcmp(ambe_d, d, sizeof(d)) == 0);
        assert(result.flags == (MBE_PROCESS_FLAG_C0_VALID | erasure | (soft_input ? MBE_PROCESS_FLAG_SOFT_INPUT : 0u)));
        assert(close_to(s.out, want, 0, 160));
    }
}

/* A stream that plays a tone of this ID after settled speech. */
static void
stream_into_tone(struct stream* s, char tone[49], int tone_id) {
    stream_settled(s, k_voice_loud);
    pack_tone(tone, tone_id);
    stream_frame(s, tone, 0, 0);
    assert(has_flag(s, MBE_PROCESS_FLAG_TONE) && !has_flag(s, MBE_PROCESS_FLAG_REPEAT));
}

/*
 * A frame of row 13, 15 or 17 as the first frame after a mute (the 4th
 * erasure) and after a tone, through the public process function: the frame
 * starts from silence (the kept model unheard, a new pulse train), and its
 * mid-frame voicing is its row's: rows 13 and 17 launch their first pulse at
 * the frame's start, row 15, whose first half is unvoiced, at sample 80. What
 * DVSI's decoder plays there was not measured (docs/dvsi-parity.md, "Rate 33:
 * rows 13, 15 and 17"); this pins what the library does.
 */
static void
test_rows_13_15_17_after_mute_or_tone(void) {
    const int* rows[3] = {k_vuv_row13, k_vuv_row15, k_vuv_row17};
    static const float first_pulse[3] = {-160.0f, -80.0f, -160.0f};
    char erasure[49], tone[49];
    pack_b(erasure, k_erasure);
    for (int after_tone = 0; after_tone < 2; ++after_tone) {
        for (int r = 0; r < 3; ++r) {
            struct stream s;
            if (after_tone) {
                stream_into_tone(&s, tone, 7);
            } else {
                stream_settled(&s, k_voice_loud);
                for (int i = 0; i < 4; ++i) {
                    stream_frame(&s, erasure, 0, 0);
                }
                assert(has_flag(&s, MBE_PROCESS_FLAG_MUTE));
            }
            stream_frame_b(&s, rows[r], 0, 0);
            assert(s.result.flags == MBE_PROCESS_FLAG_C0_VALID);
            const int count = (int)s.prev_enh.noiseOverlap[0];
            assert(count > 0);
            assert(float_bits_equal(s.prev_enh.noiseOverlap[count], first_pulse[r]));
        }
    }
}

/* Cycles per sample of pitch w0. */
static double
rate_of(float w0) {
    return (double)w0 / (2.0 * M_PI);
}

/* The first pulse a synthesized frame launched, in samples from its start:
 * the oldest of the pulses it kept (noiseOverlap after the count, most recent
 * first, each its time less the frame's 160 samples), all of them its own
 * when it kept fewer than MBE_PULSE_HISTORY. The count is read as a float and
 * checked to be a whole number in range before it is an index. */
static double
first_pulse_of(const mbe_parms* mp) {
    const float stored = mp->noiseOverlap[0];
    assert(stored >= 1.0f && stored < (float)MBE_PULSE_HISTORY);
    const int count = (int)stored;
    assert(float_bits_equal((float)count, stored));
    return (double)mp->noiseOverlap[count] + 160.0;
}

/* Advancing a frame (mbe_advance_subframes()) leaves the pulse train, the
 * harmonic phases and the mark its rendering left: `rendered` is the frame as
 * the stream left it after `before`. The advance starts from the frame's model
 * (what it reads: pitch, harmonic count, voicing, amplitudes, mark) with every
 * field it writes set to values no frame leaves (a pulse count of 33, pulse
 * times and a phase of 12345, phases of 1e6), so an advance that writes
 * nothing fails. Floats as matches_reference() compares them (the two calls can
 * be compiled apart under fast-math). */
static void
assert_advance_matches(const mbe_parms* rendered, const mbe_parms* before, int from_silence) {
    mbe_parms advanced = *rendered;
    const int slots = (int)(sizeof(advanced.noiseOverlap) / sizeof(advanced.noiseOverlap[0]));
    for (int i = 0; i < slots; ++i) {
        advanced.noiseOverlap[i] = 12345.0f;
    }
    advanced.noiseOverlap[0] = 33.0f;
    for (int l = 1; l <= 56; ++l) {
        advanced.PSIl[l] = 1.0e6f;
        advanced.PHIl[l] = 1.0e6f;
    }
    mbe_advance_subframes(&advanced, before, from_silence ? MBE_SYNTHESIS_FROM_SILENCE : MBE_SYNTHESIS_CONTINUES,
                          MBE_VOICED_SYNTHESIS_DVSI_AMBE2450);
    assert(pulse_state_matches(advanced.noiseOverlap, rendered->noiseOverlap));
    assert(matches_reference(&advanced.PSIl[1], &rendered->PSIl[1], 56));
    assert(matches_reference(&advanced.PHIl[1], &rendered->PHIl[1], 56));
    assert(float_bits_equal(advanced.PHIl[0], rendered->PHIl[0]));
}

/* Whether a frame's model, as the stream left it, has a voiced band. */
static int
any_voiced_band(const mbe_parms* mp) {
    int voiced = 0;
    for (int l = 1; l <= mp->L; ++l) {
        voiced |= mp->Vl[l] == 1;
    }
    return voiced;
}

/* A copy of a stream whose last frame's pulses are dropped and its pulse phase
 * kept: the train that frame stored without the pulses still sounding. */
static void
drop_stored_pulses(struct stream* s) {
    for (int i = 0; i <= MBE_PULSE_HISTORY; ++i) {
        s->prev_enh.noiseOverlap[i] = 0.0f;
    }
}

/* The frames test_train_through_row17() plays after a row-17 frame, at one
 * pitch code: row 13, row 5, row 15 and another row 17. Their mid-frame model
 * after a row-17 frame, the test's own statement of the rows' reading: rows 13
 * and 17 voice columns 0-1 and 0 (their marks), row 5 takes its own voicing,
 * which has voiced bands, row 15 voices none; their own models: rows 13, 5 and
 * 15 have voiced bands (Annex B), row 17 none. */
static const int k_after_rows[4] = {13, 5, 15, 17};
static const int k_after_mid_voiced[4] = {1, 1, 0, 1};
static const int k_after_own_voiced[4] = {1, 1, 1, 0};

/*
 * The pulse train through a row-17 frame, whose own model has no voiced band
 * and whose mid-frame model voices column 0, through the rate-33 data path.
 * The mid-frame pitches are the test's own: between a frame with a voiced band
 * and one with none, the voiced frame's; between two frames with none, the
 * geometric mean in float; between two voiced frames of one pitch, that
 * pitch. After speech (a voiced frame at b0 40, the row-17 frame at b0 60) the
 * train runs through the row-17 frame at the frame before's pitch f, which
 * leaves p0 + 160 f, p0 the phase the frame before left; after a tone the
 * row-17 frame starts from silence and launches a new train at its first
 * sample, at the kept model's pitch (leaving 160 f). The frame after it (b0
 * 50) takes that train on when its mid-frame model is voiced: its first pulse
 * where the running train puts it, (1 - p) / g samples in, p the phase the
 * row-17 frame stored and g its mid-frame pitch, not at its first sample,
 * leaving p + 80 g + 40 (g + f') cycles (f' its own pitch; 80 g in place of
 * the last term for another row-17 frame, whose end has no voiced band); and
 * the pulses the row-17 frame left sound in it (the same stream with those
 * pulses dropped and their phase kept plays other samples, before its first
 * new pulse already, where only a carried pulse can sound). A row-15 frame
 * after it starts a new train at mid-frame, as before: its first pulse at
 * sample 80, leaving 80 f'. Under an error-rate mute (every frame at b0 40)
 * the row-17 frame is not heard; it stores p0 + 160 f whether or not the
 * error rate's adaptive smoothing voices its end (at one pitch both read the
 * same), and the frame that ends the mute starts from silence and drops that
 * train: its first pulse at its first sample, leaving 80 g + 40 (g + f') (row
 * 15: at sample 80, leaving 80 f'). Rendering and mbe_advance_subframes()
 * leave the same train, phases and mark (assert_advance_matches()).
 */
static void
test_train_through_row17(void) {
    char tone[49];
    for (int before_row17 = 0; before_row17 < 3; ++before_row17) { /* speech, a tone, a mute */
        const int muted = before_row17 == 2;
        for (int t = 0; t < 4; ++t) {
            const int after_b0 = muted ? 40 : 50;
            const int row17[9] = {muted ? 40 : 60, 17, 20, 200, 90, 17, 11, 3, 6};
            const int third_b[9] = {after_b0, k_after_rows[t], 20, 200, 90, 17, 11, 3, 6};
            struct stream s;
            if (before_row17 == 1) {
                stream_into_tone(&s, tone, 7);
            } else {
                stream_settled(&s, k_voice_loud);
            }
            const mbe_parms before = s.prev_enh;
            assert(any_voiced_band(&before));
            if (muted) {
                s.prev.errorRate = 0.2f;
            }
            stream_frame_b(&s, row17, 0, 0);
            assert(has_flag(&s, MBE_PROCESS_FLAG_MUTE) == muted);
            const mbe_parms after17 = s.prev_enh;
            assert(mbe_frame_mark(&after17) == MBE_FRAME_MARK_MID_COLUMN_0);
            assert(muted || !any_voiced_band(&after17));
            const double f = rate_of(before.w0);
            const double stored = (before_row17 == 1) ? 160.0 * f : pulse_phase_of(&before) + (160.0 * f);
            assert(fabs(cycles_between(pulse_phase_of(&after17), stored)) < 1e-4);
            if (before_row17 == 1) {
                assert(fabs(first_pulse_of(&after17)) < 1e-3);
            }
            assert(after17.noiseOverlap[0] >= 1.0f);
            assert_advance_matches(&after17, &before, before_row17 == 1);

            if (muted) {
                s.prev.errorRate = 0.0f;
            }
            struct stream dropped = s;
            drop_stored_pulses(&dropped);
            stream_frame_b(&s, third_b, 0, 0);
            stream_frame_b(&dropped, third_b, 0, 0);
            assert(!has_flag(&s, MBE_PROCESS_FLAG_MUTE));
            const mbe_parms third = s.prev_enh;
            assert(any_voiced_band(&third) == k_after_own_voiced[t]);
            const double own = rate_of(third.w0);
            const float mid_w0 = k_after_own_voiced[t] ? third.w0 : sqrtf(after17.w0 * third.w0);
            const double g = rate_of(mid_w0);
            const double out_of_mid = k_after_own_voiced[t] ? 40.0 * (g + own) : 80.0 * g;
            const double p = pulse_phase_of(&after17);
            double want_phase, want_first;
            if (!k_after_mid_voiced[t]) {
                want_phase = 80.0 * own;
                want_first = 80.0;
            } else if (!muted) {
                assert(p > 0.01 && p < 0.99);
                want_phase = p + (80.0 * g) + out_of_mid;
                want_first = (1.0 - p) / g;
                /* Starting afresh would leave another phase and launch at 0. */
                assert(fabs(cycles_between(want_phase, (80.0 * g) + out_of_mid)) > 0.01);
            } else {
                want_phase = (80.0 * g) + out_of_mid;
                want_first = 0.0;
            }
            assert(fabs(cycles_between(pulse_phase_of(&third), want_phase)) < 1e-4);
            assert(fabs(first_pulse_of(&third) - want_first) < 1e-3);
            /* The carried pulses sound: only they reach the samples before
             * the first new pulse. */
            double before_first = 0.0;
            for (int n = 0; (double)n < want_first && n < 160; ++n) {
                before_first = running_max(before_first, fabs((double)s.out[n] - (double)dropped.out[n]));
            }
            if (k_after_mid_voiced[t] && !muted) {
                assert(before_first > 1.0);
            } else {
                assert(float_array_bits_equal(s.out, dropped.out, 160));
            }
            assert_advance_matches(&third, &after17, muted);
        }
    }
}

/*
 * A lost frame repeats the frame last played, a tone included: three lost
 * frames of any kind (an erasure, a tone frame with the zero-amplitude ID 255,
 * a frame the repeat criteria reject) after a tone play exactly what three
 * more tone frames play, from the running tone phases, at full level; each
 * counts toward the repeat limit and advances the error accounting, and the
 * tone, the kept model and the noise generator stay where they were. The
 * 4th fades the tone out under the mute noise, which does not fade, and runs
 * the generator one frame; the next frame starts from silence.
 */
static void
test_lost_frames_repeat_a_tone(void) {
    char tone[49], erasure[49], silent_tone[49], voice[49];
    struct stream s, twin;
    pack_b(erasure, k_erasure);
    pack_tone(silent_tone, 255);
    pack_b(voice, k_voice_next);
    stream_into_tone(&s, tone, 7);
    twin = s;
    const mbe_parms kept = s.prev_enh;
    const float generator = s.prev_enh.noiseSeed;

    for (int i = 1; i <= 3; ++i) {
        const float error_rate = s.prev.errorRate;
        if (i == 1) {
            stream_frame(&s, erasure, 0, 0);
            assert(s.result.flags == (MBE_PROCESS_FLAG_C0_VALID | MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_REPEAT));
        } else if (i == 2) {
            stream_frame(&s, silent_tone, 0, 0);
            assert(s.result.flags
                   == (MBE_PROCESS_FLAG_C0_VALID | MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_REPEAT
                       | MBE_PROCESS_FLAG_TONE));
        } else {
            stream_frame(&s, tone, 4, 2);
            assert(s.result.flags == (MBE_PROCESS_FLAG_C0_VALID | MBE_PROCESS_FLAG_REPEAT));
        }
        stream_frame(&twin, tone, 0, 0);
        assert(matches_reference(s.out, twin.out, 160));
        assert(!tones_sound() || peak_abs(s.out) > 1000.0f);
        assert(s.cur.repeatCount == i && s.prev.repeatCount == i);
        assert(fabsf(s.prev.errorRate - ((0.95f * error_rate) + (0.001064f * (float)s.cur.errorCountTotal))) < 1e-7f);
        assert(s.cur.swn == twin.cur.swn && s.cur.tonePhase == twin.cur.tonePhase);
        assert(kept_through_tone(&s.prev_enh, &kept, tone_word(7)));
        assert(float_bits_equal(s.cur.noiseSeed, generator));
        assert(s.cur.Vl[0] == 0);
        (void)error_rate;
    }

    /* The 4th: the tone's tail under the mute noise. */
    const struct stream before = s;
    float want[160], tail[160], noise[160];
    tail_reference(tail, tone, &before.cur);
    mute_noise_reference(noise);
    r33_output(want, noise, tail, &before.prev_enh);
    stream_frame(&s, erasure, 0, 0);
    assert(has_flag(&s, MBE_PROCESS_FLAG_MUTE) && s.cur.repeatCount == MBE_MAX_FRAME_REPEATS);
    assert(close_mix(s.out, want, tail, noise, 0, 160));
    assert_muted_state(&s, &kept, generator);

    /* The voice after it starts from silence, with no tail. */
    struct stream released;
    assert_release(&s, voice, &released);
}

/*
 * A valid tone frame after lost frames that repeated the tone goes on at once,
 * with no fade, ends the repeat run and advances the error accounting; a
 * different tone changes at once too.
 * Lost frames inside a tone are not heard: tone, two erasures, tone plays as
 * four tone frames.
 */
static void
test_tone_after_repeated_tone(void) {
    char tone[49], other[49], erasure[49];
    struct stream s, twin;
    pack_b(erasure, k_erasure);
    pack_tone(other, 32);
    stream_into_tone(&s, tone, 7);
    twin = s;
    for (int i = 0; i < 2; ++i) {
        stream_frame(&s, erasure, 0, 0);
        stream_frame(&twin, tone, 0, 0);
        assert(matches_reference(s.out, twin.out, 160));
    }
    assert(s.cur.repeatCount == 2);
    const float error_rate = s.prev.errorRate;
    stream_frame(&s, tone, 1, 1);
    stream_frame(&twin, tone, 0, 0);
    assert(float_array_bits_equal(s.out, twin.out, 160));
    assert(s.cur.repeatCount == 0 && s.prev.repeatCount == 0);
    assert(fabsf(s.prev.errorRate - ((0.95f * error_rate) + (0.001064f * 2.0f))) < 1e-7f);
    (void)error_rate;
    assert(s.prev_enh.Vl[0] == tone_word(7));

    /* Another tone after a repeated tone (over what the filter over time still
     * rings out, which only a build without tones hears). */
    stream_frame(&s, erasure, 0, 0);
    mbe_parms phases = s.cur;
    const mbe_parms enh_before = s.prev_enh;
    float want[160];
    r33_tone_after(want, other, &phases, &enh_before);
    stream_frame(&s, other, 0, 0);
    assert(matches_reference(s.out, want, 160));
    assert(s.prev_enh.Vl[0] == tone_word(32) && s.cur.repeatCount == 0);
}

/* ---- Mixed frames are limited once, after the mix ---- */

/* The output limit of the sign of `x` (K_OUTPUT_UPPER, K_OUTPUT_LOWER). */
static double
limit_of_sign(float x) {
    return (x < 0.0f) ? (double)K_OUTPUT_LOWER : (double)K_OUTPUT_UPPER;
}

/* Whether `x` passes the output limit of its sign. */
static int
past_limit(float x) {
    return x > K_OUTPUT_UPPER || x < K_OUTPUT_LOWER;
}

/* Whether `x` exceeds the output limit at a sample of [from, to) where `other`
 * is audible and of the opposite sign. */
static int
overloads_against(const float* x, const float* other, int from, int to) {
    for (int n = from; n < to; ++n) {
        if (past_limit(x[n]) && fabsf(other[n]) > 1.0f && ((x[n] < 0.0f) != (other[n] < 0.0f))) {
            return 1;
        }
    }
    return 0;
}

/* The margin by which a mix limited once differs from the same mix of a
 * limited part, somewhere: far above close_mix()'s tolerance. */
#define K_LIMIT_TWICE_MARGIN 100.0f

/*
 * The samples of [0, 80) that tell the two orders of the limit apart: where
 * part `a` passes the limit by more than part `b`'s magnitude, and `b`, at
 * least `least` in magnitude, has the opposite sign. There the sum limited
 * once is the limit itself, and `a` limited before `b` is added lies |b| inside
 * it. The output must be the limit within a few units in the last place of
 * it, and at least least / 2 away from the other order: a margin far above
 * that tolerance in any build. Returns the number of such samples, or -1 if
 * one fails.
 */
static int
limited_once_at(const float* out, const float* a, const float* b, double least) {
    int count = 0;
    for (int n = 0; n < 80; ++n) {
        const double limit = fabs(limit_of_sign(a[n]));
        if (fabs((double)a[n]) - fabs((double)b[n]) <= limit || fabs((double)b[n]) < least
            || ((a[n] < 0.0f) == (b[n] < 0.0f))) {
            continue;
        }
        const double once = limit_of_sign(a[n]);
        const double twice = once + (double)b[n];
        if (!(fabs((double)out[n] - once) <= K_FAST_MATH_ULPS * limit)
            || !(fabs((double)out[n] - twice) >= 0.5 * least)) {
            return -1;
        }
        ++count;
    }
    return count;
}

static int
differs_by(const float* a, const float* b, float by) {
    for (int n = 0; n < 160; ++n) {
        if (fabsf(a[n] - b[n]) > by) {
            return 1;
        }
    }
    return 0;
}

/* Twenty frames of loud voiced speech, whose synthesis runs past the limit. */
static void
stream_overloaded(struct stream* s) {
    stream_init(s);
    for (int i = 0; i < 20; ++i) {
        stream_frame_b(s, k_voice_loud, 0, 0);
    }
}

/*
 * The frame after a tone over loud speech: the speech, unlimited through the
 * filter over time, runs past the limit where the tone's fading tail has the
 * opposite sign, and the frame is limit(filter(speech) + tail) at every
 * sample, not limit(filter(limit(speech)) + tail).
 */
static void
test_limit_after_tone_tail(void) {
    char voice[49], tone[49];
    float tail[160], speech[160], limited[160], want[160], twice[160];
    mbe_parms model;
    struct stream s;
    pack_b(voice, k_voice_loud);
    pack_tone_ad(tone, 7, 100);
    stream_overloaded(&s);
    stream_frame(&s, tone, 0, 0);
    tail_reference(tail, tone, &s.cur);
    const struct stream before = s;
    stream_frame(&s, voice, 0, 0);
    frame_reference_out(speech, &model, &before, voice, &s, MBE_SYNTHESIS_FROM_SILENCE, MBE_OUTPUT_UNLIMITED);
    frame_reference_out(limited, &model, &before, voice, &s, MBE_SYNTHESIS_FROM_SILENCE, MBE_OUTPUT_LIMITED);
    float filtered[160];
    r33_filtered(filtered, speech, &before.prev_enh);
    r33_output(want, speech, tail, &before.prev_enh);
    r33_output(twice, limited, tail, &before.prev_enh);
    assert(close_mix(s.out, want, speech, tail, 0, 160));
    if (tones_sound()) {
        assert(overloads_against(filtered, tail, 0, 80));
        assert(differs_by(s.out, twice, K_LIMIT_TWICE_MARGIN));
        assert(limited_once_at(s.out, filtered, tail, 1.0) > 0);
    }
}

/*
 * A tone's first frame over loud speech: the repeat of the last frame under
 * the tone, unlimited, runs past the limit while it fades out, and the frame
 * is limit(filter(fading repeat) + rising tone), not the same with the
 * repeat limited first.
 */
static void
test_limit_tone_over_speech(void) {
    char tone[49];
    float speech[160], limited[160], tone_out[160], want[160], twice[160];
    struct stream s;
    pack_tone_ad(tone, 7, 100);
    stream_overloaded(&s);
    const struct stream before = s;
    mbe_parms phases = before.cur;
    mbe_startToneAmbe2450(&phases, 7);
    mbe_renderToneAmbe2450f(tone_out, &phases, 7, 100, MBE_OUTPUT_UNLIMITED);
    repeat_reference_out(speech, &before, MBE_SYNTHESIS_CONTINUES, MBE_OUTPUT_UNLIMITED);
    repeat_reference_out(limited, &before, MBE_SYNTHESIS_CONTINUES, MBE_OUTPUT_LIMITED);
    stream_frame(&s, tone, 0, 0);
    assert(has_flag(&s, MBE_PROCESS_FLAG_TONE));
    r33_tone_onset(want, tone_out, speech, &before.prev_enh);
    r33_tone_onset(twice, tone_out, limited, &before.prev_enh);
    int overload = 0;
    for (int n = 0; n < 40; ++n) {
        overload |= fabsf(speech[n]) > 1.2f * K_OUTPUT_UPPER;
    }
    assert(overload);
    assert(close_mix(s.out, want, tone_out, speech, 0, 160));
    assert(differs_by(s.out, twice, K_LIMIT_TWICE_MARGIN));
    float fading_speech[160], rising_tone[160];
    for (int n = 0; n < 160; ++n) {
        const float gain = (n < 80) ? (float)n / 80.0f : 1.0f;
        fading_speech[n] = (n < 80) ? (1.0f - gain) * speech[n] : 0.0f;
        rising_tone[n] = gain * tone_out[n];
    }
    r33_filtered(fading_speech, fading_speech, &before.prev_enh);
    assert(!tones_sound() || limited_once_at(s.out, fading_speech, rising_tone, 1.0) > 0);
}

/*
 * A mute's first frame over loud speech: the fade of the last frame,
 * unlimited, runs past the limit, and the frame is limit(filter(fade +
 * noise)), the filter from the stream's state (its response to the noise from
 * rest added to its response to the fade from that state).
 */
static void
test_limit_mute_over_speech(void) {
    char voice[49];
    float fade[160], noise[160], want[160];
    mbe_parms faded;
    struct stream s;
    pack_b(voice, k_voice_loud);
    stream_overloaded(&s);
    s.prev.errorRate = 0.2f;
    const struct stream before = s;
    fade_reference(fade, &before.prev_enh, &faded);
    mute_noise_reference(noise);
    stream_frame(&s, voice, 0, 0);
    assert(has_flag(&s, MBE_PROCESS_FLAG_MUTE));
    float filtered_fade[160], filtered_noise[160];
    r33_filtered(filtered_fade, fade, &before.prev_enh);
    r33_filtered(filtered_noise, noise, NULL);
    int overload = 0;
    for (int n = 0; n < 160; ++n) {
        overload |= past_limit(filtered_fade[n]);
    }
    r33_output_sum(want, fade, noise, &before.prev_enh);
    assert(overload);
    assert(close_mix(s.out, want, fade, noise, 0, 160));
    /* Where the fade passes the limit against the noise, the frame is the
     * limit, not the limited fade plus the noise. */
    assert(limited_once_at(s.out, filtered_fade, filtered_noise, 0.03) > 0);
}

/* ---- A tone is limited after its fade or mix ---- */

/*
 * The unlimited tone rendering is the oscillators' tone: within 1e-5 of its
 * amplitude of tone_oscillator() at every sample, for single tones (IDs 32
 * and 7), a DTMF tone (129), a KNOX tone (145) and the four call-progress
 * tones (160-163; TIA-102.BABA-1 Table 9), at several levels, from running
 * phases; limited at the library's headroom, it is the public renderer
 * (mbe_synthesizeTonef()) bit for bit, and limited at full scale the
 * unlimited tone under the rate-33 path's limit; and the phases it leaves
 * are the same either way. At AD 127 a single tone and a DTMF tone run past
 * full scale unlimited, where the two limits part.
 */
static void
test_unlimited_tone_rendering(void) {
    /* Single, single, DTMF, KNOX, then call progress. */
    static const int ids[8] = {32, 7, 129, 145, 160, 161, 162, 163};
    static const int ads[3] = {127, 100, 60};
    for (int i = 0; i < 8; ++i) {
        for (int a = 0; a < 3; ++a) {
            char tone[49];
            float unlimited[160], limited[160];
            double osc[160], envelope;
            mbe_parms start, u, l;
            memset(&start, 0, sizeof(start));
            start.swn = (int)(0x1234567u * (unsigned)(i + 1));
            start.tonePhase = 0x89ABCDEFu * (unsigned)(a + 1);
            u = start;
            l = start;
            pack_tone_ad(tone, ids[i], ads[a]);
            mbe_parms f = start;
            float full[160], headroom[160];
            mbe_renderToneAmbe2450f(unlimited, &u, ids[i], ads[a], MBE_OUTPUT_UNLIMITED);
            mbe_synthesizeTonef(limited, tone, &l);
            mbe_renderToneAmbe2450f(full, &f, ids[i], ads[a], MBE_OUTPUT_LIMITED_FULL_SCALE);
            tone_oscillator(osc, &start, ids[i], ads[a], &envelope);
            for (int n = 0; n < 160; ++n) {
                assert(fabs((double)unlimited[n] - osc[n]) <= 1e-5 * (1.0 + envelope));
            }
            assert(u.swn == l.swn && u.tonePhase == l.tonePhase);
            assert(u.swn == f.swn && u.tonePhase == f.tonePhase);
            memcpy(headroom, unlimited, sizeof(headroom));
            limit_headroom(headroom, 160);
            limit_sum(unlimited, 160);
            /* The public synthesizer at the headroom, the path's limit at full scale. */
            assert(matches_reference(headroom, limited, 160));
            assert(matches_reference(unlimited, full, 160));
            if (tones_sound() && ads[a] == 127 && (ids[i] == 32 || ids[i] == 129)) {
                assert(envelope > (double)K_OUTPUT_UPPER);
                assert(!matches_reference(full, limited, 160));
            }
        }
    }
}

/* The unlimited tone and its fading tail (1 - n / 80, n < 80) from `phases`,
 * and the same from the limited renderer. */
static void
tone_tails(const char tone[49], const mbe_parms* phases, float unlimited[160], float limited[160]) {
    mbe_parms u = *phases, l = *phases;
    mbe_renderToneAmbe2450f(unlimited, &u, tone_id_of(tone), tone_ad_of(tone), MBE_OUTPUT_UNLIMITED);
    r33_tone(limited, tone, &l);
    for (int n = 0; n < 160; ++n) {
        const float fade = (n < 80) ? (1.0f - ((float)n / 80.0f)) : 0.0f;
        unlimited[n] *= fade;
        limited[n] *= fade;
    }
}

/*
 * Loud tones (a single tone, ID 32, and a DTMF tone, ID 129, at AD 127, past
 * the output limit): three lost frames repeat the tone as the limited
 * renderer plays it (the unlimited tone over the filter's ringing, limited:
 * r33_tone_after()), bit for bit; the 4th is the unlimited tone's fading tail
 * plus the mute noise through the filter, limited, not the limited tone
 * faded. The voice frame right after the tone is the unlimited speech through
 * the filter plus the unlimited tail, limited.
 */
static void
test_loud_tone_tail(void) {
    static const int ids[2] = {32, 129};
    char tone[49], erasure[49], voice[49];
    pack_b(erasure, k_erasure);
    pack_b(voice, k_voice_next);
    for (int i = 0; i < 2; ++i) {
        struct stream s;
        float tail[160], old_tail[160], noise[160], want[160], before_fix[160], expected[160];
        pack_tone_ad(tone, ids[i], 127);
        stream_init(&s);
        stream_frame(&s, tone, 0, 0);
        for (int r = 0; r < 3; ++r) {
            mbe_parms phases = s.cur;
            const mbe_parms enh_before = s.prev_enh;
            r33_tone_after(expected, tone, &phases, &enh_before);
            stream_frame(&s, erasure, 0, 0);
            assert(has_flag(&s, MBE_PROCESS_FLAG_REPEAT) && !has_flag(&s, MBE_PROCESS_FLAG_MUTE));
            assert(matches_reference(s.out, expected, 160));
        }
        tone_tails(tone, &s.cur, tail, old_tail);
        mute_noise_reference(noise);
        r33_output(want, noise, tail, &s.prev_enh);
        r33_output(before_fix, noise, old_tail, &s.prev_enh);
        stream_frame(&s, erasure, 0, 0);
        assert(has_flag(&s, MBE_PROCESS_FLAG_MUTE));
        assert(close_mix(s.out, want, tail, noise, 0, 160));
        assert(!tones_sound() || differs_by(s.out, before_fix, K_LIMIT_TWICE_MARGIN));

        /* Voice right after the tone. */
        struct stream v;
        float speech[160];
        mbe_parms model;
        stream_settled(&v, k_voice_next);
        stream_frame(&v, tone, 0, 0);
        tone_tails(tone, &v.cur, tail, old_tail);
        const struct stream before = v;
        stream_frame(&v, voice, 0, 0);
        frame_reference_out(speech, &model, &before, voice, &v, MBE_SYNTHESIS_FROM_SILENCE, MBE_OUTPUT_UNLIMITED);
        r33_output(want, speech, tail, &before.prev_enh);
        r33_output(before_fix, speech, old_tail, &before.prev_enh);
        assert(close_mix(v.out, want, speech, tail, 0, 160));
        assert(!tones_sound() || differs_by(v.out, before_fix, K_LIMIT_TWICE_MARGIN));
    }
}

/*
 * A loud tone's first frame, over speech and after a mute: the unlimited tone
 * fades in over the unlimited repeat of the last frame (over silence after a
 * mute) through the filter and the sum is limited, not the limited tone's
 * crossfade. The tone's second frame is the unlimited tone over the filter's
 * ringing, limited (r33_tone_after()), bit for bit.
 */
static void
test_loud_tone_first_frame(void) {
    static const int ids[2] = {32, 129};
    char tone[49], erasure[49];
    pack_b(erasure, k_erasure);
    for (int k = 0; k < 4; ++k) {
        const int after_mute = k & 1;
        struct stream s;
        float unlimited[160], limited[160], speech[160], want[160], before_fix[160];
        pack_tone_ad(tone, ids[k >> 1], 127);
        stream_settled(&s, k_voice_next);
        for (int i = 0; after_mute && i < 4; ++i) {
            stream_frame(&s, erasure, 0, 0);
        }
        assert(has_flag(&s, MBE_PROCESS_FLAG_MUTE) == after_mute);
        mbe_parms u = s.cur, l = s.cur;
        mbe_startToneAmbe2450(&u, ids[k >> 1]);
        mbe_startToneAmbe2450(&l, ids[k >> 1]);
        mbe_renderToneAmbe2450f(unlimited, &u, ids[k >> 1], 127, MBE_OUTPUT_UNLIMITED);
        r33_tone(limited, tone, &l);
        if (after_mute) {
            memset(speech, 0, sizeof(speech));
        } else {
            repeat_reference_out(speech, &s, MBE_SYNTHESIS_CONTINUES, MBE_OUTPUT_UNLIMITED);
        }
        r33_tone_onset(want, unlimited, speech, &s.prev_enh);
        r33_tone_onset(before_fix, limited, speech, &s.prev_enh);
        stream_frame(&s, tone, 0, 0);
        assert(has_flag(&s, MBE_PROCESS_FLAG_TONE));
        assert(close_mix(s.out, want, unlimited, speech, 0, 160));
        assert(!tones_sound() || differs_by(s.out, before_fix, K_LIMIT_TWICE_MARGIN));
        /* The steady tone, over the filter ringing out the speech before it. */
        const mbe_parms enh_before = s.prev_enh;
        r33_tone_after(limited, tone, &l, &enh_before);
        stream_frame(&s, tone, 0, 0);
        assert(matches_reference(s.out, limited, 160));
    }
}

/*
 * The frequencies a tone frame plays, in 2^-19 cycle per sample: harmonics l1
 * and l2 of a dual tone's fundamental n on that grid as DVSI's decoders play
 * it, TIA-102.BABA-1 Annex J's except for KNOX 145 and 147, whose n are DVSI's
 * own, 150.80 and 86.47 Hz (n, l1, l2 written out here: DTMF 128 and 129, KNOX
 * 145 and 147, call progress 161 and 163),
 * and for a single tone harmonic ID / 16 + 1 of floor(2048 ID / l) (5, 16, 30,
 * 46, 57, 122). Table 9's nominal frequencies stay what the encoders and the
 * detector look for.
 */
static void
test_tone_played_steps(void) {
    static const struct {
        int id;
        unsigned upper, lower;
    } played[] = {
        {5, 10240u, 10240u},     /* l 1: 156.25 Hz */
        {16, 32768u, 32768u},    /* l 2 of 16384: 500 Hz */
        {30, 61440u, 61440u},    /* l 2 of 30720: 937.5 Hz */
        {46, 94206u, 94206u},    /* l 3 of 31402: 1437.469 Hz, not 1437.5 */
        {57, 116736u, 116736u},  /* l 4 of 29184: 1781.25 Hz */
        {122, 249856u, 249856u}, /* l 8 of 31232: 3812.5 Hz */
        {128, 17u * 5145u, 12u * 5145u},
        {129, 7u * 11369u, 4u * 11369u}, /* 1214.340 + 693.909 Hz */
        {145, 7u * 9883u, 4u * 9883u},
        {147, 15u * 5667u, 7u * 5667u},
        {161, 7u * 4642u, 6u * 4642u}, /* 495.819 + 424.988 Hz */
        {163, 7u * 4588u, 5u * 4588u},
    };

    for (size_t i = 0; i < sizeof(played) / sizeof(played[0]); ++i) {
        unsigned upper = 0u, lower = 0u;
        const int has = mbe_tone_played_steps(played[i].id, &upper, &lower);
        assert(has && upper == played[i].upper && lower == played[i].lower);
    }
    unsigned upper = 1u, lower = 1u;
    for (int id = 0; id < 256; ++id) {
        float f1, f2;
        const int has = mbe_tone_played_steps(id, &upper, &lower);
        const int nominal = mbe_tone_lookup_freqs(id, &f1, &f2);
        assert(has == nominal);
        /* Within 0.1 Hz of the nominal single tones, and 20 Hz of the dual ones. */
        if (has) {
            const double hz_upper = (double)upper * 8000.0 / 524288.0;
            const double hz_lower = (double)lower * 8000.0 / 524288.0;
            const double bound = (id <= 122) ? 0.1 : 20.0;
            assert(fabs(hz_upper - (double)f1) < bound && fabs(hz_lower - (double)f2) < bound);
        } else {
            assert(upper == 0u && lower == 0u);
        }
    }

    /* The nominal lookup is Table 9's. */
    static const struct {
        int id;
        int has;
        float f1;
        float f2;
    } nominal[] = {
        {129, 1, 1209.0f, 697.0f}, {161, 1, 480.0f, 440.0f}, {46, 1, 1437.5f, 1437.5f},
        {5, 1, 156.25f, 156.25f},  {123, 0, 0.0f, 0.0f},     {164, 0, 0.0f, 0.0f},
    };

    float f1, f2;
    for (size_t i = 0; i < sizeof(nominal) / sizeof(nominal[0]); ++i) {
        const int has = mbe_tone_lookup_freqs(nominal[i].id, &f1, &f2);
        assert(has == nominal[i].has && float_bits_equal(f1, nominal[i].f1) && float_bits_equal(f2, nominal[i].f2));
    }
}

/*
 * The phase of DVSI's fixed high-pass at `hz` in double: a third-order
 * Butterworth at 75 Hz, the argument of s^3 / ((s + 1)(s^2 + s + 1)) at
 * s = j x, 3 pi / 2 - atan(x) - atan2(x, 1 - x^2) with x = hz / 75.
 */
static double
high_pass_phase(double hz) {
    const double x = hz / 75.0;
    return (1.5 * M_PI) - atan(x) - atan2(x, 1.0 - (x * x));
}

/*
 * A tone as the library starts every tone that follows a frame that is not a
 * tone frame, a fresh pulse train (DVSI's decoders start one so only after a
 * frame with no voiced band, and continue a voiced frame's train into the
 * tone), in double: each component (m steps of 2^-19 cycle per sample) at sample t
 * from the first tone frame's start is amplitude cos(2 pi F (t - 16) + p), F =
 * m / 2^19 and p the high-pass's phase at it; one component for a single tone.
 */
static void
fresh_tone_reference(double out[160], int first_sample, unsigned upper, unsigned lower, double amplitude) {
    const unsigned steps[2] = {upper, lower};
    for (int n = 0; n < 160; ++n) {
        const double t = (double)(first_sample + n);
        out[n] = 0.0;
        for (int k = 0; k < ((upper == lower) ? 1 : 2); ++k) {
            const double f = (double)steps[k] / 524288.0;
            out[n] += amplitude * cos((2.0 * M_PI * f * (t - 16.0)) + high_pass_phase(f * 8000.0));
        }
    }
}

/*
 * A tone after a voice frame starts as a fresh pulse train (the library's
 * start, a known difference from DVSI's decoders, which continue a voiced
 * frame's train into the tone): the second half of its first frame (past the
 * crossfade with the speech) is fresh_tone_reference() within 3e-4 of the
 * amplitude, for a dual tone (DTMF 129) and a single
 * tone (46); its second frame continues the phases (the same reference from
 * sample 160), and so does a tone that changes to another (ID 32). The tone is
 * added after the filter over time: what the filter plays (the outgoing
 * speech and its ringing, rendered here through the library's filter from the
 * stream's state) is taken out before the tone is compared.
 */
static void
test_tone_start_phase(void) {
    static const int ids[2] = {129, 46};
    if (!tones_sound()) {
        return;
    }
    for (int i = 0; i < 2; ++i) {
        char tone[49], other[49];
        struct stream s;
        double want[160];
        unsigned upper, lower;
        const int ad = 100;
        const double db = -2.523 + (((3.17 + 87.13) / 127.0) * (double)(ad - 127));
        const double amplitude = sqrt(2.0) * 32768.0 * pow(10.0, db / 20.0) / 7.0;
        pack_tone_ad(tone, ids[i], ad);
        const int played = mbe_tone_played_steps(ids[i], &upper, &lower);
        assert(played);
        stream_settled(&s, k_voice_next);
        /* Phases a voice frame could not have left the oscillators: they do not count. */
        s.cur.swn = 0x5A5A5A5A;
        s.cur.tonePhase = 0xA5A5A5A5u;
        for (int f = 0; f < 2; ++f) {
            float filtered[160] = {0.0f};
            if (f == 0) {
                repeat_reference_out(filtered, &s, MBE_SYNTHESIS_CONTINUES, MBE_OUTPUT_UNLIMITED);
                for (int n = 0; n < 160; ++n) {
                    filtered[n] = (n < 80) ? (1.0f - fade_in_gain(n)) * filtered[n] : 0.0f;
                }
            }
            r33_filtered(filtered, filtered, &s.prev_enh);
            stream_frame(&s, tone, 0, 0);
            assert(has_flag(&s, MBE_PROCESS_FLAG_TONE));
            fresh_tone_reference(want, 160 * f, upper, lower, amplitude);
            for (int n = (f == 0) ? 80 : 0; n < 160; ++n) {
                assert(fabs((double)s.out[n] - (double)filtered[n] - want[n]) < 3e-4 * amplitude);
            }
        }
        /* Another tone goes on from the phases the last left. */
        mbe_parms phases = s.cur;
        float expected[160];
        const mbe_parms enh_before = s.prev_enh;
        pack_tone_ad(other, 32, ad);
        r33_tone_after(expected, other, &phases, &enh_before);
        stream_frame(&s, other, 0, 0);
        assert(matches_reference(s.out, expected, 160));
    }
}

/*
 * The all-ones 72-bit frame, which DVSI's host software writes into its DTX
 * vectors for the frames it does not send: demodulated and corrected, it is a
 * tone frame (no C0 error, three corrected in all) whose index is not 255 and
 * cannot be played, so an erasure flagged as a tone frame, repeating the frame
 * before it, through the hard and the soft frame entry points alike. Beside
 * it, a cleanly encoded ID-255 tone frame is an erasure too.
 */
static void
test_all_ones_frame(void) {
    static const unsigned lost = MBE_PROCESS_FLAG_TONE | MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_REPEAT;
    char ones[4][24], d[49], ambe_d[49], tone[49];
    mbe_soft_bit soft[4][24];
    memset(ones, 1, sizeof(ones));
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 24; ++j) {
            soft[i][j].bit = 1;
            soft[i][j].reliability = 255;
        }
    }
    for (int soft_input = 0; soft_input < 3; ++soft_input) {
        struct stream s;
        float want[160];
        mbe_process_result result;
        stream_settled(&s, k_voice_loud);
        repeat_reference(want, &s, MBE_SYNTHESIS_CONTINUES);
        int rc;
        if (soft_input == 2) {
            /* A cleanly encoded tone frame with ID 255. */
            pack_tone(tone, 255);
            char fr[4][24];
            const int encoded = mbe_encodeAmbe3600x2450Frame(tone, fr);
            assert(encoded == 0);
            (void)encoded;
            rc = mbe_processAmbe3600x2450Framef(s.out, &result, (const char (*)[24])fr, ambe_d, &s.cur, &s.prev,
                                                &s.prev_enh);
            assert(rc == 0 && result.c0_errors == 0);
            assert(tone_id_of(ambe_d) == 255);
        } else if (soft_input) {
            rc = mbe_processAmbe3600x2450SoftFramef(s.out, &result, (const mbe_soft_bit(*)[24])soft, ambe_d, &s.cur,
                                                    &s.prev, &s.prev_enh);
            assert(rc == 3 && result.c0_errors == 0 && result.total_errors == 3);
        } else {
            rc = mbe_processAmbe3600x2450Framef(s.out, &result, (const char (*)[24])ones, ambe_d, &s.cur, &s.prev,
                                                &s.prev_enh);
            assert(rc == 3 && result.c0_errors == 0 && result.total_errors == 3);
            memcpy(d, ambe_d, sizeof(d));
        }
        (void)rc;
        const unsigned context = MBE_PROCESS_FLAG_C0_VALID | ((soft_input == 1) ? MBE_PROCESS_FLAG_SOFT_INPUT : 0u);
        assert(result.flags == (context | lost));
        assert(close_to(s.out, want, 0, 160));
        assert(s.cur.repeatCount == 1);
        if (soft_input < 2) {
            /* A tone frame whose index has no tone, and not the silent 255. */
            int bits_set = 0;
            for (int i = 0; i < 6; ++i) {
                bits_set += ambe_d[i];
            }
            assert(bits_set == 6);
            assert(tone_id_of(ambe_d) != 255);
            assert(mbe_classifyAmbe2450Frame(ambe_d) == MBE_AMBE2450_FRAME_ERASURE);
            assert(memcmp(ambe_d, d, sizeof(d)) == 0);
        }
    }
}

/* The unvoiced noise generator, x <- 173 x + 13849 mod 2^16 from 0, one step
 * per output sample. */
static float
noise_state_after(int frames) {
    uint32_t state = 0u;
    for (int i = 0; i < frames * 160; ++i) {
        state = (173u * state + 13849u) & 0xFFFFu;
    }
    return (float)state;
}

/*
 * DVSI's noise generator runs through every frame that does not play a tone:
 * voice, silence, repeats and mutes each move it 160 samples on (a mute once,
 * whatever it renders), and a tone frame, or a lost frame that repeats a tone,
 * leaves it where it was.
 */
static void
test_noise_generator_through_frame_kinds(void) {
    static const int k_silence[9] = {124, 16, 0, 0, 0, 0, 0, 0, 0};
    struct stream s;
    char d[49];
    int frames = 0;

    stream_init(&s);
    stream_frame_b(&s, k_voice_loud, 0, 0);
    ++frames;
    assert(float_bits_equal(s.cur.noiseSeed, noise_state_after(frames)));
    stream_frame_b(&s, k_voice_next, 0, 0);
    ++frames;
    assert(float_bits_equal(s.cur.noiseSeed, noise_state_after(frames)));
    /* Three repeats, then two mutes at the repeat limit. */
    for (int i = 0; i < 5; ++i) {
        stream_frame_b(&s, k_erasure, 0, 0);
        assert(has_flag(&s, MBE_PROCESS_FLAG_MUTE) == (i >= 3));
        ++frames;
        assert(float_bits_equal(s.cur.noiseSeed, noise_state_after(frames)));
        assert(float_bits_equal(s.prev_enh.noiseSeed, s.cur.noiseSeed));
    }
    pack_tone(d, 7);
    for (int i = 0; i < 2; ++i) {
        stream_frame(&s, d, 0, 0);
        assert(has_flag(&s, MBE_PROCESS_FLAG_TONE));
        assert(float_bits_equal(s.cur.noiseSeed, noise_state_after(frames)));
    }
    /* ID 255 is a lost frame, which repeats the tone. */
    pack_tone(d, 255);
    stream_frame(&s, d, 0, 0);
    assert(has_flag(&s, MBE_PROCESS_FLAG_TONE) && has_flag(&s, MBE_PROCESS_FLAG_REPEAT));
    assert(float_bits_equal(s.cur.noiseSeed, noise_state_after(frames)));
    stream_frame_b(&s, k_voice_loud, 0, 0);
    ++frames;
    assert(float_bits_equal(s.cur.noiseSeed, noise_state_after(frames)));
    pack_b(d, k_silence);
    assert(mbe_classifyAmbe2450Frame(d) == MBE_AMBE2450_FRAME_SILENCE);
    stream_frame(&s, d, 0, 0);
    assert(has_flag(&s, MBE_PROCESS_FLAG_SILENCE));
    ++frames;
    assert(float_bits_equal(s.cur.noiseSeed, noise_state_after(frames)));
    assert(float_bits_equal(s.prev_enh.noiseSeed, s.cur.noiseSeed));
    /* A voice frame and a tone frame muted by the error rate: the first fades
     * the last frame out (its own model's unheard synthesis moving the state),
     * the second plays the noise alone. One frame each, as any mute. */
    pack_tone(d, 7);
    for (int i = 0; i < 2; ++i) {
        s.prev.errorRate = 0.2f;
        if (i == 0) {
            stream_frame_b(&s, k_voice_loud, 0, 0);
        } else {
            stream_frame(&s, d, 0, 0);
        }
        assert(has_flag(&s, MBE_PROCESS_FLAG_MUTE));
        ++frames;
        assert(float_bits_equal(s.cur.noiseSeed, noise_state_after(frames)));
        assert(float_bits_equal(s.prev_enh.noiseSeed, s.cur.noiseSeed));
    }
    /* A tone, three lost frames repeating it (still), then the repeat
     * limit's mute fading it out (one frame). */
    s.prev.errorRate = 0.0f;
    pack_tone(d, 7);
    stream_frame(&s, d, 0, 0);
    assert(!has_flag(&s, MBE_PROCESS_FLAG_MUTE));
    for (int i = 0; i < 4; ++i) {
        stream_frame_b(&s, k_erasure, 0, 0);
        assert(has_flag(&s, MBE_PROCESS_FLAG_MUTE) == (i == 3));
        frames += (i == 3) ? 1 : 0;
        assert(float_bits_equal(s.cur.noiseSeed, noise_state_after(frames)));
        assert(float_bits_equal(s.prev_enh.noiseSeed, s.cur.noiseSeed));
    }
    /* The thread seed does not move it: every stream starts DVSI's generator from 0. */
    assert(frames == 12);
}

/* FNV-1a over 32-bit values, each as four bytes from the least significant.
 * Not every change of a value moves the result (two 32-bit values can hash
 * alike from one state); every one-unit change of any entry of the tables
 * pinned with it was checked to move it. */
static uint32_t
fnv1a_add(uint32_t hash, uint32_t value) {
    for (int byte = 0; byte < 4; ++byte) {
        hash ^= (value >> (8 * byte)) & 0xFFu;
        hash *= UINT32_C(16777619);
    }
    return hash;
}

/*
 * The played tone table pinned: an FNV-1a hash of (found, upper, lower) of
 * mbe_tone_played_steps() for every ID 0..255, then of (found, first, second)
 * of mbe_tone_dstar_played_steps() for every index 0..255, 0xE538DD77. A
 * one-unit change of any of the 36 dual-tone rows' fundamental n or harmonics
 * l1, l2 moves a component (upper = l2 n, lower = l1 n), and every such change
 * was checked to move the hash; a change of the single-tone rule or of
 * D-STAR's DTMF mapping moves components too.
 */
#define PLAYED_TONE_TABLE_HASH UINT32_C(0xE538DD77)

static void
test_played_tone_table_pinned(void) {
    uint32_t hash = UINT32_C(2166136261);
    for (int id = 0; id < 256; ++id) {
        unsigned upper, lower;
        const int found = mbe_tone_played_steps(id, &upper, &lower);
        hash = fnv1a_add(fnv1a_add(fnv1a_add(hash, (uint32_t)found), upper), lower);
    }
    for (int index = 0; index < 256; ++index) {
        unsigned first, second;
        const int found = mbe_tone_dstar_played_steps(index, &first, &second);
        hash = fnv1a_add(fnv1a_add(fnv1a_add(hash, (uint32_t)found), first), second);
    }
    printf("played tones: the table pinned (hash 0x%08X)\n", (unsigned)hash);
    assert(hash == PLAYED_TONE_TABLE_HASH);
}

/*
 * A held-tone word counts only with a tone ID rate 33 plays (the ID test the
 * decoder applies to a tone frame, mbe_tone_id_is_valid()): a word in the
 * last synthesized frame that says a tone is held but names an ID with no
 * tone (255, Table 9's zero-amplitude ID; 0; 123; 164; 127), with or without
 * the start-afresh bit, plays as the same word without the held tone: the
 * next tone frame a tone after a frame that was not one (the fade over the
 * repeated speech, the fresh start), the next voice frame without a tone's
 * tail, an erasure a plain repeat; bit for bit, the frame after them too, and
 * the states left.
 */
static void
test_invalid_held_tone(void) {
    static const int ids[] = {255, 0, 123, 164, 127};
    char tone[49], voice[49], erasure[49];
    pack_tone(tone, 129);
    pack_b(voice, k_voice_loud);
    pack_b(erasure, k_erasure);
    const char* nexts[] = {tone, voice, erasure};
    for (size_t i = 0; i < sizeof(ids) / sizeof(ids[0]); ++i) {
        for (int afresh = 0; afresh < 2; ++afresh) {
            for (size_t k = 0; k < sizeof(nexts) / sizeof(nexts[0]); ++k) {
                struct stream s, plain;
                stream_settled(&s, k_voice_next);
                assert(s.prev_enh.Vl[0] == 0);
                plain = s;
                s.prev_enh.Vl[0] = W_TONE_HELD | (afresh ? W_AFRESH : 0) | (127 << 8) | ids[i];
                plain.prev_enh.Vl[0] = afresh ? W_AFRESH : 0;
                for (int f = 0; f < 2; ++f) {
                    const char* d = (f == 0) ? nexts[k] : voice;
                    stream_frame(&s, d, 0, 0);
                    stream_frame(&plain, d, 0, 0);
                    assert(s.result.flags == plain.result.flags);
                    assert(float_array_bits_equal(s.out, plain.out, 160));
                }
                assert(parms_equal(&s.cur, &plain.cur) && parms_equal(&s.prev, &plain.prev)
                       && parms_equal(&s.prev_enh, &plain.prev_enh));
            }
        }
    }
    puts("held tones: a word counts only with a tone rate 33 plays");
}

/* ---- Adaptive smoothing voices no band ---- */

/* Voiced bands 1..L of a model. */
static int
voiced_count(const mbe_parms* mp) {
    int n = 0;
    for (int l = 1; l <= mp->L; ++l) {
        n += mp->Vl[l] == 1;
    }
    return n;
}

/* A stream settled on voice, its prediction history then forced loud (gain
 * and log2 amplitudes `level`) and the smoothing's energy at 10,000, the
 * error rate it enters the next frame with set to `rate`. */
static void
stream_loud_history(struct stream* s, float level, float rate) {
    stream_settled(s, k_voice_loud);
    s->prev.gamma = level;
    for (int l = 1; l <= 56; ++l) {
        s->prev.log2Ml[l] = level;
    }
    s->prev.errorRate = rate;
    s->prev_enh.localEnergy = 10000.0f;
}

/* Two streams' states alike but for the error fields the error rate writes. */
static int
alike_but_error_fields(const mbe_parms* a, const mbe_parms* b) {
    mbe_parms x = *a;
    x.errorRate = b->errorRate;
    x.amplitudeThreshold = b->amplitudeThreshold;
    return parms_equal(&x, b);
}

/*
 * Rate 33's adaptive smoothing voices no band (docs/dvsi-parity.md, "Rate 33
 * and D-STAR: adaptive smoothing voices no band"; a measured departure from
 * TIA-102.BABA eqs 111-113). Each case enters a frame with a loud prediction
 * history and the smoothing's energy low, at an error rate of 0.08: on the
 * frame's decoded,
 * enhanced model the smoothing as TIA-102.BABA specifies it
 * (mbe_applyAdaptiveSmoothingWithRm0Limit(), the error rate the path computes)
 * voices bands the decode left unvoiced, and the case says so first. The
 * stream then plays that frame and the next exactly as the same stream at an
 * error rate of 0, under which the threshold is never passed: the samples bit
 * for bit and all three states alike but for the error rate and the amplitude
 * threshold the error counts move; the model it synthesized keeps the decoded
 * voicing, band for band, and carries the smoothed energy, the amplitude
 * threshold and the magnitudes TIA-102.BABA's smoothing gives, by bits. The frames: a voice frame of V/UV row 16 (no voiced band), one of
 * row 8 (voiced in its lower bands), one of row 18 (a pulsed row) and a silence
 * frame (b0 124, b1 16). At 0.2 the frame is muted and synthesized unheard,
 * its model keeping the decoded voicing too.
 */
static void
test_smoothing_voices_no_band(void) {
    static const int frames[4][9] = {
        {40, 16, 20, 200, 90, 17, 11, 3, 6},
        {40, 8, 20, 200, 90, 17, 11, 3, 6},
        {37, 18, 20, 200, 90, 17, 11, 3, 6},
        {124, 16, 20, 76, 0, 10, 5, 5, 3},
    };
    for (int f = 0; f < 4; ++f) {
        const float level = (f == 2) ? 17.0f : 21.0f;
        char bits[49], next[49];
        pack_b(bits, frames[f]);
        pack_b(next, k_voice_next);
        struct stream a, b;
        stream_loud_history(&a, level, 0.08f);
        stream_loud_history(&b, level, 0.0f);

        /* The decoded model, and what TIA-102.BABA's smoothing makes of it. */
        mbe_parms dcur = a.cur, dprev = a.prev;
        const int kind = mbe_decodeAmbe2450Parms(bits, &dcur, &dprev);
        assert(kind >= 0);
        (void)kind;
        mbe_parms smoothed = dcur;
        smoothed.errorRate = (0.95f * a.prev.errorRate);
        smoothed.errorCountTotal = 0;
        smoothed.errorCount4 = 0;
        const float rm0 = mbe_spectralAmpEnhanceWithRm0(&smoothed, MBE_HIGH_BAND_GAIN_AMBE2450);
        mbe_applyAdaptiveSmoothingWithRm0Limit(&smoothed, &a.prev_enh, rm0, MBE_AMPLITUDE_LIMIT_NONE);
        assert(voiced_count(&smoothed) > voiced_count(&dcur));

        stream_frame(&a, bits, 0, 0);
        stream_frame(&b, bits, 0, 0);
        assert(!has_flag(&a, MBE_PROCESS_FLAG_MUTE) && !has_flag(&b, MBE_PROCESS_FLAG_MUTE));
        assert(has_flag(&a, MBE_PROCESS_FLAG_SILENCE) == (f == 3));
        assert(float_array_bits_equal(a.out, b.out, 160));
        const int states_alike = alike_but_error_fields(&a.cur, &b.cur) && alike_but_error_fields(&a.prev, &b.prev)
                                 && alike_but_error_fields(&a.prev_enh, &b.prev_enh);
        assert(states_alike);
        (void)states_alike;
        if (f < 3) {
            assert(a.prev_enh.L == dcur.L && voiced_count(&a.prev_enh) == voiced_count(&dcur));
            assert(memcmp(&a.prev_enh.Vl[1], &dcur.Vl[1], sizeof(int) * (size_t)dcur.L) == 0);
        } else {
            assert(voiced_count(&a.prev_enh) == 0);
        }
        /* The rest of the smoothing as TIA-102.BABA's: the smoothed energy,
         * the amplitude threshold and the magnitudes it leaves, by bits. */
        assert(float_bits_equal(a.prev_enh.localEnergy, smoothed.localEnergy));
        assert(a.prev_enh.amplitudeThreshold == smoothed.amplitudeThreshold);
        assert(a.prev_enh.L == smoothed.L && float_array_bits_equal(&a.prev_enh.Ml[1], &smoothed.Ml[1], smoothed.L));
        stream_frame(&a, next, 0, 0);
        stream_frame(&b, next, 0, 0);
        assert(float_array_bits_equal(a.out, b.out, 160));
        const int next_alike = alike_but_error_fields(&a.prev_enh, &b.prev_enh);
        assert(next_alike);
        (void)next_alike;

        struct stream m;
        stream_loud_history(&m, level, 0.2f);
        stream_frame(&m, bits, 0, 0);
        assert(has_flag(&m, MBE_PROCESS_FLAG_MUTE));
        assert(voiced_count(&m.prev_enh) == ((f < 3) ? voiced_count(&dcur) : 0));
    }
}

/*
 * mbe_applyAdaptiveSmoothingKeepingVoicing() is TIA-102.BABA's smoothing
 * (mbe_applyAdaptiveSmoothingWithRm0Limit()) but for the voicing: on a model
 * of 20 bands with every third voiced, sentinels in Vl[0] and in Vl[56] (a
 * slot above L, which a restore of Vl[0..L] alone would lose) and magnitudes
 * that pass the threshold an error rate of 0.08 sets, the smoothed energy, the
 * amplitude threshold and every magnitude equal the ordinary smoothing's by
 * bits, which voices bands, while Vl[0..56] stay as they were. Three cases:
 * no scaling (the rate-33 limit, MBE_AMPLITUDE_LIMIT_NONE), eq 116's scaling
 * (MBE_AMPLITUDE_LIMIT_SPEC, amplitudes summing past 20480) and the rate-33
 * limit's numeric guard (amplitudes summing past 10^9), the last two scaling
 * every magnitude.
 */
static void
test_keeping_voicing_smoothing(void) {
    static const float levels[3] = {300.0f, 3000.0f, 1.0e8f};

    static const enum mbe_amplitude_limit limits[3] = {MBE_AMPLITUDE_LIMIT_NONE, MBE_AMPLITUDE_LIMIT_SPEC,
                                                       MBE_AMPLITUDE_LIMIT_NONE};

    for (int c = 0; c < 3; ++c) {
        mbe_parms model, prev, unused;
        mbe_initMbeParms(&model, &prev, &unused);
        model.L = 20;
        model.w0 = 0.15f;
        model.errorRate = 0.08f;
        model.errorCountTotal = 6;
        model.Vl[0] = 0x5A5A5A;
        model.Vl[56] = 0x0F0F0F; /* an inactive slot above L */
        for (int l = 1; l <= model.L; ++l) {
            model.Vl[l] = (l % 3) == 0;
            model.Ml[l] = levels[c] * (1.0f + (0.05f * (float)l));
        }
        prev.localEnergy = 10000.0f;
        const float rm0 = 1.0e6f;
        mbe_parms ordinary = model, keeping = model;
        mbe_applyAdaptiveSmoothingWithRm0Limit(&ordinary, &prev, rm0, limits[c]);
        mbe_applyAdaptiveSmoothingKeepingVoicing(&keeping, &prev, rm0, limits[c]);
        assert(voiced_count(&ordinary) > voiced_count(&model));
        assert(float_bits_equal(keeping.localEnergy, ordinary.localEnergy)
               && !float_bits_equal(keeping.localEnergy, model.localEnergy));
        assert(keeping.amplitudeThreshold == ordinary.amplitudeThreshold);
        assert(float_array_bits_equal(keeping.Ml, ordinary.Ml, 57));
        assert(memcmp(keeping.Vl, model.Vl, sizeof(model.Vl)) == 0);
        assert((c == 0) == float_bits_equal(keeping.Ml[1], model.Ml[1]));
    }
}

int
main(void) {
    test_repeat_preserves_model();
    test_frame_after_tone();
    test_release_after_repeat_mute();
    test_release_after_error_rate_mute();
    test_repeat_after_mute_starts_from_silence();
    test_silence_frame_after_mute_or_tone();
    test_dvsi_silence_vector();
    test_silence_freezes_history();
    test_silence_model_both_codes();
    test_silence_codes_by_row();
    test_silence_rows_after_tone_and_mute();
    test_silence_holds_previous_model();
    test_pulse_train_through_one_silence_frame();
    test_consecutive_silence_frames();
    test_silence_first_after_init();
    test_repeat_after_silence_repeats_silence();
    test_silence_flag_round_trip();
    test_erasure_run_repeats_then_mutes();
    test_repeat_advances_error_rate();
    test_error_rate_mute_boundary();
    test_mute_fades_the_last_frame();
    test_mute_onsets();
    test_mute_after_silence_frame();
    test_rows_13_15_17_mid_voicing();
    test_row15_keeps_the_train();
    test_train_through_row17();
    test_repeat_of_rows_13_15_17();
    test_p25_mark_in_state();
    test_tone_after_rows_13_15_17();
    test_row17_then_row16();
    test_rows_13_15_17_after_mute_or_tone();
    test_mute_fades_a_held_tone();
    test_mute_first_frame();
    test_noise_generator_through_frame_kinds();
    test_valid_tone_keeps_state();
    test_tone_255_is_erasure();
    test_all_ones_frame();
    test_lost_frames_repeat_a_tone();
    test_tone_after_repeated_tone();
    test_invalid_tone_is_erasure();
    test_unverified_tone_is_erasure();
    test_classify_matches_decode();
    test_tone_repeat_and_mute_order();
    test_repeat_count_is_clamped();
    test_null_result();
    test_aliased_parms_rejected();
    test_limit_after_tone_tail();
    test_limit_tone_over_speech();
    test_limit_mute_over_speech();
    test_unlimited_tone_rendering();
    test_tone_played_steps();
    test_tone_start_phase();
    test_loud_tone_tail();
    test_loud_tone_first_frame();
    test_invalid_held_tone();
    test_played_tone_table_pinned();
    test_frame_after_heard_silence();
    test_frame_after_forged_silence();
    test_silence_mean_oracle();
    test_silence_mean_oracle_silent_bands();
    test_silence_gain_bounds_are_the_decoders();
    test_smoothing_voices_no_band();
    test_keeping_voicing_smoothing();
    printf("test_ambe2450_frame_types: OK\n");
    return 0;
}
