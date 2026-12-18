// SPDX-License-Identifier: GPL-2.0-or-later
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 */

/*
 * A magnitude Ml[1..L] that is negative (other than -0), a NaN or infinite is
 * none in three functions, which set it to +0 in the model before they
 * compute with it (docs/dvsi-parity.md, "Untrusted magnitudes"): the spectral
 * enhancement, the public synthesizer (both models) and the public adaptive
 * smoothing; in each build such a state then plays as its zeroed twin plays in
 * that build. Both sides of every comparison run this library in one build:
 * no tolerance, and nothing compared across builds.
 *
 * - The pass itself (mbe_clear_untrusted_magnitudes()): the stored bits right
 *   after it, every class at +0, every positive magnitude, -0 and every slot
 *   above L as written, a model of invalid L untouched, a second pass a no-op.
 * - Each codec's data path, every class in all three states, replayed by a
 *   lost frame and two frames after it: status, the whole result and the
 *   samples by their bits as the zeroed twin's, and the returned states by
 *   their bits but for slots of Ml holding the caller's value (its class, for
 *   a NaN, whose payload a float copy can quiet) where the twin holds +0, the
 *   count of such slots per state pinned per codec, kind of class, extent and
 *   frame (the value stays in a model a path does not pass through the three
 *   functions and in slots above a later frame's L); the forgery changes the
 *   stream's samples (the fixture reaches the reader).
 * - A decode that writes such a value (an infinite magnitude from a log
 *   magnitude of 65536 in the history): finite samples, the model played +0.
 * - The enhancement on every class and sentinels above L; a clean model
 *   through the wrapper as through mbe_spectral_enhance(), bit for bit.
 * - The public synthesizer, float and 16-bit, every class in the current
 *   model, the previous one, both and one model passed as both: finite
 *   samples and both returned models as the twin's, by their bits; a
 *   rejected call leaves both models' bits as they were.
 * - The public adaptive smoothing: the model as its twin's, by its bits.
 *
 * Every value of a class is written and read with memcpy (a float copy in an
 * x87 build quiets a signalling NaN).
 */
#include <assert.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "mbe_adaptive.h"
#include "mbelib-neo/mbelib.h"

enum codec { C_DSTAR, C_R33, C_P25, C_PROVOICE, C_COUNT };

static const char* const codec_names[C_COUNT] = {"D-STAR", "rate 33", "P25", "ProVoice"};

/* The classes: a negative value, a quiet and a signalling NaN of either sign, both infinities, -0, a negative
 * subnormal. */
enum klass {
    K_NEGATIVE,
    K_NAN,
    K_NEG_NAN,
    K_SNAN,
    K_NEG_SNAN,
    K_POS_INF,
    K_NEG_INF,
    K_NEG_ZERO,
    K_NEG_SUBNORMAL,
    K_COUNT
};

static const uint32_t class_bits[K_COUNT] = {0xC5CCCCCDu /* -6553.6 */,
                                             0x7FC00000u,
                                             0xFFC00000u,
                                             0x7F800057u,
                                             0xFF800057u,
                                             0x7F800000u,
                                             0xFF800000u,
                                             0x80000000u,
                                             0x80000001u};
static const char* const class_names[K_COUNT] = {"negative", "NaN",  "-NaN", "sNaN",      "-sNaN",
                                                 "+inf",     "-inf", "-0",   "-subnormal"};

/* Where: one harmonic, every third, all of them; and the review's dial shape (Ml[4] 327680, Ml[5] 655360, every third
 * other harmonic the class, the rest 0, log2Ml -4). */
enum extent { E_ONE, E_THIRDS, E_ALL, E_DIAL, E_COUNT };

static uint32_t rng = 0x2468ACE1u;

static unsigned
next_bit(void) {
    rng ^= rng << 13;
    rng ^= rng >> 17;
    rng ^= rng << 5;
    return rng & 1u;
}

static uint32_t
bits_of(float x) {
    uint32_t b;
    memcpy(&b, &x, sizeof(b));
    return b;
}

/* A magnitude the rule takes as none (negative other than -0, NaN, infinite), by its bits: the test's own copy. */
static int
untrusted(float m) {
    const uint32_t b = bits_of(m);
    return (b > 0x80000000u) || ((b & 0x7F800000u) == 0x7F800000u);
}

enum { WORDS = sizeof(mbe_parms) / sizeof(uint32_t), ML_FIRST = offsetof(mbe_parms, Ml) / sizeof(uint32_t) };

typedef char words_cover_the_state[(sizeof(mbe_parms) % sizeof(uint32_t)) == 0 ? 1 : -1];

static int
samples_alike(const float* a, const float* b) {
    for (int n = 0; n < 160; ++n) {
        if (bits_of(a[n]) != bits_of(b[n])) {
            return 0;
        }
    }
    return 1;
}

static int
samples_finite(const float* a) {
    for (int n = 0; n < 160; ++n) {
        if ((bits_of(a[n]) & 0x7F800000u) == 0x7F800000u) {
            return 0;
        }
    }
    return 1;
}

/* Whether a word holds the class's value: exactly, or for a NaN class any NaN (a float copy in an x87 build quiets a
 * signalling NaN; only the class is checked, not its payload or sign). */
static int
holds_value(uint32_t word, uint32_t value) {
    const int nan_class = ((value & 0x7F800000u) == 0x7F800000u) && ((value & 0x007FFFFFu) != 0u);
    if (!nan_class) {
        return word == value;
    }
    return ((word & 0x7F800000u) == 0x7F800000u) && ((word & 0x007FFFFFu) != 0u);
}

/*
 * Two returned states by their bits: alike but for slots of Ml[0..56] where `a` holds the class's value and `b` +0
 * (the caller's value left in a model the library does not rewrite, the twin's +0 there). Returns 0 if any other
 * word differs, else 1; `slots` holds, per state, a bit for each index of Ml holding such a value.
 */
static int
states_alike_but_value(const mbe_parms a[3], const mbe_parms b[3], uint32_t value, uint64_t slots[3]) {
    slots[0] = slots[1] = slots[2] = 0u;
    for (int i = 0; i < 3; ++i) {
        uint32_t x[WORDS], y[WORDS];
        memcpy(x, &a[i], sizeof(x));
        memcpy(y, &b[i], sizeof(y));
        for (size_t k = 0; k < WORDS; ++k) {
            if (x[k] == y[k]) {
                continue;
            }
            const int in_ml = k >= ML_FIRST && k <= ML_FIRST + 56;
            if (!in_ml || !holds_value(x[k], value) || y[k] != 0u) {
                return 0;
            }
            slots[i] |= UINT64_C(1) << (k - ML_FIRST);
        }
    }
    return 1;
}

static int
results_alike(const mbe_process_result* a, const mbe_process_result* b) {
    return a->c0_errors == b->c0_errors && a->protected_errors == b->protected_errors && a->c4_errors == b->c4_errors
           && a->total_errors == b->total_errors && a->flags == b->flags;
}

/* One frame of a codec's public data path; `lost` asks for a lost frame (C0 uncorrectable for D-STAR and rate 33,
 * C0 and total errors over P25's repeat threshold for P25 and ProVoice). */
static int
frame(enum codec c, const char* bits, int lost, float out[160], mbe_process_result* r, mbe_parms s[3]) {
    mbe_initProcessResult(r);
    if (lost) {
        r->flags = MBE_PROCESS_FLAG_C0_VALID;
        r->c0_errors = (c == C_DSTAR || c == C_R33) ? 4 : 3;
        r->protected_errors = 9;
        r->total_errors = r->c0_errors + 9;
        if (c == C_DSTAR || c == C_R33) {
            r->flags |= MBE_PROCESS_FLAG_C0_UNCORRECTABLE;
        }
    }
    if (c == C_PROVOICE) {
        r->flags |= MBE_PROCESS_FLAG_PROVOICE;
    }
    switch (c) {
        case C_DSTAR: return mbe_processAmbe2400Dataf(out, r, bits, &s[0], &s[1], &s[2]);
        case C_R33: return mbe_processAmbe2450Dataf(out, r, bits, &s[0], &s[1], &s[2]);
        default: return mbe_processImbe4400Dataf(out, r, bits, &s[0], &s[1], &s[2]);
    }
}

/* Ml[1..L] (L clamped to 1..56) set as the extent says, to the class's value. */
static void
set_bits(float* slot, uint32_t b) {
    memcpy(slot, &b, sizeof(b));
}

static void
forge(mbe_parms* mp, enum klass k, enum extent e) {
    const uint32_t v = class_bits[k];
    const int L = (mp->L >= 1 && mp->L <= 56) ? mp->L : 56;
    for (int l = 1; l <= L; ++l) {
        switch (e) {
            case E_ONE:
                if (l == 2) {
                    set_bits(&mp->Ml[l], v);
                }
                break;
            case E_THIRDS:
                if ((l % 3) == 0) {
                    set_bits(&mp->Ml[l], v);
                }
                break;
            case E_ALL: set_bits(&mp->Ml[l], v); break;
            default:
                set_bits(&mp->Ml[l], (l == 4)         ? 0x48A00000u /* 327680 */
                                     : (l == 5)       ? 0x49200000u /* 655360 */
                                     : ((l % 3) == 0) ? v
                                                      : 0u);
                mp->log2Ml[l] = -4.0f;
                break;
        }
    }
}

static uint32_t
slot_bits(const float* slot) {
    uint32_t b;
    memcpy(&b, slot, sizeof(b));
    return b;
}

/* The same states with every untrusted magnitude of Ml[1..L] at +0, and -0 too unless `keep_neg_zero`. */
static void
zeroed_as(const mbe_parms* in, mbe_parms* out, int n, int keep_neg_zero) {
    for (int i = 0; i < n; ++i) {
        memcpy(&out[i], &in[i], sizeof(mbe_parms));
        const int L = (out[i].L >= 1 && out[i].L <= 56) ? out[i].L : 56;
        for (int l = 1; l <= L; ++l) {
            const uint32_t b = slot_bits(&out[i].Ml[l]);
            if ((b > 0x80000000u) || ((b & 0x7F800000u) == 0x7F800000u) || (!keep_neg_zero && b == 0x80000000u)) {
                set_bits(&out[i].Ml[l], 0u);
            }
        }
    }
}

static void
zeroed(const mbe_parms in[3], mbe_parms out[3]) {
    zeroed_as(in, out, 3, 0);
}

/* The slots of Ml holding the caller's value in each returned state after each of the three frames (the lost frame
 * and the two after it), a bit per index of Ml: [codec][-0 or another class][extent][frame][cur, prev, enhanced],
 * observed and pinned. The value stays in a model a path does not pass through the three functions (P25's and
 * ProVoice's repeat copies the raw model into prev_mp, D-STAR's keeps prev_mp as its history, rate 33's replays the
 * enhanced history without the enhancement and copies it back), in the decoders' copies of Ml[1] into Ml[0] and of
 * Ml[L] past L, and in slots above a later frame's L, which no decode rewrites in every state; -0 is kept in the
 * enhanced model too. D-STAR's lost frame here is one the decoders did not trust (an uncorrectable C0 word), which is
 * not decoded (#253): it leaves the slots a b0 125 lost frame leaves, where 2.6.15 decoded it and left
 * the forged value in more slots of all three states. Rate 33's second frame after the forging is a frame of V/UV row 18..31, which decodes on 56
 * bands and rewrites every slot (before the 56-band grid it took its code's 16 bands and left the forged slots
 * above 16, 18 or 17 to 19, as they were; the same stream with that frame at row 16 keeps that check,
 * expected_r33_ordinary). */
static const uint64_t expected_slots[C_COUNT][2][E_COUNT][3][3] = {
    {{{{UINT64_C(0x0), UINT64_C(0x4), UINT64_C(0x0)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)}},
      {{UINT64_C(0x0), UINT64_C(0x1248), UINT64_C(0x0)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)}},
      {{UINT64_C(0x0), UINT64_C(0x1ffe), UINT64_C(0x0)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)}},
      {{UINT64_C(0x0), UINT64_C(0x1248), UINT64_C(0x0)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)}}},
     {{{UINT64_C(0x4), UINT64_C(0x4), UINT64_C(0x4)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)}},
      {{UINT64_C(0x1248), UINT64_C(0x1248), UINT64_C(0x1248)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)}},
      {{UINT64_C(0x1ffe), UINT64_C(0x1ffe), UINT64_C(0x1ffe)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)}},
      {{UINT64_C(0x1248), UINT64_C(0x1248), UINT64_C(0x1248)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)}}}}, /* D-STAR */
    {{{{UINT64_C(0x4), UINT64_C(0x4), UINT64_C(0x4)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)}},
      {{UINT64_C(0x49248), UINT64_C(0x49248), UINT64_C(0x49248)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)}},
      {{UINT64_C(0xffffe), UINT64_C(0xffffe), UINT64_C(0xffffe)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)}},
      {{UINT64_C(0x49248), UINT64_C(0x49248), UINT64_C(0x49248)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)}}},
     {{{UINT64_C(0x4), UINT64_C(0x4), UINT64_C(0x4)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)}},
      {{UINT64_C(0x49248), UINT64_C(0x49248), UINT64_C(0x49248)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)}},
      {{UINT64_C(0xffffe), UINT64_C(0xffffe), UINT64_C(0xffffe)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)}},
      {{UINT64_C(0x49248), UINT64_C(0x49248), UINT64_C(0x49248)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)}}}}, /* rate 33 */
    {{{{UINT64_C(0x0), UINT64_C(0x4), UINT64_C(0x0)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)}},
      {{UINT64_C(0x0), UINT64_C(0x249249249248), UINT64_C(0x0)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)}},
      {{UINT64_C(0x1), UINT64_C(0x3fffffffffff), UINT64_C(0x1)},
       {UINT64_C(0x1), UINT64_C(0x1), UINT64_C(0x1)},
       {UINT64_C(0x1), UINT64_C(0x1), UINT64_C(0x1)}},
      {{UINT64_C(0x0), UINT64_C(0x249249249248), UINT64_C(0x0)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)}}},
     {{{UINT64_C(0x4), UINT64_C(0x4), UINT64_C(0x4)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)}},
      {{UINT64_C(0x249249249248), UINT64_C(0x249249249248), UINT64_C(0x249249249248)},
       {UINT64_C(0x249200000000), UINT64_C(0x249200000000), UINT64_C(0x249200000000)},
       {UINT64_C(0x240000000000), UINT64_C(0x240000000000), UINT64_C(0x240000000000)}},
      {{UINT64_C(0x3fffffffffff), UINT64_C(0x3fffffffffff), UINT64_C(0x3fffffffffff)},
       {UINT64_C(0x3fff00000001), UINT64_C(0x3fff00000001), UINT64_C(0x3fff00000001)},
       {UINT64_C(0x3f0000000001), UINT64_C(0x3f0000000001), UINT64_C(0x3f0000000001)}},
      {{UINT64_C(0x249249249248), UINT64_C(0x249249249248), UINT64_C(0x249249249248)},
       {UINT64_C(0x249200000000), UINT64_C(0x249200000000), UINT64_C(0x249200000000)},
       {UINT64_C(0x240000000000), UINT64_C(0x240000000000), UINT64_C(0x240000000000)}}}}, /* P25 */
    {{{{UINT64_C(0x0), UINT64_C(0x4), UINT64_C(0x0)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)}},
      {{UINT64_C(0x0), UINT64_C(0x9249249249248), UINT64_C(0x0)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)}},
      {{UINT64_C(0x1), UINT64_C(0xfffffffffffff), UINT64_C(0x1)},
       {UINT64_C(0x1), UINT64_C(0x1), UINT64_C(0x1)},
       {UINT64_C(0x1), UINT64_C(0x1), UINT64_C(0x1)}},
      {{UINT64_C(0x0), UINT64_C(0x9249249249248), UINT64_C(0x0)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)}}},
     {{{UINT64_C(0x4), UINT64_C(0x4), UINT64_C(0x4)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)},
       {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)}},
      {{UINT64_C(0x9249249249248), UINT64_C(0x9249249249248), UINT64_C(0x9249249249248)},
       {UINT64_C(0x9249249249000), UINT64_C(0x9249249249000), UINT64_C(0x9249249249000)},
       {UINT64_C(0x9240000000000), UINT64_C(0x9240000000000), UINT64_C(0x9240000000000)}},
      {{UINT64_C(0xfffffffffffff), UINT64_C(0xfffffffffffff), UINT64_C(0xfffffffffffff)},
       {UINT64_C(0xffffffffff001), UINT64_C(0xffffffffff001), UINT64_C(0xffffffffff001)},
       {UINT64_C(0xffe0000000001), UINT64_C(0xffe0000000001), UINT64_C(0xffe0000000001)}},
      {{UINT64_C(0x9249249249248), UINT64_C(0x9249249249248), UINT64_C(0x9249249249248)},
       {UINT64_C(0x9249249249000), UINT64_C(0x9249249249000), UINT64_C(0x9249249249000)},
       {UINT64_C(0x9240000000000), UINT64_C(0x9240000000000), UINT64_C(0x9240000000000)}}}}, /* ProVoice */
};

/* Rate 33's pins when the second frame after the forging is a voice frame of V/UV row 16 at its own code (16
 * bands): the forged slots above 16 (18, or 17 to 19) stay as they were in all three returned states, as rate 33's
 * second frame left them before that frame of the stream decoded on 56 bands. */
static const uint64_t expected_r33_ordinary[2][E_COUNT][3][3] = {
    {{{UINT64_C(0x4), UINT64_C(0x4), UINT64_C(0x4)},
      {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)},
      {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)}},
     {{UINT64_C(0x49248), UINT64_C(0x49248), UINT64_C(0x49248)},
      {UINT64_C(0x40000), UINT64_C(0x40000), UINT64_C(0x40000)},
      {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)}},
     {{UINT64_C(0xffffe), UINT64_C(0xffffe), UINT64_C(0xffffe)},
      {UINT64_C(0xe0000), UINT64_C(0xe0000), UINT64_C(0xe0000)},
      {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)}},
     {{UINT64_C(0x49248), UINT64_C(0x49248), UINT64_C(0x49248)},
      {UINT64_C(0x40000), UINT64_C(0x40000), UINT64_C(0x40000)},
      {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)}}},
    {{{UINT64_C(0x4), UINT64_C(0x4), UINT64_C(0x4)},
      {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)},
      {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)}},
     {{UINT64_C(0x49248), UINT64_C(0x49248), UINT64_C(0x49248)},
      {UINT64_C(0x40000), UINT64_C(0x40000), UINT64_C(0x40000)},
      {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)}},
     {{UINT64_C(0xffffe), UINT64_C(0xffffe), UINT64_C(0xffffe)},
      {UINT64_C(0xe0000), UINT64_C(0xe0000), UINT64_C(0xe0000)},
      {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)}},
     {{UINT64_C(0x49248), UINT64_C(0x49248), UINT64_C(0x49248)},
      {UINT64_C(0x40000), UINT64_C(0x40000), UINT64_C(0x40000)},
      {UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0)}}},
};

/* Rate 33's V/UV row field b1 in the 49 parameter bits. */
static const int r33_b1_bits[5] = {4, 5, 6, 7, 35};

/*
 * A stream of a codec: three frames of random bits from the initial state, then the forged states (all three) and a
 * lost frame, then two frames of random bits, against the same with the magnitudes at +0 and against the stream with
 * no forgery (the lost frame's samples must differ from that one's: the forgery reaches the reader). With
 * `ordinary`, rate 33's second frame after the forging (a frame of V/UV row 18..31 in the random stream) is given
 * row 16, so that a narrow successor (16 bands) keeps the forged slots above its L (expected_r33_ordinary).
 */
static int
replay(enum codec c, enum klass k, enum extent e, int ordinary) {
    mbe_parms s[3];
    char bits[5][88];
    float out[160];
    mbe_process_result r;
    rng = 0x2468ACE1u + (uint32_t)c * 977u;
    for (int f = 0; f < 5; ++f) {
        for (int i = 0; i < 88; ++i) {
            bits[f][i] = (char)next_bit();
        }
    }
    if (ordinary && c == C_R33) {
        for (int i = 0; i < 5; ++i) {
            bits[4][r33_b1_bits[i]] = (char)((16 >> (4 - i)) & 1);
        }
    }
    mbe_setThreadRngSeed(17u);
    mbe_initMbeParms(&s[0], &s[1], &s[2]);
    for (int f = 0; f < 3; ++f) {
        (void)frame(c, bits[f], 0, out, &r, s);
    }
    mbe_parms a[3], z[3], u[3] = {s[0], s[1], s[2]};
    for (int i = 0; i < 3; ++i) {
        a[i] = s[i];
        forge(&a[i], k, e);
    }
    zeroed(a, z);
    int alike = 1, reaches = 1;
    for (int f = 0; f < 3; ++f) {
        float oa[160], oz[160], ou[160];
        mbe_process_result ra, rz, ru;
        const char* b = (f == 0) ? bits[3] : bits[(f == 1) ? 4 : 0];
        mbe_setThreadRngSeed(100u + (uint32_t)f);
        const int rca = frame(c, b, f == 0, oa, &ra, a);
        mbe_setThreadRngSeed(100u + (uint32_t)f);
        const int rcz = frame(c, b, f == 0, oz, &rz, z);
        mbe_setThreadRngSeed(100u + (uint32_t)f);
        (void)frame(c, b, f == 0, ou, &ru, u);
        if (f == 0) {
            reaches = !samples_alike(oa, ou);
        }
        uint64_t slots[3];
        const int states_ok = states_alike_but_value(a, z, class_bits[k], slots);
        const uint64_t* pinned = (ordinary && c == C_R33) ? expected_r33_ordinary[k == K_NEG_ZERO][e][f]
                                                          : expected_slots[c][k == K_NEG_ZERO][e][f];
        alike &= rca == rcz && samples_alike(oa, oz) && results_alike(&ra, &rz) && states_ok && slots[0] == pinned[0]
                 && slots[1] == pinned[1] && slots[2] == pinned[2];
        if (!alike) {
            printf("%s %s %d: frame %d after the forging differs (rc %d/%d, samples %s, states %s, slots %016llx "
                   "%016llx %016llx, pinned %016llx %016llx %016llx)\n",
                   codec_names[c], class_names[k], (int)e, f, rca, rcz, samples_alike(oa, oz) ? "alike" : "differ",
                   states_ok ? "alike" : "differ", (unsigned long long)slots[0], (unsigned long long)slots[1],
                   (unsigned long long)slots[2], (unsigned long long)pinned[0], (unsigned long long)pinned[1],
                   (unsigned long long)pinned[2]);
            break;
        }
    }
    if (!reaches) {
        printf("%s %s %d: the forgery does not change the stream's samples\n", codec_names[c], class_names[k], (int)e);
    }
    return alike && reaches;
}

static void
test_codec_paths(void) {
    int cases = 0;
    for (int c = 0; c < C_COUNT; ++c) {
        for (int k = 0; k < K_COUNT; ++k) {
            for (int e = 0; e < E_COUNT; ++e) {
                const int ok = replay((enum codec)c, (enum klass)k, (enum extent)e, 0);
                assert(ok);
                (void)ok;
                cases++;
                if (c == C_R33) {
                    const int narrow = replay((enum codec)c, (enum klass)k, (enum extent)e, 1);
                    assert(narrow);
                    (void)narrow;
                    cases++;
                }
            }
        }
    }
    printf(
        "untrusted magnitudes: %d replays (4 codecs and rate 33 with a narrow successor, 9 classes, 4 extents) play as "
        "their zeroed twins in this build\n",
        cases);
}

/* The decode itself writes one: from the initial state with log2Ml[4] of the history at 65536, an all-zero P25
 * frame decodes to an infinite magnitude at harmonic 1; through the data path the frame plays finite samples, the
 * history keeps the value as decoded and the model played has +0 there. */
static void
test_decoded_infinity(void) {
    mbe_parms cur, prev, enh;
    char d[88] = {0};
    mbe_initMbeParms(&cur, &prev, &enh);
    prev.log2Ml[4] = 65536.0f;
    const int rc = mbe_decodeImbe4400Parms(d, &cur, &prev);
    assert(rc == 0 && bits_of(cur.Ml[1]) == 0x7F800000u);
    (void)rc;
    mbe_parms a = cur, z = cur;
    z.Ml[1] = 0.0f;
    mbe_spectralAmpEnhance(&a);
    mbe_spectralAmpEnhance(&z);
    for (int l = 0; l <= 56; ++l) {
        assert(bits_of(a.Ml[l]) == bits_of(z.Ml[l]));
    }
    float out[160];
    mbe_process_result r;
    mbe_initMbeParms(&cur, &prev, &enh);
    prev.log2Ml[4] = 65536.0f;
    mbe_initProcessResult(&r);
    (void)mbe_processImbe4400Dataf(out, &r, d, &cur, &prev, &enh);
    assert(samples_finite(out));
    assert(bits_of(prev.Ml[1]) == 0x7F800000u && bits_of(enh.Ml[1]) == 0u);
    puts("untrusted magnitudes: a decoded infinity plays finite samples, the history keeping it, the model played +0");
}

/* A model of L harmonics at pitch w0 with positive magnitudes. */
static mbe_parms
model(int L, float w0) {
    mbe_parms cur, prev, e;
    mbe_initMbeParms(&cur, &prev, &e);
    cur.L = L;
    cur.w0 = w0;
    for (int l = 1; l <= L; ++l) {
        cur.Ml[l] = 100.0f + 37.0f * (float)((l * 7) % 11);
        cur.log2Ml[l] = log2f(cur.Ml[l]);
        cur.Vl[l] = (l % 2);
    }
    return cur;
}

/* Two models by their bits. */
static int
models_alike(const mbe_parms* a, const mbe_parms* b) {
    uint32_t p[WORDS], q[WORDS];
    memcpy(p, a, sizeof(p));
    memcpy(q, b, sizeof(q));
    for (size_t k = 0; k < WORDS; ++k) {
        if (p[k] != q[k]) {
            return 0;
        }
    }
    return 1;
}

/* The pass itself, its stored bits read right after it: every class in Ml[1..L] at +0, every positive magnitude
 * (+0, the least and the largest subnormal, FLT_MIN, 100, FLT_MAX) and -0 as written, every slot above L as written
 * (each class there), a model whose L is out of range untouched, and a second pass changing nothing. */
static void
test_the_pass(void) {
    static const uint32_t positive[] = {0x00000000u, 0x00000001u, 0x007FFFFFu, 0x00800000u, 0x42C80000u, 0x7F7FFFFFu};
    mbe_parms m = model(40, 0.15f), before;
    for (int l = 1; l <= 40; ++l) {
        set_bits(&m.Ml[l], (l <= 18) ? class_bits[(l - 1) % K_COUNT] : positive[(l - 19) % 6]);
    }
    for (int l = 41; l <= 56; ++l) {
        set_bits(&m.Ml[l], class_bits[l % K_COUNT]);
    }
    memcpy(&before, &m, sizeof(m));
    mbe_clear_untrusted_magnitudes(&m);
    for (int l = 0; l <= 56; ++l) {
        const uint32_t was = slot_bits(&before.Ml[l]), now = slot_bits(&m.Ml[l]);
        const int cleared = l >= 1 && l <= 40 && ((was > 0x80000000u) || ((was & 0x7F800000u) == 0x7F800000u));
        assert(now == (cleared ? 0u : was));
        (void)now;
        (void)cleared;
    }
    memcpy(&before, &m, sizeof(m));
    mbe_clear_untrusted_magnitudes(&m);
    assert(models_alike(&m, &before));
    static const int bad_counts[] = {0, 57, -1};
    for (size_t i = 0; i < sizeof(bad_counts) / sizeof(bad_counts[0]); ++i) {
        mbe_parms x = model(30, 0.2f);
        forge(&x, K_NAN, E_THIRDS);
        x.L = bad_counts[i];
        memcpy(&before, &x, sizeof(x));
        mbe_clear_untrusted_magnitudes(&x);
        assert(models_alike(&x, &before));
    }
    puts("untrusted magnitudes: the pass clears every class in Ml[1..L] and writes nothing else; a second pass changes "
         "nothing");
}

static void
test_enhancement(void) {
    int cases = 0;
    for (int k = 0; k < K_COUNT; ++k) {
        for (int e = 0; e < E_COUNT; ++e) {
            mbe_parms a = model(30, 0.2f), z;
            forge(&a, (enum klass)k, (enum extent)e);
            /* sentinels of the class above L: their stored bits survive the enhancement (not that no arithmetic
             * reads them: vector arithmetic may) */
            for (int l = 31; l <= 56; ++l) {
                set_bits(&a.Ml[l], class_bits[k]);
            }
            zeroed_as(&a, &z, 1, 1);
            mbe_spectralAmpEnhance(&a);
            mbe_spectralAmpEnhance(&z);
            assert(models_alike(&a, &z));
            for (int l = 1; l <= a.L; ++l) {
                assert(!untrusted(a.Ml[l]));
            }
            for (int l = 31; l <= 56; ++l) {
                assert(slot_bits(&a.Ml[l]) == class_bits[k]);
            }
            cases++;
        }
    }
    /* every magnitude such a value: nothing left, the model all zero (-0 kept where it was), finite */
    for (int k = 0; k < K_COUNT; ++k) {
        mbe_parms a = model(25, 0.25f);
        forge(&a, (enum klass)k, E_ALL);
        mbe_spectralAmpEnhance(&a);
        for (int l = 1; l <= a.L; ++l) {
            assert(slot_bits(&a.Ml[l]) == ((k == K_NEG_ZERO) ? 0x80000000u : 0u));
        }
    }
    /* A clean model through the wrapper enhances bit for bit as through the enhancement proper, returning the same
     * energy: the pass writes no positive magnitude. */
    static const uint32_t positive[] = {0x7F7FFFFFu /* FLT_MAX */,
                                        0x7F000000u /* 2^127 */,
                                        0x7E967699u /* 1e38 */,
                                        0x4CBEBC20u /* 1e8 */,
                                        0x00000001u /* the least subnormal */,
                                        0x42C80000u /* 100 */};
    static const float gains[] = {1.0f, 1.25f};
    for (size_t h = 0; h < sizeof(positive) / sizeof(positive[0]); ++h) {
        for (size_t g = 0; g < sizeof(gains) / sizeof(gains[0]); ++g) {
            mbe_parms a = model(30, 0.2f);
            set_bits(&a.Ml[7], positive[h]);
            mbe_parms b = a;
            const float ra = mbe_spectralAmpEnhanceWithRm0(&a, gains[g]);
            const float rb = mbe_spectral_enhance(&b, gains[g]);
            assert(bits_of(ra) == bits_of(rb) && models_alike(&a, &b));
            (void)ra;
            (void)rb;
        }
    }
    printf("untrusted magnitudes: mbe_spectralAmpEnhance() on %d forged models as on their zeroed twins, slots above "
           "L kept, all-untrusted models all zero, clean models as through the enhancement proper\n",
           cases);
}

/* The public synthesizer (no enhancement): one class forged into the current model, the previous one or both, or
 * into one model passed as both; float and 16-bit samples, finite and equal by their bits to the zeroed twin's,
 * both returned models equal by their bits to the twin's (-0 kept on both sides). */
static void
synth_case(enum klass k, int where, int sixteen) {
    mbe_parms m[2] = {model(28, 0.21f), model(24, 0.24f)}, z[2];
    m[1].Vl[3] = 0;
    m[0].Vl[2] = 0;
    if ((where & 1) || where == 4) {
        forge(&m[0], k, E_THIRDS);
    }
    if (where & 2) {
        forge(&m[1], k, E_ONE);
    }
    zeroed_as(m, z, 2, 1);
    const int alias = where == 4;
    float fa[160], fz[160];
    short sa[160], sz[160];
    mbe_setThreadRngSeed(5u);
    if (sixteen) {
        mbe_synthesizeSpeech(sa, &m[0], alias ? &m[0] : &m[1]);
    } else {
        mbe_synthesizeSpeechf(fa, &m[0], alias ? &m[0] : &m[1]);
    }
    mbe_setThreadRngSeed(5u);
    if (sixteen) {
        mbe_synthesizeSpeech(sz, &z[0], alias ? &z[0] : &z[1]);
        for (int n = 0; n < 160; ++n) {
            assert(sa[n] == sz[n]);
        }
    } else {
        mbe_synthesizeSpeechf(fz, &z[0], alias ? &z[0] : &z[1]);
        assert(samples_finite(fa) && samples_alike(fa, fz));
    }
    assert(models_alike(&m[0], &z[0]) && models_alike(&m[1], &z[1]));
}

static void
test_public_synthesizer(void) {
    int cases = 0;
    for (int k = 0; k < K_COUNT; ++k) {
        /* forged before the call: the current model (1), the previous (2), both (3), one model as both (4) */
        for (int where = 1; where <= 4; ++where) {
            synth_case((enum klass)k, where, 0);
            synth_case((enum klass)k, where, 1);
            cases += 2;
        }
    }
    /* A rejected call leaves both models' bits as they were, an output buffer that is no part of either model given:
     * through both entry points, with an output buffer and without one, a harmonic count of 0 or 57 in either model,
     * and either model or both given as null. */
    int rejected = 0;
    for (int entry = 0; entry < 2; ++entry) {
        for (int with_output = 0; with_output < 2; ++with_output) {
            for (int which = 0; which < 2; ++which) {
                static const int bad_counts[] = {0, 57};
                for (size_t b = 0; b < sizeof(bad_counts) / sizeof(bad_counts[0]); ++b) {
                    mbe_parms m[2] = {model(28, 0.21f), model(24, 0.24f)}, before[2];
                    set_bits(&m[1 - which].Ml[1], 0xC1100000u); /* -9 */
                    forge(&m[1 - which], K_NAN, E_THIRDS);
                    forge(&m[which], K_NEG_INF, E_ONE);
                    m[which].L = bad_counts[b];
                    memcpy(before, m, sizeof(m));
                    float fout[160];
                    short sout[160];
                    if (entry == 0) {
                        mbe_synthesizeSpeechf(with_output ? fout : NULL, &m[0], &m[1]);
                    } else {
                        mbe_synthesizeSpeech(with_output ? sout : NULL, &m[0], &m[1]);
                    }
                    assert(models_alike(&m[0], &before[0]) && models_alike(&m[1], &before[1]));
                    rejected++;
                }
                /* one model given, the other null */
                mbe_parms one = model(28, 0.21f), was;
                forge(&one, K_NAN, E_THIRDS);
                memcpy(&was, &one, sizeof(one));
                float fout[160];
                short sout[160];
                if (entry == 0) {
                    mbe_synthesizeSpeechf(with_output ? fout : NULL, which ? &one : NULL, which ? NULL : &one);
                } else {
                    mbe_synthesizeSpeech(with_output ? sout : NULL, which ? &one : NULL, which ? NULL : &one);
                }
                assert(models_alike(&one, &was));
                rejected++;
            }
            float fout[160];
            short sout[160];
            if (entry == 0) {
                mbe_synthesizeSpeechf(with_output ? fout : NULL, NULL, NULL);
            } else {
                mbe_synthesizeSpeech(with_output ? sout : NULL, NULL, NULL);
            }
            rejected++;
        }
    }
    /* A valid pair given without an output buffer is rejected too: both models as they were. */
    for (int entry = 0; entry < 2; ++entry) {
        mbe_parms m[2] = {model(28, 0.21f), model(24, 0.24f)}, before[2];
        forge(&m[0], K_NAN, E_THIRDS);
        forge(&m[1], K_NEGATIVE, E_THIRDS);
        memcpy(before, m, sizeof(m));
        if (entry == 0) {
            mbe_synthesizeSpeechf(NULL, &m[0], &m[1]);
        } else {
            mbe_synthesizeSpeech(NULL, &m[0], &m[1]);
        }
        assert(models_alike(&m[0], &before[0]) && models_alike(&m[1], &before[1]));
        rejected++;
    }
    printf("untrusted magnitudes: mbe_synthesizeSpeechf()/mbe_synthesizeSpeech() on %d forged pairs as on their "
           "zeroed twins, both models; %d rejected calls leave both as they were\n",
           cases, rejected);
}

/* The public adaptive smoothing on every class and extent: the model as its zeroed twin's, by its bits. */
static void
test_public_smoothing(void) {
    int cases = 0;
    const mbe_parms prev = model(20, 0.3f);
    for (int k = 0; k < K_COUNT; ++k) {
        for (int e = 0; e < E_COUNT; ++e) {
            mbe_parms a = model(30, 0.2f), z;
            a.errorRate = 0.05f;
            forge(&a, (enum klass)k, (enum extent)e);
            zeroed_as(&a, &z, 1, 1);
            mbe_applyAdaptiveSmoothing(&a, &prev);
            mbe_applyAdaptiveSmoothing(&z, &prev);
            assert(models_alike(&a, &z));
            cases++;
        }
    }
    printf("untrusted magnitudes: mbe_applyAdaptiveSmoothing() on %d forged models as on their zeroed twins\n", cases);
}

int
main(void) {
    test_the_pass();
    test_codec_paths();
    test_decoded_infinity();
    test_enhancement();
    test_public_synthesizer();
    test_public_smoothing();
    puts("ALL OK");
    return 0;
}
