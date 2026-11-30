// SPDX-License-Identifier: GPL-2.0-or-later
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 */

/**
 * @file
 * @brief D-STAR: a tone entered right after a heard voiced frame starts where
 * that frame's pulse train leaves it.
 *
 * DVSI's decoder runs a voiced frame's pulse train on into a tone that follows
 * it (docs/dvsi-parity.md, "D-STAR tone transitions"); the library starts the
 * tone's oscillators at the phase a linear crossing of the train's rate over
 * the first 80 samples leaves (dstar_tone_train_oracle.h computes it here from
 * the states, apart from the decoder). These tests pin: the two phase words a
 * tone frame returns, for every voice code before every tone index, against
 * that computation; the octave step's strict brackets; the first frame's
 * samples against a rendering of the crossfade; and the frames that start
 * fresh, as before: after a lost frame's repeat, a b0 124 frame, speech with
 * no voiced band or voiced by adaptive smoothing alone, a mute, a tone's tail,
 * with aliased states, forged or foreign states; a tone after a tone keeps its
 * phases, a muted tone frame advances them, and a build without tones
 * (NOTONES) leaves them.
 */

#include <assert.h>
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "ambe3600x2400_internal.h"
#include "dstar_tone_train_oracle.h"
#include "mbe_adaptive.h"
#include "mbe_subframe.h"
#include "mbe_tone.h"
#include "mbe_unvoiced_fft.h"
#include "mbelib-neo/mbelib.h"

/* The D-STAR path's float output limit, int16 full scale on the float scale. */
#define DSTAR_UPPER 4681.0f
#define DSTAR_LOWER (-4681.14306640625f)

struct triple {
    mbe_parms cur, prev, enh;
};

static void
assert_status(int got, int want) {
    assert(got == want);
}

static void
put_b0(char d[49], int b0) {
    for (int i = 0; i < 6; ++i) {
        d[i] = (char)((b0 >> (6 - i)) & 1);
    }
    d[48] = (char)(b0 & 1);
}

static void
put_b1(char d[49], int b1) {
    for (int i = 0; i < 4; ++i) {
        d[38 + i] = (char)((b1 >> (3 - i)) & 1);
    }
}

static void
put_b2(char d[49], int b2) {
    static const int bits[6] = {6, 7, 8, 9, 42, 43};
    for (int i = 0; i < 6; ++i) {
        d[bits[i]] = (char)((b2 >> (5 - i)) & 1);
    }
}

/* A voice frame of pitch code b0 and voicing b1, its envelope bits varied by `seed`. */
static void
pack_voice(char d[49], int b0, int b1, int seed) {
    memset(d, 0, 49);
    put_b0(d, b0);
    put_b2(d, 36 + (seed % 9));
    for (int i = 18; i < 38; ++i) {
        d[i] = (char)(((i * 5) + seed) % 3 == 0);
    }
    put_b1(d, b1);
}

static void
pack_tone(char d[49], int index, int volume) {
    memset(d, 0, 49);
    put_b0(d, 126);
    mbe_ambe2400_set_tone_index(d, index);
    mbe_tone_dstar_set_volume(d, volume);
}

static void
make_result(mbe_process_result* r, int errors, unsigned flags) {
    mbe_initProcessResult(r);
    r->flags = MBE_PROCESS_FLAG_C0_VALID | flags;
    r->protected_errors = errors;
    r->total_errors = errors;
}

/* One frame through the float data path, with `errors` reported. */
static void
frame(float out[160], const char d[49], int errors, unsigned flags, mbe_parms* cur, mbe_parms* prev, mbe_parms* enh,
      mbe_process_result* r) {
    mbe_process_result local;
    mbe_process_result* use = (r != NULL) ? r : &local;
    make_result(use, errors, flags);
    assert_status(mbe_processAmbe2400Dataf(out, use, d, cur, prev, enh), errors);
}

static void
triple_frame(float out[160], const char d[49], struct triple* t) {
    frame(out, d, 0, 0u, &t->cur, &t->prev, &t->enh, NULL);
}

/* A stream of voiced frames ending at code b0 (b1 15), from reset. */
static void
voiced_lead(struct triple* t, int b0) {
    char d[49];
    float out[160];
    mbe_initMbeParms(&t->cur, &t->prev, &t->enh);
    for (int f = 0; f < 3; ++f) {
        pack_voice(d, (f < 2) ? 50 + (5 * f) : b0, 15, f);
        triple_frame(out, d, t);
    }
}

/* A build that plays no tones (NOTONES). */
static int
tones_silent(void) {
    char d[49];
    mbe_parms probe;
    float out[160];
    pack_tone(d, 134, 180);
    memset(&probe, 0, sizeof(probe));
    mbe_synthesizeTonefdstar(out, d, &probe, 134);
    uint32_t a, b;
    memcpy(&a, &out[40], sizeof(a));
    memcpy(&b, &out[41], sizeof(b));
    return ((a | b) & 0x7FFFFFFFu) == 0u;
}

/* The phase words a tone of `index` leaves after one frame from `start`. */
static void
advanced(const mbe_parms* start, int index, uint32_t* first, uint32_t* second) {
    unsigned s1, s2;
    const int found = mbe_tone_dstar_played_steps(index, &s1, &s2);
    assert(found);
    memcpy(first, &start->swn, sizeof(*first));
    *first += 160u * (s1 << 13);
    *second = start->tonePhase;
    if (s2 != s1) {
        *second += 160u * (s2 << 13);
    }
}

/* Whether two objects hold the same bytes (floats compared by their bits). */
static int
same_bytes(const void* a, const void* b, size_t n) {
    const unsigned char* x = (const unsigned char*)a;
    const unsigned char* y = (const unsigned char*)b;
    for (size_t i = 0; i < n; ++i) {
        if (x[i] != y[i]) {
            return 0;
        }
    }
    return 1;
}

static uint32_t
swn_word(const mbe_parms* mp) {
    uint32_t w;
    memcpy(&w, &mp->swn, sizeof(w));
    return w;
}

/*
 * Play a tone frame of `index` from the states `t` (three distinct objects)
 * and check the phase words it returns against the oracle's start: on the
 * voiced frame's train where `expect` is 1, fresh where it is 0. A build
 * without tones leaves the words the decode found. Returns the oracle.
 */
static struct train_oracle
check_tone_words(struct triple* t, int index, int volume, int errors, int expect, const char* what) {
    char tone[49];
    float out[160];
    struct train_oracle o;
    mbe_parms start = t->cur;
    const uint32_t before1 = swn_word(&t->cur), before2 = t->cur.tonePhase;
    pack_tone(tone, index, volume);
    oracle_tone_start(&start, &t->prev, &t->enh, index, &o);
    frame(out, tone, errors, 0u, &t->cur, &t->prev, &t->enh, NULL);
    uint32_t want1, want2;
    advanced(&start, index, &want1, &want2);
    if (tones_silent()) {
        want1 = before1;
        want2 = before2;
    }
    if (o.continues != expect || swn_word(&t->cur) != want1 || t->cur.tonePhase != want2) {
        printf("%s: index %d code %d: continues %d (want %d), words %08x %08x, want %08x %08x\n", what, index, o.code,
               o.continues, expect, swn_word(&t->cur), t->cur.tonePhase, want1, want2);
        assert(0);
    }
    return o;
}

/*
 * Every voice code (0..123) before every D-STAR tone index (5..122, 128..147):
 * a voiced frame of the code, then the tone; the phase words the tone frame
 * returns are the oracle's, which finds the code by trying all of them and
 * forms the offset in binary64. Each code's train is found (the library's
 * nearest-code search by the law's inverse finds every code), every
 * code/tone pair's ratio lies at least ORACLE_OCTAVE_MARGIN from the octave
 * brackets (the class of a code off the grid, decided on its law pitch, cannot
 * move between builds), and every code off the grid has a fundamental in
 * [2^-8, 1), whose 2^35 multiple is a whole number.
 */
static void
test_every_code_before_every_tone(void) {
    int classes[3] = {0, 0, 0};
    double least = 1.0, least_off_grid = 1.0;
    int least_code = -1, least_index = -1, pairs = 0;
    for (int b0 = 0; b0 <= 123; ++b0) {
        struct triple lead;
        voiced_lead(&lead, b0);
        float f0, w0;
        mbe_ambe2400_code_pitch(b0, &f0, &w0);
        assert(f0 >= 0.00390625f && f0 < 1.0f);
        for (int index = 5; index <= 147; ++index) {
            unsigned a, b;
            if (!mbe_tone_dstar_played_steps(index, &a, &b)) {
                continue;
            }
            struct triple t = lead;
            const struct train_oracle o = check_tone_words(&t, index, 180, 0, 1, "every code before every tone");
            classes[o.octave + 1]++;
            ++pairs;
            if (o.margin < least) {
                least = o.margin;
                least_code = b0;
                least_index = index;
            }
            if (!o.on_grid && o.margin < least_off_grid) {
                least_off_grid = o.margin;
            }
        }
    }
    assert(pairs == 124 * 138);
    printf("tone train: %d code/tone pairs, %d halved, %d doubled, %d gliding; least margin %.3g (code %d, index %d), "
           "%.3g off the grid\n",
           pairs, classes[2], classes[0], classes[1], least, least_code, least_index, least_off_grid);
}

/*
 * The octave step's brackets are strict, decided on whole numbers: a ratio of
 * exactly 1.6, 2.4, 0.4 or 0.6 glides, one unit of 2^-35 cycle per sample
 * inside each is stepped. No code/tone pair lies at a bracket (the least
 * margin above), so these synthetic inputs alone tell `<` from `<=`.
 */
static void
test_octave_brackets(void) {
    const unsigned tone = 10000u;               /* 2^-19 cycle per sample */
    const uint64_t unit = (uint64_t)tone << 16; /* the tone in 2^-35 */
    assert(mbe_ambe2400_tone_octave(unit, tone) == 0);
    assert(mbe_ambe2400_tone_octave(2u * unit, tone) == 1);
    assert(mbe_ambe2400_tone_octave(unit / 2u, tone) == -1);
    const uint64_t at16 = (unit * 8u) / 5u, at24 = (unit * 12u) / 5u, at04 = (unit * 2u) / 5u, at06 = (unit * 3u) / 5u;
    assert(at16 * 5u == unit * 8u && at24 * 5u == unit * 12u && at04 * 5u == unit * 2u && at06 * 5u == unit * 3u);
    assert(mbe_ambe2400_tone_octave(at16, tone) == 0 && mbe_ambe2400_tone_octave(at16 + 1u, tone) == 1);
    assert(mbe_ambe2400_tone_octave(at24, tone) == 0 && mbe_ambe2400_tone_octave(at24 - 1u, tone) == 1);
    assert(mbe_ambe2400_tone_octave(at04, tone) == 0 && mbe_ambe2400_tone_octave(at04 + 1u, tone) == -1);
    assert(mbe_ambe2400_tone_octave(at06, tone) == 0 && mbe_ambe2400_tone_octave(at06 - 1u, tone) == -1);
    assert(mbe_ambe2400_tone_octave(at16 - 1u, tone) == 0 && mbe_ambe2400_tone_octave(at24 + 1u, tone) == 0);
    assert(mbe_ambe2400_tone_octave(at04 - 1u, tone) == 0 && mbe_ambe2400_tone_octave(at06 + 1u, tone) == 0);
    puts("tone train: the octave brackets are strict");
}

static float
full_scale(float v) {
    if (v > DSTAR_UPPER) {
        return DSTAR_UPPER;
    }
    return (v < DSTAR_LOWER) ? DSTAR_LOWER : v;
}

static int
finite_sample(float x) {
    uint32_t bits;
    memcpy(&bits, &x, sizeof(bits));
    return (bits & 0x7FFFFFFFu) < 0x7F800000u;
}

/* A computed sample within rounding of the expected one (optimized builds may
 * order or fuse the crossfade's blend otherwise than here): relative to the
 * parts blended, never below 1e-3 of an int16 step. */
static void
assert_close(float got, float want, float scale, const char* what, int n) {
    assert(finite_sample(got) && finite_sample(want));
    const float tolerance = 1e-5f * fmaxf(10.0f, scale);
    if (fabsf(got - want) > tolerance) {
        printf("%s: sample %d differs (%g vs %g)\n", what, n, (double)got, (double)want);
        assert(0);
    }
}

/*
 * The first tone frame after a voiced frame, sample by sample: the last frame
 * repeated, as a lost frame plays it (a twin stream with a b0 125 frame there),
 * fading out over the first 80 samples while the tone, from the oracle's start
 * (rendered by the library's tone renderer from those phase words), fades in,
 * limited after the blend; the tone alone after that; and the second tone
 * frame goes on from the phases the first left. One case per octave class:
 * index 32 after code 42 glides (ratio 0.665), DTMF index 131 after code 30
 * halves (1.978), index 32 after code 62 doubles (0.492); call progress 145
 * (harmonics 7 and 6 of 4642 steps) after code 100 glides (1.305) with two
 * components of other harmonic numbers.
 */
static void
test_first_frame_samples(void) {
    static const int cases[][3] = {{42, 32, 0}, {30, 131, 1}, {62, 32, -1}, {100, 145, 0}};
    if (tones_silent()) {
        puts("tone train: first frames (no tones in this build)");
        return;
    }
    for (size_t c = 0; c < sizeof(cases) / sizeof(cases[0]); ++c) {
        const int b0 = cases[c][0], index = cases[c][1];
        struct triple t, lost;
        char tone[49], b125[49];
        float out[160], ref[160], plain[160];
        voiced_lead(&t, b0);
        lost = t;
        pack_tone(tone, index, 180);
        pack_voice(b125, b0, 15, 2);
        put_b0(b125, 125);
        mbe_parms tone_state = t.cur;
        struct train_oracle o;
        oracle_tone_start(&tone_state, &t.prev, &t.enh, index, &o);
        assert(o.continues && o.octave == cases[c][2]);
        mbe_renderToneDstarf(plain, &tone_state, index, 180, MBE_OUTPUT_UNLIMITED);
        triple_frame(out, tone, &t);
        triple_frame(ref, b125, &lost);
        for (int n = 0; n < 160; ++n) {
            const float gain = (n >= 80) ? 1.0f : (float)n / 80.0f;
            const float want = full_scale((gain * plain[n]) + ((1.0f - gain) * ref[n]));
            assert_close(out[n], want, fmaxf(fabsf(plain[n]), fabsf(ref[n])), "first tone frame", n);
        }
        mbe_renderToneDstarf(plain, &tone_state, index, 180, MBE_OUTPUT_UNLIMITED);
        triple_frame(out, tone, &t);
        for (int n = 0; n < 160; ++n) {
            assert_close(out[n], full_scale(plain[n]), fabsf(plain[n]), "second tone frame", n);
        }
    }
    puts("tone train: the first frame crossfades from the repeat to the tone on the train");
}

/* A voiced lead (code 42, b1 15), then `tail` frames of the given kinds. */
enum lead_end {
    END_VOICED,       /* the voiced frame itself: continues */
    END_LOST,         /* a b0 125 frame: the voiced frame repeated */
    END_NULL,         /* a b0 124 frame */
    END_UNVOICED,     /* a b0 34 frame with no voiced band */
    END_SMOOTHED,     /* a frame decoded with no voiced band that adaptive smoothing voices */
    END_ERROR_MUTED,  /* a voiced frame the error level mutes */
    END_REPEAT_LIMIT, /* five lost frames: the repeat limit's mute */
    END_TONE_LOST,    /* a single tone, then a lost frame (its tail) */
    END_COUNT,
};

static const char* const end_names[END_COUNT] = {
    "voiced",
    "lost",
    "b0 124",
    "unvoiced b0 34",
    "voiced by smoothing alone",
    "muted by the error level",
    "repeat limit",
    "tone then a lost frame",
};

static void
lead_ending(struct triple* t, enum lead_end end) {
    char d[49];
    float out[160];
    voiced_lead(t, 42);
    switch (end) {
        case END_LOST:
            pack_voice(d, 42, 15, 3);
            put_b0(d, 125);
            triple_frame(out, d, t);
            break;
        case END_NULL:
            pack_voice(d, 124, 0, 3);
            triple_frame(out, d, t);
            break;
        case END_UNVOICED:
            pack_voice(d, 34, 0, 3);
            triple_frame(out, d, t);
            break;
        case END_SMOOTHED:
            /* A high error rate lowers the smoothing's threshold under every
             * magnitude; soft decisions keep the error level from muting. */
            t->prev.errorRate = 0.08f;
            pack_voice(d, 40, 0, 3);
            frame(out, d, 3, MBE_PROCESS_FLAG_SOFT_INPUT, &t->cur, &t->prev, &t->enh, NULL);
            assert(!oracle_voiced(&t->prev) && oracle_voiced(&t->enh));
            break;
        case END_ERROR_MUTED: {
            mbe_process_result r;
            pack_voice(d, 42, 15, 3);
            for (int i = 0; i < 100; ++i) {
                frame(out, d, 7, 0u, &t->cur, &t->prev, &t->enh, &r);
            }
            assert((r.flags & MBE_PROCESS_FLAG_MUTE) != 0u);
            break;
        }
        case END_REPEAT_LIMIT:
            pack_voice(d, 42, 15, 3);
            put_b0(d, 125);
            for (int i = 0; i < 5; ++i) {
                triple_frame(out, d, t);
            }
            break;
        case END_TONE_LOST:
            pack_tone(d, 32, 180);
            triple_frame(out, d, t);
            pack_voice(d, 42, 15, 3);
            put_b0(d, 125);
            triple_frame(out, d, t);
            break;
        default: break;
    }
}

/*
 * Which frames a tone continues: the heard, unrepeated voiced frame only. A
 * lost frame's repeat, a b0 124 frame, speech with no voiced band (b0 34, the
 * pitch-absent mark) or voiced by adaptive smoothing alone, a frame the error
 * level muted, the repeat limit's mute and a single tone's tail through a lost
 * frame each start the tone fresh, as before: none of them comes before a tone
 * in DVSI's vectors. With hard and soft decisions alike.
 */
static void
test_which_frames_continue(void) {
    for (int end = 0; end < END_COUNT; ++end) {
        struct triple t;
        lead_ending(&t, (enum lead_end)end);
        (void)check_tone_words(&t, 32, 180, 0, end == END_VOICED, end_names[end]);
        /* The second tone frame goes on from the first's phases. */
        mbe_parms start = t.cur;
        uint32_t want1, want2;
        advanced(&start, 32, &want1, &want2);
        char tone[49];
        float out[160];
        pack_tone(tone, 32, 180);
        triple_frame(out, tone, &t);
        if (!tones_silent()) {
            assert(swn_word(&t.cur) == want1 && t.cur.tonePhase == want2);
        }
    }
    puts("tone train: a tone continues a heard voiced frame only; the other frames start it fresh");
}

/*
 * A tone after a tone keeps the phases it left, whatever the index or the
 * volume (the volume ramp as before); a dual tone held through a lost frame
 * goes on; a tone frame the error level mutes still starts on the train and
 * advances its phases.
 */
static void
test_tone_after_tone_and_muted(void) {
    static const int next[][2] = {{32, 180}, {32, 90}, {40, 180}, {131, 200}};
    for (size_t k = 0; k < sizeof(next) / sizeof(next[0]); ++k) {
        struct triple t;
        char tone[49];
        float out[160];
        voiced_lead(&t, 42);
        (void)check_tone_words(&t, 32, 180, 0, 1, "first tone");
        const mbe_parms start = t.cur;
        uint32_t want1, want2;
        advanced(&start, next[k][0], &want1, &want2);
        pack_tone(tone, next[k][0], next[k][1]);
        triple_frame(out, tone, &t);
        if (!tones_silent()) {
            assert(swn_word(&t.cur) == want1 && t.cur.tonePhase == want2);
        }
    }
    /* A dual tone, a lost frame (the tone goes on), the tone again. */
    {
        struct triple t;
        char tone[49], lost[49];
        float out[160];
        voiced_lead(&t, 30);
        (void)check_tone_words(&t, 131, 180, 0, 1, "dual tone");
        pack_voice(lost, 30, 15, 3);
        put_b0(lost, 125);
        mbe_parms start = t.cur;
        uint32_t want1, want2;
        advanced(&start, 131, &want1, &want2);
        triple_frame(out, lost, &t);
        if (!tones_silent()) {
            assert(swn_word(&t.cur) == want1 && t.cur.tonePhase == want2);
        }
        start = t.cur;
        advanced(&start, 131, &want1, &want2);
        pack_tone(tone, 131, 180);
        triple_frame(out, tone, &t);
        if (!tones_silent()) {
            assert(swn_word(&t.cur) == want1 && t.cur.tonePhase == want2);
        }
    }
    /* The error level mutes the tone frame itself: the voiced frame before
     * it was heard, its level just under the mute's. */
    {
        struct triple t;
        voiced_lead(&t, 42);
        t.prev.PSIl[0] = 340.0f;
        (void)check_tone_words(&t, 145, 180, 7, 1, "muted tone frame");
        assert((t.prev.Vl[0] & (1 << 17)) != 0);
    }
    puts("tone train: a tone after a tone keeps its phases; a muted tone frame still advances them");
}

/*
 * Forged states start fresh: a train phase that is no phase of [0, 1) by its
 * bits (1, -0, an infinity, NaN; 0x3F7FFFFF still is one), no subframe mark,
 * a pitch an ulp off the code's (in the synthesized model alone, and in both
 * models), another harmonic count (in the synthesized model, in both, in the
 * decoded one), a decoded model of another pitch, a repeat count, a decoded or
 * synthesized model with no voiced band, a voicing word other than 1. A state
 * of the rate-33 path (its pitch no D-STAR code's) starts fresh too. A copy of
 * an eligible state, every byte, plays as the original. Phases under 2^-9,
 * whose multiple of 2^-32 is not whole, are rounded to the nearest (a half up)
 * after the octave step, in each class.
 */
static void
test_forged_and_copied_states(void) {
    static const uint32_t phases[] = {0x3F800000u, 0x80000000u, 0x7F800000u, 0x7FC00000u, 0xFF800000u, 0x3F7FFFFFu};
    for (size_t i = 0; i < sizeof(phases) / sizeof(phases[0]); ++i) {
        struct triple t;
        voiced_lead(&t, 42);
        memcpy(&t.enh.noiseOverlap[MBE_PULSE_PHASE_SLOT], &phases[i], sizeof(phases[i]));
        (void)check_tone_words(&t, 32, 180, 0, phases[i] == 0x3F7FFFFFu, "forged train phase");
    }
    static const uint32_t tiny[] = {0x2F400000u, 0x2F200000u, 0x2F600000u, 0x2FC00000u, 0x00000001u, 0x30000000u};
    static const int classes[][2] = {{42, 32}, {30, 131}, {62, 32}};
    for (size_t k = 0; k < sizeof(classes) / sizeof(classes[0]); ++k) {
        for (size_t i = 0; i < sizeof(tiny) / sizeof(tiny[0]); ++i) {
            struct triple t;
            voiced_lead(&t, classes[k][0]);
            memcpy(&t.enh.noiseOverlap[MBE_PULSE_PHASE_SLOT], &tiny[i], sizeof(tiny[i]));
            (void)check_tone_words(&t, classes[k][1], 180, 0, 1, "tiny train phase");
        }
    }
    for (int forge = 0; forge < 12; ++forge) {
        struct triple t;
        voiced_lead(&t, 42);
        uint32_t bits;
        switch (forge) {
            case 0: t.enh.noiseOverlap[MBE_SUBFRAME_STATE_SLOT] = 0.0f; break;
            case 1:
                memcpy(&bits, &t.enh.w0, sizeof(bits));
                bits += 1u;
                memcpy(&t.enh.w0, &bits, sizeof(bits));
                break;
            case 2: t.enh.L += 1; break;
            case 3: t.prev.w0 = t.prev.w0 * 1.01f; break;
            case 4: t.prev.repeatCount = 1; break;
            case 5:
                for (int l = 1; l <= 56; ++l) {
                    t.prev.Vl[l] = 0;
                }
                break;
            case 6:
                for (int l = 1; l <= 56; ++l) {
                    t.enh.Vl[l] = 0;
                }
                break;
            case 7:
                for (int l = 1; l <= 56; ++l) {
                    t.enh.Vl[l] = (t.enh.Vl[l] == 1) ? 2 : t.enh.Vl[l];
                }
                break;
            case 8: t.prev.Vl[0] |= 1 << 17; break; /* the last frame muted */
            case 9:
                memcpy(&bits, &t.enh.w0, sizeof(bits));
                bits += 1u;
                memcpy(&t.enh.w0, &bits, sizeof(bits));
                t.prev.w0 = t.enh.w0;
                break;
            case 10:
                t.enh.L += 1;
                t.prev.L += 1;
                break;
            default: t.prev.L -= 1; break;
        }
        (void)check_tone_words(&t, 32, 180, 0, 0, "forged state");
    }
    /* A rate-33 stream's states. */
    {
        struct triple t;
        char d[49];
        float out[160];
        mbe_initMbeParms(&t.cur, &t.prev, &t.enh);
        for (int f = 0; f < 3; ++f) {
            memset(d, 0, sizeof(d));
            for (int i = 0; i < 7; ++i) {
                d[i] = (char)(((40 + f) >> (6 - i)) & 1);
            }
            d[7] = 1;
            d[8] = 1;
            d[9] = 1;
            d[13] = 1;
            assert_status(mbe_processAmbe2450Dataf(out, NULL, d, &t.cur, &t.prev, &t.enh), 0);
        }
        assert(oracle_voiced(&t.enh) && oracle_code(&t.enh) < 0);
        (void)check_tone_words(&t, 32, 180, 0, 0, "rate-33 states");
    }
    /* A copy plays as the original, sample for sample. */
    {
        struct triple t, *copy = malloc(sizeof(*copy));
        char tone[49];
        float a[160], b[160];
        assert(copy != NULL);
        voiced_lead(&t, 42);
        memcpy(copy, &t, sizeof(t));
        pack_tone(tone, 145, 180);
        triple_frame(a, tone, &t);
        triple_frame(b, tone, copy);
        assert(same_bytes(a, b, sizeof(a)) && same_bytes(&t, copy, sizeof(t)));
        free(copy);
    }
    puts("tone train: forged and foreign states start fresh; a copied state plays as the original");
}

/*
 * With aliased states (cur_mp as prev_mp, as prev_mp_enhanced, prev_mp as
 * prev_mp_enhanced, one object for all three) a tone after voiced speech
 * starts fresh, the rendering before the rule: the rule reads the last frame
 * from three distinct states only.
 */
static void
test_aliased_states(void) {
    for (int arrangement = 0; arrangement < 4; ++arrangement) {
        mbe_parms s[3];
        mbe_parms *cur = &s[0], *prev = &s[1], *enh = &s[2];
        if (arrangement == 0) {
            prev = cur;
        } else if (arrangement == 1) {
            enh = cur;
        } else if (arrangement == 2) {
            enh = prev;
        } else {
            prev = cur;
            enh = cur;
        }
        mbe_initMbeParms(&s[0], &s[1], &s[2]);
        char d[49];
        float out[160];
        for (int f = 0; f < 3; ++f) {
            pack_voice(d, 42, 15, f);
            frame(out, d, 0, 0u, cur, prev, enh, NULL);
        }
        mbe_parms start = *cur;
        mbe_startToneDstar(&start, 32);
        uint32_t want1, want2;
        advanced(&start, 32, &want1, &want2);
        pack_tone(d, 32, 180);
        const uint32_t before1 = swn_word(cur), before2 = cur->tonePhase;
        frame(out, d, 0, 0u, cur, prev, enh, NULL);
        if (tones_silent()) {
            want1 = before1;
            want2 = before2;
        }
        assert(swn_word(cur) == want1 && cur->tonePhase == want2);
    }
    puts("tone train: aliased states start the tone fresh");
}

int
main(void) {
    test_octave_brackets();
    test_which_frames_continue();
    test_tone_after_tone_and_muted();
    test_forged_and_copied_states();
    test_aliased_states();
    test_first_frame_samples();
    test_every_code_before_every_tone();
    return 0;
}
