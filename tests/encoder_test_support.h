// SPDX-License-Identifier: GPL-2.0-or-later
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 */

/* Codec-neutral checks for the AMBE+2 and IMBE encoder tests: each test
 * describes its codec with a struct enc_codec and runs these against it. */
#ifndef MBELIB_TESTS_ENCODER_TEST_SUPPORT_H
#define MBELIB_TESTS_ENCODER_TEST_SUPPORT_H

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "mbe_adaptive.h"
#include "mbelib-neo/mbelib.h"
#include "running_extrema.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

struct enc_codec {
    const char* name;
    int bits;      /* parameter bits per frame */
    int tone_kind; /* encoder return value for a tone frame, or -1 */
    void* (*alloc)(void);
    void (*reset)(void* enc);
    void (*release)(void* enc);
    int (*encode)(void* enc, const float* pcm, char* bits, mbe_parms* cur, const mbe_parms* prev);
    int (*encode_short)(void* enc, const short* pcm, char* bits, mbe_parms* cur, const mbe_parms* prev);
    int (*decode)(const char* bits, mbe_parms* cur, mbe_parms* prev);
    int (*process)(float* out, mbe_process_result* result, const char* bits, mbe_parms* cur, mbe_parms* prev,
                   mbe_parms* enhanced);
    const char* peak_frame;           /* parameter bits ('0'/'1') whose repetition takes the decoder's log2Ml highest */
    int (*tone_id)(const char* bits); /* the tone index a tone frame carries, else -1; NULL without tone frames */
    /* The level, in dB, by which the codec's decoder plays a frame lower than its decoded magnitudes, computed by the
     * test itself from the frame's decoded model (P25's quiet frames: the documented law of the mean log2
     * magnitude), or NULL for a decoder that plays every frame at its decoded level. */
    double (*predicted_loss_db)(const mbe_parms* decoded);
    /* The least log2 magnitude the peak frame repeated must reach for the reachable-history test to mean what it
     * says; 0 for 30 (rate 33's gain cap holds its peak at 29.6, so its codec asks 29). */
    double peak_log2_min;
};

static uint32_t enc_rng = 0x2450u;

static inline uint32_t
enc_rnd(void) {
    enc_rng = (enc_rng * 1664525u) + 1013904223u;
    return enc_rng >> 8;
}

static inline double
enc_gauss(void) {
    double sum = 0.0;
    for (int i = 0; i < 12; i++) {
        sum += (double)(enc_rnd() & 0xffffu) / 65536.0;
    }
    return sum - 6.0;
}

static inline int
enc_float_bits_equal(float a, float b) {
    uint32_t x, y;
    memcpy(&x, &a, sizeof(x));
    memcpy(&y, &b, sizeof(y));
    return x == y;
}

/* Bitwise identity of two parameter sets (compared as bytes, as exact
 * reproducibility is what the checks want). */
static inline int
enc_parms_identical(const mbe_parms* a, const mbe_parms* b) {
    unsigned char x[sizeof(mbe_parms)];
    unsigned char y[sizeof(mbe_parms)];
    memcpy(x, a, sizeof(x));
    memcpy(y, b, sizeof(y));
    return memcmp(x, y, sizeof(x)) == 0;
}

/* At most 2^127 in magnitude: a range test on the bit pattern read from
 * memory, which unlike an exponent-mask test or a by-value float survives
 * fast-math. */
static inline int
enc_float_finite(const float* x) {
    uint32_t bits;
    memcpy(&bits, x, sizeof(bits));
    return (bits & 0x7FFFFFFFu) <= 0x7F000000u;
}

/* The same for a double: at most 2^1023 in magnitude, NaN failing. */
static inline int
enc_double_finite(const double* x) {
    uint64_t bits;
    memcpy(&bits, x, sizeof(bits));
    return (bits & UINT64_C(0x7FFFFFFFFFFFFFFF)) <= UINT64_C(0x7FE0000000000000);
}

/* w0, gamma, and log2Ml and Ml over the model's harmonics are finite. */
static inline int
enc_model_finite(const mbe_parms* mp) {
    int ok = enc_float_finite(&mp->w0) && enc_float_finite(&mp->gamma);
    for (int l = 1; ok && l <= mp->L && l <= 56; l++) {
        ok = enc_float_finite(&mp->log2Ml[l]) && enc_float_finite(&mp->Ml[l]);
    }
    return ok;
}

/* Whether the decoder's model of a voice frame has no voiced harmonic. */
static inline int
enc_no_voiced_band(const mbe_parms* mp) {
    for (int l = 1; l <= mp->L && l <= 56; l++) {
        if (mp->Vl[l]) {
            return 0;
        }
    }
    return 1;
}

/* Decoded fundamental in Hz. */
static inline double
enc_f0_hz(const mbe_parms* mp) {
    return (double)mp->w0 * 8000.0 / (2.0 * M_PI);
}

/* A speech-like test signal: a gliding harmonic voice, noise, silence and a
 * steady 200 Hz voice in 200 ms segments. */
static inline void
enc_speech_like(short* pcm, int n) {
    double phase = 0.0;
    for (int i = 0; i < n; i++) {
        int segment = (i / 1600) % 6;
        double t = (double)i / 8000.0;
        double v = 0.0;
        if (segment == 0 || segment == 1 || segment == 3) {
            phase += 2.0 * M_PI * (120.0 + (60.0 * sin(2.0 * M_PI * 0.7 * t))) / 8000.0;
            for (int h = 1; h <= 20; h++) {
                v += sin(h * phase) / ((h * 0.8) + 0.5);
            }
            v *= 0.25 * (0.6 + (0.4 * sin(2.0 * M_PI * 3.0 * t)));
        } else if (segment == 2) {
            v = 0.05 * (((double)(enc_rnd() & 0xffff) / 32768.0) - 1.0);
        } else if (segment == 5) {
            phase += 2.0 * M_PI * 200.0 / 8000.0;
            for (int h = 1; h <= 10; h++) {
                v += sin(h * phase) / h;
            }
            v *= 0.15;
        }
        v = (v > 0.99) ? 0.99 : ((v < -0.99) ? -0.99 : v);
        pcm[i] = (short)(v * 32767.0);
    }
}

/* Formant-like envelope: -6 dB/oct tilt with peaks near 500, 1500, 2500 Hz. */
static inline double
enc_vowel_envelope(double hz) {
    double peaks = 1.0 + (2.0 * exp(-pow((hz - 500.0) / 150.0, 2))) + (1.5 * exp(-pow((hz - 1500.0) / 200.0, 2)))
                   + exp(-pow((hz - 2500.0) / 250.0, 2));
    return peaks / (1.0 + (hz / 300.0));
}

enum enc_fixture_kind {
    ENC_NOISE,
    ENC_COLORED_NOISE,
    ENC_VOWEL,
    ENC_MISSING_F0,
    ENC_STRONG_H2,
    ENC_GLIDE,
    ENC_SERIES,
    ENC_HUM
};

struct enc_fixture {
    enum enc_fixture_kind kind;
    double f0;    /* Hz; a glide starts here and doubles over 150 frames */
    double level; /* noise RMS or harmonic scale, full scale 1 */
    double phase[64];
    double lowpass;
};

static inline double
enc_fixture_f0(const struct enc_fixture* fx, int frame) {
    return (fx->kind == ENC_GLIDE) ? fx->f0 * pow(2.0, (double)frame / 150.0) : fx->f0;
}

static inline double
enc_fixture_harmonics(struct enc_fixture* fx, double f0) {
    double v = 0.0;
    for (int h = 1; h < 64 && h * f0 < 3800.0; h++) {
        double hz = h * f0;
        double a = enc_vowel_envelope(hz);
        if (fx->kind == ENC_SERIES) {
            a = (h <= 8) ? 1.0 / h : 0.0; /* eight harmonics, amplitude 1/h */
        } else if (fx->kind == ENC_MISSING_F0 && h == 1) {
            a = 0.0;
        } else if (fx->kind == ENC_STRONG_H2 && h == 2) {
            a *= 3.0;
        }
        fx->phase[h] += 2.0 * M_PI * hz / 8000.0;
        v += a * sin(fx->phase[h]);
    }
    return v * fx->level;
}

static inline void
enc_fixture_frame(struct enc_fixture* fx, int frame, float pcm[160]) {
    const double f0 = enc_fixture_f0(fx, frame);
    for (int i = 0; i < 160; i++) {
        double v;
        if (fx->kind == ENC_NOISE) {
            v = fx->level * enc_gauss();
        } else if (fx->kind == ENC_COLORED_NOISE) {
            fx->lowpass = (0.8 * fx->lowpass) + (fx->level * enc_gauss());
            v = fx->lowpass;
        } else if (fx->kind == ENC_HUM) {
            /* Mains hum with weak 2nd and 3rd harmonics over a noise floor
             * about 12 dB down, as in the quiet stretches of #149's recording. */
            fx->phase[1] += 2.0 * M_PI * f0 / 8000.0;
            v = fx->level
                * (sin(fx->phase[1]) + (0.1 * sin((2.0 * fx->phase[1]) + 1.0)) + (0.1 * sin((3.0 * fx->phase[1]) + 2.0))
                   + (0.17 * enc_gauss()));
        } else {
            v = enc_fixture_harmonics(fx, f0);
        }
        pcm[i] = (float)v;
    }
}

/* The level at which a vowel at f0 has this RMS. */
static inline double
enc_vowel_level(double f0, double rms) {
    enum { FRAMES = 50 };

    struct enc_fixture fx = {.kind = ENC_VOWEL, .f0 = f0, .level = 1.0};
    double power = 0.0;
    for (int f = 0; f < FRAMES; f++) {
        float pcm[160];
        enc_fixture_frame(&fx, f, pcm);
        for (int i = 0; i < 160; i++) {
            power += (double)pcm[i] * pcm[i];
        }
    }
    return rms / sqrt(power / (FRAMES * 160));
}

struct enc_fixture_stats {
    int frames;           /* settled voice frames */
    int other_frames;     /* settled frames that are not voice frames */
    int on_pitch;         /* decoded f0 within 3% of the input's */
    int octave_errors;    /* decoded f0 off by more than 30% */
    int voiced_harmonics; /* below 3 kHz */
    int harmonics;        /* below 3 kHz */
};

/* Encode a fixture through the codec and judge the settled frames by the
 * model the decoder plays. */
static inline int
enc_run_fixture(const struct enc_codec* c, void* enc, struct enc_fixture* fx, int frames, int settle,
                struct enc_fixture_stats* st) {
    mbe_parms cur, prev, enhanced;
    memset(st, 0, sizeof(*st));
    c->reset(enc);
    mbe_initMbeParms(&cur, &prev, &enhanced);
    for (int f = 0; f < frames; f++) {
        float pcm[160];
        char bits[88];
        enc_fixture_frame(fx, f, pcm);
        int r = c->encode(enc, pcm, bits, &cur, &prev);
        if (r < 0) {
            return 1;
        }
        st->other_frames += (r != 0 && f >= settle);
        if (r == 0 && f >= settle) {
            const double want = enc_fixture_f0(fx, f);
            st->frames++;
            if (want > 0.0) { /* noise has no pitch to judge */
                double ratio = enc_f0_hz(&cur) / want;
                st->on_pitch += fabs(ratio - 1.0) <= 0.03;
                st->octave_errors += ratio < 0.7 || ratio > 1.4;
            }
            for (int l = 1; l <= cur.L && (double)l * enc_f0_hz(&cur) < 3000.0; l++) {
                st->voiced_harmonics += cur.Vl[l];
                st->harmonics++;
            }
        }
        mbe_moveMbeParms(&cur, &prev);
    }
    return 0;
}

/* The encoder's cur_mp is the decoder's model of the emitted bits, its frame
 * mark (PHIl[0], compared by bit pattern) included; prev_mp is never touched;
 * tone frames leave cur_mp a copy of prev_mp. The input's noise and silence
 * give frames with no voiced band, whose mark depends on their pitch code. */
static inline int
enc_test_state_parity(const struct enc_codec* c, void* enc) {
    enum { FRAMES = 600 };

    static short pcm[FRAMES * 160];
    mbe_parms ec, ep, eh, dc, dp, dh;
    int mismatches = 0, mark_mismatches = 0, unvoiced = 0, marked = 0;
    enc_speech_like(pcm, FRAMES * 160);
    c->reset(enc);
    mbe_initMbeParms(&ec, &ep, &eh);
    mbe_initMbeParms(&dc, &dp, &dh);
    for (int f = 0; f < FRAMES; f++) {
        char bits[88];
        mbe_parms before = ep;
        int r = c->encode_short(enc, pcm + ((size_t)f * 160), bits, &ec, &ep);
        if (r < 0 || !enc_parms_identical(&before, &ep)) {
            printf("%s state parity: frame %d returned %d or changed prev_mp\n", c->name, f, r);
            return 1;
        }
        if (r == c->tone_kind) {
            mismatches += !enc_parms_identical(&ec, &ep);
            continue;
        }
        if (c->decode(bits, &dc, &dp) != 0) {
            return 1;
        }
        int bad = dc.L != ec.L || !enc_float_bits_equal(dc.w0, ec.w0) || !enc_float_bits_equal(dc.gamma, ec.gamma);
        for (int l = 1; l <= dc.L && l <= 56; l++) {
            bad |= dc.Vl[l] != ec.Vl[l] || !enc_float_bits_equal(dc.log2Ml[l], ec.log2Ml[l])
                   || !enc_float_bits_equal(dc.Ml[l], ec.Ml[l]);
        }
        const int mark_bad = !enc_float_bits_equal(dc.PHIl[0], ec.PHIl[0]);
        mark_mismatches += mark_bad;
        mismatches += bad | mark_bad;
        unvoiced += enc_no_voiced_band(&dc);
        marked += mbe_frame_mark(&dc) != MBE_FRAME_MARK_NONE;
        mbe_moveMbeParms(&dc, &dp);
        mbe_moveMbeParms(&ec, &ep);
    }
    printf("%s encoder/decoder state parity over %d frames: %d mismatching frames (%d in the frame mark); %d frames "
           "with no voiced band, %d marked\n",
           c->name, FRAMES, mismatches, mark_mismatches, unvoiced, marked);
    return mismatches != 0 || unvoiced == 0;
}

/* A cur_mp handed in with a stale frame mark comes back with the mark the
 * decoder gives the emitted bits, as the decoder replaces it too. The stale
 * mark is MBE_FRAME_MARK_PREVIOUS_HELD, which only a rate-33 silence frame
 * carries and no encoder sends; the input alternates noise and a vowel. */
static inline int
enc_test_stale_mark(const struct enc_codec* c, void* enc) {
    enum { FRAMES = 120, SEGMENT = 10 };

    struct enc_fixture vowel = {.kind = ENC_VOWEL, .f0 = 150.0, .level = 0.05};
    struct enc_fixture noise = {.kind = ENC_NOISE, .level = 0.02};
    mbe_parms ec, ep, eh, dc, dp, dh;
    int wrong = 0, voice = 0, unvoiced = 0;
    enc_rng = 0x57a1eu;
    c->reset(enc);
    mbe_initMbeParms(&ec, &ep, &eh);
    mbe_initMbeParms(&dc, &dp, &dh);
    for (int f = 0; f < FRAMES; f++) {
        float pcm[160];
        char bits[88];
        enc_fixture_frame(((f / SEGMENT) % 2 == 0) ? &noise : &vowel, f, pcm);
        mbe_set_frame_mark(&ec, MBE_FRAME_MARK_PREVIOUS_HELD);
        mbe_set_frame_mark(&dc, MBE_FRAME_MARK_PREVIOUS_HELD);
        const int r = c->encode(enc, pcm, bits, &ec, &ep);
        if (r < 0) {
            return 1;
        }
        const int kind = (r == c->tone_kind) ? 1 : c->decode(bits, &dc, &dp);
        if (kind < 0) {
            return 1;
        }
        if (kind == 0) { /* a voice frame */
            voice++;
            unvoiced += enc_no_voiced_band(&dc);
            wrong +=
                !enc_float_bits_equal(dc.PHIl[0], ec.PHIl[0]) || mbe_frame_mark(&ec) == MBE_FRAME_MARK_PREVIOUS_HELD;
            mbe_moveMbeParms(&dc, &dp);
        }
        mbe_moveMbeParms(&ec, &ep);
    }
    printf(
        "%s stale frame mark: %d of %d voice frames (%d with no voiced band) kept a mark the decoder does not give\n",
        c->name, wrong, voice, unvoiced);
    return wrong != 0 || unvoiced == 0 || voice == unvoiced;
}

/* A rejected frame leaves the stream exactly as if it had never been offered. */
static inline int
enc_test_invalid_samples(const struct enc_codec* c, void* enc) {
    const float bad_values[] = {NAN, INFINITY, -INFINITY, 3.40282347e38f, 2097152.0f};
    for (size_t b = 0; b < sizeof(bad_values) / sizeof(bad_values[0]); b++) {
        char reference[30][88];
        char observed[30][88];
        for (int pass = 0; pass < 2; pass++) {
            mbe_parms cur, prev, enhanced;
            c->reset(enc);
            mbe_initMbeParms(&cur, &prev, &enhanced);
            for (int f = 0; f < 30; f++) {
                float pcm[160];
                for (int i = 0; i < 160; i++) {
                    pcm[i] = 0.2f * sinf((float)(2.0 * M_PI * 200.0 * (f * 160 + i) / 8000.0));
                    pcm[i] += 0.05f * sinf((float)(2.0 * M_PI * 400.0 * (f * 160 + i) / 8000.0));
                }
                if (pass == 1 && f == 10) {
                    float bad[160];
                    char unused[88];
                    mbe_parms before = cur;
                    memcpy(bad, pcm, sizeof(bad));
                    bad[37] = bad_values[b];
                    if (c->encode(enc, bad, unused, &cur, &prev) != MBE_STATUS_INVALID_ARGUMENT
                        || !enc_parms_identical(&before, &cur)) {
                        printf("%s invalid samples: value %zu was not rejected cleanly\n", c->name, b);
                        return 1;
                    }
                }
                if (c->encode(enc, pcm, (pass == 0) ? reference[f] : observed[f], &cur, &prev) < 0) {
                    return 1;
                }
                mbe_moveMbeParms(&cur, &prev);
            }
        }
        for (int f = 0; f < 30; f++) {
            if (memcmp(reference[f], observed[f], (size_t)c->bits) != 0) {
                printf("%s invalid samples: value %zu changed the stream\n", c->name, b);
                return 1;
            }
        }
    }
    printf("%s: non-finite and out-of-range samples are rejected without touching state\n", c->name);
    return 0;
}

/* Prediction against any previous harmonic count and edge values matches the
 * decoder's, without modifying the caller's prev_mp. */
static inline int
enc_test_prediction_boundaries(const struct enc_codec* c, void* enc) {
    const int counts[] = {-7, 1, 10, 56, 99};
    for (size_t test = 0; test < sizeof(counts) / sizeof(counts[0]); test++) {
        mbe_parms cur, prev, enhanced, decoded, decode_prev;
        char bits[88];
        short pcm[160];
        c->reset(enc);
        mbe_initMbeParms(&cur, &prev, &enhanced);
        prev.L = counts[test];
        for (int l = 0; l <= 56; l++) {
            prev.log2Ml[l] = (float)l * 0.125f;
            prev.Ml[l] = exp2f(prev.log2Ml[l]);
        }
        prev.log2Ml[0] = -12.0f; /* the decoders read index 1 there */
        decode_prev = prev;
        decoded = cur;
        for (int i = 0; i < 160; i++) {
            pcm[i] = (short)(3000.0f * sinf(0.08f * (float)i) + 900.0f * sinf(0.21f * (float)i));
        }
        if (c->encode_short(enc, pcm, bits, &cur, &prev) != 0 || c->decode(bits, &decoded, &decode_prev) != 0) {
            return 1;
        }
        if (cur.L != decoded.L || !enc_float_bits_equal(cur.gamma, decoded.gamma) || prev.L != counts[test]
            || !enc_float_bits_equal(prev.log2Ml[0], -12.0f)) {
            return 1;
        }
        for (int l = 1; l <= cur.L; l++) {
            if (!enc_float_bits_equal(cur.log2Ml[l], decoded.log2Ml[l])) {
                return 1;
            }
        }
    }
    printf("%s: prediction boundary taps and harmonic-count clamps match the decoder\n", c->name);
    return 0;
}

/* The same frames as float and as 16-bit PCM give the same bits. */
static inline int
enc_test_short_float(const struct enc_codec* c, void* enc) {
    enum { FRAMES = 60 };

    static short pcm[FRAMES * 160];
    char from_short[FRAMES][88];
    mbe_parms cur, prev, enhanced;
    enc_speech_like(pcm, FRAMES * 160);
    for (int pass = 0; pass < 2; pass++) {
        c->reset(enc);
        mbe_initMbeParms(&cur, &prev, &enhanced);
        for (int f = 0; f < FRAMES; f++) {
            float x[160];
            char bits[88];
            const short* frame = pcm + ((size_t)f * 160);
            for (int i = 0; i < 160; i++) {
                x[i] = (float)frame[i] / 32768.0f;
            }
            int r = (pass == 0) ? c->encode_short(enc, frame, from_short[f], &cur, &prev)
                                : c->encode(enc, x, bits, &cur, &prev);
            if (r < 0 || (pass == 1 && memcmp(bits, from_short[f], (size_t)c->bits) != 0)) {
                printf("%s short/float parity: frame %d differs\n", c->name, f);
                return 1;
            }
            mbe_moveMbeParms(&cur, &prev);
        }
    }
    printf("%s: 16-bit and float input encode alike\n", c->name);
    return 0;
}

/* Interleaved streams match standalone runs; a reset replays the stream. */
static inline int
enc_test_context_stream(const struct enc_codec* c, void* stream, void* neighbor) {
    mbe_parms cur, prev, enhanced, other_cur, other_prev, other_enhanced;
    char expected[24][88];
    mbe_initMbeParms(&cur, &prev, &enhanced);
    mbe_initMbeParms(&other_cur, &other_prev, &other_enhanced);
    c->reset(stream);
    c->reset(neighbor);
    for (int pass = 0; pass < 2; pass++) {
        if (pass == 1) {
            c->reset(stream);
            mbe_initMbeParms(&cur, &prev, &enhanced);
        }
        for (int frame = 0; frame < 24; frame++) {
            float pcm[160], noise[160];
            char bits[88], other_bits[88];
            for (int i = 0; i < 160; i++) {
                pcm[i] = frame % 12 < 6 ? 0.01f * sinf(0.1f * (float)(frame * 160 + i)) : 0.0f;
                pcm[i] += frame % 12 < 6 ? 0.004f * sinf(0.3f * (float)(frame * 160 + i)) : 0.0f;
                noise[i] = 0.2f * cosf(0.23f * (float)(frame * 160 + i)) + 0.05f * (float)enc_gauss();
            }
            if (c->encode(stream, pcm, bits, &cur, &prev) < 0) {
                return 1;
            }
            if (pass == 0) {
                memcpy(expected[frame], bits, (size_t)c->bits);
                if (c->encode(neighbor, noise, other_bits, &other_cur, &other_prev) < 0) {
                    return 1;
                }
                mbe_moveMbeParms(&other_cur, &other_prev);
            } else if (memcmp(expected[frame], bits, (size_t)c->bits) != 0) {
                return 1;
            }
            mbe_moveMbeParms(&cur, &prev);
        }
    }
    return 0;
}

static inline int
enc_test_contexts(const struct enc_codec* c, void* enc) {
    void* other = c->alloc();
    if (other == NULL) {
        return 1;
    }
    int fails = enc_test_context_stream(c, enc, other);
    fails += enc_test_context_stream(c, other, enc);
    c->release(other);
    c->release(NULL);
    c->reset(NULL);
    printf("%s independent contexts and reset replay: %s\n", c->name, fails ? "FAIL" : "ok");
    return fails;
}

/* Noise of any colour and level stays essentially unvoiced. The bound is 10%
 * rather than the D-STAR encoder's 5%: these codecs decide voicing per
 * three-harmonic band (TIA-102.BABA 5.2), and low-pass noise leaves a few
 * low bands voiced; an encoder that voices noise voices most of it. */
static inline int
enc_test_noise_unvoiced(const struct enc_codec* c, void* enc) {
    const struct {
        enum enc_fixture_kind kind;
        double level;
    } cases[] = {{ENC_NOISE, 0.1}, {ENC_NOISE, 0.0056}, {ENC_COLORED_NOISE, 0.03}};

    for (size_t k = 0; k < sizeof(cases) / sizeof(cases[0]); k++) {
        struct enc_fixture fx = {.kind = cases[k].kind, .level = cases[k].level};
        struct enc_fixture_stats st;
        enc_rng = 0x1234u + (uint32_t)k;
        if (enc_run_fixture(c, enc, &fx, 200, 50, &st) != 0 || st.harmonics == 0 || st.other_frames != 0) {
            return 1;
        }
        if (st.voiced_harmonics * 10 > st.harmonics) {
            printf("%s noise case %zu: %d/%d voiced harmonics\n", c->name, k, st.voiced_harmonics, st.harmonics);
            return 1;
        }
    }
    printf("%s: white and coloured noise at most 10%% voiced\n", c->name);
    return 0;
}

/* Mains hum, at #149's level (-53 dBFS) and louder, is noise to the encoders:
 * it is learned as background, and from the 10th frame on at most one
 * harmonic in ten is voiced (the encoders used to voice all of them, at the
 * lowest pitch). */
static inline int
enc_test_hum_unvoiced(const struct enc_codec* c, void* enc) {
    const struct {
        double hz;
        double level;
    } cases[] = {{60.0, 0.0023}, {50.0, 0.0023}, {60.0, 0.02}, {50.0, 0.02}};

    for (size_t k = 0; k < sizeof(cases) / sizeof(cases[0]); k++) {
        struct enc_fixture fx = {.kind = ENC_HUM, .f0 = cases[k].hz, .level = cases[k].level};
        struct enc_fixture_stats st;
        enc_rng = 0x149u + (uint32_t)k;
        if (enc_run_fixture(c, enc, &fx, 200, 10, &st) != 0 || st.harmonics == 0 || st.other_frames != 0) {
            return 1;
        }
        if (st.voiced_harmonics * 10 > st.harmonics) {
            printf("%s %.0f Hz hum at %.4f: %d/%d voiced harmonics\n", c->name, cases[k].hz, cases[k].level,
                   st.voiced_harmonics, st.harmonics);
            return 1;
        }
    }
    printf("%s: 50 and 60 Hz mains hum at most 10%% voiced\n", c->name);
    return 0;
}

/* Steady vowels across the pitch range, from the lowest pitch every codec
 * sends, are voiced and on pitch. */
static inline int
enc_test_vowels(const struct enc_codec* c, void* enc) {
    const double f0s[] = {66.0, 70.0, 95.0, 120.0, 150.0, 200.0, 240.0, 310.0};
    for (size_t i = 0; i < sizeof(f0s) / sizeof(f0s[0]); i++) {
        struct enc_fixture fx = {.kind = ENC_VOWEL, .f0 = f0s[i], .level = 0.05};
        struct enc_fixture_stats st;
        if (enc_run_fixture(c, enc, &fx, 150, 50, &st) != 0 || st.frames != 100 || st.other_frames != 0) {
            return 1;
        }
        if (st.on_pitch * 20 < st.frames * 19 || st.voiced_harmonics * 10 < st.harmonics * 9) {
            printf("%s vowel %.0f Hz: on pitch %d/%d, voiced %d/%d harmonics\n", c->name, f0s[i], st.on_pitch,
                   st.frames, st.voiced_harmonics, st.harmonics);
            return 1;
        }
    }
    printf("%s: vowels 66-310 Hz voiced and on pitch\n", c->name);
    return 0;
}

/* Signals that trip simple pitch trackers: no octave errors once settled. */
static inline int
enc_test_pitch_cases(const struct enc_codec* c, void* enc) {
    const struct {
        enum enc_fixture_kind kind;
        double f0;
        const char* name;
    } cases[] = {{ENC_VOWEL, 240.0, "240 Hz vowel"},         {ENC_MISSING_F0, 120.0, "missing fundamental"},
                 {ENC_STRONG_H2, 150.0, "dominant 2nd"},     {ENC_GLIDE, 100.0, "100-200 Hz glide"},
                 {ENC_SERIES, 400.0 / 3.0, "133 Hz series"}, {ENC_SERIES, 200.0, "200 Hz series"},
                 {ENC_SERIES, 390.0, "390 Hz series"}};

    for (size_t k = 0; k < sizeof(cases) / sizeof(cases[0]); k++) {
        struct enc_fixture fx = {.kind = cases[k].kind, .f0 = cases[k].f0, .level = 0.05};
        struct enc_fixture_stats st;
        if (enc_run_fixture(c, enc, &fx, 150, 5, &st) != 0 || st.frames != 145 || st.other_frames != 0) {
            return 1;
        }
        if (st.octave_errors != 0 || st.on_pitch * 20 < st.frames * 19) {
            printf("%s %s: %d octave errors, on pitch in %d/%d frames\n", c->name, cases[k].name, st.octave_errors,
                   st.on_pitch, st.frames);
            return 1;
        }
    }
    printf("%s: 240 Hz, missing fundamental, strong 2nd, glide, 133/200/390 Hz series on pitch\n", c->name);
    return 0;
}

/* The levels of a steady 140 Hz voice amplitude * sum sin(h x) / h over the given number of harmonics, over frames
 * 20 to 79, in dB re an RMS of 32768 on the int16 scale (float output is int16 / 7): what the process path decodes,
 * end to end (decoded); the level of the models the encoder sent, read from the decoded parameters of its frames
 * (the encoder's cur_mp, the decoder's model of its bits) with no synthesis, as 10 log10 of the mean over the frames
 * of the sum of Ml^2 (model; a level on the codec's own scale, which enc_test_quiet_tone_level() calibrates); and the
 * loss the codec's decoder is predicted to apply, the mean over the frames of c->predicted_loss_db() (0 without it). */
struct enc_levels {
    double decoded, model, loss;
};

static inline struct enc_levels
enc_tone_levels(const struct enc_codec* c, void* enc, double amplitude, int harmonics) {
    mbe_parms ec, ep, eh, dc, dp, dh;
    double phase = 0.0, sum = 0.0, model = 0.0, loss = 0.0;
    int n = 0, frames = 0;
    struct enc_levels out = {1e9, 1e9, 0.0};
    c->reset(enc);
    mbe_initMbeParms(&ec, &ep, &eh);
    mbe_initMbeParms(&dc, &dp, &dh);
    for (int frame = 0; frame < 80; frame++) {
        float pcm[160], audio[160];
        char bits[88];
        for (int i = 0; i < 160; i++) {
            double v = 0.0;
            phase += 2.0 * M_PI * 140.0 / 8000.0;
            for (int h = 1; h <= harmonics; h++) {
                v += sin(h * phase) / h;
            }
            pcm[i] = (float)(amplitude * v);
        }
        if (c->encode(enc, pcm, bits, &ec, &ep) != 0 || c->process(audio, NULL, bits, &dc, &dp, &dh) < 0) {
            return out;
        }
        if (frame >= 20) {
            for (int l = 1; l <= ec.L; l++) {
                model += (double)ec.Ml[l] * (double)ec.Ml[l];
            }
            loss += (c->predicted_loss_db != NULL) ? c->predicted_loss_db(&ec) : 0.0;
            ++frames;
            for (int i = 0; i < 160; i++) {
                double x = 7.0 * (double)audio[i];
                sum += x * x;
                n++;
            }
        }
        mbe_moveMbeParms(&ec, &ep);
    }
    out.decoded = 10.0 * log10((sum / n) + 1e-30) - (20.0 * log10(32768.0));
    out.model = 10.0 * log10((model / frames) + 1e-30);
    out.loss = loss / frames;
    return out;
}

/* Decoded level (process path, first 20 frames skipped), as enc_tone_levels(). */
static inline double
enc_decoded_level_db(const struct enc_codec* c, void* enc, double amplitude, int harmonics) {
    return enc_tone_levels(c, enc, amplitude, harmonics).decoded;
}

/* The decoded level follows the input down 20 and 40 dB, and a -21 dBFS voice
 * decodes near its own level. */
static inline int
enc_test_level(const struct enc_codec* c, void* enc) {
    const double input_db = 20.0 * log10(0.1 * sqrt(1.5962 / 2.0)); /* RMS of 0.1 sum sin(h x)/h, h 1..20 */
    double loud = enc_decoded_level_db(c, enc, 0.1, 20);
    double quiet = enc_decoded_level_db(c, enc, 0.01, 20);
    double faint = enc_decoded_level_db(c, enc, 0.001, 20);
    printf("%s level: input %.1f dB decodes at %.1f, -20 dB at %.1f, -40 dB at %.1f\n", c->name, input_db, loud,
           quiet - loud, faint - loud);
    return fabs(loud - input_db) > 2.0 || fabs((quiet - loud) + 20.0) > 1.0 || fabs((faint - loud) + 40.0) > 2.0;
}

/* A quiet pure tone has a far lower mean log magnitude than its peak; two
 * checks, each with a finite result required. (i) The encoder sends it at the
 * input level: the level of the models it sent, read from their decoded
 * parameters with no synthesis, calibrated on the codec's own scale by the
 * same reading of a loud 20-harmonic voice (0.1, which no decoder plays lower)
 * against that voice's decoded level, lies within 3 dB of the input. (ii) The
 * decoder plays it at that level less the loss its rule predicts for those
 * frames, computed by the test from their decoded means (P25's quiet frames;
 * none for the AMBE codecs): the decoded level lies within 2 dB of the input
 * less the predicted loss. */
static inline int
enc_test_quiet_tone_level(const struct enc_codec* c, void* enc) {
    int fails = 0;
    const struct enc_levels voice = enc_tone_levels(c, enc, 0.1, 20);
    const double calibration = voice.decoded + voice.loss - voice.model;
    const double amplitudes[] = {0.03, 0.003, 0.0003};
    for (size_t k = 0; k < sizeof(amplitudes) / sizeof(amplitudes[0]); k++) {
        const double input_db = 20.0 * log10(amplitudes[k] / sqrt(2.0));
        const struct enc_levels tone = enc_tone_levels(c, enc, amplitudes[k], 1);
        const double sent = tone.model + calibration;
        const double want = input_db - tone.loss;
        printf("%s quiet tone: %.3f dBFS sent at %.3f (its models' level), decodes at %.3f: %.3f dB under the input "
               "(the rule predicts %.3f)\n",
               c->name, input_db, sent, tone.decoded, input_db - tone.decoded, tone.loss);
        /* A NaN fails both comparisons. */
        fails += !(fabs(sent - input_db) <= 3.0);
        fails += !(fabs(tone.decoded - want) <= 2.0);
    }
    return fails != 0;
}

/* A prediction history with a non-finite or out-of-range value, or one from
 * which the model would overflow (log2 +1000 over the lower half of the
 * harmonics and -1000 over the rest, which no mean removal cancels), is rejected
 * without touching state: cur_mp keeps its contents and the stream continues
 * as if the frame had never been offered. */
static inline int
enc_test_bad_history(const struct enc_codec* c, void* enc) {
    static const struct {
        int harmonic; /* the log2Ml index, -1 for gamma, or -2 for the +-value step */
        float value;
    } cases[] = {{3, NAN}, {0, INFINITY}, {1, 3e9f}, {-1, NAN}, {-1, -INFINITY}, {-1, -3e9f}, {-2, 1000.0f}};

    for (size_t b = 0; b < sizeof(cases) / sizeof(cases[0]); b++) {
        char reference[12][88];
        char observed[12][88];
        for (int pass = 0; pass < 2; pass++) {
            mbe_parms cur, prev, enhanced;
            c->reset(enc);
            mbe_initMbeParms(&cur, &prev, &enhanced);
            for (int f = 0; f < 12; f++) {
                float pcm[160];
                for (int i = 0; i < 160; i++) {
                    /* A voice, not a tone: a tone frame never reads the history. */
                    float phase = (float)(2.0 * M_PI * 150.0 * (f * 160 + i) / 8000.0);
                    pcm[i] = (0.1f * sinf(phase)) + (0.05f * sinf(2.0f * phase)) + (0.03f * sinf(3.0f * phase));
                }
                if (pass == 1 && f == 6) {
                    mbe_parms bad = prev;
                    const mbe_parms before = cur;
                    char unused[88];
                    if (cases[b].harmonic == -2) {
                        for (int l = 0; l <= 56; l++) {
                            bad.log2Ml[l] = (2 * l <= bad.L) ? cases[b].value : -cases[b].value;
                        }
                    } else if (cases[b].harmonic < 0) {
                        bad.gamma = cases[b].value;
                    } else {
                        bad.log2Ml[cases[b].harmonic] = cases[b].value;
                    }
                    if (c->encode(enc, pcm, unused, &cur, &bad) != MBE_STATUS_INVALID_ARGUMENT) {
                        printf("%s bad history %zu was not rejected\n", c->name, b);
                        return 1;
                    }
                    if (!enc_parms_identical(&cur, &before)) {
                        printf("%s bad history %zu changed cur_mp\n", c->name, b);
                        return 1;
                    }
                }
                if (c->encode(enc, pcm, (pass == 0) ? reference[f] : observed[f], &cur, &prev) < 0) {
                    return 1;
                }
                mbe_moveMbeParms(&cur, &prev);
            }
        }
        for (int f = 0; f < 12; f++) {
            if (memcmp(reference[f], observed[f], (size_t)c->bits) != 0) {
                printf("%s bad history %zu changed the stream\n", c->name, b);
                return 1;
            }
        }
    }
    printf("%s: malformed and overflowing prediction histories are rejected without touching state\n", c->name);
    return 0;
}

/* One harmonic at +48 over the rest at -48 with gamma +-48, at the edge of
 * what any decoder reaches, encodes to a finite model; histories far beyond
 * it (+-1000, +-2^20) encode to a finite model or are rejected with cur_mp
 * untouched. */
static inline int
enc_test_extreme_history(const struct enc_codec* c, void* enc) {
    const float magnitudes[] = {48.0f, 1000.0f, 1048576.0f};
    int rejected = 0;
    for (size_t m = 0; m < sizeof(magnitudes) / sizeof(magnitudes[0]); m++) {
        for (int k = 0; k < 4; k++) {
            mbe_parms cur, prev, enhanced;
            float pcm[160];
            char bits[88];
            c->reset(enc);
            mbe_initMbeParms(&cur, &prev, &enhanced);
            const mbe_parms before = cur;
            prev.L = (k & 1) ? 9 : 56;
            for (int l = 0; l <= 56; l++) {
                prev.log2Ml[l] = (l == 1) ? magnitudes[m] : -magnitudes[m];
            }
            prev.gamma = (k & 2) ? -magnitudes[m] : magnitudes[m];
            for (int i = 0; i < 160; i++) {
                pcm[i] = (k & 1) ? 0.9f * sinf(0.3f * (float)i) : 0.0f;
            }
            int status = c->encode(enc, pcm, bits, &cur, &prev);
            if (status == MBE_STATUS_INVALID_ARGUMENT && m > 0 && enc_parms_identical(&cur, &before)) {
                rejected++;
                continue;
            }
            if (status < 0 || !enc_model_finite(&cur)) {
                printf("%s extreme history %g/%d: status %d, finite %d\n", c->name, (double)magnitudes[m], k, status,
                       enc_model_finite(&cur));
                return 1;
            }
        }
    }
    printf("%s: extreme histories give a finite model (%d of 8 far beyond the edge rejected)\n", c->name, rejected);
    return 0;
}

/* The decoder's own highest state (its peak frame repeated) encodes: no state a
 * decoder reaches is mistaken for a malformed one. The peak must reach the
 * codec's peak_log2_min (30 by default; rate 33's, held lower by its gain cap,
 * reaches 29.6 and asks 29) for the test to mean that. */
static inline int
enc_test_reachable_history(const struct enc_codec* c, void* enc) {
    mbe_parms cur, prev, enhanced;
    char bits[88];
    double peak = -1e9;
    if (strlen(c->peak_frame) != (size_t)c->bits) {
        return 1;
    }
    for (int i = 0; i < c->bits; i++) {
        bits[i] = (char)(c->peak_frame[i] - '0');
    }
    mbe_initMbeParms(&cur, &prev, &enhanced);
    for (int f = 0; f < 40; f++) {
        if (c->decode(bits, &cur, &prev) != 0) {
            printf("%s peak frame did not decode as voice\n", c->name);
            return 1;
        }
        mbe_moveMbeParms(&cur, &prev);
    }
    for (int l = 1; l <= prev.L; l++) {
        peak = running_max(peak, (double)prev.log2Ml[l]);
    }
    c->reset(enc);
    for (int f = 0; f < 2; f++) {
        float pcm[160];
        for (int i = 0; i < 160; i++) {
            pcm[i] = (f == 0) ? 0.0f : 0.9f * sinf((float)(2.0 * M_PI * 150.0 * i / 8000.0));
        }
        int status = c->encode(enc, pcm, bits, &cur, &prev);
        if (status < 0 || !enc_model_finite(&cur)) {
            printf("%s: the decoder's highest state was rejected (status %d)\n", c->name, status);
            return 1;
        }
    }
    printf("%s: the decoder's highest state (log2 amplitude %.1f) encodes\n", c->name, peak);
    return peak < ((c->peak_log2_min > 0.0) ? c->peak_log2_min : 30.0);
}

/* Silent and -70 dBFS input is coded as voice frames that decode near silence. */
static inline int
enc_test_quiet_input(const struct enc_codec* c, void* enc) {
    mbe_parms ec, ep, eh, dc, dp, dh;
    double peak = 0.0;
    c->reset(enc);
    mbe_initMbeParms(&ec, &ep, &eh);
    mbe_initMbeParms(&dc, &dp, &dh);
    for (int frame = 0; frame < 60; frame++) {
        float pcm[160], out[160];
        char bits[88];
        mbe_process_result result;
        for (int i = 0; i < 160; i++) {
            pcm[i] = frame < 30 ? 0.0f : 3e-4f * (float)(((enc_rnd() & 0xffff) / 32768.0) - 1.0);
        }
        mbe_initProcessResult(&result);
        if (c->encode(enc, pcm, bits, &ec, &ep) != 0 || c->process(out, &result, bits, &dc, &dp, &dh) < 0
            || (result.flags & (MBE_PROCESS_FLAG_TONE | MBE_PROCESS_FLAG_SILENCE)) != 0) {
            printf("%s quiet input: frame %d was not coded as voice\n", c->name, frame);
            return 1;
        }
        mbe_moveMbeParms(&ec, &ep);
        for (int i = 0; i < 160; i++) {
            peak = running_max(peak, fabs(7.0 * (double)out[i]));
        }
    }
    printf("%s quiet input: voice frames, decoded peak %.1f\n", c->name, peak);
    return peak > 64.0;
}

/* One frame of zeros flushes the tail: a burst in the last 40 samples of the
 * final input frame reaches the model by the flush frame. */
static inline int
enc_test_flush(const struct enc_codec* c, void* enc) {
    mbe_parms cur, prev, enhanced;
    double energy[12] = {0};
    c->reset(enc);
    mbe_initMbeParms(&cur, &prev, &enhanced);
    for (int frame = 0; frame < 12; frame++) {
        float pcm[160] = {0};
        char bits[88];
        for (int i = 120; frame == 10 && i < 160; i++) {
            pcm[i] = 0.3f * sinf((float)(2.0 * M_PI * 1000.0 * i / 8000.0)) + 0.2f * sinf((float)(0.9 * i));
        }
        if (c->encode(enc, pcm, bits, &cur, &prev) < 0) {
            return 1;
        }
        for (int l = 1; l <= cur.L; l++) {
            energy[frame] += (double)cur.Ml[l] * (double)cur.Ml[l];
        }
        mbe_moveMbeParms(&cur, &prev);
    }
    printf("%s flush: model energy before the burst %.3g, after one zero frame %.3g\n", c->name, energy[9], energy[11]);
    return energy[11] < 100.0 * (energy[9] + 1e-6);
}

/* A frame of a dial tone (350 + 440 Hz) of the given peak per component over
 * stream samples [on, off), silent elsewhere; then from samples at and after
 * dtmf_on, DTMF 5 (770 + 1336 Hz) at the same level. */
static inline void
enc_dial_frame(float pcm[160], int frame, int on, int off, int dtmf_on, double peak) {
    for (int i = 0; i < 160; i++) {
        int n = (frame * 160) + i;
        double t = (double)n / 8000.0;
        double v = 0.0;
        if (n >= on && n < off) {
            v = sin(2.0 * M_PI * 350.0 * t) + sin(2.0 * M_PI * 440.0 * t);
        } else if (dtmf_on >= 0 && n >= dtmf_on) {
            v = sin(2.0 * M_PI * 770.0 * t) + sin(2.0 * M_PI * 1336.0 * t);
        }
        pcm[i] = (float)(peak * v);
    }
}

/* Encode `frames` frames of enc_dial_frame() input; ids[f] is the tone index
 * frame f carries, or -1. If bad_at >= 0, a louder copy of that frame is first
 * offered with a finite history whose model overflows (log2 +1000 over the
 * lower half of the harmonics, -1000 above), which voice and tone frames alike
 * reject after their analysis. */
static inline int
enc_dial_run(const struct enc_codec* c, void* enc, int on, int off, int dtmf_on, int frames, int bad_at, int ids[],
             char bits[][88]) {
    mbe_parms cur, prev, enhanced;
    c->reset(enc);
    mbe_initMbeParms(&cur, &prev, &enhanced);
    for (int f = 0; f < frames; f++) {
        float pcm[160];
        if (f == bad_at) {
            mbe_parms bad = prev;
            const mbe_parms before = cur;
            enc_dial_frame(pcm, f, on, off, dtmf_on, 0.11);
            for (int l = 0; l <= 56; l++) {
                bad.log2Ml[l] = (2 * l <= bad.L) ? 1000.0f : -1000.0f;
            }
            if (c->encode(enc, pcm, bits[f], &cur, &bad) != MBE_STATUS_INVALID_ARGUMENT
                || !enc_parms_identical(&cur, &before)) {
                printf("%s call progress: the bad history at frame %d was not rejected cleanly\n", c->name, f);
                return 1;
            }
        }
        enc_dial_frame(pcm, f, on, off, dtmf_on, 0.1);
        if (c->encode(enc, pcm, bits[f], &cur, &prev) < 0) {
            return 1;
        }
        ids[f] = c->tone_id(bits[f]);
        mbe_moveMbeParms(&cur, &prev);
    }
    return 0;
}

/*
 * Call-progress timing (mbe_tone_track()): a dial tone (Table 9 index 160,
 * D-STAR 144, passed as dial) is sent once it has filled three spans and held
 * two frames after. 45 ms bursts never are, at any alignment; an 80 ms tone is
 * sent for frames 7..9; a frame rejected during confirmation leaves the
 * stream unchanged; a 20 ms dropout is bridged; DTMF 5 (index 133 in both
 * codecs) that follows is sent from its first detection.
 */
static inline int
enc_test_call_progress(const struct enc_codec* c, void* enc, int dial) {
    enum { FRAMES = 40 };

    int ids[FRAMES];
    int again[FRAMES];
    static char bits[FRAMES][88];
    static char replay[FRAMES][88];
    for (int shift = 0; shift < 160; shift += 20) {
        if (enc_dial_run(c, enc, 800 + shift, 1160 + shift, -1, 14, -1, ids, bits) != 0) {
            return 1;
        }
        for (int f = 0; f < 14; f++) {
            if (ids[f] >= 0) {
                printf("%s call progress: a 45 ms burst (shift %d) sent tone %d at frame %d\n", c->name, shift, ids[f],
                       f);
                return 1;
            }
        }
    }
    if (enc_dial_run(c, enc, 640, 1280, -1, 14, -1, ids, bits) != 0
        || enc_dial_run(c, enc, 640, 1280, -1, 14, 6, again, replay) != 0) {
        return 1;
    }
    for (int f = 0; f < 14; f++) {
        if (ids[f] != ((f >= 7 && f <= 9) ? dial : -1) || memcmp(bits[f], replay[f], (size_t)c->bits) != 0) {
            printf("%s call progress: 80 ms tone frame %d carries %d, replay %s\n", c->name, f, ids[f],
                   memcmp(bits[f], replay[f], (size_t)c->bits) ? "differs" : "matches");
            return 1;
        }
    }
    {
        /* A dial tone over frames 0..29 with frame 15 (2400..2559) silent. */
        int dropout[34];
        static char dropout_bits[34][88];
        mbe_parms cur, prev, enhanced;
        c->reset(enc);
        mbe_initMbeParms(&cur, &prev, &enhanced);
        for (int f = 0; f < 34; f++) {
            float pcm[160];
            enc_dial_frame(pcm, f, 0, 4800, -1, 0.1);
            for (int i = 0; i < 160; i++) {
                int n = (f * 160) + i;
                pcm[i] = (n >= 2400 && n < 2560) ? 0.0f : pcm[i];
            }
            if (c->encode(enc, pcm, dropout_bits[f], &cur, &prev) < 0) {
                return 1;
            }
            dropout[f] = c->tone_id(dropout_bits[f]);
            mbe_moveMbeParms(&cur, &prev);
            if (dropout[f] != ((f >= 3 && f <= 31) ? dial : -1)) {
                printf("%s call progress: with a 20 ms dropout, frame %d carries %d\n", c->name, f, dropout[f]);
                return 1;
            }
        }
    }
    if (enc_dial_run(c, enc, 0, 3200, 3200, FRAMES, -1, ids, bits) != 0) {
        return 1;
    }
    int first_dtmf = -1;
    for (int f = 0; f < FRAMES; f++) {
        if (first_dtmf < 0 && ids[f] == 133) {
            first_dtmf = f;
        }
        if (first_dtmf >= 0 && ids[f] != 133) {
            printf("%s call progress: frame %d after DTMF carries %d\n", c->name, f, ids[f]);
            return 1;
        }
    }
    if (first_dtmf < 20 || first_dtmf > 21) {
        printf("%s call progress: DTMF after the dial tone first sent at frame %d\n", c->name, first_dtmf);
        return 1;
    }
    printf("%s call progress: sent after three spans and held two frames; 45 ms bursts are voice\n", c->name);
    return 0;
}

/* Encode `frames` frames of tone a over stream samples [on, change), then tone
 * b over [change, off), silent elsewhere; a tone is {low Hz or 0 for a single
 * tone, high Hz, peak per component}. ids[f] is the tone index frame f
 * carries, or -1. */
static inline int
enc_tone_run(const struct enc_codec* c, void* enc, const double a[3], const double b[3], int on, int change, int off,
             int frames, int ids[]) {
    mbe_parms cur, prev, enhanced;
    c->reset(enc);
    mbe_initMbeParms(&cur, &prev, &enhanced);
    for (int f = 0; f < frames; f++) {
        float pcm[160];
        char bits[88];
        for (int i = 0; i < 160; i++) {
            int n = (f * 160) + i;
            const double* tone = (n < change) ? a : b;
            double t = (double)n / 8000.0;
            double v = ((tone[0] > 0.0) ? sin(2.0 * M_PI * tone[0] * t) : 0.0) + sin(2.0 * M_PI * tone[1] * t);
            pcm[i] = (n >= on && n < off) ? (float)(tone[2] * v) : 0.0f;
        }
        if (c->encode(enc, pcm, bits, &cur, &prev) < 0) {
            return 1;
        }
        ids[f] = c->tone_id(bits);
        mbe_moveMbeParms(&cur, &prev);
    }
    return 0;
}

/* Whether ids are voice, then DTMF 5 (index 133), then `next`, then voice,
 * with none of them skipped and nothing else. */
static inline int
enc_tone_sequence_ok(const int ids[], int frames, int next) {
    int seen = 0;
    for (int f = 0; f < frames; f++) {
        int phase = (ids[f] == 133) ? 1 : ((ids[f] == next) ? 2 : ((ids[f] < 0 && seen > 0) ? 3 : 0));
        if ((ids[f] >= 0 && phase == 0) || (phase != seen && phase != seen + 1)) {
            return 0;
        }
        seen = phase;
    }
    return seen == 3;
}

/*
 * Tone edges (mbe_tone_track()): a 60 ms DTMF 5 (index 133) or 1 kHz tone
 * (index 32) is sent for three or four frames, those whose span it fills at
 * least 45%, wherever it starts within the detector's 20-sample blocks, and is
 * not held after it ends. DTMF 5 changing directly to DTMF 9 (index digit9)
 * leaves no voice frame between the two wherever the change falls, at a level
 * well above the detector's floor and at one just above it (a 34 peak per
 * component on the 16-bit scale, below the floor for half a span).
 */
static inline int
enc_test_tone_edges(const struct enc_codec* c, void* enc, int digit9) {
    enum { FRAMES = 24 };

    static const double tones[2][3] = {{770.0, 1336.0, 0.1}, {0.0, 1000.0, 0.1}};
    static const int tone_ids[2] = {133, 32};
    int ids[FRAMES];
    for (int t = 0; t < 2; t++) {
        for (int start = 640; start < 800; start += 5) {
            if (enc_tone_run(c, enc, tones[t], tones[t], start, start + 480, start + 480, FRAMES, ids) != 0) {
                return 1;
            }
            int sent = 0;
            int first = -1;
            int last = -1;
            for (int f = 0; f < FRAMES; f++) {
                sent += (ids[f] >= 0);
                first = (first < 0 && ids[f] >= 0) ? f : first;
                last = (ids[f] >= 0) ? f : last;
            }
            int ok = sent >= 3 && sent <= 4 && last - first + 1 == sent;
            for (int f = first; ok && f <= last; f++) {
                ok = ids[f] == tone_ids[t];
            }
            if (!ok) {
                printf("%s tone edges: a 60 ms tone %d from sample %d sent as %d frames %d..%d\n", c->name, tone_ids[t],
                       start, sent, first, last);
                return 1;
            }
        }
    }
    for (int quiet = 0; quiet < 2; quiet++) {
        const double peak = quiet ? 34.0 / 32768.0 : 0.1;
        const double five[3] = {770.0, 1336.0, peak};
        const double nine[3] = {852.0, 1477.0, peak};
        for (int change = 1600; change < 1760; change += 10) {
            if (enc_tone_run(c, enc, five, nine, 640, change, change + 960, FRAMES, ids) != 0) {
                return 1;
            }
            if (!enc_tone_sequence_ok(ids, FRAMES, digit9)) {
                printf("%s tone edges: DTMF 5 changing to DTMF 9 at sample %d (peak %.4g): frame tones", c->name,
                       change, peak);
                for (int f = 0; f < FRAMES; f++) {
                    printf(" %d", ids[f]);
                }
                printf("\n");
                return 1;
            }
        }
    }
    printf("%s tone edges: 60 ms tones sent for 3-4 frames at any alignment; no voice frame at a change\n", c->name);
    return 0;
}

/* What an encoder sends on a voice frame with no voiced band: one pitch code
 * and the harmonic count that code gives. */
struct enc_unvoiced_code {
    int (*b0_of)(const char* bits); /* the pitch code of a voice frame */
    int b0;
    int L;
};

/* A voice frame with no voiced band at another pitch code or harmonic count;
 * prints and returns 1 if so. */
static inline int
enc_unvoiced_frame_wrong(const struct enc_codec* c, const struct enc_unvoiced_code* u, const char* bits,
                         const mbe_parms* cur, const char* what, int frame) {
    if (!enc_no_voiced_band(cur) || (u->b0_of(bits) == u->b0 && cur->L == u->L)) {
        return 0;
    }
    printf("%s %s: frame %d has no voiced band at b0 %d, L %d (want b0 %d, L %d)\n", c->name, what, frame,
           u->b0_of(bits), cur->L, u->b0, u->L);
    return 1;
}

/* Decoded level of noise (white of RMS `level`, or low-passed) over frames 30..119 against the input's over the
 * same frames, in dB; *unvoiced counts those frames sent with no voiced band. Returns 1e9 on a failure. */
static inline double
enc_unvoiced_noise_offset_db(const struct enc_codec* c, void* enc, const struct enc_unvoiced_code* u,
                             enum enc_fixture_kind kind, double level, int* unvoiced) {
    enum { FRAMES = 120, SETTLE = 30 };

    struct enc_fixture fx = {.kind = kind, .level = level};
    mbe_parms ec, ep, eh, dc, dp, dh;
    double in_sum = 0.0, out_sum = 0.0;
    int wrong = 0;
    *unvoiced = 0;
    c->reset(enc);
    mbe_initMbeParms(&ec, &ep, &eh);
    mbe_initMbeParms(&dc, &dp, &dh);
    for (int f = 0; f < FRAMES; f++) {
        float pcm[160], out[160];
        char bits[88];
        enc_fixture_frame(&fx, f, pcm);
        if (c->encode(enc, pcm, bits, &ec, &ep) != 0 || c->process(out, NULL, bits, &dc, &dp, &dh) < 0) {
            return 1e9;
        }
        wrong += enc_unvoiced_frame_wrong(c, u, bits, &ec, "noise", f);
        *unvoiced += (f >= SETTLE) && enc_no_voiced_band(&ec);
        mbe_moveMbeParms(&ec, &ep);
        for (int i = 0; f >= SETTLE && i < 160; i++) {
            double x = 7.0 * (double)out[i] / 32768.0; /* float output is int16 / 7 */
            in_sum += (double)pcm[i] * (double)pcm[i];
            out_sum += x * x;
        }
    }
    return wrong ? 1e9 : 10.0 * log10((out_sum + 1e-30) / (in_sum + 1e-30));
}

/*
 * Noise is sent as frames with no voiced band, each at the codec's fixed pitch
 * code and harmonic count, and its decoded level follows the input level. On
 * these four inputs (white noise at -20, -40 and -60 dBFS, low-passed noise)
 * the encoders before the fixed code decoded -2.1 to -0.2 dB from the input
 * level (D-STAR; the loudest white noise lowest), -1.1 to +0.3 dB (AMBE+2)
 * and -1.2 to -0.1 dB (IMBE); with it -2.2 to -0.4, -1.3 to 0.0 and -0.9 to
 * 0.0 dB. The tolerance: within 3 dB of the input level, and within 2.5 dB of
 * each other.
 */
static inline int
enc_test_unvoiced_noise(const struct enc_codec* c, void* enc, const struct enc_unvoiced_code* u) {
    const struct {
        enum enc_fixture_kind kind;
        double level;
    } cases[] = {{ENC_NOISE, 0.1}, {ENC_NOISE, 0.01}, {ENC_NOISE, 0.001}, {ENC_COLORED_NOISE, 0.03}};

    double lo = 1e9, hi = -1e9;
    for (size_t k = 0; k < sizeof(cases) / sizeof(cases[0]); k++) {
        int unvoiced;
        enc_rng = 0x5eedu + (uint32_t)k;
        double offset = enc_unvoiced_noise_offset_db(c, enc, u, cases[k].kind, cases[k].level, &unvoiced);
        printf("%s unvoiced noise case %zu: %d/90 frames with no voiced band, decoded %+.2f dB from the input\n",
               c->name, k, unvoiced, offset);
        /* A NaN offset (a NaN sample) fails as well as a large one. */
        if (!enc_double_finite(&offset) || offset > 1e8 || unvoiced < 80 || fabs(offset) > 3.0) {
            return 1;
        }
        lo = running_min(lo, offset);
        hi = running_max(hi, offset);
    }
    if (hi - lo > 2.5) {
        printf("%s unvoiced noise: decoded levels spread over %.2f dB\n", c->name, hi - lo);
        return 1;
    }
    printf("%s: noise sent with no voiced band at b0 %d (L %d), at the input level\n", c->name, u->b0, u->L);
    return 0;
}

/*
 * Over voiced segments (a 150 Hz vowel) alternating with noise, no frame with
 * no voiced band carries any pitch code but the fixed one, and the frames in
 * the middle of each vowel are voiced at its pitch, as before.
 */
static inline int
enc_test_unvoiced_alternating(const struct enc_codec* c, void* enc, const struct enc_unvoiced_code* u) {
    enum { FRAMES = 240, SEGMENT = 12 };

    struct enc_fixture vowel = {.kind = ENC_VOWEL, .f0 = 150.0, .level = 0.05};
    struct enc_fixture noise = {.kind = ENC_NOISE, .level = 0.02};
    mbe_parms cur, prev, enhanced;
    int wrong = 0, unvoiced = 0, steady = 0, on_pitch = 0;
    enc_rng = 0xa17eu;
    c->reset(enc);
    mbe_initMbeParms(&cur, &prev, &enhanced);
    for (int f = 0; f < FRAMES; f++) {
        float pcm[160];
        char bits[88];
        const int voiced_segment = (f / SEGMENT) % 2 == 0;
        enc_fixture_frame(voiced_segment ? &vowel : &noise, f, pcm);
        if (c->encode(enc, pcm, bits, &cur, &prev) != 0) {
            return 1;
        }
        wrong += enc_unvoiced_frame_wrong(c, u, bits, &cur, "alternating input", f);
        unvoiced += enc_no_voiced_band(&cur);
        if (voiced_segment && f % SEGMENT >= 4) {
            steady++;
            on_pitch += !enc_no_voiced_band(&cur) && fabs((enc_f0_hz(&cur) / 150.0) - 1.0) <= 0.03;
        }
        mbe_moveMbeParms(&cur, &prev);
    }
    printf("%s alternating vowel and noise: %d frames with no voiced band, %d/%d steady vowel frames voiced on pitch\n",
           c->name, unvoiced, on_pitch, steady);
    return wrong != 0 || unvoiced < FRAMES / 3 || on_pitch != steady;
}

/*
 * The loud frame of the rollback test below, encoded in a control context
 * that replays the same frames before it with a valid history, goes out with
 * no voiced band at the fixed code: the rejected call runs the fixed-code
 * path, not the voiced one.
 */
static inline int
enc_unvoiced_rollback_control(const struct enc_codec* c, void* enc, const struct enc_unvoiced_code* u, int frames,
                              float pcm[][160], const float louder[160]) {
    mbe_parms cur, prev, enhanced;
    char bits[88];
    c->reset(enc);
    mbe_initMbeParms(&cur, &prev, &enhanced);
    for (int f = 0; f < frames; f++) {
        if (c->encode(enc, pcm[f], bits, &cur, &prev) != 0) {
            return 1;
        }
        mbe_moveMbeParms(&cur, &prev);
    }
    if (c->encode(enc, louder, bits, &cur, &prev) != 0 || !enc_no_voiced_band(&cur) || u->b0_of(bits) != u->b0
        || cur.L != u->L) {
        printf("%s unvoiced rollback: the louder frame is not sent at the fixed code with a valid history\n", c->name);
        return 1;
    }
    return 0;
}

/*
 * A frame that takes the fixed code but fails (a prediction history from which
 * the model would overflow) is rejected with cur_mp untouched, its frame mark
 * included, and leaves the analysis state as it was: the stream goes on
 * exactly as if it had never been offered. The rejected frame is louder than
 * the one retried, so analysis it left behind would change the stream; the
 * control context shows that it takes the fixed code itself.
 */
static inline int
enc_test_unvoiced_rollback(const struct enc_codec* c, void* enc, const struct enc_unvoiced_code* u) {
    enum { FRAMES = 16, AT = 10 };

    float pcm[FRAMES][160];
    float louder[160];
    char reference[FRAMES][88];
    char observed[FRAMES][88];
    struct enc_fixture fx = {.kind = ENC_NOISE, .level = 0.03};
    enc_rng = 0xfa11u;
    for (int f = 0; f < FRAMES; f++) {
        enc_fixture_frame(&fx, f, pcm[f]);
    }
    for (int i = 0; i < 160; i++) {
        louder[i] = 3.0f * pcm[AT][i];
    }
    if (enc_unvoiced_rollback_control(c, enc, u, AT, pcm, louder) != 0) {
        return 1;
    }
    for (int pass = 0; pass < 2; pass++) {
        mbe_parms cur, prev, enhanced;
        c->reset(enc);
        mbe_initMbeParms(&cur, &prev, &enhanced);
        for (int f = 0; f < FRAMES; f++) {
            if (pass == 1 && f == AT) {
                mbe_parms bad = prev;
                char unused[88];
                for (int l = 0; l <= 56; l++) {
                    bad.log2Ml[l] = (2 * l <= bad.L) ? 1000.0f : -1000.0f;
                }
                /* A mark the frame would replace if it were accepted. */
                mbe_set_frame_mark(&cur, MBE_FRAME_MARK_PREVIOUS_HELD);
                const mbe_parms before = cur;
                if (c->encode(enc, louder, unused, &cur, &bad) != MBE_STATUS_INVALID_ARGUMENT
                    || !enc_parms_identical(&cur, &before)) {
                    printf("%s unvoiced rollback: the failing frame was not rejected cleanly\n", c->name);
                    return 1;
                }
            }
            char* bits = (pass == 0) ? reference[f] : observed[f];
            if (c->encode(enc, pcm[f], bits, &cur, &prev) != 0) {
                return 1;
            }
            /* The frame rejected in the second pass takes the fixed code in the first. */
            if (pass == 0 && f == AT && (!enc_no_voiced_band(&cur) || u->b0_of(bits) != u->b0)) {
                printf("%s unvoiced rollback: frame %d is not sent at the fixed code\n", c->name, f);
                return 1;
            }
            mbe_moveMbeParms(&cur, &prev);
        }
    }
    for (int f = 0; f < FRAMES; f++) {
        if (memcmp(reference[f], observed[f], (size_t)c->bits) != 0) {
            printf("%s unvoiced rollback: frame %d changed\n", c->name, f);
            return 1;
        }
    }
    printf("%s: a failing frame at the fixed code leaves the stream untouched\n", c->name);
    return 0;
}

/* Noise band-passed to [lo_hz, hi_hz] (a 129-tap windowed-sinc filter,
 * Blackman window, stopband about 58 dB down) at RMS `level`. */
static inline void
enc_band_noise(float* out, int n, double lo_hz, double hi_hz, double level) {
    enum { TAPS = 129, HALF = TAPS / 2 };

    double h[TAPS];
    double history[TAPS] = {0.0};
    const double f1 = lo_hz / 8000.0, f2 = hi_hz / 8000.0;
    for (int k = 0; k < TAPS; k++) {
        const double t = (double)(k - HALF);
        const double window =
            0.42 - (0.5 * cos(2.0 * M_PI * k / (TAPS - 1))) + (0.08 * cos(4.0 * M_PI * k / (TAPS - 1)));
        const double band =
            (k == HALF) ? 2.0 * (f2 - f1) : (sin(2.0 * M_PI * f2 * t) - sin(2.0 * M_PI * f1 * t)) / (M_PI * t);
        h[k] = band * window;
    }
    double sum = 0.0;
    for (int i = -TAPS; i < n; i++) {
        memmove(history + 1, history, (TAPS - 1) * sizeof(history[0]));
        history[0] = enc_gauss();
        double v = 0.0;
        for (int k = 0; k < TAPS; k++) {
            v += h[k] * history[k];
        }
        if (i >= 0) {
            out[i] = (float)v;
            sum += v * v;
        }
    }
    const double gain = level / sqrt(sum / n);
    for (int i = 0; i < n; i++) {
        out[i] = (float)(gain * out[i]);
    }
}

/* Over the settled frames sent with no voiced band at the fixed code, the
 * smallest and the mean of mean(log2Ml) over the harmonics l * w0 well inside
 * [lo_hz, hi_hz] less that over those well outside, in dB. Returns the number
 * of such frames, or -1 on a failure. */
static inline int
enc_band_margins(const struct enc_codec* c, void* enc, const struct enc_unvoiced_code* u, double lo_hz, double hi_hz,
                 double* least_db, double* mean_db) {
    enum { FRAMES = 60, SETTLE = 10, INSIDE_HZ = 200, OUTSIDE_HZ = 500 };

    static float pcm[FRAMES * 160];
    mbe_parms cur, prev, enhanced;
    int counted = 0;
    double total = 0.0;
    *least_db = 1e9;
    *mean_db = 0.0;
    enc_band_noise(pcm, FRAMES * 160, lo_hz, hi_hz, 0.05);
    c->reset(enc);
    mbe_initMbeParms(&cur, &prev, &enhanced);
    for (int f = 0; f < FRAMES; f++) {
        char bits[88];
        if (c->encode(enc, pcm + ((size_t)f * 160), bits, &cur, &prev) != 0) {
            return -1;
        }
        if (f >= SETTLE && enc_no_voiced_band(&cur) && u->b0_of(bits) == u->b0 && cur.L == u->L) {
            double in_sum = 0.0, out_sum = 0.0;
            int in_n = 0, out_n = 0;
            for (int l = 1; l <= cur.L && l <= 56; l++) {
                const double hz = l * enc_f0_hz(&cur);
                const double value = (double)cur.log2Ml[l];
                if (!enc_double_finite(&value)) {
                    return -1;
                }
                if (hz >= lo_hz + INSIDE_HZ && hz <= hi_hz - INSIDE_HZ) {
                    in_sum += value;
                    in_n++;
                } else if (hz <= lo_hz - OUTSIDE_HZ || hz >= hi_hz + OUTSIDE_HZ) {
                    out_sum += value;
                    out_n++;
                }
            }
            if (in_n == 0 || out_n == 0) {
                return -1;
            }
            const double margin = 20.0 * log10(2.0) * ((in_sum / in_n) - (out_sum / out_n));
            if (!enc_double_finite(&margin)) {
                return -1; /* fmin() would pass over a NaN margin */
            }
            *least_db = running_min(*least_db, margin);
            total += margin;
            counted++;
        }
        mbe_moveMbeParms(&cur, &prev);
    }
    if (counted > 0) {
        *mean_db = total / counted;
    }
    return counted;
}

/*
 * The amplitudes of a frame sent at the fixed code are measured on that
 * code's harmonic grid: for noise band-passed to 1-2 kHz and to 2.4-3.2 kHz,
 * the decoded log2 amplitudes of the harmonics whose frequency l * w0 lies
 * 200 Hz or more inside the band stand above those 500 Hz or more outside it,
 * on every frame sent at the fixed code (about a quarter of the 1-2 kHz
 * frames are voiced). Measured, the smallest margin of any frame: 54.8 and
 * 56.3 dB (D-STAR, the two bands), 54.1 and 58.3 (AMBE+2), 42.6 and 53.3
 * (IMBE). With the amplitudes taken on the tracked pitch's grid instead, it
 * was 2.4 and -32.5, -5.7 and -38.2, 2.4 and -8.7 dB. The test asks for 20 dB.
 */
static inline int
enc_test_unvoiced_band(const struct enc_codec* c, void* enc, const struct enc_unvoiced_code* u) {
    static const double bands[2][2] = {{1000.0, 2000.0}, {2400.0, 3200.0}};
    const double MIN_MARGIN_DB = 20.0;
    int fails = 0;
    for (int b = 0; b < 2; b++) {
        double least = 0.0, mean = 0.0;
        enc_rng = 0xba4du + (uint32_t)b;
        const int frames = enc_band_margins(c, enc, u, bands[b][0], bands[b][1], &least, &mean);
        printf("%s band-limited noise %.0f-%.0f Hz: %d/50 frames at the fixed code, in-band harmonics above the "
               "others by %.1f dB at least, %.1f dB on average\n",
               c->name, bands[b][0], bands[b][1], frames, least, mean);
        fails += frames < 30 || !enc_double_finite(&least) || least < MIN_MARGIN_DB;
    }
    return fails != 0;
}

static inline int
enc_test_unvoiced_code(const struct enc_codec* c, void* enc, const struct enc_unvoiced_code* u) {
    return enc_test_unvoiced_noise(c, enc, u) + enc_test_unvoiced_alternating(c, enc, u)
           + enc_test_unvoiced_rollback(c, enc, u) + enc_test_unvoiced_band(c, enc, u);
}

/* The voiced harmonics of a voice frame's model whose frequency lies in [low, high) Hz, and their count. */
static inline void
enc_count_voiced(const mbe_parms* mp, double low, double high, int* voiced, int* count) {
    for (int l = 1; l <= mp->L && l <= 56; l++) {
        const double hz = l * enc_f0_hz(mp);
        if (hz >= low && hz < high) {
            *voiced += mp->Vl[l] != 0;
            (*count)++;
        }
    }
}

enum { ENC_VOICED = 95 }; /* percent of the harmonics from which on a frame is voiced throughout */

/* Harmonics voiced and harmonics by 500 Hz column, summed over frames. */
struct enc_columns {
    int voiced[8];
    int count[8];
};

static inline void
enc_count_columns(const mbe_parms* mp, struct enc_columns* columns) {
    for (int k = 0; k < 8; k++) {
        enc_count_voiced(mp, 500.0 * k, 500.0 * (k + 1), &columns->voiced[k], &columns->count[k]);
    }
}

/* The smallest share voiced of a column that has harmonics. */
static inline double
enc_least_voiced(const struct enc_columns* columns) {
    double least = 1.0;
    for (int k = 0; k < 8; k++) {
        if (columns->count[k] > 0) {
            least = running_min(least, (double)columns->voiced[k] / columns->count[k]);
        }
    }
    return least;
}

/* A voice in phrases of 40 frames, each after a pause of 25, over steady white noise: harmonics of f0 up to `top` Hz
 * falling by e every 1500 Hz, at an RMS of 0.05, and noise snr_db under it. */
struct enc_phrases {
    double f0, top, snr_db;
    double phase[64];
};

enum { ENC_PHRASE_PAUSE = 25, ENC_PHRASE_FRAMES = 65 };

static inline void
enc_phrase_frame(struct enc_phrases* s, int frame, float pcm[160]) {
    double power = 0.0;
    const int harmonics = (int)(s->top / s->f0);
    for (int h = 1; h <= harmonics; h++) {
        power += 0.5 * exp(-2.0 * h * s->f0 / 1500.0);
    }
    const double gain = (frame % ENC_PHRASE_FRAMES >= ENC_PHRASE_PAUSE) ? 0.05 / sqrt(power) : 0.0;
    const double noise = 0.05 * pow(10.0, -s->snr_db / 20.0);
    for (int i = 0; i < 160; i++) {
        double v = 0.0;
        for (int h = 1; h <= harmonics; h++) {
            s->phase[h] += 2.0 * M_PI * h * s->f0 / 8000.0;
            v += exp(-h * s->f0 / 1500.0) * sin(s->phase[h] + (0.7 * h * h));
        }
        pcm[i] = (float)((gain * v) + (noise * enc_gauss()));
    }
}

/*
 * A low voice whose harmonics end below 2 kHz, over white noise 20 and 30 dB under it (#277): at pitches where noise
 * passes the voicing test, the noise above the voice is not voiced with it. Judged by the decoder's model from five
 * frames into each phrase on, once the noise has been learned: over the eight voices at most one harmonic in ten above
 * 2.5 kHz is voiced (35 to 46% were, by codec) and at most one in five in any, and at least 19 in 20 below 1.5 kHz. A
 * voice that reaches 3.8 kHz, 25 dB over the noise, keeps at least 19 in 20 in every 500 Hz column.
 */
static inline int
enc_test_voice_over_noise(const struct enc_codec* c, void* enc) {
    const double f0s[] = {95.0, 110.0, 125.0, 150.0};

    const struct {
        double top, snr_db;
    } voices[] = {{1950.0, 20.0}, {1950.0, 30.0}, {3800.0, 25.0}};

    int fails = 0, voices_over_noise = 0;
    double sum = 0.0, most = 0.0, least = 1.0;
    for (size_t k = 0; k < sizeof(f0s) / sizeof(f0s[0]); k++) {
        for (size_t v = 0; v < sizeof(voices) / sizeof(voices[0]); v++) {
            struct enc_phrases s = {.f0 = f0s[k], .top = voices[v].top, .snr_db = voices[v].snr_db};
            const int full = voices[v].top > 2500.0;
            mbe_parms cur, prev, enhanced;
            int high[2] = {0, 0}, low[2] = {0, 0};
            struct enc_columns columns = {{0}, {0}};
            enc_rng = 0x277u + (uint32_t)(16 * k + v);
            c->reset(enc);
            mbe_initMbeParms(&cur, &prev, &enhanced);
            for (int f = 0; f < 5 * ENC_PHRASE_FRAMES; f++) {
                float pcm[160];
                char bits[88];
                enc_phrase_frame(&s, f, pcm);
                if (c->encode(enc, pcm, bits, &cur, &prev) != 0) {
                    return 1;
                }
                if (f >= ENC_PHRASE_FRAMES && f % ENC_PHRASE_FRAMES >= ENC_PHRASE_PAUSE + 5) {
                    enc_count_voiced(&cur, 2500.0, 4000.0, &high[0], &high[1]);
                    enc_count_voiced(&cur, 0.0, 1500.0, &low[0], &low[1]);
                    enc_count_columns(&cur, &columns);
                }
                mbe_moveMbeParms(&cur, &prev);
            }
            const double above = (double)high[0] / high[1];
            const double below = full ? enc_least_voiced(&columns) : (double)low[0] / low[1];
            const int bad = below < 0.95 || (!full && above > 0.2);
            if (bad) {
                printf("%s: a %.0f Hz voice up to %.0f Hz, %.0f dB over noise: %.3f voiced above 2.5 kHz, %.3f %s\n",
                       c->name, s.f0, s.top, s.snr_db, above, below, full ? "in a 500 Hz column" : "below 1.5 kHz");
            }
            fails += bad;
            least = running_min(least, below);
            if (!full) {
                most = running_max(most, above);
                sum += above;
                voices_over_noise++;
            }
        }
    }
    const double mean = sum / voices_over_noise;
    printf("%s: the noise over a low voice %.1f%% voiced on average, at most %.1f%%, the voice at least %.1f%%\n",
           c->name, 100.0 * mean, 100.0 * most, 100.0 * least);
    return fails != 0 || mean > 0.1;
}

/*
 * The noise is learned where a relay or a noisy place puts it (#277): noise that returns after a pause of 60 nearly
 * silent frames, 32 frames before the voice, and noise at -25 dBFS from the start, 10 dB under the voice, which comes in
 * syllables of 8 frames with 4 between them, since loud noise counts for ten frames after the last of it. Four low
 * voices whose harmonics end below 2 kHz, for 40 frames each: at most 20% of the harmonics above 2.5 kHz are voiced (50
 * to 78% were, by codec, with one estimate that remembered twice as long and left loud noise out), and at least 19 in 20
 * below 1.5 kHz.
 */
static inline int
enc_test_noise_learned(const struct enc_codec* c, void* enc) {
    enum { VOICE = 40, SETTLED = 2 };

    const double f0s[] = {95.0, 110.0, 125.0, 150.0};

    const struct {
        double level, snr_db; /* of the voice, RMS and over the noise */
        int pause, before;    /* frames nearly silent, then of noise alone */
        int syllable;         /* frames of voice between gaps of four */
        const char* name;
    } cases[] = {{0.05, 20.0, 60, 32, VOICE, "that returns after a pause"}, {0.18, 10.0, 0, 40, 8, "at -25 dBFS"}};

    int fails = 0;
    for (size_t k = 0; k < sizeof(cases) / sizeof(cases[0]); k++) {
        const int from = cases[k].pause + cases[k].before;
        const double noise = cases[k].level * pow(10.0, -cases[k].snr_db / 20.0);
        int high[2] = {0, 0}, low[2] = {0, 0};
        for (size_t v = 0; v < sizeof(f0s) / sizeof(f0s[0]); v++) {
            const int harmonics = (int)(1950.0 / f0s[v]);
            double power = 0.0, phase[64] = {0};
            mbe_parms cur, prev, enhanced;
            for (int h = 1; h <= harmonics; h++) {
                power += 0.5 * exp(-2.0 * h * f0s[v] / 1500.0);
            }
            enc_rng = 0x277u + (uint32_t)v;
            c->reset(enc);
            mbe_initMbeParms(&cur, &prev, &enhanced);
            for (int f = 0; f < from + VOICE; f++) {
                const int at = (f < from) ? -1 : (f - from) % (cases[k].syllable + 4); /* frame of the syllable */
                const int voiced = at >= 0 && at < cases[k].syllable;
                float pcm[160];
                char bits[88];
                for (int i = 0; i < 160; i++) {
                    double s = 0.0;
                    for (int h = 1; voiced && h <= harmonics; h++) {
                        phase[h] += 2.0 * M_PI * h * f0s[v] / 8000.0;
                        s += exp(-h * f0s[v] / 1500.0) * sin(phase[h] + (0.7 * h * h));
                    }
                    s *= cases[k].level / sqrt(power);
                    pcm[i] = (float)(s + (((f < cases[k].pause) ? 0.0003 : noise) * enc_gauss()));
                }
                if (c->encode(enc, pcm, bits, &cur, &prev) != 0) {
                    return 1;
                }
                if (voiced && at >= SETTLED) {
                    enc_count_voiced(&cur, 2500.0, 4000.0, &high[0], &high[1]);
                    enc_count_voiced(&cur, 0.0, 1500.0, &low[0], &low[1]);
                }
                mbe_moveMbeParms(&cur, &prev);
            }
        }
        const double above = (double)high[0] / high[1];
        const double below = (double)low[0] / low[1];
        printf("%s: over noise %s, %.1f%% of a low voice's upper harmonics voiced, %.1f%% of its own\n", c->name,
               cases[k].name, 100.0 * above, 100.0 * below);
        fails += above > 0.2 || below < 0.95;
    }
    return fails != 0;
}

/*
 * A voice does not become its own noise by moving (#277). Where its pitch jumps a frame repeats at no pitch, as noise
 * does. A loud vowel that jumps between 110 and 80 Hz every five frames, or swings by 16 Hz about 90 Hz, ten frames a
 * turn, for 40 or, after a second of digital silence, 60 frames, and then holds the lower pitch, also 14 dB weaker and
 * after a second of noise at -60 dBFS, and one that goes from 100 to 85 Hz where louder noise has just stopped: every
 * frame it holds is voiced in every harmonic. So is a quiet one that falls from 110 to 80 Hz a fifth of a second after
 * such noise, before which there was faint noise. One that swings by 10 Hz about 80 Hz after louder noise, from five
 * places in the swing, has a voiced harmonic in every frame from the thirteenth on, though it goes on swinging.
 */
static inline int
enc_test_moving_voice(const struct enc_codec* c, void* enc) {
    enum {
        JUMPS,
        SWINGS,
        SILENCE_SWINGS,
        QUIET_SWINGS,
        FAINT_NOISE_SWINGS,
        NOISE_STEPS,
        NOISE_FALLS,
        NOISE_SWINGS,
        KINDS,
        FAINT = 40, /* frames of noise 40 dB lower at the start of the lead of NOISE_FALLS */
        HELD = 48
    };

    static const struct {
        const char* name;
        int lead, moves; /* frames before the voice, and of it before those counted */
        double noise;    /* rms of the lead */
        double level;
        int places; /* in the swing, to begin from */
    } kinds[KINDS] = {
        {"jumps", 0, 40, 0.0, 0.05, 1},
        {"swings", 0, 40, 0.0, 0.05, 1},
        {"swings after silence", 60, 60, 0.0, 0.05, 1},
        {"swings quietly after silence", 60, 60, 0.0, 0.01, 1},
        {"swings quietly after faint noise", 60, 60, 0.001, 0.01, 1},
        {"steps after loud noise", 40, 20, 0.1, 0.02, 1},
        {"falls quietly after loud noise", FAINT + 30, 13, 0.1, 0.014, 1},
        {"goes on swinging after loud noise", 40, 10, 0.1, 0.03, 5},
    };

    int fails = 0;
    for (int kind = 0; kind < KINDS; kind++) {
        for (int place = 0; place < kinds[kind].places; place++) {
            const int from = kinds[kind].lead + kinds[kind].moves + 2;
            struct enc_fixture fx = {.kind = ENC_VOWEL, .f0 = 80.0, .level = kinds[kind].level};
            mbe_parms cur, prev, enhanced;
            int whole = 0;
            enc_rng = 0x277u;
            c->reset(enc);
            mbe_initMbeParms(&cur, &prev, &enhanced);
            for (int f = 0; f < from + HELD; f++) {
                const int g = f - kinds[kind].lead; /* frames of the vowel */
                const int held = g >= kinds[kind].moves;
                float pcm[160] = {0};
                char bits[88];
                int some = 0, count = 0;
                if (kind == JUMPS) {
                    fx.f0 = (held || (g / 5) % 2 != 0) ? 80.0 : 110.0;
                } else if (kind == NOISE_STEPS) {
                    fx.f0 = held ? 85.0 : 100.0;
                } else if (kind == NOISE_FALLS) {
                    fx.f0 = (g < 11) ? 110.0 : (g < 13) ? 100.0 - (10.0 * (g - 11)) : 80.0;
                } else if (kind == NOISE_SWINGS) {
                    fx.f0 = 80.0 + (10.0 * sin(2.0 * M_PI * (g + 0.5 + (2 * place)) / 10.0));
                } else {
                    fx.f0 = 90.0 + (held ? 0.0 : 16.0 * sin(2.0 * M_PI * (g + 0.5) / 10.0));
                }
                if (g >= 0) {
                    enc_fixture_frame(&fx, g, pcm);
                }
                for (int i = 0; kinds[kind].noise > 0.0 && g < 0 && i < 160; i++) {
                    pcm[i] =
                        (float)(((kind == NOISE_FALLS && f < FAINT) ? 0.01 : 1.0) * kinds[kind].noise * enc_gauss());
                }
                if (c->encode(enc, pcm, bits, &cur, &prev) != 0) {
                    return 1;
                }
                enc_count_voiced(&cur, 0.0, 4000.0, &some, &count);
                whole += f >= from && ((kind == NOISE_SWINGS) ? some > 0 : 100 * some >= ENC_VOICED * count);
                mbe_moveMbeParms(&cur, &prev);
            }
            if (whole != HELD) {
                printf("%s: a voice that %s: %d of %d frames are voiced\n", c->name, kinds[kind].name, whole, HELD);
                fails++;
            }
        }
    }
    if (fails == 0) {
        printf("%s: a voice whose pitch moves is voiced as soon as it holds\n", c->name);
    }
    return fails != 0;
}

/*
 * Mains hum is seldom voiced after another sound (#149, #277). Where a vowel over it ends, its harmonics repeat in the voice
 * band too, over a low floor, and the frames in which the vowel ends are all that tells it from a voice: hum of 75, 7
 * and 3 LSB over a floor of 1 LSB after a vowel at -26 dBFS, and one of 300, 28 and 12 LSB over 5 LSB after a quiet one
 * at -34 dBFS. Where it takes the place of noise of 300 to 2500 Hz, as a receiver's, here with a third harmonic of 7
 * LSB, what is known of that noise says nothing of the band of the hum. For eight phases, 60 frames of a 150 Hz vowel
 * over the hum or 20 of the noise, and 50 of the hum: from the third frame on at most one in six has a voiced harmonic.
 */
static inline int
enc_test_hum_after_sound(const struct enc_codec* c, void* enc) {
    enum { PHASES = 8, SOUND = 60, HUM = 50 };

    static const struct {
        const char* name;
        int sound;    /* frames of it */
        double vowel; /* its RMS, 0 for noise */
        double hum[3], floor_rms;
    } cases[] = {{"a vowel", SOUND, 0.05, {75.0, 7.0, 3.0}, 1.0},
                 {"a quiet vowel", SOUND, 0.02, {300.0, 28.0, 12.0}, 5.0},
                 {"noise without its band", 20, 0.0, {75.0, 7.0, 7.0}, 1.0}};

    int fails = 0;
    for (size_t n = 0; n < sizeof(cases) / sizeof(cases[0]); n++) {
        const int noise = cases[n].vowel <= 0.0;
        const int sound = cases[n].sound;
        const double* a = cases[n].hum;
        int voiced = 0;
        for (int k = 0; k < PHASES; k++) {
            struct enc_fixture fx = {.kind = ENC_VOWEL, .f0 = 150.0, .level = enc_vowel_level(150.0, cases[n].vowel)};
            float band[SOUND * 160];
            mbe_parms cur, prev, enhanced;
            enc_rng = 0x277u + (uint32_t)k;
            enc_band_noise(band, SOUND * 160, 300.0, 2500.0, 0.1);
            c->reset(enc);
            mbe_initMbeParms(&cur, &prev, &enhanced);
            for (int f = 0; f < sound + HUM; f++) {
                float pcm[160] = {0};
                char bits[88];
                int some = 0, count = 0;
                if (f < sound && noise) {
                    memcpy(pcm, band + ((size_t)f * 160), sizeof(pcm));
                } else if (f < sound) {
                    enc_fixture_frame(&fx, f, pcm);
                }
                for (int i = 0; (!noise || f >= sound) && i < 160; i++) {
                    const double p = 2.0 * M_PI * 60.0 * ((160 * f) + i + (20 * k)) / 8000.0;
                    pcm[i] += (float)(((a[0] * sin(p)) + (a[1] * sin((2.0 * p) + 1.0)) + (a[2] * sin((3.0 * p) + 2.0))
                                       + (cases[n].floor_rms * enc_gauss()))
                                      / 32768.0);
                }
                if (c->encode(enc, pcm, bits, &cur, &prev) != 0) {
                    return 1;
                }
                enc_count_voiced(&cur, 0.0, 4000.0, &some, &count);
                voiced += f >= sound + 2 && some > 0;
                mbe_moveMbeParms(&cur, &prev);
            }
        }
        printf("%s: hum after %s: %d of %d frames voiced\n", c->name, cases[n].name, voiced, PHASES * (HUM - 2));
        fails += voiced * 6 > PHASES * (HUM - 2);
    }
    return fails != 0;
}

/*
 * No noise estimate mutes a low voice that is not noise (#277). At the lowest pitches noise itself fits a harmonic band,
 * and so would the voice's own frames, so a limit made from a wrong estimate leaves nothing of it. A steady vowel at 66
 * or 80 Hz, the last one also moving by 3 Hz, has a voiced harmonic in every frame from its third on, for eight draws of
 * the noise and eight places in its period to begin at, and one at 62.5 Hz, the lowest pitch searched, in at least 19 of
 * 20 (3 in 4 at half of the places before #277):
 *
 * - after a burst of 32 frames of noise at -34 dBFS, which is quiet enough to be learned as background, over a floor of
 *   -66 dBFS: the vowel at -48 dBFS lies 14 dB under the burst and 18 over the floor;
 * - after 40 frames of noise at -20 dBFS, as a vowel at -26 dBFS;
 * - held alone for 200 frames at -26 dBFS: one in four of the frames at 62.5 Hz does not repeat, as noise does not.
 */
static inline int
enc_test_low_voice_by_noise(const struct enc_codec* c, void* enc) {
    enum { DRAWS = 8, VOICES = 4 };

    static const struct {
        const char* name;
        int quiet, noisy, voice; /* frames of the floor, of the noise and of the vowel */
        double floor_rms, noise, rms;
    } cases[] = {{"after a burst of quiet noise", 60, 32, 50, 0.0005, 0.02, 0.004},
                 {"after loud noise", 0, 40, 50, 0.0, 0.1, 0.05},
                 {"held alone", 0, 0, 200, 0.0, 0.0, 0.05}};

    static const double f0s[VOICES] = {62.5, 66.0, 80.0, 80.0};
    int fails = 0;
    for (size_t n = 0; n < sizeof(cases) / sizeof(cases[0]); n++) {
        const int from = cases[n].quiet + cases[n].noisy;
        for (int v = 0; v < VOICES; v++) {
            const double level = enc_vowel_level(f0s[v], cases[n].rms);
            int voiced = 0;
            for (int k = 0; k < DRAWS; k++) {
                struct enc_fixture fx = {.kind = ENC_VOWEL, .f0 = f0s[v], .level = level};
                mbe_parms cur, prev, enhanced;
                for (int h = 1; h < 64; h++) {
                    fx.phase[h] = 2.0 * M_PI * h * k / DRAWS;
                }
                enc_rng = 0x277u + (uint32_t)k;
                c->reset(enc);
                mbe_initMbeParms(&cur, &prev, &enhanced);
                for (int f = 0; f < from + cases[n].voice; f++) {
                    const double noise = (f >= cases[n].quiet && f < from) ? cases[n].noise : cases[n].floor_rms;
                    float pcm[160] = {0};
                    char bits[88];
                    int some = 0, count = 0;
                    if (f >= from) {
                        fx.f0 = f0s[v] + ((v == VOICES - 1) ? 3.0 * sin(2.0 * M_PI * (f - from) / 20.0) : 0.0);
                        enc_fixture_frame(&fx, f - from, pcm);
                    }
                    for (int i = 0; noise > 0.0 && i < 160; i++) {
                        pcm[i] += (float)(noise * enc_gauss());
                    }
                    if (c->encode(enc, pcm, bits, &cur, &prev) != 0) {
                        return 1;
                    }
                    enc_count_voiced(&cur, 0.0, 4000.0, &some, &count);
                    voiced += f >= from + 2 && some > 0;
                    mbe_moveMbeParms(&cur, &prev);
                }
            }
            if (voiced * 100 < DRAWS * (cases[n].voice - 2) * ((v == 0) ? 95 : 100)) {
                printf("%s: a %.1f Hz vowel%s %s: %d of %d frames voiced\n", c->name, f0s[v],
                       (v == VOICES - 1) ? ", moving," : "", cases[n].name, voiced, DRAWS * (cases[n].voice - 2));
                fails++;
            }
        }
    }
    if (fails == 0) {
        printf("%s: low vowels near noise and alone are voiced\n", c->name);
    }
    return fails != 0;
}

/*
 * A rough voice is not its own noise (#277). The pitch of a 90 Hz vowel at -20 dBFS swings by 6% up and down from one
 * period to the next, as a hoarse voice's can: every frame repeats as a whole, and one in five does not in the voice
 * band. Over the last of two seconds, for eight phases, at least nine in ten of its harmonics are voiced; a third were
 * with those frames taken for loud noise.
 */
static inline int
enc_test_rough_voice(const struct enc_codec* c, void* enc) {
    enum { PHASES = 8, FRAMES = 100, HARMONICS = 40 };

    const double f0 = 90.0;
    double power = 0.0;
    int voiced = 0, count = 0;
    for (int h = 1; h <= HARMONICS; h++) {
        power += 0.5 * enc_vowel_envelope(h * f0) * enc_vowel_envelope(h * f0);
    }
    for (int k = 0; k < PHASES; k++) {
        mbe_parms cur, prev, enhanced;
        c->reset(enc);
        mbe_initMbeParms(&cur, &prev, &enhanced);
        for (int f = 0; f < FRAMES; f++) {
            float pcm[160];
            char bits[88];
            for (int i = 0; i < 160; i++) {
                const double u = (f0 * ((160 * f) + i) / 8000.0) + ((double)k / PHASES);
                double v = 0.0;
                for (int h = 1; h <= HARMONICS; h++) {
                    v += enc_vowel_envelope(h * f0)
                         * sin((2.0 * M_PI * h * (u + (0.02 * sin(M_PI * u)))) + (0.7 * h * h));
                }
                pcm[i] = (float)(0.1 * v / sqrt(power));
            }
            if (c->encode(enc, pcm, bits, &cur, &prev) != 0) {
                return 1;
            }
            if (f >= FRAMES / 2) {
                enc_count_voiced(&cur, 0.0, 4000.0, &voiced, &count);
            }
            mbe_moveMbeParms(&cur, &prev);
        }
    }
    printf("%s: a rough voice %.1f%% voiced\n", c->name, 100.0 * voiced / count);
    return voiced * 10 < count * 9;
}

/*
 * What a moving voice can lose is bounded (#277; docs/dvsi-parity.md, "December 2026: the encoders' voicing over channel
 * noise", "Costs"). Syllables of 120 ms without a gap between them, the pitch of each gliding from 102.5 down to 77.5 Hz,
 * at -20 dBFS: at each join a frame repeats at no pitch, and from the tenth of them on the limit near loud noise holds the
 * voice. Over 25 syllables and eight phases at least three quarters of the harmonics are voiced, the first two frames of
 * each syllable aside (79, 85 and 82% in D-STAR, AMBE+2 and P25; 95, 100 and 100% without that limit).
 */
static inline int
enc_test_syllables_without_gaps(const struct enc_codec* c, void* enc) {
    enum { PHASES = 8, SYLLABLES = 25, LONG = 6, HARMONICS = 36, RAMP = 32 };

    double power = 0.0;
    int voiced = 0, count = 0;
    for (int h = 1; h <= HARMONICS; h++) {
        power += 0.5 * enc_vowel_envelope(h * 90.0) * enc_vowel_envelope(h * 90.0);
    }
    for (int k = 0; k < PHASES; k++) {
        mbe_parms cur, prev, enhanced;
        double turns = 0.0;
        c->reset(enc);
        mbe_initMbeParms(&cur, &prev, &enhanced);
        for (int f = 0; f < SYLLABLES * LONG; f++) {
            float pcm[160];
            char bits[88];
            for (int i = 0; i < 160; i++) {
                const int at = (160 * (f % LONG)) + i;
                const int end = (160 * LONG) - at;
                const int edge = (at < end) ? at : end;
                double v = 0.0;
                turns = ((at == 0) ? (double)k / PHASES : turns) + ((102.5 - (25.0 * at / (160.0 * LONG))) / 8000.0);
                for (int h = 1; h <= HARMONICS; h++) {
                    v += enc_vowel_envelope(h * 90.0) * sin((2.0 * M_PI * h * turns) + (0.7 * h * h));
                }
                pcm[i] = (float)(((edge < RAMP) ? (double)edge / RAMP : 1.0) * 0.1 * v / sqrt(power));
            }
            if (c->encode(enc, pcm, bits, &cur, &prev) != 0) {
                return 1;
            }
            if (f % LONG >= 2) {
                enc_count_voiced(&cur, 0.0, 4000.0, &voiced, &count);
            }
            mbe_moveMbeParms(&cur, &prev);
        }
    }
    printf("%s: syllables without a gap %.1f%% voiced\n", c->name, 100.0 * voiced / count);
    return voiced * 4 < count * 3;
}

/*
 * The other side of the noise limit: what holds no more than the noise but fits is voiced. White noise is learned for
 * 60 frames and stops where a voice of even harmonics as loud as it begins. The estimate, which lies 3 dB under the
 * noise, stands for another second, so every 500 Hz column of the voice holds twice it: under the margin of 4, where
 * the limit applies. The clean voice fits, and from its third frame on at least 19 in 20 harmonics of every column are
 * voiced; a rule that unvoiced such columns outright would leave none.
 */
static inline int
enc_test_voice_at_noise_level(const struct enc_codec* c, void* enc) {
    const double f0s[] = {130.0, 200.0, 280.0};
    const double noise = 0.02;

    double least = 1.0;
    for (size_t k = 0; k < sizeof(f0s) / sizeof(f0s[0]); k++) {
        const double f0 = f0s[k];
        const double amplitude = noise * sqrt(2.0 * f0 / 4000.0);
        double phase[64] = {0};
        mbe_parms cur, prev, enhanced;
        struct enc_columns columns = {{0}, {0}};
        enc_rng = 0x5eedu + (uint32_t)k;
        c->reset(enc);
        mbe_initMbeParms(&cur, &prev, &enhanced);
        for (int f = 0; f < 90; f++) {
            float pcm[160];
            char bits[88];
            for (int i = 0; i < 160; i++) {
                double v = 0.0;
                for (int h = 1; f >= 60 && h * f0 < 3900.0; h++) {
                    phase[h] += 2.0 * M_PI * h * f0 / 8000.0;
                    v += amplitude * sin(phase[h] + (0.7 * h * h));
                }
                pcm[i] = (float)((f < 60) ? noise * enc_gauss() : v);
            }
            if (c->encode(enc, pcm, bits, &cur, &prev) != 0) {
                return 1;
            }
            if (f >= 62) {
                enc_count_columns(&cur, &columns);
            }
            mbe_moveMbeParms(&cur, &prev);
        }
        least = running_min(least, enc_least_voiced(&columns));
    }
    printf("%s: a clean voice at the level of the noise before it at least %.1f%% voiced\n", c->name, 100.0 * least);
    return least < 0.95;
}

/*
 * The voicing of a voice over noise does not depend on its level up to the largest input the encoders take: at 1, 2^10
 * and 2^20 times the same signal every frame is voiced alike. The noise limit compares energies, whose products would
 * leave the float range at the highest level. (Four louder frames first, 24 dB over the noise: at any level the noise
 * after them then counts as background, which at the highest two it does not by its level alone.)
 */
static inline int
enc_test_loud_voicing(const struct enc_codec* c, void* enc) {
    enum { FRAMES = 2 * ENC_PHRASE_FRAMES, SCALES = 3 };

    static const float scales[SCALES] = {1.0f, 1024.0f, 1048576.0f};
    static unsigned char voicing[SCALES][FRAMES][57];
    int differ[SCALES] = {0, 0, 0}, voiced = 0;
    memset(voicing, 0, sizeof(voicing));
    for (int k = 0; k < SCALES; k++) {
        struct enc_phrases s = {.f0 = 110.0, .top = 1950.0, .snr_db = 20.0};
        mbe_parms cur, prev, enhanced;
        enc_rng = 0x10adu;
        c->reset(enc);
        mbe_initMbeParms(&cur, &prev, &enhanced);
        for (int f = 0; f < FRAMES; f++) {
            float pcm[160];
            char bits[88];
            enc_phrase_frame(&s, f, pcm);
            for (int i = 0; i < 160; i++) {
                pcm[i] *= ((f < 4) ? 16.0f : 1.0f) * scales[k];
            }
            if (c->encode(enc, pcm, bits, &cur, &prev) != 0) {
                printf("%s: frame %d of a voice at %.0f times full scale was not coded\n", c->name, f, scales[k]);
                return 1;
            }
            voicing[k][f][0] = (unsigned char)cur.L;
            for (int l = 1; l <= cur.L && l <= 56; l++) {
                voicing[k][f][l] = cur.Vl[l] != 0;
            }
            voiced += k == 0 && !enc_no_voiced_band(&cur);
            differ[k] += memcmp(voicing[0][f], voicing[k][f], sizeof(voicing[0][f])) != 0;
            mbe_moveMbeParms(&cur, &prev);
        }
    }
    printf("%s: of %d frames, %d voiced, %d and %d are voiced otherwise at 2^10 and 2^20 times the level\n", c->name,
           FRAMES, voiced, differ[1], differ[2]);
    return differ[1] != 0 || differ[2] != 0 || voiced < 70;
}

/* Encode `frames` frames of pcm from a reset; voiced[f] is the percentage of frame f's harmonics that are voiced, 0
 * only where none is, or -1 for a tone frame, told by the bits where the codec has tone frames (P25 sends its tones as
 * voice frames). */
static inline int
enc_voiced_shares(const struct enc_codec* c, void* enc, float (*pcm)[160], int frames, int voiced[]) {
    mbe_parms cur, prev, enhanced;
    c->reset(enc);
    mbe_initMbeParms(&cur, &prev, &enhanced);
    for (int f = 0; f < frames; f++) {
        char bits[88];
        const int kind = c->encode(enc, pcm[f], bits, &cur, &prev);
        if (kind < 0) {
            return 1;
        }
        const int tone = c->tone_id != NULL && c->tone_id(bits) >= 0;
        int some = 0, count = 0;
        enc_count_voiced(&cur, 0.0, 4000.0, &some, &count);
        voiced[f] = tone ? -1 : ((count > 0) ? (100 * some) / count : 0);
        mbe_moveMbeParms(&cur, &prev);
    }
    return 0;
}

/*
 * A frame below 68 Hz starts a voice only after a frame that was periodic at about its pitch. A click repeats at no
 * pitch, but fits the longest period in the one frame it falls in, and was sent with every band voiced: it is not
 * voiced now, in the first frame after a reset (which has no frame before it) nor later. Nor are clicks voiced that
 * follow digital silence, in which the DC filter's decay is all the window holds and passes for periodic at the highest
 * pitch: after a single small sample, and after a 150 Hz vowel. A 66 Hz vowel goes out one frame later, a 100 Hz one in
 * its first periodic frame, the second, as before; both are voiced in all their harmonics from there to their end, and
 * in none after it.
 */
static inline int
enc_test_low_start(const struct enc_codec* c, void* enc) {
    enum { FRAMES = 16, LENGTH = 10 };

    static float pcm[FRAMES][160];
    int voiced[FRAMES];
    int fails = 0;
    for (int at = 0; at <= 4; at += 2) {
        memset(pcm, 0, sizeof(pcm));
        pcm[at][20] = 0.6f;
        if (enc_voiced_shares(c, enc, pcm, FRAMES, voiced) != 0) {
            return 1;
        }
        for (int f = 0; f < FRAMES; f++) {
            if (voiced[f] != 0) {
                printf("%s: a click in frame %d voices %d%% of frame %d\n", c->name, at, voiced[f], f);
                fails++;
            }
        }
        for (int low = 0; low <= 1; low++) {
            struct enc_fixture fx = {.kind = ENC_VOWEL, .f0 = low ? 66.0 : 100.0, .level = 0.05};
            memset(pcm, 0, sizeof(pcm));
            for (int f = at; f < at + LENGTH; f++) {
                enc_fixture_frame(&fx, f, pcm[f]);
            }
            if (enc_voiced_shares(c, enc, pcm, FRAMES, voiced) != 0) {
                return 1;
            }
            for (int f = 0; f < FRAMES; f++) {
                /* the frame after the last holds the vowel's end */
                const int vowel = f > at && f < at + LENGTH;
                if (f != at + LENGTH && (vowel ? voiced[f] < ENC_VOICED : voiced[f] != 0)) {
                    printf("%s: a %.0f Hz vowel from frame %d is %d%% voiced in frame %d\n", c->name, fx.f0, at,
                           voiced[f], f);
                    fails++;
                }
            }
        }
    }
    for (int vowel = 0; vowel <= 1; vowel++) {
        enum { CLICK = 8 }; /* and one 169 samples later, in the next frame */

        struct enc_fixture fx = {.kind = ENC_VOWEL, .f0 = 150.0, .level = 0.05};
        memset(pcm, 0, sizeof(pcm));
        for (int f = 0; vowel && f < 4; f++) {
            enc_fixture_frame(&fx, f, pcm[f]);
        }
        pcm[4][80] = vowel ? 0.0f : 0.0005f;
        pcm[CLICK][20] = 0.6f;
        pcm[CLICK + 1][29] = 0.6f;
        if (enc_voiced_shares(c, enc, pcm, FRAMES, voiced) != 0) {
            return 1;
        }
        for (int f = CLICK - 2; f < FRAMES; f++) {
            if (voiced[f] != 0) {
                printf("%s: clicks after %s and digital silence voice %d%% of frame %d\n", c->name,
                       vowel ? "a vowel" : "a small sample", voiced[f], f);
                fails++;
            }
        }
    }
    if (fails == 0) {
        printf("%s: clicks are not voiced, a 66 Hz vowel from its second frame on\n", c->name);
    }
    return fails != 0;
}

/*
 * What makes a 100 Hz vowel of enc_fixture_frame() at a level of 0.05 half periodic: a 650 Hz tone, between two of its
 * harmonics. Steady, it leaves E(P) at 0.50 in every frame: too much to start voicing, and to follow another such
 * frame. Swelling and fading over two frames, it leaves 0.49 in the frames whose centre is an odd number of frames
 * after sample `from` and 0.16 in those between: each weak frame follows a strong one.
 */
static inline double
enc_half_periodic_tone(int n, int from, int swelling) {
    const double level = swelling ? 0.0425 * (1.0 - cos(2.0 * M_PI * (n - from) / 320.0)) : 0.0629;
    return level * sin(2.0 * M_PI * 650.0 * n / 8000.0);
}

/*
 * A frame refused after its analysis (a prediction history from which the model would overflow) leaves the voicing of
 * the frames after it as if it had never been offered: noise offered so before each frame of a 66 Hz vowel, whose start
 * needs a periodic frame before it, and before each frame of a voice that is half periodic in every other one: those go
 * on only directly after a frame that was voiced and strongly periodic.
 */
static inline int
enc_test_voicing_rollback(const struct enc_codec* c, void* enc) {
    enum { FRAMES = 16, FROM = 4 };

    static float pcm[FRAMES][160];
    static char bits[2][FRAMES][88];
    for (int going_on = 0; going_on <= 1; going_on++) {
        struct enc_fixture fx = {.kind = ENC_VOWEL, .f0 = going_on ? 100.0 : 66.0, .level = 0.05};
        memset(pcm, 0, sizeof(pcm));
        for (int f = going_on ? 0 : FROM; f < FRAMES; f++) {
            enc_fixture_frame(&fx, f, pcm[f]);
            for (int i = 0; going_on && f >= FROM && i < 160; i++) {
                pcm[f][i] += (float)enc_half_periodic_tone((f * 160) + i, FROM * 160, 1);
            }
        }
        for (int at = FROM; at < FRAMES; at++) {
            for (int pass = 0; pass < 2; pass++) {
                mbe_parms cur, prev, enhanced;
                enc_rng = 0x66u;
                c->reset(enc);
                mbe_initMbeParms(&cur, &prev, &enhanced);
                for (int f = 0; f < FRAMES; f++) {
                    if (pass == 1 && f == at) {
                        mbe_parms bad = prev;
                        float noise[160];
                        char unused[88];
                        for (int i = 0; i < 160; i++) {
                            noise[i] = (float)(0.1 * enc_gauss());
                        }
                        for (int l = 0; l <= 56; l++) {
                            bad.log2Ml[l] = (2 * l <= bad.L) ? 1000.0f : -1000.0f;
                        }
                        if (c->encode(enc, noise, unused, &cur, &bad) != MBE_STATUS_INVALID_ARGUMENT) {
                            printf("%s: the frame offered at %d was not refused\n", c->name, at);
                            return 1;
                        }
                    }
                    if (c->encode(enc, pcm[f], bits[pass][f], &cur, &prev) != 0) {
                        return 1;
                    }
                    if (f > FROM && enc_no_voiced_band(&cur)) {
                        printf("%s: frame %d of a voice from %d is not voiced (pass %d)\n", c->name, f, FROM, pass);
                        return 1;
                    }
                    mbe_moveMbeParms(&cur, &prev);
                }
            }
            for (int f = 0; f < FRAMES; f++) {
                if (memcmp(bits[0][f], bits[1][f], (size_t)c->bits) != 0) {
                    printf("%s: frame %d changed after a frame refused at %d\n", c->name, f, at);
                    return 1;
                }
            }
        }
    }
    printf("%s: refused frames leave a low vowel's start and a half periodic voice as they are\n", c->name);
    return 0;
}

/*
 * Nor does a refused frame leave a trace in what is known of loud noise. White noise at -20 dBFS for 12 frames, two more
 * than it takes to count, then a 110 Hz vowel 10 dB over that noise for 20: with a frame of noise refused before any one
 * frame of it, every frame is sent as without that.
 */
static inline int
enc_test_noise_rollback(const struct enc_codec* c, void* enc) {
    enum { NOISE = 12, FRAMES = NOISE + 20 };

    static float pcm[FRAMES][160];
    static char bits[2][FRAMES][88];
    float refused[160];
    struct enc_fixture fx = {.kind = ENC_VOWEL, .f0 = 110.0, .level = enc_vowel_level(110.0, 0.316)};
    enc_rng = 0x277u;
    memset(pcm, 0, sizeof(pcm));
    for (int f = 0; f < FRAMES; f++) {
        if (f >= NOISE) {
            enc_fixture_frame(&fx, f - NOISE, pcm[f]);
        }
        for (int i = 0; i < 160; i++) {
            pcm[f][i] += (float)(0.1 * enc_gauss());
        }
    }
    for (int i = 0; i < 160; i++) {
        refused[i] = (float)(0.1 * enc_gauss());
    }
    for (int at = -1; at < FRAMES; at++) { /* -1: none refused */
        const int pass = at >= 0;
        mbe_parms cur, prev, enhanced;
        c->reset(enc);
        mbe_initMbeParms(&cur, &prev, &enhanced);
        for (int f = 0; f < FRAMES; f++) {
            if (f == at) {
                mbe_parms bad = prev;
                char unused[88];
                for (int l = 0; l <= 56; l++) {
                    bad.log2Ml[l] = (2 * l <= bad.L) ? 1000.0f : -1000.0f;
                }
                if (c->encode(enc, refused, unused, &cur, &bad) != MBE_STATUS_INVALID_ARGUMENT) {
                    printf("%s: the noise offered at %d was not refused\n", c->name, at);
                    return 1;
                }
            }
            if (c->encode(enc, pcm[f], bits[pass][f], &cur, &prev) != 0) {
                return 1;
            }
            if (pass && memcmp(bits[0][f], bits[1][f], (size_t)c->bits) != 0) {
                printf("%s: frame %d changed after noise refused at %d\n", c->name, f, at);
                return 1;
            }
            mbe_moveMbeParms(&cur, &prev);
        }
    }
    printf("%s: refused frames leave what is known of loud noise as it is\n", c->name);
    return 0;
}

/*
 * A voice goes over a half periodic frame (enc_half_periodic_tone()) only directly after a voiced and strongly periodic
 * one. After a vowel the steady mixture is voiced in its first frame and in none after it; where every other frame is
 * strong it is voiced throughout. The steady one does not start a voice: from a reset, after a pause of two frames, or
 * after a tone, which ends the voice before it. In the last two, E is low in the frame before the first weak one (0.21,
 * a silence that ends inside its window, and 0.00, the tone), which was sent without a voiced band or as a tone.
 */
static inline int
enc_test_going_on(const struct enc_codec* c, void* enc) {
    enum { LEAD = 3840, FRAMES = 44, MOST = 75 };

    const struct {
        int vowel_to;  /* the vowel ends here (samples) */
        int tone_from; /* a 1 kHz tone runs from here */
        int tone_to;
        int mixture_from;
        int swelling;
        int voiced_from, voiced_to; /* frames that have most harmonics voiced */
        int none_from;              /* and from here on none has any */
        const char* name;
    } cases[] = {{LEAD, 0, 0, LEAD, 0, 2, 25, 26, "a vowel"},
                 {LEAD, 0, 0, LEAD, 1, 2, FRAMES - 1, FRAMES, "a vowel, every other frame"},
                 {0, 0, 0, 0, 0, 1, 0, 0, "a reset"},
                 {3500, 0, 0, 3820, 0, 2, 20, 23, "a vowel and a pause"},
                 {1510, 1510, 3980, 3980, 0, 2, 8, 25, "a vowel and a tone"},
                 {0, 1600, 3980, 3980, 0, 1, 0, 25, "a tone"}};

    static float pcm[FRAMES][160];
    int voiced[FRAMES];
    int fails = 0;
    for (size_t k = 0; k < sizeof(cases) / sizeof(cases[0]); k++) {
        struct enc_fixture fx = {.kind = ENC_VOWEL, .f0 = 100.0, .level = 0.05};
        for (int f = 0; f < FRAMES; f++) {
            enc_fixture_frame(&fx, f, pcm[f]);
            for (int i = 0; i < 160; i++) {
                const int n = (f * 160) + i;
                const int mixture = n >= cases[k].mixture_from;
                double v = (mixture || n < cases[k].vowel_to) ? (double)pcm[f][i] : 0.0;
                v += mixture ? enc_half_periodic_tone(n, cases[k].mixture_from, cases[k].swelling) : 0.0;
                v += (n >= cases[k].tone_from && n < cases[k].tone_to) ? 0.05 * sin(2.0 * M_PI * n / 8.0) : 0.0;
                pcm[f][i] = (float)v;
            }
        }
        if (enc_voiced_shares(c, enc, pcm, FRAMES, voiced) != 0) {
            return 1;
        }
        int missing = 0, extra = 0, tones = 0;
        for (int f = 0; f < FRAMES; f++) {
            tones += voiced[f] < 0;
            missing += f >= cases[k].voiced_from && f <= cases[k].voiced_to && voiced[f] < MOST;
            extra += f >= cases[k].none_from && voiced[f] != 0;
        }
        const int tone = cases[k].tone_to > 0;
        if (missing != 0 || extra != 0 || (c->tone_id != NULL && tone != (tones >= 10))) {
            printf("%s: half periodic after %s: %d frames not voiced that go on, %d voiced after the end, %d tones\n",
                   c->name, cases[k].name, missing, extra, tones);
            fails++;
        }
    }
    if (fails == 0) {
        printf("%s: a voice goes over one half periodic frame after a strong one, and none starts one\n", c->name);
    }
    return fails != 0;
}

/* The encoders' voicing over noise (#277): the noise limit, the start and the going on. */
static inline int
enc_test_noise_voicing(const struct enc_codec* c, void* enc) {
    int fails = 0;
    fails += enc_test_voice_over_noise(c, enc);
    fails += enc_test_noise_learned(c, enc);
    fails += enc_test_moving_voice(c, enc);
    fails += enc_test_hum_after_sound(c, enc);
    fails += enc_test_low_voice_by_noise(c, enc);
    fails += enc_test_rough_voice(c, enc);
    fails += enc_test_syllables_without_gaps(c, enc);
    fails += enc_test_voice_at_noise_level(c, enc);
    fails += enc_test_loud_voicing(c, enc);
    fails += enc_test_low_start(c, enc);
    fails += enc_test_voicing_rollback(c, enc);
    fails += enc_test_noise_rollback(c, enc);
    fails += enc_test_going_on(c, enc);
    return fails;
}

static inline int
enc_run_common(const struct enc_codec* c, void* enc) {
    int fails = 0;
    fails += enc_test_state_parity(c, enc);
    fails += enc_test_stale_mark(c, enc);
    fails += enc_test_invalid_samples(c, enc);
    fails += enc_test_prediction_boundaries(c, enc);
    fails += enc_test_short_float(c, enc);
    fails += enc_test_contexts(c, enc);
    fails += enc_test_noise_unvoiced(c, enc);
    fails += enc_test_hum_unvoiced(c, enc);
    fails += enc_test_vowels(c, enc);
    fails += enc_test_pitch_cases(c, enc);
    fails += enc_test_level(c, enc);
    fails += enc_test_quiet_tone_level(c, enc);
    fails += enc_test_bad_history(c, enc);
    fails += enc_test_extreme_history(c, enc);
    fails += enc_test_reachable_history(c, enc);
    fails += enc_test_quiet_input(c, enc);
    fails += enc_test_flush(c, enc);
    return fails + enc_test_noise_voicing(c, enc);
}

#endif /* MBELIB_TESTS_ENCODER_TEST_SUPPORT_H */
