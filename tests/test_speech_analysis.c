// SPDX-License-Identifier: GPL-2.0-or-later
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 */

/**
 * @file
 * @brief Numerics of the MBE speech analysis used by the encoders.
 */

#include <assert.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include "mbe_speech_analysis.h"
#include "mbe_unvoiced_fft.h"
#include "mbelib-neo/mbelib.h"
#include "running_extrema.h"

static struct mbe_analysis_tables tables;
static uint32_t rng = 0x5EEDu;

/* 24 random bits. */
static uint32_t
next_random(void) {
    rng = (rng * 1664525u) + 1013904223u;
    return rng >> 8;
}

static double
gauss(void) {
    double sum = 0.0;
    for (int i = 0; i < 12; i++) {
        sum += (double)next_random() / 16777216.0;
    }
    return sum - 6.0;
}

static double
bessel_i0(double x) {
    double sum = 1.0;
    double term = 1.0;
    for (int k = 1; k < 60; k++) {
        term *= (x / (2.0 * k)) * (x / (2.0 * k));
        sum += term;
    }
    return sum;
}

static int
near(double a, double b, double tolerance) {
    return fabs(a - b) <= tolerance;
}

/* The windows are the Kaiser windows the standard's Annex B and C tabulate. */
static void
test_windows(void) {
    double sum_sq = 0.0;
    for (int n = 0; n <= 2 * MBE_ANALYSIS_PITCH_HALF; n++) {
        sum_sq += (double)tables.w_i[n] * tables.w_i[n];
    }
    assert(near(sum_sq, 1.0, 1e-5)); /* eq (6) */
    double peak = tables.w_i[MBE_ANALYSIS_PITCH_HALF];
    assert(near(tables.w_i[0] / peak, 1.0 / bessel_i0(5.25), 1e-6));
    assert(near(tables.w_r[MBE_ANALYSIS_WR_HALF], 1.0, 1e-7));
    assert(near(tables.w_r[0], 1.0 / bessel_i0(6.0), 1e-7));
    assert(near(tables.w_r[(size_t)2 * MBE_ANALYSIS_WR_HALF], tables.w_r[0], 1e-9));

    double lpf_sum = 0.0;
    for (int n = 0; n <= 2 * MBE_ANALYSIS_LPF_HALF; n++) {
        lpf_sum += tables.lpf[n];
        assert(near(tables.lpf[n], tables.lpf[(2 * MBE_ANALYSIS_LPF_HALF) - n], 1e-9));
    }
    assert(near(lpf_sum, 1.0, 1e-6));
}

/* W_R(nu) matches the signed-index DTFT of w_R. */
static void
test_window_transform(void) {
    const double offsets[] = {0.0, 0.5, 1.37, 2.0, 3.2, -4.75, 6.5};
    const int centre = MBE_ANALYSIS_WTAB_BINS * MBE_ANALYSIS_WTAB_STEPS;
    for (size_t i = 0; i < sizeof(offsets) / sizeof(offsets[0]); i++) {
        int index = centre + (int)lround(offsets[i] * MBE_ANALYSIS_WTAB_STEPS);
        double nu = (double)(index - centre) / MBE_ANALYSIS_WTAB_STEPS; /* the table's grid point */
        double direct = 0.0;
        for (int n = -MBE_ANALYSIS_WR_HALF; n <= MBE_ANALYSIS_WR_HALF; n++) {
            direct += tables.w_r[n + MBE_ANALYSIS_WR_HALF] * cos(2.0 * M_PI * nu * n / 256.0);
        }
        assert(near(tables.w_r_dtft[index], direct, 1e-4 * tables.w_r_sum));
    }
    assert(near(tables.w_r_dtft[centre], tables.w_r_sum, 1e-3));
}

struct harmonic_signal {
    double f0;  /* Hz */
    double amp; /* 16-bit scale */
    int count;
    double phase[64];
};

static void
synthesize(struct harmonic_signal* s, float out[MBE_ANALYSIS_FRAME]) {
    for (int i = 0; i < MBE_ANALYSIS_FRAME; i++) {
        double v = 0.0;
        for (int h = 1; h <= s->count; h++) {
            s->phase[h] += 2.0 * M_PI * h * s->f0 / 8000.0;
            v += (s->amp / h) * sin(s->phase[h]);
        }
        out[i] = (float)v;
    }
}

/* Off-grid harmonics with arbitrary phases: pitch within a quarter sample,
 * magnitudes A/2 within 1 dB for resolved harmonics, small fit errors. */
static void
test_harmonic_fit(mbe_fft_plan* fft, mbe_acf_plan* acf) {
    const double f0s[] = {137.3, 181.9, 233.7};
    for (size_t c = 0; c < sizeof(f0s) / sizeof(f0s[0]); c++) {
        struct mbe_analysis_state state;
        struct mbe_analysis_result r;
        struct harmonic_signal s = {.f0 = f0s[c], .amp = 4000.0, .count = (int)(3500.0 / f0s[c])};
        for (int h = 1; h <= s.count; h++) {
            s.phase[h] = 0.7 * h * h;
        }
        mbe_analysis_reset(&state);
        for (int f = 0; f < 8; f++) {
            float in[MBE_ANALYSIS_FRAME];
            synthesize(&s, in);
            mbe_analysis_push(&state, in);
            assert(mbe_analysis_frame(&tables, &state, fft, acf, &r) == 0);
        }
        double period = 8000.0 / s.f0;
        assert(near(1.0 / r.f0, period, 0.3));
        for (int h = 1; h <= s.count && h <= 8; h++) {
            double db = 20.0 * log10(r.magnitude[h] / ((s.amp / h) / 2.0));
            assert(fabs(db) < 1.0);
            assert(r.fit_error[h] < 0.05f);
        }
        assert(r.pitch_error < 0.25f);
    }
}

/* White noise: E(P) near 1 on average, fit errors large, and no
 * alternating-width ripple across harmonics on average. */
static void
test_noise(mbe_fft_plan* fft, mbe_acf_plan* acf) {
    struct mbe_analysis_state state;
    double error_sum = 0.0;
    double fit_sum = 0.0;
    double ripple[MBE_ANALYSIS_HARMONICS + 1] = {0};
    int fit_count = 0;
    int frames = 0;
    mbe_analysis_reset(&state);
    for (int f = 0; f < 900; f++) {
        float in[MBE_ANALYSIS_FRAME];
        struct mbe_analysis_result r;
        for (int i = 0; i < MBE_ANALYSIS_FRAME; i++) {
            in[i] = (float)(2000.0 * gauss());
        }
        mbe_analysis_push(&state, in);
        assert(mbe_analysis_frame(&tables, &state, fft, acf, &r) == 0);
        if (f < 4) {
            continue;
        }
        frames++;
        error_sum += r.pitch_error;
        const double f0_bins = r.f0 * 256.0;
        for (int l = 2; l < r.harmonics; l++) {
            fit_sum += r.fit_error[l];
            fit_count++;
            /* M_l^2 = sigma^2 f0_bins / 256 for flat noise (DC-filter gain ~1) */
            ripple[l] += (r.magnitude[l] * r.magnitude[l]) / (2000.0 * 2000.0 * f0_bins / 256.0);
        }
    }
    assert(error_sum / frames > 0.6);
    assert(fit_sum / fit_count > 0.2); /* periodic signals stay below 0.05 */
    double lo = 1e9;
    double hi = 0.0;
    for (int l = 4; l <= 12; l++) {
        double v = ripple[l] / frames;
        lo = (v < lo) ? v : lo;
        hi = (v > hi) ? v : hi;
    }
    assert(10.0 * log10(hi / lo) < 1.0);
}

/* Feed one frame and analyse it. */
static void
analyse(mbe_fft_plan* fft, mbe_acf_plan* acf, struct mbe_analysis_state* state, const float in[MBE_ANALYSIS_FRAME],
        struct mbe_analysis_result* r) {
    mbe_analysis_push(state, in);
    assert(mbe_analysis_frame(&tables, state, fft, acf, r) == 0);
}

/* Voiced bands of the frame, and its band count in *bands_out. */
static int
voiced_bands(const struct mbe_analysis_result* r, int* bands_out) {
    unsigned char prev[MBE_ANALYSIS_BANDS] = {0};
    unsigned char bands[MBE_ANALYSIS_BANDS];
    const int L = (int)(0.9254 * 0.5 / r->f0);
    const int K = mbe_analysis_band_voicing(r, L, prev, bands);
    int voiced = 0;
    for (int k = 0; k < K; k++) {
        voiced += bands[k];
    }
    *bands_out = K;
    return voiced;
}

/* Finite, judged by the bit pattern read from memory, which fast-math keeps. */
static int
finite_float(const float* x) {
    uint32_t bits;
    memcpy(&bits, x, sizeof(bits));
    return (bits & 0x7FFFFFFFu) <= 0x7F000000u;
}

/* The bands voiced after the bands `prev`, and their count K in *bands_out. */
static int
bands_voiced_after(const struct mbe_analysis_result* r, const unsigned char prev[MBE_ANALYSIS_BANDS],
                   unsigned char bands[MBE_ANALYSIS_BANDS], int* bands_out) {
    const int K = mbe_analysis_band_voicing(r, (int)(0.9254 * 0.5 / r->f0), prev, bands);
    int voiced = 0;
    for (int k = 0; k < K; k++) {
        voiced += bands[k];
    }
    *bands_out = K;
    return voiced;
}

/* The same in a stream: after the decisions of the frame before, which `prev` holds, and stored for the next, as an
 * encoder does. */
static int
bands_voiced_in_stream(struct mbe_analysis_state* state, const struct mbe_analysis_result* r,
                       unsigned char prev[MBE_ANALYSIS_BANDS], int* bands_out) {
    unsigned char bands[MBE_ANALYSIS_BANDS] = {0};
    const int voiced = bands_voiced_after(r, prev, bands, bands_out);
    memcpy(prev, bands, sizeof(bands));
    mbe_analysis_commit_voiced(state, bands, MBE_ANALYSIS_BANDS);
    return voiced;
}

/* The lasting noise, summed over the bins. */
static double
lasting_total(const struct mbe_analysis_state* state) {
    double total = 0.0;
    for (int m = 0; m < MBE_ANALYSIS_BINS; m++) {
        total += state->noise_quiet.lasting[m];
    }
    return total;
}

/* The recent noise, summed over the bins. */
static double
recent_total(const struct mbe_analysis_state* state) {
    const float* recent = mbe_analysis_recent_noise(state);
    double total = 0.0;
    for (int m = 0; m < MBE_ANALYSIS_BINS; m++) {
        total += recent[m];
    }
    return total;
}

/* The frames of one kind of noise that are remembered: finished sub-windows of 6,
 * and the open one. */
static int
noise_frames_in(const struct mbe_analysis_noise* n) {
    return (6 * n->windows) + n->count;
}

/* Mains hum at the level of #149's quiet stretches (about 75 LSB, with weak
 * 2nd and 3rd harmonics) over its noise floor (13 LSB RMS), and over a nearly
 * silent one, also at 16 times the level, -32 dBFS, just quiet enough to be lasting
 * noise: after a second at most one band in twenty is voiced (all of them used to
 * be), from the start of a stream and after a loud voice, and one in a hundred of
 * all twelve cases. It is seldom voiced before that either: in at most 9 of the
 * first 50 frames of a case and 16 of all twelve. Each is the mean of four draws of
 * the noise. (400 times four draws: up to 3.0% and 0.7%, 6.5 and 12.2 frames.) */
static void
test_hum_unvoiced(mbe_fft_plan* fft, mbe_acf_plan* acf) {
    enum { DRAWS = 4, KINDS = 3, CASES = 4 * KINDS };

    const double mains[KINDS] = {60.0, 50.0, 60.0};
    const double floor_rms[KINDS] = {13.0, 13.0, 1.0};
    int all_early = 0;
    int all_voiced = 0;
    int all_bands = 0;
    for (int c = 0; c < CASES; c++) {
        const int voice = ((c / KINDS) % 2) ? 40 : 0; /* frames of a voice over the hum first */
        const double level = (c >= 2 * KINDS) ? 16.0 : 1.0;
        int early = 0;
        int voiced = 0;
        int bands = 0;
        for (int draw = 0; draw < DRAWS; draw++) {
            struct harmonic_signal s = {.f0 = 150.0, .amp = 4000.0, .count = 25};
            struct mbe_analysis_state state;
            unsigned char prev[MBE_ANALYSIS_BANDS] = {0};
            double phase = 0.0;
            mbe_analysis_reset(&state);
            for (int f = 0; f < voice + 150; f++) {
                float in[MBE_ANALYSIS_FRAME] = {0};
                struct mbe_analysis_result r;
                int count;
                if (f < voice) {
                    synthesize(&s, in);
                }
                for (int i = 0; i < MBE_ANALYSIS_FRAME; i++) {
                    phase += 2.0 * M_PI * mains[c % KINDS] / 8000.0;
                    const double hum =
                        (75.0 * sin(phase)) + (7.0 * sin((2.0 * phase) + 1.0)) + (7.0 * sin((3.0 * phase) + 2.0));
                    in[i] += (float)(level * (hum + (floor_rms[c % KINDS] * gauss())));
                }
                analyse(fft, acf, &state, in, &r);
                const int some = bands_voiced_in_stream(&state, &r, prev, &count);
                early += f > voice && f < voice + 50 && some > 0; /* the first frame holds the voice's end */
                voiced += (f >= voice + 50) ? some : 0;
                bands += (f >= voice + 50) ? count : 0;
            }
        }
        assert(early <= 9 * DRAWS);
        assert(voiced * 20 <= bands);
        all_early += early;
        all_voiced += voiced;
        all_bands += bands;
    }
    assert(all_early <= 16 * DRAWS);
    assert(all_voiced * 100 <= all_bands);
}

/* Steady voices at the bottom of the pitch range, the lowest the codecs send
 * (62.5 Hz) included, repeat in the voice band, so they never reach the noise
 * estimate: they keep their pitch, pass the periodicity gate and stay voiced. */
static void
test_low_voices(mbe_fft_plan* fft, mbe_acf_plan* acf) {
    const double f0s[] = {62.5, 66.0, 75.0};
    for (size_t c = 0; c < sizeof(f0s) / sizeof(f0s[0]); c++) {
        struct mbe_analysis_state state;
        struct mbe_analysis_result r;
        struct harmonic_signal s = {.f0 = f0s[c], .amp = 4000.0, .count = (int)(3500.0 / f0s[c])};
        for (int h = 1; h <= s.count; h++) {
            s.phase[h] = 0.7 * h * h;
        }
        mbe_analysis_reset(&state);
        for (int f = 0; f < 100; f++) {
            float in[MBE_ANALYSIS_FRAME];
            synthesize(&s, in);
            analyse(fft, acf, &state, in, &r);
        }
        assert(near(1.0 / r.f0, 8000.0 / s.f0, 0.5));
        assert(r.pitch_error < 0.25f);
        assert(lasting_total(&state) == 0.0 && recent_total(&state) == 0.0);
        for (int l = 1; l <= r.harmonics; l++) {
            assert(r.lasting_noise[l] == 0.0f && r.recent_noise[l] == 0.0f);
        }
    }
}

/* White noise at the given RMS for `frames` frames. */
static void
feed_noise(mbe_fft_plan* fft, mbe_acf_plan* acf, struct mbe_analysis_state* state, double rms, int frames,
           struct mbe_analysis_result* r) {
    for (int f = 0; f < frames; f++) {
        float in[MBE_ANALYSIS_FRAME];
        for (int i = 0; i < MBE_ANALYSIS_FRAME; i++) {
            in[i] = (float)(rms * gauss());
        }
        analyse(fft, acf, state, in, r);
    }
}

/* A loud sustained low voice whose harmonics are weak beside its fundamental
 * (1/h^2), in noise 10 dB down, is periodic in the voice band only faintly,
 * as hum is, but repeats as a whole. Above -30 dBFS and within 15 dB of the
 * loudest sound so far, on its own or after a vowel 13 dB louder, it is never
 * taken for noise, and stays voiced. */
static void
test_loud_low_voice(mbe_fft_plan* fft, mbe_acf_plan* acf) {
    for (int history = 0; history <= 1; history++) {
        struct mbe_analysis_state state;
        struct mbe_analysis_result r;
        double phase[64] = {0};
        int voiced = 0;
        int frames = 0;
        mbe_analysis_reset(&state);
        if (history) {
            struct harmonic_signal loud = {.f0 = 150.0, .amp = 16000.0, .count = 23};
            for (int f = 0; f < 100; f++) {
                float in[MBE_ANALYSIS_FRAME];
                synthesize(&loud, in);
                analyse(fft, acf, &state, in, &r);
            }
        }
        for (int f = 0; f < 200; f++) {
            float in[MBE_ANALYSIS_FRAME];
            for (int i = 0; i < MBE_ANALYSIS_FRAME; i++) {
                double v = 0.0;
                for (int h = 1; h <= 53; h++) {
                    phase[h] += 2.0 * M_PI * h * 66.0 / 8000.0;
                    v += (4000.0 / (h * h)) * sin(phase[h] + (0.7 * h * h));
                }
                in[i] = (float)(v + (900.0 * gauss()));
            }
            analyse(fft, acf, &state, in, &r);
            assert(r.pitch_error > 0.4f || noise_frames_in(&state.noise_loud) == 0);
            if (f >= 50) {
                int bands;
                voiced += voiced_bands(&r, &bands) > 0;
                frames++;
            }
        }
        assert(lasting_total(&state) == 0.0 && recent_total(&state) == 0.0);
        assert(voiced * 20 >= frames * 19);
    }
}

/* Where one voiced sound changes to another, a frame or two repeat at no pitch, as
 * noise does. In a loud voice they are no lasting noise, and too few to be recent
 * noise: a voice that goes from 100 Hz to 145 or 87 Hz, from 110 to 80 or from 120
 * to 75, at 16 places in a frame, at -19 dBFS, has every band voiced from the
 * second frame after it on. */
static void
test_change_of_voice(mbe_fft_plan* fft, mbe_acf_plan* acf) {
    enum { CHANGE = 20, PAIRS = 4, PLACES = 16 };

    const double pitches[PAIRS][2] = {{100.0, 145.0}, {100.0, 87.0}, {110.0, 80.0}, {120.0, 75.0}};
    int weak = 0;
    for (int c = 0; c < PAIRS * PLACES; c++) {
        const double* hz = pitches[c % PAIRS];
        const int at = (CHANGE * MBE_ANALYSIS_FRAME) + (10 * (c / PAIRS));
        struct mbe_analysis_state state;
        struct mbe_analysis_result r;
        double phase = 0.0;
        mbe_analysis_reset(&state);
        for (int f = 0; f < CHANGE + 20; f++) {
            float in[MBE_ANALYSIS_FRAME];
            for (int i = 0; i < MBE_ANALYSIS_FRAME; i++) {
                const double f0 = hz[(f * MBE_ANALYSIS_FRAME) + i >= at];
                double v = 0.0;
                phase += 2.0 * M_PI * f0 / 8000.0;
                for (int h = 1; h * f0 < 3920.0; h++) {
                    v += (4000.0 / h) * sin((h * phase) + (0.7 * h * h));
                }
                in[i] = (float)v;
            }
            analyse(fft, acf, &state, in, &r);
            weak += f >= CHANGE && r.pitch_error > 0.4f;
            assert(lasting_total(&state) == 0.0 && recent_total(&state) == 0.0);
            if (f >= CHANGE + 2) {
                int bands;
                const int voiced = voiced_bands(&r, &bands);
                assert(voiced == bands);
            }
        }
    }
    assert(weak >= 10);
}

/* What repeats in the voice band is never noise, whatever it does as a whole: a
 * 100 Hz voice with a 50 Hz tone under it, which repeats at no pitch the search
 * reaches and leaves E at 0.47. */
static void
test_voice_over_rumble(mbe_fft_plan* fft, mbe_acf_plan* acf) {
    struct mbe_analysis_state state;
    struct harmonic_signal s = {.f0 = 100.0, .amp = 4000.0, .count = 35};
    double phase = 0.0;
    int whole = 0;
    mbe_analysis_reset(&state);
    for (int f = 0; f < 40; f++) {
        float in[MBE_ANALYSIS_FRAME];
        struct mbe_analysis_result r;
        synthesize(&s, in);
        for (int i = 0; i < MBE_ANALYSIS_FRAME; i++) {
            phase += 2.0 * M_PI * 50.0 / 8000.0;
            in[i] += (float)(3000.0 * sin(phase));
        }
        analyse(fft, acf, &state, in, &r);
        whole += r.pitch_error > 0.4f;
        assert(lasting_total(&state) == 0.0 && recent_total(&state) == 0.0);
    }
    assert(whole >= 30);
}

/* Loud sound is noise only if it does not repeat as a whole either. Two voices at once, at 90 and 141.3 Hz, the second
 * 0.6 times as strong, have an E(P) about 0.4. The same 36 dB lower, where a frame that does not repeat in the voice band
 * is noise whatever E(P) it has, tells which frames do not: of those a loud one is remembered if E(P) is over 0.4 and only
 * then, in every frame. At least 50 lie within 0.05 of it on either side. */
static void
test_loud_noise_repeats_nowhere(mbe_fft_plan* fft, mbe_acf_plan* acf) {
    struct harmonic_signal first = {.f0 = 90.0, .amp = 4000.0, .count = 25};
    struct harmonic_signal second = {.f0 = 141.3, .amp = 2400.0, .count = 18};
    struct mbe_analysis_state loud, quiet;
    int under = 0;
    int over = 0;
    mbe_analysis_reset(&loud);
    mbe_analysis_reset(&quiet);
    for (int f = 0; f < 300; f++) {
        float in[MBE_ANALYSIS_FRAME], more[MBE_ANALYSIS_FRAME], low[MBE_ANALYSIS_FRAME];
        struct mbe_analysis_result r, low_r;
        synthesize(&first, in);
        synthesize(&second, more);
        for (int i = 0; i < MBE_ANALYSIS_FRAME; i++) {
            in[i] += more[i];
            low[i] = in[i] / 64.0f;
        }
        analyse(fft, acf, &loud, in, &r);
        analyse(fft, acf, &quiet, low, &low_r);
        const int aperiodic = quiet.noise_quiet.idle == 0 && noise_frames_in(&quiet.noise_quiet) > 0;
        const int taken = loud.noise_loud.idle == 0 && noise_frames_in(&loud.noise_loud) > 0;
        if (f >= 3) { /* once the voices fill the analysis window */
            assert(taken == (aperiodic && r.pitch_error > 0.4f));
            assert(noise_frames_in(&loud.noise_quiet) == 0);
            under += aperiodic && r.pitch_error > 0.35f && !taken;
            over += taken && r.pitch_error < 0.45f;
        }
    }
    assert(under >= 50 && over >= 50);
}

/* `frames` frames of the voice s, taken up where it stopped. */
static void
feed_voice(mbe_fft_plan* fft, mbe_acf_plan* acf, struct mbe_analysis_state* state, struct harmonic_signal* s,
           int frames, struct mbe_analysis_result* r) {
    for (int f = 0; f < frames; f++) {
        float in[MBE_ANALYSIS_FRAME];
        synthesize(s, in);
        analyse(fft, acf, state, in, r);
    }
}

/* Each harmonic of a frame has the noise of both estimates in force over its own bins, from (l - 1/2) f0 up to (l + 1/2)
 * f0, and none lies past the last harmonic. */
static void
check_noise_bands(const struct mbe_analysis_state* state, const struct mbe_analysis_result* r) {
    const float* recent = mbe_analysis_recent_noise(state);
    const float f0_bins = r->f0 * 256.0f;
    for (int l = 1; l <= MBE_ANALYSIS_HARMONICS; l++) {
        const int from = (int)ceilf(((float)l - 0.5f) * f0_bins);
        const int to = (int)ceilf(((float)l + 0.5f) * f0_bins);
        double lasting = 0.0;
        double now = 0.0;
        for (int m = from; l <= r->harmonics && m < to && m < MBE_ANALYSIS_BINS; m++) {
            lasting += state->noise_quiet.lasting[m];
            now += recent[m];
        }
        assert(near(r->lasting_noise[l], lasting, (1e-4 * lasting) + 1e-28));
        assert(near(r->recent_noise[l], now, (1e-4 * now) + 1e-28));
    }
}

/* A memory of noise worked out anew: the spectrum power of the frames it took since it was last empty, the newest at
 * (taken - 1) % KEPT, and the frames since that one. */
enum { KEPT = 64 };

struct noise_model {
    float power[KEPT][MBE_ANALYSIS_BINS];
    int taken;
    int idle;
};

/* Follow the memory `n` through a frame; 1 if it took the frame. It is empty again 50 frames after the last it took. */
static int
model_frame(struct noise_model* model, const struct mbe_analysis_noise* n, const float power[MBE_ANALYSIS_BINS]) {
    const int took = noise_frames_in(n) > 0 && n->idle == 0;
    if (took) {
        memcpy(model->power[model->taken % KEPT], power, sizeof(model->power[0]));
        model->taken++;
        model->idle = 0;
    } else if (++model->idle >= 50) {
        model->taken = 0;
    }
    return took;
}

/* The estimate it makes of a bin: `bias` times the lowest power, at most the mean, over the frames of the open
 * sub-window and of up to `windows` finished ones, six frames each. */
static double
model_estimate(const struct noise_model* model, int windows, double bias, int m) {
    const int finished = model->taken / 6;
    const int frames = (model->taken % 6) + (6 * ((finished < windows) ? finished : windows));
    double low = 1e30;
    double sum = 0.0;
    for (int f = 1; f <= frames; f++) {
        const double p = model->power[(model->taken - f) % KEPT][m];
        low = (p < low) ? p : low;
        sum += p;
    }
    if (frames == 0) {
        return 0.0;
    }
    return (bias * low < sum / frames) ? bias * low : sum / frames;
}

/*
 * The two memories and the estimates made of them, frame by frame over a stream of 400 stretches of noise at six levels,
 * a loud and a quiet voice, and digital silence, of 1 to 70 frames each. Noise of 1040 LSB lies at -30 dBFS, and noise
 * of 2150 LSB 15 dB under one of 12000:
 *
 * - a frame of noise is remembered if it is within 6 dB of the one before, and only then; the first of a stream never.
 *   (Now and then one repeats in the voice band by chance, and is not.) The voices, once they have settled, never are.
 * - it goes to the quiet noise when it lies under -30 dBFS or 15 dB under the loudest sound, else to the loud noise,
 *   unless it repeats as a whole.
 * - the lasting noise is twice the minimum of the newest eight sub-windows of quiet noise and the open one.
 * - the recent noise is 1.5 times that of the newest four, or twice that of the newest four of loud noise up to the
 *   ninth frame after the last of it. Neither counts before ten frames of it are remembered.
 * - no estimate lies over the mean of its frames, and the harmonics have the two in force.
 */
static void
test_noise_memories(mbe_fft_plan* fft, mbe_acf_plan* acf) {
    static struct noise_model quiet, loud;
    struct mbe_analysis_state state;
    int frames = 0, missed = 0, seen[2] = {0, 0}, steps = 0;
    memset(&quiet, 0, sizeof(quiet));
    memset(&loud, 0, sizeof(loud));
    mbe_analysis_reset(&state);
    struct mbe_analysis_result silence;
    feed_noise(fft, acf, &state, 0.0, 1, &silence);
    assert(noise_frames_in(&state.noise_quiet) == 0); /* the first frame of a stream, though as silent as the reset */
    feed_noise(fft, acf, &state, 0.0, 1, &silence);
    assert(noise_frames_in(&state.noise_quiet) == 1);
    mbe_analysis_reset(&state);
    for (int stretch = 0; stretch < 400; stretch++) {
        static const double noise[] = {30.0, 700.0, 1040.0, 2150.0, 3280.0, 12000.0, 0.0, 0.0, 0.0};
        static const double voice[] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 4000.0, 300.0, 0.0};
        const uint32_t kind = next_random() % 9u;
        const int length = 1 + (int)(next_random() % 70u);
        struct harmonic_signal s = {.f0 = 150.0, .amp = voice[kind], .count = 25};
        for (int f = 0; f < length; f++) {
            struct mbe_analysis_result r;
            float in[MBE_ANALYSIS_FRAME];
            const double last = state.noise_prev_total;
            const double loudest = state.xi_max;
            synthesize(&s, in);
            for (int i = 0; i < MBE_ANALYSIS_FRAME; i++) {
                in[i] += (float)(noise[kind] * gauss());
            }
            analyse(fft, acf, &state, in, &r);
            double level = 0.0;
            for (int m = 0; m < MBE_ANALYSIS_BINS; m++) {
                level += ((double)r.spectrum.re[m] * r.spectrum.re[m]) + ((double)r.spectrum.im[m] * r.spectrum.im[m]);
            }
            const int in_quiet = model_frame(&quiet, &state.noise_quiet, state.noise_power);
            const int in_loud = model_frame(&loud, &state.noise_loud, state.noise_power);
            assert(!in_loud || r.pitch_error > 0.4f);
            const double xi0 = level / ((double)tables.w_r_sum * tables.w_r_sum);
            const double ceiling = (0.0316 * loudest > 9.1e5) ? 0.0316 * loudest : 9.1e5;
            if (level > 1.0 && fabs(level - (3.98107 * last)) > 0.001 * level
                && fabs(last - (3.98107 * level)) > 0.001 * last) {
                const int steady = level < 3.98107 * last && last < 3.98107 * level && frames > 0;
                assert(steady || (!in_quiet && !in_loud));
                missed += steady && noise[kind] > 0.0 && f >= 2 && !in_quiet && !in_loud;
                steps += !steady;
                assert(voice[kind] <= 0.0 || f < 3 || (!in_quiet && !in_loud));
            }
            if (fabs((xi0 / ceiling) - 1.0) > 0.001) {
                assert(!in_quiet || xi0 < ceiling);
                assert(!in_loud || xi0 > ceiling);
            }
            check_noise_bands(&state, &r);
            const int counts = loud.taken >= 10 && loud.idle < 10;
            const float* recent = mbe_analysis_recent_noise(&state);
            assert(recent == (counts ? state.noise_loud.recent : state.noise_quiet.recent));
            seen[counts]++;
            for (int m = 0; m < MBE_ANALYSIS_BINS; m++) {
                const double lasting = model_estimate(&quiet, 8, 2.0, m);
                const double now = counts              ? model_estimate(&loud, 4, 2.0, m)
                                   : quiet.taken >= 10 ? model_estimate(&quiet, 4, 1.5, m)
                                                       : 0.0;
                assert(near(state.noise_quiet.lasting[m], lasting, (1e-4 * lasting) + 1e-30)); /* silence decays */
                assert(near(recent[m], now, (1e-4 * now) + 1e-30));
            }
            frames++;
        }
    }
    printf("noise memories: %d frames, loud noise counts in %d of them, %d steps, %d of the noise repeat by chance\n",
           frames, seen[1], steps, missed);
    assert(seen[0] > 2000 && seen[1] > 2000 && steps > 200 && missed * 20 < frames);
}

/* Noise is remembered while its power changes by less than 6 dB from frame to frame. Of noise that grows or falls
 * steadily, for ten frames in each of 40 runs, more than half of the frames are at 5.5 dB a frame and less than half at
 * 6.5 dB: the power of a single frame of noise strays by about 1 dB. (400 noise draws: 272 to 316 of 400 frames, and 86
 * to 127.) */
static void
test_noise_steps(mbe_fft_plan* fft, mbe_acf_plan* acf) {
    enum { RUNS = 40, FRAMES = 12, SETTLED = 2 };

    const double steps[] = {5.5, -5.5, 6.5, -6.5};
    for (size_t k = 0; k < sizeof(steps) / sizeof(steps[0]); k++) {
        int taken = 0;
        for (int run = 0; run < RUNS; run++) {
            struct mbe_analysis_state state;
            double level = (steps[k] > 0.0) ? 5.0 : 12000.0;
            mbe_analysis_reset(&state);
            for (int f = 0; f < FRAMES; f++) {
                struct mbe_analysis_result r;
                float in[MBE_ANALYSIS_FRAME];
                for (int i = 0; i < MBE_ANALYSIS_FRAME; i++) {
                    level *= pow(10.0, steps[k] / (20.0 * MBE_ANALYSIS_FRAME));
                    in[i] = (float)(level * gauss());
                }
                const int before = noise_frames_in(&state.noise_quiet) + noise_frames_in(&state.noise_loud);
                analyse(fft, acf, &state, in, &r);
                taken +=
                    f >= SETTLED && noise_frames_in(&state.noise_quiet) + noise_frames_in(&state.noise_loud) != before;
            }
        }
        const int half = RUNS * (FRAMES - SETTLED) / 2;
        printf("noise that changes by %+.1f dB a frame: %d of %d frames remembered\n", steps[k], taken, 2 * half);
        assert((fabs(steps[k]) < 6.0) ? taken > half : taken < half);
    }
}

/* Loud noise that stops costs a low voice that repeats clearly nothing: after white
 * noise at -20 dBFS an 85 Hz voice, at which pitch noise would fit, has every band
 * voiced from its third frame on, whether it is 9 dB weaker than the noise, as loud
 * or 6 dB stronger. */
static void
test_voice_after_loud_noise(mbe_fft_plan* fft, mbe_acf_plan* acf) {
    const double amps[] = {1250.0, 3600.0, 7200.0};
    for (size_t k = 0; k < sizeof(amps) / sizeof(amps[0]); k++) {
        struct mbe_analysis_state state;
        struct mbe_analysis_result r;
        struct harmonic_signal low = {.f0 = 85.0, .amp = amps[k], .count = 45};
        mbe_analysis_reset(&state);
        feed_noise(fft, acf, &state, 3280.0, 40, &r);
        assert(mbe_analysis_recent_noise(&state) == state.noise_loud.recent && recent_total(&state) > 0.0);
        for (int f = 0; f < 25; f++) {
            feed_voice(fft, acf, &state, &low, 1, &r);
            int bands;
            const int voiced = voiced_bands(&r, &bands);
            assert(f < 2 || voiced == bands);
        }
    }
}

/* The estimate of quiet noise lasts longer, since what is under it may be hum:
 * mains hum alone after noise 20 dB over it, at -34 dBFS, has no voiced band but in
 * the frame in which the noise stops (400 noise draws: at most 1 other). */
static void
test_hum_after_noise(mbe_fft_plan* fft, mbe_acf_plan* acf) {
    struct mbe_analysis_state state;
    struct mbe_analysis_result r;
    unsigned char prev[MBE_ANALYSIS_BANDS] = {0};
    double phase = 0.0;
    int voiced = 0;
    mbe_analysis_reset(&state);
    for (int f = 0; f < 110; f++) {
        float in[MBE_ANALYSIS_FRAME];
        for (int i = 0; i < MBE_ANALYSIS_FRAME; i++) {
            phase += 2.0 * M_PI * 60.0 / 8000.0;
            in[i] = (float)((75.0 * sin(phase)) + (7.0 * sin((2.0 * phase) + 1.0)) + (3.0 * sin((3.0 * phase) + 2.0)));
            in[i] += (float)((f < 60) ? 655.0 * gauss() : 0.0);
        }
        analyse(fft, acf, &state, in, &r);
        int bands;
        const int some = bands_voiced_in_stream(&state, &r, prev, &bands);
        voiced += some > 0 && f > 60;
    }
    assert(voiced <= 3);
}

/* Steady white noise is learned and the magnitudes are left as they are. The
 * lasting noise lies 3.0 dB under the noise's power, the recent noise 3.4 dB, or 2.2
 * dB where the noise is loud (each +- 0.1 over 400 draws of the noise), so the
 * voicing rules' margin of 4 times an estimate is about twice the noise. Noise that is neither quiet nor
 * under a louder sound, at -20 and -8 dBFS, is recent noise and not lasting noise.
 * A voice starting abruptly out of the noise never raises the lasting noise, leaves
 * it standing, and is voiced from the frame that fills the analysis window. */
static void
test_noise_estimate(mbe_fft_plan* fft, mbe_acf_plan* acf) {
    const double levels[] = {13000.0, 3280.0, 300.0};
    struct mbe_analysis_state state;
    struct mbe_analysis_result r;
    for (size_t k = 0; k < sizeof(levels) / sizeof(levels[0]); k++) {
        mbe_analysis_reset(&state);
        feed_noise(fft, acf, &state, levels[k], 100, &r);
        double lasting = 0.0;
        double recent = 0.0;
        double energy = 0.0;
        double magnitude = 0.0;
        int count = 0;
        for (int f = 0; f < 50; f++) {
            feed_noise(fft, acf, &state, levels[k], 1, &r);
            for (int l = 2; l < r.harmonics; l++) {
                lasting += r.lasting_noise[l];
                recent += r.recent_noise[l];
                energy += r.fit_energy[l];
                /* M_l^2 = sigma^2 f0_bins / 256 for flat noise, as in test_noise() */
                magnitude += r.magnitude[l] * r.magnitude[l] / (levels[k] * levels[k] * r.f0);
                count++;
            }
        }
        const int loud = levels[k] > 1036.0; /* -30 dBFS */
        assert(loud ? lasting <= 0.0 : fabs(10.0 * log10(lasting / energy) + 3.0) < 0.7);
        assert(fabs(10.0 * log10(recent / energy) + (loud ? 2.15 : 3.4)) < 0.5);
        assert(fabs(10.0 * log10(magnitude / count)) < 1.5); /* magnitudes untouched */
    }

    const double settled = lasting_total(&state);
    struct harmonic_signal s = {.f0 = 150.0, .amp = 4000.0, .count = 23};
    for (int f = 0; f < 10; f++) {
        float in[MBE_ANALYSIS_FRAME];
        synthesize(&s, in);
        for (int i = 0; i < MBE_ANALYSIS_FRAME; i++) {
            in[i] += (float)(300.0 * gauss());
        }
        analyse(fft, acf, &state, in, &r);
        assert(lasting_total(&state) <= settled && lasting_total(&state) > 0.0); /* the voice never raises it */
        if (f >= 1) { /* once the onset fills the analysis window */
            int bands;
            const int voiced = voiced_bands(&r, &bands);
            assert(voiced * 2 >= bands);
            for (int h = 1; h <= 4; h++) {
                assert(fabs(20.0 * log10(r.magnitude[h] / ((s.amp / h) / 2.0))) < 1.5);
            }
        }
    }
}

/* Noise until `frames` more frames of it are remembered as quiet noise. Now and then one repeats in the voice band by
 * chance, and is not. */
static void
feed_quiet_noise_taken(mbe_fft_plan* fft, mbe_acf_plan* acf, struct mbe_analysis_state* state, double sigma,
                       int frames) {
    struct mbe_analysis_result r;
    for (int f = 0; f < 200 && frames > 0; f++) {
        feed_noise(fft, acf, state, sigma, 1, &r);
        frames -= state->noise_quiet.idle == 0;
    }
    assert(frames == 0);
}

/* The recent noise follows noise that grows, as a relay's does after a pause. It is
 * the minimum of four finished sub-windows of 6 noise-like frames and the open one:
 * after quiet noise has grown by 27 dB it is that of the fainter noise until the
 * sub-window that holds the last of it is no longer among them, and from that frame
 * on that of the louder one, 24 to 29 frames after the change by where in a
 * sub-window it falls. The lasting noise, over eight, takes twice as long. */
static void
test_noise_grows(mbe_fft_plan* fft, mbe_acf_plan* acf) {
    struct mbe_analysis_state state;
    struct mbe_analysis_result r;
    mbe_analysis_reset(&state);
    feed_noise(fft, acf, &state, 700.0, 100, &r);
    const double loud = recent_total(&state);
    for (int taken = 0; taken < 6; taken++) { /* of the open sub-window */
        const int frames = 24 + ((6 - taken) % 6);
        mbe_analysis_reset(&state);
        feed_noise(fft, acf, &state, 31.0, 60, &r);
        for (int f = 0; f < 60 && state.noise_quiet.count != taken; f++) {
            feed_noise(fft, acf, &state, 31.0, 1, &r);
        }
        assert(state.noise_quiet.count == taken);
        const double faint = recent_total(&state);
        feed_quiet_noise_taken(fft, acf, &state, 700.0, frames - 1);
        assert(faint > 0.0 && recent_total(&state) < 20.0 * faint);
        feed_quiet_noise_taken(fft, acf, &state, 700.0, 1);
        assert(fabs(10.0 * log10(recent_total(&state) / loud)) < 3.0);
        assert(lasting_total(&state) < 20.0 * faint);
    }
}

/* Noise that is no longer there is forgotten 50 frames after the last
 * noise-like frame: after noise that stops under a sustained vowel 4 dB quieter,
 * which holds more than half of the estimate, or under digital silence. At 150
 * Hz, where the voicing test needs no help from it, the vowel is voiced
 * throughout. */
static void
test_noise_recovery(mbe_fft_plan* fft, mbe_acf_plan* acf) {
    for (int silence = 0; silence <= 1; silence++) {
        struct mbe_analysis_state state;
        struct mbe_analysis_result r;
        mbe_analysis_reset(&state);
        feed_noise(fft, acf, &state, 700.0, 100, &r); /* -33 dBFS */
        assert(lasting_total(&state) > 0.0);
        if (silence) {
            feed_noise(fft, acf, &state, 0.0, 10, &r);
        }
        struct harmonic_signal s = {.f0 = 150.0, .amp = 500.0, .count = 23}; /* under the noise */
        /* Held until 50 frames after the last noise-like one (the vowel's
         * first frame may still be one), and forgotten at the 50th. */
        int idle_seen = 0;
        int last = 0;
        for (int f = 0; f < 60; f++) {
            float in[MBE_ANALYSIS_FRAME];
            synthesize(&s, in);
            analyse(fft, acf, &state, in, &r);
            if (noise_frames_in(&state.noise_quiet) > 0) {
                assert(!idle_seen && state.noise_quiet.idle < 50);
                assert(lasting_total(&state) > 0.0 || silence); /* silence drops it to 0 at once */
                last = state.noise_quiet.idle;
            } else {
                assert(lasting_total(&state) == 0.0 && (idle_seen || last == 49));
                idle_seen = 1;
            }
            if (f >= 3) {
                int bands;
                const int voiced = voiced_bands(&r, &bands);
                assert(voiced * 2 >= bands);
            }
        }
        assert(idle_seen);
        assert(lasting_total(&state) == 0.0);
        int bands;
        const int voiced = voiced_bands(&r, &bands);
        assert(voiced * 2 >= bands); /* most bands voiced */
        for (int h = 1; h <= 8; h++) {
            assert(fabs(20.0 * log10(r.magnitude[h] / ((s.amp / h) / 2.0))) < 1.5);
        }
    }
}

/* The estimate limits a low voice only while it stands. A quiet vowel starts as
 * louder noise stops: until the estimate is forgotten, 50 frames after the last
 * noise-like one, a 95 Hz vowel keeps at least 4 in 10 of its bands (measured:
 * half) and a 110 Hz one 9 in 10 (98%); from then on every band is voiced. */
static void
test_low_voice_after_noise(mbe_fft_plan* fft, mbe_acf_plan* acf) {
    const struct {
        double f0;
        int least; /* tenths of the bands, while the estimate stands */
    } voices[] = {{95.0, 4}, {110.0, 9}};

    for (size_t k = 0; k < sizeof(voices) / sizeof(voices[0]); k++) {
        struct mbe_analysis_state state;
        struct mbe_analysis_result r;
        struct harmonic_signal s = {.f0 = voices[k].f0, .amp = 400.0, .count = (int)(3420.0 / voices[k].f0)};
        unsigned char prev[MBE_ANALYSIS_BANDS] = {0};
        int standing[3] = {0, 0, 0}, after[3] = {0, 0, 0}; /* voiced bands, bands, frames */
        mbe_analysis_reset(&state);
        feed_noise(fft, acf, &state, 700.0, 100, &r);
        for (int f = 0; f < 80; f++) {
            float in[MBE_ANALYSIS_FRAME];
            int count;
            synthesize(&s, in);
            analyse(fft, acf, &state, in, &r);
            const int voiced = bands_voiced_in_stream(&state, &r, prev, &count);
            if (f >= 3) { /* the onset has filled the analysis window */
                int* sums = (lasting_total(&state) > 0.0) ? standing : after;
                sums[0] += voiced;
                sums[1] += count;
                sums[2]++;
            }
        }
        assert(standing[2] >= 40 && standing[2] <= 50 && after[2] >= 27);
        assert(standing[0] * 10 >= standing[1] * voices[k].least);
        assert(after[0] == after[1]);
    }
}

/* Noise alone is seldom voiced, coloured noise with most of its power at the
 * lowest harmonics too: 0.9 to 1.6% of the frames have a voiced band over 24
 * draws of the noise, and 3.0 to 4.5% where a frame below 68 Hz can start
 * voicing by itself. */
static void
test_noise_seldom_voiced(mbe_fft_plan* fft, mbe_acf_plan* acf) {
    enum { FRAMES = 4000 };

    struct mbe_analysis_state state;
    unsigned char prev[MBE_ANALYSIS_BANDS] = {0};
    double lowpass = 0.0;
    int voiced = 0;
    rng = 0x277u;
    mbe_analysis_reset(&state);
    for (int f = 0; f < FRAMES; f++) {
        float in[MBE_ANALYSIS_FRAME];
        struct mbe_analysis_result r;
        unsigned char bands[MBE_ANALYSIS_BANDS] = {0};
        for (int i = 0; i < MBE_ANALYSIS_FRAME; i++) {
            lowpass = (0.8 * lowpass) + (3500.0 * gauss()); /* about -15 dBFS, -6 dB/oct above 300 Hz */
            in[i] = (float)lowpass;
        }
        analyse(fft, acf, &state, in, &r);
        const int K = mbe_analysis_band_voicing(&r, (int)(0.9254 * 0.5 / r.f0), prev, bands);
        int any = 0;
        for (int k = 0; k < K; k++) {
            any |= bands[k];
        }
        voiced += any;
        memcpy(prev, bands, sizeof(prev));
        mbe_analysis_commit_voiced(&state, bands, MBE_ANALYSIS_BANDS);
    }
    printf("coloured noise: %d of %d frames with a voiced band\n", voiced, FRAMES);
    assert(voiced * 1000 < FRAMES * 23);
}

#define MEASURE_TONES 5

/* Five tones on harmonics 3, 9, 12, 21 and 36 of a grid, at unequal amplitudes
 * (16-bit scale). */
static const int measure_tone[MEASURE_TONES] = {3, 9, 12, 21, 36};
static const double measure_amp[MEASURE_TONES] = {2000.0, 6000.0, 1500.0, 3000.0, 2500.0};

/* One estimator's levels against the tones: the largest error of a tone's
 * level from 20 log10(amplitude) + offset dB, the smallest drop from a tone to
 * the harmonics beside it, and the smallest drop from the weakest tone to every
 * other harmonic. 0 if the harmonics end before the last tone's neighbour or a
 * magnitude is negative or not finite. */
static int
measure_margins(const float* m, int harmonics, double offset, double* error, double* side, double* rest) {
    double level[MBE_ANALYSIS_HARMONICS + 1];
    if (harmonics <= measure_tone[MEASURE_TONES - 1] || harmonics > MBE_ANALYSIS_HARMONICS) {
        return 0;
    }
    for (int l = 1; l <= harmonics; l++) {
        if (!finite_float(&m[l]) || !(m[l] >= 0.0f)) {
            return 0;
        }
        level[l] = 20.0 * log10(fmax((double)m[l], 1e-6));
    }
    double weakest = 1e9;
    *error = 0.0;
    *side = 1e9;
    for (int c = 0; c < MEASURE_TONES; c++) {
        const int l = measure_tone[c];
        *error = running_max(*error, fabs(level[l] - (20.0 * log10(measure_amp[c]) + offset)));
        *side = running_min(*side, fmin(level[l] - level[l - 1], level[l] - level[l + 1]));
        weakest = running_min(weakest, level[l]);
    }
    *rest = 1e9;
    for (int l = 1; l <= harmonics; l++) {
        int near_tone = 0;
        for (int c = 0; c < MEASURE_TONES; c++) {
            near_tone |= abs(l - measure_tone[c]) <= 1;
        }
        if (!near_tone) {
            *rest = running_min(*rest, weakest - level[l]);
        }
    }
    return 1;
}

/*
 * mbe_analysis_measure_at() reads every harmonic from its own bins. The five
 * tones lie on the IMBE encoder's fixed grid (b0 127, f0 = 2 / 166.5, eq 46),
 * the last near the top of the 37 harmonics that encoder codes, and repeat at
 * three times its fundamental, which the analysis tracks (287 Hz against 96.1
 * Hz). Measured again on the fixed grid, the result holds every harmonic whose
 * centre lies below Nyquist (41), and the harmonic that holds each tone carries
 * its level: the magnitude within 1 dB of half the tone's amplitude, and eq
 * (44)'s estimate within 1 dB of the tones' ratios to the loudest; the
 * harmonics beside a tone lie at least 10 dB below it, and every other harmonic
 * at least 25 dB below the weakest tone (measured: errors at most 0.14 dB, at
 * least 15.7 dB beside, 38 dB elsewhere). A grid shifted by one harmonic either
 * way, or a tone's harmonic exchanged with the one above, fails all three;
 * harmonics 1 and 2 exchanged fail the last.
 */
static void
test_measure_at(mbe_fft_plan* fft, mbe_acf_plan* acf) {
    const double grid = 2.0 / 166.5; /* cycles per sample */
    const float grid_f0 = (float)grid;
    double phase[MEASURE_TONES] = {0.3, 1.1, 2.0, 0.6, 1.7};
    double worst_error = 0.0, worst_side = 1e9, worst_rest = 1e9;
    struct mbe_analysis_state state;
    mbe_analysis_reset(&state);
    for (int f = 0; f < 20; f++) {
        float in[MBE_ANALYSIS_FRAME];
        for (int i = 0; i < MBE_ANALYSIS_FRAME; i++) {
            double v = 0.0;
            for (int c = 0; c < MEASURE_TONES; c++) {
                phase[c] += 2.0 * M_PI * measure_tone[c] * grid;
                v += measure_amp[c] * sin(phase[c]);
            }
            in[i] = (float)v;
        }
        struct mbe_analysis_result r;
        mbe_analysis_push(&state, in);
        const int status = mbe_analysis_frame(&tables, &state, fft, acf, &r);
        assert(status == 0);
        (void)status;
        if (f < 4) {
            continue; /* the tracker settles */
        }
        const double tracked = r.f0 / grid;
        assert(fabs(tracked - 1.0) > 0.1); /* the analysis tracked another grid */
        (void)tracked;
        mbe_analysis_measure_at(&tables, &state, grid_f0, &r);
        uint32_t f0_bits, grid_bits;
        memcpy(&f0_bits, &r.f0, sizeof(f0_bits));
        memcpy(&grid_bits, &grid_f0, sizeof(grid_bits));
        assert(f0_bits == grid_bits);
        int below_nyquist = 0; /* the grid's harmonics whose centre lies below 4 kHz */
        while (below_nyquist < MBE_ANALYSIS_HARMONICS && (below_nyquist + 1) * grid < 0.5) {
            below_nyquist++;
        }
        assert(r.harmonics == below_nyquist);
        (void)below_nyquist;
        (void)f0_bits;
        (void)grid_bits;

        double error, side, rest;
        const int magnitude_ok = measure_margins(r.magnitude, r.harmonics, -20.0 * log10(2.0), &error, &side, &rest);
        assert(magnitude_ok);
        assert(error <= 1.0);
        assert(side >= 10.0);
        assert(rest >= 25.0);
        (void)magnitude_ok;
        worst_error = running_max(worst_error, error);
        worst_side = running_min(worst_side, side);
        worst_rest = running_min(worst_rest, rest);

        /* eq (44) on its own scale: relative to the loudest tone (harmonic 9). */
        const int loudest = measure_tone[1];
        assert(finite_float(&r.noise_magnitude[loudest]) && r.noise_magnitude[loudest] > 0.0f);
        const double offset = (20.0 * log10((double)r.noise_magnitude[loudest])) - (20.0 * log10(measure_amp[1]));
        const int noise_ok = measure_margins(r.noise_magnitude, r.harmonics, offset, &error, &side, &rest);
        assert(noise_ok);
        assert(error <= 1.0);
        assert(side >= 10.0);
        assert(rest >= 25.0);
        (void)noise_ok;
        worst_error = running_max(worst_error, error);
        worst_side = running_min(worst_side, side);
        worst_rest = running_min(worst_rest, rest);
    }
    printf("measure_at: tone levels within %.2f dB, %.1f dB above their neighbours, %.1f dB above the rest\n",
           worst_error, worst_side, worst_rest);
}

/* Measured anew at another pitch, a frame has the noise of that pitch's bands: that
 * of every bin from the first band to the last, and none past the last. At its own
 * pitch again it has what it had before. */
static void
test_measure_noise_at(mbe_fft_plan* fft, mbe_acf_plan* acf) {
    const double pitches[] = {62.5, 150.0, 390.0};
    struct mbe_analysis_state state;
    struct mbe_analysis_result r;
    mbe_analysis_reset(&state);
    feed_noise(fft, acf, &state, 300.0, 60, &r);
    const struct mbe_analysis_result first = r;
    assert(lasting_total(&state) > 0.0 && recent_total(&state) > 0.0);
    for (size_t k = 0; k < sizeof(pitches) / sizeof(pitches[0]); k++) {
        mbe_analysis_measure_at(&tables, &state, (float)(pitches[k] / 8000.0), &r);
        check_noise_bands(&state, &r);
    }
    mbe_analysis_measure_at(&tables, &state, first.f0, &r);
    for (int l = 1; l <= MBE_ANALYSIS_HARMONICS; l++) {
        assert(near(r.lasting_noise[l], first.lasting_noise[l], 1e-6 * first.lasting_noise[l]));
        assert(near(r.recent_noise[l], first.recent_noise[l], 1e-6 * first.recent_noise[l]));
    }
}

/* eq (37) at omega0 0.1309 with the hysteresis, the frequency taper and the
 * periodicity gate. */
static void
test_thresholds(void) {
    struct mbe_analysis_state state;
    struct mbe_analysis_result r;
    mbe_analysis_reset(&state);
    memset(&r, 0, sizeof(r));
    r.f0 = (float)(150.0 / 8000.0);
    r.pitch_error = 0.2f;
    r.energy_factor = 1.0f;
    assert(near(mbe_analysis_column_threshold(&state, &r, 1), 0.45, 1e-6));
    state.columns_prev[0] = 1;
    assert(near(mbe_analysis_column_threshold(&state, &r, 1), 0.5625, 1e-6));
    double taper = 1.0 - (0.3096 * 7.0 * 0.1309);
    assert(near(mbe_analysis_column_threshold(&state, &r, 8), 0.45 * taper, 1e-6));
    r.energy_factor = 0.5f;
    assert(near(mbe_analysis_column_threshold(&state, &r, 1), 0.28125, 1e-6));
    r.pitch_error = 0.45f;
    for (int k = 1; k <= MBE_ANALYSIS_COLUMNS; k++) {
        assert(mbe_analysis_column_threshold(&state, &r, k) == 0.0f);
    }
}

/* A frame at `hz` whose harmonics are all alike: the energy, the two noise
 * estimates, the fit error noise would leave and the fit error of each. */
static void
flat_result(struct mbe_analysis_result* r, double hz, float energy, float lasting, float recent, float noise_error,
            float error) {
    memset(r, 0, sizeof(*r));
    r->f0 = (float)(hz / 8000.0);
    r->pitch_error = 0.1f;
    r->energy_factor = 1.0f;
    r->harmonics = (int)(3999.0 / hz);
    if (r->harmonics > MBE_ANALYSIS_HARMONICS) {
        r->harmonics = MBE_ANALYSIS_HARMONICS;
    }
    for (int l = 1; l <= r->harmonics; l++) {
        r->fit_energy[l] = energy;
        r->lasting_noise[l] = lasting;
        r->recent_noise[l] = recent;
        r->noise_fit_error[l] = noise_error;
        r->fit_error[l] = error;
    }
}

/*
 * The periodicity gate, in the 500 Hz columns and in the three-harmonic bands
 * alike: E(P) at most 0.4 starts voicing. Where the frame before was sent with a
 * voiced band, a frame up to 0.4 goes on whatever that frame's E was, and one up
 * to 0.6 if the two average 0.4 or less. Under 68 Hz a frame starts only after a
 * frame that was periodic too, and going on asks no such thing of that frame.
 * A closed gate unvoices every band, an open one leaves each to its own
 * threshold, whatever the decisions kept from an earlier frame say.
 */
static void
test_periodicity_gate(void) {
    const struct {
        double hz;
        float before; /* E of the frame before */
        float error;
        int after_periodic;
        int after_voiced;
        int open;
    } cases[] = {
        {150.0, 0.900f, 0.399f, 0, 0, 1},
        {150.0, 0.100f, 0.401f, 0, 0, 0},
        {150.0, 0.100f, 0.401f, 1, 0, 0},
        {150.0, 0.600f, 0.399f, 0, 1, 1},
        {150.0, 0.398f, 0.401f, 0, 1, 1},
        {150.0, 0.400f, 0.401f, 1, 1, 0},
        {150.0, 0.299f, 0.500f, 0, 1, 1},
        {150.0, 0.301f, 0.500f, 1, 1, 0},
        {150.0, 0.500f, 0.500f, 1, 1, 0},
        {150.0, 0.199f, 0.599f, 0, 1, 1},
        {150.0, 0.299f, 0.599f, 1, 1, 0},
        {150.0, 0.100f, 0.601f, 1, 1, 0},
        {150.0, 0.000f, 0.601f, 1, 1, 0},
        {150.0, -0.050f, 0.601f, 1, 1, 0}, /* a perfect fit can leave E a little under 0 */
        {150.0, 0.600f, -0.050f, 0, 1, 1},
        {67.9, 0.900f, 0.200f, 0, 0, 0},
        {67.9, 0.100f, 0.200f, 1, 0, 1},
        {67.9, 0.100f, 0.399f, 1, 0, 1},
        {67.9, 0.100f, 0.401f, 1, 0, 0},
        {68.1, 0.900f, 0.200f, 0, 0, 1},
        {62.5, 0.900f, 0.200f, 0, 0, 0},
        {62.5, 0.600f, 0.399f, 0, 1, 1},
        {62.5, 0.199f, 0.599f, 0, 1, 1},
        {62.5, 0.299f, 0.599f, 1, 1, 0},
        /* the limits themselves are inside; 0.6f + 0.2f is 0.8f once it is rounded to float */
        {150.0, 0.900f, 0.4f, 0, 0, 1},
        {150.0, 0.600f, 0.4f, 0, 1, 1},
        {150.0, 0.3f, 0.5f, 0, 1, 1},
        {150.0, 0.2f, 0.6f, 0, 1, 1},
        {68.0, 0.900f, 0.200f, 0, 0, 1},
    };

    for (size_t c = 0; c < sizeof(cases) / sizeof(cases[0]); c++) {
        struct mbe_analysis_result r;
        flat_result(&r, cases[c].hz, 1.0f, 0.0f, 0.0f, 0.5f, 0.01f);
        r.pitch_error = cases[c].error;
        r.error_before = cases[c].before;
        r.after_periodic = cases[c].after_periodic;
        r.after_voiced = cases[c].after_voiced;
        for (int kept = 0; kept <= 1; kept++) {
            struct mbe_analysis_state state;
            mbe_analysis_reset(&state);
            state.columns_prev[3] = (unsigned char)kept;
            for (int k = 1; k <= MBE_ANALYSIS_COLUMNS; k++) {
                const int open = mbe_analysis_column_threshold(&state, &r, k) > 0.0f;
                assert(open == cases[c].open);
                (void)open;
            }
            unsigned char prev[MBE_ANALYSIS_BANDS] = {0};
            unsigned char bands[MBE_ANALYSIS_BANDS];
            int count;
            prev[3] = (unsigned char)kept;
            const int voiced = bands_voiced_after(&r, prev, bands, &count);
            assert(voiced == (cases[c].open ? count : 0));
            (void)voiced;
        }
    }
}

/*
 * Near the noise floor, where a 500 Hz column holds under 4 times a noise
 * estimate. Near the recent noise a band is voiced only if it fits better than
 * noise would: its fit error under 0.4 of the one white noise is expected to
 * leave, where that is 0.25 or more. Near the lasting noise nothing is voiced
 * where noise is expected to leave under 0.3, and elsewhere that one has no say. Over the floor and without an estimate the threshold of eq
 * (37) decides alone. At 125 Hz every band of an even spectrum lies in columns
 * of the same measures. The decisions do not depend on the scale of the
 * energies: a product of two of them would leave the float range at both ends.
 */
static void
test_noise_floor(void) {
    const struct {
        float lasting, recent; /* per unit of energy: 0.25 is the margin of 4 */
        float noise_error;
        float error;
        int voiced;
    } cases[] = {
        {0.0f, 0.0f, 0.5f, 0.25f, 1},    {0.0f, 0.24f, 0.5f, 0.25f, 1},   {0.0f, 0.26f, 0.5f, 0.25f, 0},
        {0.0f, 0.26f, 0.5f, 0.21f, 0},   {0.0f, 0.26f, 0.5f, 0.19f, 1},   {0.0f, 0.26f, 0.31f, 0.13f, 0},
        {0.0f, 0.26f, 0.31f, 0.12f, 1},  {0.0f, 0.26f, 0.26f, 0.11f, 0},  {0.0f, 0.26f, 0.26f, 0.10f, 1},
        {0.0f, 0.26f, 0.24f, 0.11f, 1},  {0.0f, 0.26f, 0.05f, 0.25f, 1},  {0.0f, 4.0f, 0.5f, 0.25f, 0},
        {0.0f, 4.0f, 0.5f, 0.19f, 1},    {0.24f, 0.0f, 0.29f, 0.01f, 1},  {0.26f, 0.0f, 0.29f, 0.01f, 0},
        {0.26f, 0.0f, 0.31f, 0.25f, 1},  {4.0f, 0.0f, 0.29f, 0.01f, 0},   {4.0f, 0.0f, 0.5f, 0.25f, 1},
        {0.26f, 0.26f, 0.24f, 0.01f, 0}, {0.26f, 0.26f, 0.29f, 0.01f, 0}, {0.26f, 0.26f, 0.5f, 0.21f, 0},
        {0.26f, 0.26f, 0.5f, 0.19f, 1},
    };

    const float scales[] = {1.0f, 1e25f, 1e-25f};
    const unsigned char prev[MBE_ANALYSIS_BANDS] = {0};
    for (size_t c = 0; c < sizeof(cases) / sizeof(cases[0]); c++) {
        for (size_t s = 0; s < sizeof(scales) / sizeof(scales[0]); s++) {
            struct mbe_analysis_result r;
            unsigned char bands[MBE_ANALYSIS_BANDS];
            int count;
            flat_result(&r, 125.0, scales[s], cases[c].lasting * scales[s], cases[c].recent * scales[s],
                        cases[c].noise_error, cases[c].error);
            const int voiced = bands_voiced_after(&r, prev, bands, &count);
            assert(count == 10);
            assert(voiced == (cases[c].voiced ? count : 0));
            (void)voiced;
        }
    }

    /* The limit itself: none over the margin (which is over it), without an estimate and where there is nothing to judge
     * by; 0 near the lasting noise where noise would fit; and 0.4 of the noise's error near the recent noise, unless that
     * is under 0.25. At 0.3 itself noise does not fit, also where 0.3f times the energy lies over the error before it is
     * rounded (the last), and at 0.25 itself the recent noise has its say. */
    const struct {
        float energy, noise_error, lasting, recent, limit;
    } limits[] = {{4.0f, 1.0f, 1.0f, 1.0f, 1.0f},  {1.0f, 0.1f, 0.0f, 0.0f, 1.0f},   {0.0f, 0.0f, 1.0f, 1.0f, 1.0f},
                  {2.0f, 0.55f, 1.0f, 0.0f, 0.0f}, {2.0f, 0.55f, 0.0f, 1.0f, 0.11f}, {2.0f, 0.55f, 1.0f, 1.0f, 0.0f},
                  {2.0f, 0.49f, 0.0f, 1.0f, 1.0f}, {2.0f, 0.49f, 1.0f, 1.0f, 0.0f},  {2.0f, 0.5f, 0.0f, 1.0f, 0.1f},
                  {2.0f, 1.0f, 1.0f, 0.0f, 1.0f},  {2.0f, 1.0f, 0.0f, 1.0f, 0.2f},   {2.0f, 0.7f, 1.0f, 1.0f, 0.14f},
                  {2.0f, 0.6f, 1.0f, 1.0f, 0.12f}, {5.0f, 1.5f, 2.0f, 2.0f, 0.12f}};

    for (size_t c = 0; c < sizeof(limits) / sizeof(limits[0]); c++) {
        const float limit =
            mbe_analysis_noise_limit(limits[c].energy, limits[c].noise_error, limits[c].lasting, limits[c].recent);
        assert(finite_float(&limit));
        assert(near(limit, limits[c].limit, 1e-6));
        (void)limit;
    }
    /* Digital silence under a live estimate holds nothing to voice. */
    struct mbe_analysis_result r;
    unsigned char bands[MBE_ANALYSIS_BANDS];
    int count;
    flat_result(&r, 125.0, 0.0f, 1.0f, 1.0f, 1.0f, 1.0f);
    int voiced = bands_voiced_after(&r, prev, bands, &count);
    assert(voiced == 0);
    /* The limit only lowers a threshold: eq (37)'s at a quarter of its height is under it, and decides. */
    flat_result(&r, 125.0, 1.0f, 0.0f, 0.26f, 0.5f, 0.19f);
    r.energy_factor = 0.25f;
    voiced = bands_voiced_after(&r, prev, bands, &count);
    assert(voiced == 0);

    /* The limit in the last place, alike in every build (one harmonic, so that the sums are exact): 0.4 of the noise's
     * error is not under it, though at 5 times the energy the product of the two lies over the voice's error before it is
     * rounded; and where a division by 3 is rounded before 0.4 of it is taken, and not after, the other decision falls. */
    const struct {
        float energy, noise_error, error;
        int voiced;
    } edges[] = {{1.0f, 0.5f, 0.199f, 1},
                 {1.0f, 0.5f, 0.2f, 0},
                 {5.0f, 0.5f, 0.199f, 1},
                 {5.0f, 0.5f, 0.2f, 0},
                 {3.0f, 0.275390625f, 0x1.c33332p-4f, 1},
                 {3.0f, 0.27734375f, 0x1.c66664p-4f, 0}};

    for (size_t c = 0; c < sizeof(edges) / sizeof(edges[0]); c++) {
        flat_result(&r, 125.0, 0.0f, 0.0f, 0.0f, edges[c].noise_error, edges[c].error);
        r.fit_energy[5] = edges[c].energy;
        r.recent_noise[5] = 0.26f * edges[c].energy;
        voiced = bands_voiced_after(&r, prev, bands, &count);
        assert(voiced == edges[c].voiced);
    }
    /* A band whose middle harmonic lies in a column without energy has no limit: band 3, harmonics 7 to 9, by the 7th. */
    for (int known = 0; known <= 1; known++) {
        flat_result(&r, 125.0, 0.0f, known ? 0.1f : 0.0f, known ? 0.1f : 0.0f, 0.2f, 0.01f);
        r.fit_energy[7] = 1.0f;
        voiced = bands_voiced_after(&r, prev, bands, &count);
        assert(voiced == 1 && bands[2] == 1);
    }
    (void)voiced;
}

/*
 * Three-harmonic bands do not line up with the 500 Hz columns, and a band is
 * judged by the column of its middle harmonic. At 125 Hz band 3 is harmonics 7
 * to 9 with only 7 below 1 kHz: a strong 7th harmonic lifts band 3 over the
 * noise while its column (8 to 11) stays at the floor. Such a band is not near
 * the floor and keeps the threshold of eq (37); band 2 lies in the column
 * the 7th harmonic lifts. Where noise itself would fit (#149), the column's
 * lasting noise decides alone, as before. Next, a 7th harmonic that brings band 3 to exactly 4
 * times its noise, and its own column to 3.5 times: band 3 alone is over. Last,
 * each band in turn at 95 Hz, where every one shares the column of its middle
 * harmonic with another band, whose noise keeps the column at the floor.
 */
static void
test_noise_floor_band_over_column(void) {
    const unsigned char prev[MBE_ANALYSIS_BANDS] = {0};
    for (int hum = 0; hum <= 1; hum++) {
        struct mbe_analysis_result r;
        unsigned char bands[MBE_ANALYSIS_BANDS];
        int count;
        flat_result(&r, 125.0, 1.0f, 0.26f, 0.26f, hum ? 0.29f : 0.5f, 0.25f);
        r.fit_energy[7] = 100.0f;
        bands_voiced_after(&r, prev, bands, &count);
        assert(count == 10);
        for (int k = 1; k <= count; k++) {
            assert(bands[k - 1] == (k == 2 || (k == 3 && !hum)));
        }
    }
    struct mbe_analysis_result r;
    unsigned char bands[MBE_ANALYSIS_BANDS];
    int count;
    flat_result(&r, 125.0, 1.0f, 0.5f, 0.5f, 0.5f, 0.25f);
    r.fit_energy[7] = 4.0f;
    bands_voiced_after(&r, prev, bands, &count);
    for (int k = 1; k <= count; k++) {
        assert(bands[k - 1] == (k == 3));
    }
    for (int over = 1; over <= MBE_ANALYSIS_BANDS; over++) {
        for (int hum = 0; hum <= 1; hum++) {
            flat_result(&r, 95.0, 1.0f, 10.0f, 10.0f, hum ? 0.29f : 0.5f, 0.25f);
            for (int l = 1; l <= r.harmonics; l++) {
                if (mbe_analysis_band_of(l) == over) {
                    r.lasting_noise[l] = 0.2f;
                    r.recent_noise[l] = 0.2f;
                }
            }
            bands_voiced_after(&r, prev, bands, &count);
            assert(count == MBE_ANALYSIS_BANDS);
            for (int k = 1; k <= count; k++) {
                assert(bands[k - 1] == (k == over && !hum));
            }
        }
    }
}

/*
 * after_periodic tells whether the frame before passed the gate that starts
 * voicing at about the same pitch, its period within 10% of this frame's, and
 * error_before is that frame's E. After a reset the look-back stands at 5.1.3's
 * initial values, E 0 at 80 Hz, which is no pitch below 68 Hz.
 */
static void
test_after_periodic(mbe_fft_plan* fft, mbe_acf_plan* acf) {
    struct mbe_analysis_state state;
    int seen[2] = {0, 0};
    for (int start = 0; start < 2; start++) { /* a voice from the first frame on, or noise */
        struct harmonic_signal s = {.f0 = 180.0, .amp = 4000.0, .count = 19};
        double error = 0.0, period = 100.0; /* of the frame before */
        mbe_analysis_reset(&state);
        for (int f = 0; f < 60; f++) {
            float in[MBE_ANALYSIS_FRAME];
            struct mbe_analysis_result r;
            synthesize(&s, in);
            for (int i = 0; i < MBE_ANALYSIS_FRAME; i++) {
                in[i] = (((f / 10) % 2) == start) ? in[i] : (float)(500.0 * gauss());
            }
            analyse(fft, acf, &state, in, &r);
            assert(near(r.error_before, error, 0.0));
            const double change = fabs((period * r.f0) - 1.0);
            if (fabs(error - 0.4) > 1e-3 && fabs(change - 0.1) > 0.02) { /* the periods here are the refined ones */
                const int want = error < 0.4 && change < 0.1;
                assert(r.after_periodic == want);
                seen[want]++;
            }
            error = (double)r.pitch_error;
            period = 1.0 / r.f0;
        }
    }
    assert(seen[0] >= 40 && seen[1] >= 40);

    /* The limits of both are inside: E 0.4 as stored, though not the next float up, and a period 12 samples from this
     * frame's 120, though not one half a sample, the step of the pitch grid, further. */
    const struct {
        double error_ulps, period;
        int after;
    } edges[] = {{0.0, 120.0, 1}, {1.0, 120.0, 0}, {0.0, 108.0, 1}, {0.0, 107.5, 0}, {0.0, 132.0, 1}, {0.0, 132.5, 0}};

    for (size_t e = 0; e < sizeof(edges) / sizeof(edges[0]); e++) {
        struct harmonic_signal s = {.f0 = 8000.0 / 120.0, .amp = 4000.0, .count = 53};
        struct mbe_analysis_result r;
        mbe_analysis_reset(&state);
        for (int f = 0; f < 6; f++) {
            float in[MBE_ANALYSIS_FRAME];
            synthesize(&s, in);
            if (f == 5) {
                state.error_prev[0] = (edges[e].error_ulps > 0.0) ? nextafterf(0.4f, 1.0f) : 0.4f;
                state.pitch_prev[0] = (float)edges[e].period;
                state.trusted = 0; /* the look-back would follow the period set here */
            }
            analyse(fft, acf, &state, in, &r);
        }
        assert(near(state.pitch_prev[0], 120.0, 0.0));
        assert(r.after_periodic == edges[e].after);
    }
}

/*
 * after_voiced tells whether the frame before was sent as speech with a voiced
 * band. An encoder commits the voicing of a speech frame after it is coded; a
 * tone frame commits nothing, so a voice from before a tone does not go on
 * after it, though the decisions kept for eq (37)'s hysteresis do. Any one band
 * is enough, and any one of D-STAR's columns.
 */
static void
test_after_voiced(mbe_fft_plan* fft, mbe_acf_plan* acf) {
    enum { NOTHING, UNVOICED, VOICED_COLUMN, VOICED_BAND };

    const int committed[] = {NOTHING, VOICED_COLUMN, NOTHING, NOTHING, VOICED_BAND, VOICED_BAND, UNVOICED, VOICED_BAND};
    const unsigned char none[MBE_ANALYSIS_BANDS] = {0};
    const unsigned char one[MBE_ANALYSIS_BANDS] = {0, 0, 0, 0, 0, 1};
    struct mbe_analysis_state state;
    int before = NOTHING; /* a reset has no frame before */
    mbe_analysis_reset(&state);
    for (size_t f = 0; f < sizeof(committed) / sizeof(committed[0]); f++) {
        struct mbe_analysis_result r;
        const float in[MBE_ANALYSIS_FRAME] = {0};
        analyse(fft, acf, &state, in, &r);
        assert((r.after_voiced != 0) == (before == VOICED_COLUMN || before == VOICED_BAND));
        before = committed[f];
        if (before == VOICED_COLUMN) {
            mbe_analysis_commit(&state, one);
        } else if (before != NOTHING) {
            mbe_analysis_commit_voiced(&state, (before == VOICED_BAND) ? one : none, MBE_ANALYSIS_BANDS);
        }
    }
    assert(state.columns_prev[5] == 1); /* kept over every frame since */

    for (int k = 0; k < MBE_ANALYSIS_BANDS + MBE_ANALYSIS_COLUMNS; k++) {
        unsigned char single[MBE_ANALYSIS_BANDS] = {0};
        struct mbe_analysis_result r;
        const float in[MBE_ANALYSIS_FRAME] = {0};
        mbe_analysis_reset(&state);
        analyse(fft, acf, &state, in, &r);
        if (k < MBE_ANALYSIS_BANDS) {
            single[k] = 1;
            mbe_analysis_commit_voiced(&state, single, MBE_ANALYSIS_BANDS);
        } else {
            single[k - MBE_ANALYSIS_BANDS] = 1;
            mbe_analysis_commit(&state, single);
        }
        analyse(fft, acf, &state, in, &r);
        assert(r.after_voiced != 0);
    }
}

static void
test_reset_and_commit(void) {
    struct mbe_analysis_state state;
    const unsigned char voiced[MBE_ANALYSIS_COLUMNS] = {1, 1, 0, 0, 1, 1, 0, 0};
    mbe_analysis_reset(&state);
    assert(near(state.pitch_prev[0], 100.0, 0.0) && near(state.pitch_prev[1], 100.0, 0.0));
    assert(state.trusted == 0 && near(state.xi_max, 20000.0, 0.0));
    mbe_analysis_commit(&state, voiced);
    assert(memcmp(state.columns_prev, voiced, sizeof(voiced)) == 0);
    mbe_analysis_commit(&state, NULL);
    assert(memcmp(state.columns_prev, voiced, sizeof(voiced)) == 0);
    assert(mbe_analysis_frame(NULL, &state, NULL, NULL, NULL) == MBE_STATUS_INVALID_ARGUMENT);
}

/* Check the 256-point ordered spectrum against a direct DFT, including DC
 * and Nyquist packing. This exercises the production FFT integration only. */
static void
test_fft_spectrum(mbe_fft_plan* fft) {
    float input[MBE_FFT_SIZE];
    float spectrum[MBE_FFT_SIZE];
    float again[MBE_FFT_SIZE];
    for (int n = 0; n < MBE_FFT_SIZE; ++n) {
        input[n] = (float)(0.3 + 0.7 * cos(2.0 * M_PI * 13.0 * n / MBE_FFT_SIZE)
                           + 0.2 * sin(2.0 * M_PI * 31.0 * n / MBE_FFT_SIZE));
        input[n] += n % 2 ? -0.1f : 0.1f;
    }
    assert(mbe_fft_forward_real(fft, input, spectrum) == 0);
    assert(mbe_fft_forward_real(fft, input, again) == 0);
    for (int n = 0; n < MBE_FFT_SIZE; ++n) {
        uint32_t first_bits;
        uint32_t second_bits;
        memcpy(&first_bits, &spectrum[n], sizeof(first_bits));
        memcpy(&second_bits, &again[n], sizeof(second_bits));
        assert(first_bits == second_bits);
    }
    for (int k = 0; k <= MBE_FFT_SIZE / 2; ++k) {
        double real = 0.0;
        double imag = 0.0;
        for (int n = 0; n < MBE_FFT_SIZE; ++n) {
            double phase = 2.0 * M_PI * k * n / MBE_FFT_SIZE;
            real += input[n] * cos(phase);
            imag -= input[n] * sin(phase);
        }
        int index = k == MBE_FFT_SIZE / 2 ? 1 : 2 * k;
        assert(fabs(spectrum[index] - real) < 1e-4);
        if (k > 0 && k < MBE_FFT_SIZE / 2) {
            assert(fabs(spectrum[index + 1] - imag) < 1e-4);
        }
    }
}

/* FFT autocorrelation matches the direct sum for every lag. */
static void
test_autocorrelation(mbe_acf_plan* acf) {
    float x[301];
    double scale = 0.0;
    for (int n = 0; n < 301; ++n) {
        x[n] = (float)(gauss() * 1000.0);
    }
    float r[153];
    assert(mbe_acf_compute(acf, x, 301, r, 152) == 0);
    for (int n = 0; n < 301; ++n) {
        scale += (double)x[n] * x[n];
    }
    for (int lag = 0; lag <= 152; ++lag) {
        double want = 0.0;
        for (int n = 0; n + lag < 301; ++n) {
            want += (double)x[n] * x[n + lag];
        }
        assert(fabs((double)r[lag] - want) <= 1e-5 * scale);
    }
    assert(mbe_acf_compute(acf, x, 400, r, 152) == MBE_STATUS_INVALID_ARGUMENT); /* 400 + 152 > 512 */
    assert(mbe_acf_compute(NULL, x, 301, r, 152) == MBE_STATUS_INVALID_ARGUMENT);
}

/* Counts at and past the transform size: lags up to 511, len + lags up to 512,
 * and sums that would overflow int are rejected before any access. */
static void
test_autocorrelation_bounds(mbe_acf_plan* acf) {
    static float x[MBE_ACF_SIZE];
    static float r[MBE_ACF_SIZE];
    for (int n = 0; n < MBE_ACF_SIZE; ++n) {
        x[n] = 1.0f;
        r[n] = -1.0f;
    }
    assert(mbe_acf_compute(acf, x, 0, r, MBE_ACF_SIZE - 1) == 0);
    for (int lag = 0; lag < MBE_ACF_SIZE; ++lag) {
        assert(fabsf(r[lag]) < 1e-6f); /* empty input */
    }
    assert(mbe_acf_compute(acf, x, MBE_ACF_SIZE, r, 0) == 0 && fabsf(r[0] - (float)MBE_ACF_SIZE) < 1e-2f);
    assert(mbe_acf_compute(acf, x, 301, r, MBE_ACF_SIZE - 301) == 0);
    assert(fabsf(r[MBE_ACF_SIZE - 301] - 90.0f) < 1e-3f); /* 301 - 211 overlapping ones */
    assert(mbe_acf_compute(acf, x, 0, r, MBE_ACF_SIZE) == MBE_STATUS_INVALID_ARGUMENT);
    assert(mbe_acf_compute(acf, x, 301, r, MBE_ACF_SIZE - 300) == MBE_STATUS_INVALID_ARGUMENT);
    assert(mbe_acf_compute(acf, x, MBE_ACF_SIZE + 1, r, 0) == MBE_STATUS_INVALID_ARGUMENT);
    assert(mbe_acf_compute(acf, x, INT_MAX, r, INT_MAX) == MBE_STATUS_INVALID_ARGUMENT);
    assert(mbe_acf_compute(acf, x, -1, r, 10) == MBE_STATUS_INVALID_ARGUMENT);
    assert(mbe_acf_compute(acf, x, 10, r, -1) == MBE_STATUS_INVALID_ARGUMENT);
}

int
main(void) {
    mbe_fft_plan* fft = mbe_fft_plan_alloc();
    assert(fft != NULL);
    test_fft_spectrum(fft);
    mbe_acf_plan* acf = mbe_acf_plan_alloc();
    assert(acf != NULL);
    test_autocorrelation(acf);
    test_autocorrelation_bounds(acf);
    mbe_analysis_init_tables(&tables);
    test_windows();
    test_window_transform();
    test_harmonic_fit(fft, acf);
    test_noise(fft, acf);
    test_hum_unvoiced(fft, acf);
    test_low_voices(fft, acf);
    test_noise_estimate(fft, acf);
    test_loud_low_voice(fft, acf);
    test_noise_recovery(fft, acf);
    test_low_voice_after_noise(fft, acf);
    test_noise_grows(fft, acf);
    test_change_of_voice(fft, acf);
    test_voice_over_rumble(fft, acf);
    test_loud_noise_repeats_nowhere(fft, acf);
    test_noise_memories(fft, acf);
    test_noise_steps(fft, acf);
    test_voice_after_loud_noise(fft, acf);
    test_hum_after_noise(fft, acf);
    test_noise_seldom_voiced(fft, acf);
    test_measure_at(fft, acf);
    test_measure_noise_at(fft, acf);
    test_thresholds();
    test_periodicity_gate();
    test_noise_floor();
    test_noise_floor_band_over_column();
    test_after_periodic(fft, acf);
    test_after_voiced(fft, acf);
    test_reset_and_commit();
    mbe_acf_plan_free(acf);
    mbe_fft_plan_free(fft);
    puts("speech analysis: ok");
    return 0;
}
