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

static double
gauss(void) {
    double sum = 0.0;
    for (int i = 0; i < 12; i++) {
        rng = (rng * 1664525u) + 1013904223u;
        sum += (double)(rng >> 8) / 16777216.0;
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
    for (int f = 0; f < 300; f++) {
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

static double
noise_total(const struct mbe_analysis_state* state) {
    double total = 0.0;
    for (int m = 0; m < MBE_ANALYSIS_BINS; m++) {
        total += state->noise[m];
    }
    return total;
}

/* Mains hum at the level of #149's quiet stretches (about 75 LSB, with weak
 * 2nd and 3rd harmonics) over its noise floor (13 LSB RMS), and over a nearly
 * silent one: after a second it is learned as noise, and at most one band in
 * twenty is voiced (all of them used to be). */
static void
test_hum_unvoiced(mbe_fft_plan* fft, mbe_acf_plan* acf) {
    const double mains[] = {60.0, 50.0, 60.0};
    const double floor_rms[] = {13.0, 13.0, 1.0};
    for (size_t c = 0; c < sizeof(mains) / sizeof(mains[0]); c++) {
        struct mbe_analysis_state state;
        double phase = 0.0;
        int voiced = 0;
        int bands = 0;
        mbe_analysis_reset(&state);
        for (int f = 0; f < 150; f++) {
            float in[MBE_ANALYSIS_FRAME];
            struct mbe_analysis_result r;
            for (int i = 0; i < MBE_ANALYSIS_FRAME; i++) {
                phase += 2.0 * M_PI * mains[c] / 8000.0;
                in[i] = (float)((75.0 * sin(phase)) + (7.0 * sin((2.0 * phase) + 1.0))
                                + (7.0 * sin((3.0 * phase) + 2.0)) + (floor_rms[c] * gauss()));
            }
            analyse(fft, acf, &state, in, &r);
            if (f >= 50) {
                int count;
                voiced += voiced_bands(&r, &count);
                bands += count;
            }
        }
        assert(voiced * 20 <= bands);
    }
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
        assert(noise_total(&state) == 0.0);
        for (int l = 1; l <= r.harmonics; l++) {
            assert(r.noise_energy[l] == 0.0f);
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
 * as hum is. Above -30 dBFS and within 15 dB of the loudest sound so far, on
 * its own or after a vowel 13 dB louder, it is never taken for noise, and
 * stays voiced. */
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
            if (f >= 50) {
                int bands;
                voiced += voiced_bands(&r, &bands) > 0;
                frames++;
            }
        }
        assert(noise_total(&state) == 0.0);
        assert(voiced * 20 >= frames * 19);
    }
}

/* Steady white noise is learned and the magnitudes are left as they are. The
 * estimate lies 3 dB under the noise's power (-3.0 dB +- 0.12 over 400 draws of
 * the noise), so the voicing rules' margin of 4 times the estimate is twice the
 * noise. A voice starting abruptly out of the noise never raises the estimate
 * and is voiced from the frame that fills the analysis window. */
static void
test_noise_estimate(mbe_fft_plan* fft, mbe_acf_plan* acf) {
    struct mbe_analysis_state state;
    struct mbe_analysis_result r;
    mbe_analysis_reset(&state);
    feed_noise(fft, acf, &state, 300.0, 100, &r);
    double noise = 0.0;
    double energy = 0.0;
    double magnitude = 0.0;
    int count = 0;
    for (int f = 0; f < 50; f++) {
        feed_noise(fft, acf, &state, 300.0, 1, &r);
        for (int l = 2; l < r.harmonics; l++) {
            noise += r.noise_energy[l];
            energy += r.fit_energy[l];
            /* M_l^2 = sigma^2 f0_bins / 256 for flat noise, as in test_noise() */
            magnitude += r.magnitude[l] * r.magnitude[l] / (300.0 * 300.0 * r.f0);
            count++;
        }
    }
    assert(fabs(10.0 * log10(noise / energy) + 3.0) < 0.7);
    assert(fabs(10.0 * log10(magnitude / count)) < 1.5); /* magnitudes untouched */

    const double settled = noise_total(&state);
    struct harmonic_signal s = {.f0 = 150.0, .amp = 4000.0, .count = 23};
    for (int f = 0; f < 10; f++) {
        float in[MBE_ANALYSIS_FRAME];
        synthesize(&s, in);
        for (int i = 0; i < MBE_ANALYSIS_FRAME; i++) {
            in[i] += (float)(300.0 * gauss());
        }
        analyse(fft, acf, &state, in, &r);
        assert(noise_total(&state) <= settled); /* the voice never raises it */
        if (f >= 1) {                           /* once the onset fills the analysis window */
            int bands;
            const int voiced = voiced_bands(&r, &bands);
            assert(voiced * 2 >= bands);
            for (int h = 1; h <= 4; h++) {
                assert(fabs(20.0 * log10(r.magnitude[h] / ((s.amp / h) / 2.0))) < 1.5);
            }
        }
    }
}

/* A noise estimate that no longer applies is forgotten 50 frames after the last
 * noise-like frame: after
 * noise that stops under a quieter sustained vowel, or under digital silence.
 * At 150 Hz, where the voicing test needs no help from it, the vowel is voiced
 * throughout. */
static void
test_noise_recovery(mbe_fft_plan* fft, mbe_acf_plan* acf) {
    for (int silence = 0; silence <= 1; silence++) {
        struct mbe_analysis_state state;
        struct mbe_analysis_result r;
        mbe_analysis_reset(&state);
        feed_noise(fft, acf, &state, 700.0, 100, &r); /* -33 dBFS */
        assert(noise_total(&state) > 0.0);
        if (silence) {
            feed_noise(fft, acf, &state, 0.0, 10, &r);
        }
        struct harmonic_signal s = {.f0 = 150.0, .amp = 400.0, .count = 23}; /* under the noise */
        /* Held until 50 frames after the last noise-like one (the vowel's
         * first frame may still be one), and forgotten at the 50th. */
        int idle_seen = 0;
        for (int f = 0; f < 60; f++) {
            float in[MBE_ANALYSIS_FRAME];
            synthesize(&s, in);
            analyse(fft, acf, &state, in, &r);
            if (state.noise_idle < 50) {
                assert(noise_total(&state) > 0.0 || silence); /* silence drops it to 0 at once */
            } else {
                assert(noise_total(&state) == 0.0);
                idle_seen = 1;
            }
            if (f >= 3) {
                int bands;
                const int voiced = voiced_bands(&r, &bands);
                assert(voiced * 2 >= bands);
            }
        }
        assert(idle_seen);
        assert(noise_total(&state) == 0.0);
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
            unsigned char bands[MBE_ANALYSIS_BANDS];
            int count;
            synthesize(&s, in);
            analyse(fft, acf, &state, in, &r);
            const int voiced = bands_voiced_after(&r, prev, bands, &count);
            memcpy(prev, bands, sizeof(prev));
            mbe_analysis_commit_voiced(&state, bands, MBE_ANALYSIS_BANDS);
            if (f >= 3) { /* the onset has filled the analysis window */
                int* sums = (noise_total(&state) > 0.0) ? standing : after;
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
 * lowest harmonics too: 1.2 to 2.4% of the frames have a voiced band over 24
 * draws of the noise, and 4.6 to 6.2% where a frame below 68 Hz can start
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
    assert(voiced * 1000 < FRAMES * 35);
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

/* A frame at `hz` whose harmonics are all alike: the energy, the estimated
 * noise, the fit error noise would leave and the fit error of each. */
static void
flat_result(struct mbe_analysis_result* r, double hz, float energy, float noise, float noise_error, float error) {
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
        r->noise_energy[l] = noise;
        r->noise_fit_error[l] = noise_error;
        r->fit_error[l] = error;
    }
}

/*
 * The periodicity gate, in the 500 Hz columns and in the three-harmonic bands
 * alike: E(P) at most 0.4 to start voicing and at most 0.6 to go on, where the
 * frame before was sent with a voiced band. Under 68 Hz a frame starts only
 * after a frame that was periodic too, and going on asks nothing of that frame.
 * A closed gate unvoices every band, an open one leaves each to its own
 * threshold, whatever the decisions kept from an earlier frame say.
 */
static void
test_periodicity_gate(void) {
    const struct {
        double hz;
        float error;
        int after_periodic;
        int after_voiced;
        int open;
    } cases[] = {
        {150.0, 0.399f, 0, 0, 1},
        {150.0, 0.401f, 0, 0, 0},
        {150.0, 0.401f, 1, 0, 0},
        {150.0, 0.401f, 0, 1, 1},
        {150.0, 0.599f, 0, 1, 1},
        {150.0, 0.601f, 1, 1, 0},
        {67.9, 0.200f, 0, 0, 0},
        {67.9, 0.200f, 1, 0, 1},
        {67.9, 0.399f, 1, 0, 1},
        {67.9, 0.401f, 1, 0, 0},
        {68.1, 0.200f, 0, 0, 1},
        {62.5, 0.200f, 0, 0, 0},
        {62.5, 0.599f, 0, 1, 1},
        /* the limits themselves are inside */
        {150.0, 0.4f, 0, 0, 1},
        {150.0, 0.6f, 0, 1, 1},
        {68.0, 0.200f, 0, 0, 1},
    };

    for (size_t c = 0; c < sizeof(cases) / sizeof(cases[0]); c++) {
        struct mbe_analysis_result r;
        flat_result(&r, cases[c].hz, 1.0f, 0.0f, 0.5f, 0.01f);
        r.pitch_error = cases[c].error;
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
 * Near the noise floor, where a 500 Hz column holds under 4 times the noise
 * estimate, a band is voiced only if it fits better than noise would: its fit
 * error under 0.4 of the one white noise is expected to leave, and never where
 * that is under 0.3. Over the floor and without an estimate the threshold of eq
 * (37) decides alone. At 125 Hz every band of an even spectrum lies in columns
 * of the same measures. The decisions do not depend on the scale of the
 * energies: a product of two of them would leave the float range at both ends.
 */
static void
test_noise_floor(void) {
    const struct {
        float noise; /* per unit of energy: 0.25 is the margin of 4 */
        float noise_error;
        float error;
        int voiced;
    } cases[] = {
        {0.0f, 0.5f, 0.25f, 1},   {0.24f, 0.5f, 0.25f, 1},  {0.26f, 0.5f, 0.25f, 0},  {0.26f, 0.5f, 0.21f, 0},
        {0.26f, 0.5f, 0.19f, 1},  {0.26f, 0.31f, 0.13f, 0}, {0.26f, 0.31f, 0.12f, 1}, {0.26f, 0.29f, 0.01f, 0},
        {0.24f, 0.29f, 0.01f, 1}, {4.0f, 0.5f, 0.25f, 0},   {4.0f, 0.5f, 0.19f, 1},
    };

    const float scales[] = {1.0f, 1e25f, 1e-25f};
    const unsigned char prev[MBE_ANALYSIS_BANDS] = {0};
    for (size_t c = 0; c < sizeof(cases) / sizeof(cases[0]); c++) {
        for (size_t s = 0; s < sizeof(scales) / sizeof(scales[0]); s++) {
            struct mbe_analysis_result r;
            unsigned char bands[MBE_ANALYSIS_BANDS];
            int count;
            flat_result(&r, 125.0, scales[s], cases[c].noise * scales[s], cases[c].noise_error, cases[c].error);
            const int voiced = bands_voiced_after(&r, prev, bands, &count);
            assert(count == 10);
            assert(voiced == (cases[c].voiced ? count : 0));
            (void)voiced;
        }
    }

    /* The limit itself: none over the margin (which is over it) and without an estimate, 0 where nothing or only what
     * noise would fit is there, 0.4 of the noise's error otherwise. */
    const struct {
        float energy, noise, noise_error, limit;
    } limits[] = {{4.0f, 1.0f, 2.0f, 1.0f},  {1.0f, 0.0f, 0.5f, 1.0f}, {0.0f, 1.0f, 0.0f, 0.0f},
                  {0.0f, 0.0f, 0.0f, 1.0f},  {2.0f, 1.0f, 0.5f, 0.0f}, {2.0f, 1.0f, 1.0f, 0.2f},
                  {2.0f, 1.0f, 0.7f, 0.14f}, {2.0f, 1.0f, 0.6f, 0.12f} /* at 0.3 itself noise does not fit */};

    for (size_t c = 0; c < sizeof(limits) / sizeof(limits[0]); c++) {
        const float limit = mbe_analysis_noise_limit(limits[c].energy, limits[c].noise, limits[c].noise_error);
        assert(finite_float(&limit));
        assert(near(limit, limits[c].limit, 1e-6));
        (void)limit;
    }
    /* Digital silence under a live estimate holds nothing to voice. */
    struct mbe_analysis_result r;
    unsigned char bands[MBE_ANALYSIS_BANDS];
    int count;
    flat_result(&r, 125.0, 0.0f, 1.0f, 1.0f, 1.0f);
    int voiced = bands_voiced_after(&r, prev, bands, &count);
    assert(voiced == 0);
    /* The limit only lowers a threshold: eq (37)'s at a quarter of its height is under it, and decides. */
    flat_result(&r, 125.0, 1.0f, 0.26f, 0.5f, 0.19f);
    r.energy_factor = 0.25f;
    voiced = bands_voiced_after(&r, prev, bands, &count);
    assert(voiced == 0);
    /* A fit error of 0.4 of the noise's is not under the limit (one harmonic, so that the band's error is exact). */
    for (int over = 0; over <= 1; over++) {
        flat_result(&r, 125.0, 0.0f, 0.0f, 0.5f, over ? 0.2f : 0.199f);
        r.fit_energy[5] = 1.0f;
        r.noise_energy[5] = 0.26f;
        voiced = bands_voiced_after(&r, prev, bands, &count);
        assert(voiced == !over);
    }
    (void)voiced;
}

/*
 * Three-harmonic bands do not line up with the 500 Hz columns, and a band is
 * judged by the column of its middle harmonic. At 125 Hz band 3 is harmonics 7
 * to 9 with only 7 below 1 kHz: a strong 7th harmonic lifts band 3 over the
 * noise while its column (8 to 11) stays at the floor. Such a band is not near
 * the floor and keeps the threshold of eq (37); band 2 lies in the column
 * the 7th harmonic lifts. Where noise itself would fit (#149), the column
 * decides alone, as before. Next, a 7th harmonic that brings band 3 to exactly 4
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
        flat_result(&r, 125.0, 1.0f, 0.26f, hum ? 0.29f : 0.5f, 0.25f);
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
    flat_result(&r, 125.0, 1.0f, 0.5f, 0.5f, 0.25f);
    r.fit_energy[7] = 4.0f;
    bands_voiced_after(&r, prev, bands, &count);
    for (int k = 1; k <= count; k++) {
        assert(bands[k - 1] == (k == 3));
    }
    for (int over = 1; over <= MBE_ANALYSIS_BANDS; over++) {
        for (int hum = 0; hum <= 1; hum++) {
            flat_result(&r, 95.0, 1.0f, 10.0f, hum ? 0.29f : 0.5f, 0.25f);
            for (int l = 1; l <= r.harmonics; l++) {
                if (mbe_analysis_band_of(l) == over) {
                    r.noise_energy[l] = 0.2f;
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
 * voicing at about the same pitch, its period within 10% of this frame's. After
 * a reset the look-back stands at 5.1.3's initial values, E 0 at 80 Hz, which is
 * no pitch below 68 Hz.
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
    test_noise_seldom_voiced(fft, acf);
    test_measure_at(fft, acf);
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
