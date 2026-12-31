// SPDX-License-Identifier: GPL-2.0-or-later
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 */

/* Independently implemented from TIA-102.BABA equations 117--126 and the policies in legal/implementation-provenance.md. */
#include "mbe_unvoiced_fft.h"
#include "mbe_adaptive.h"
#include "mbe_compiler.h"
#include "mbe_low_band.h"
#include "mbe_voiced.h"

#include "pffft.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

struct transform_storage {
    PFFFT_Setup* setup;
    float* allocation;
    float* time;
    float* spectrum;
    float* shaped;
    float* work;
};

struct mbe_fft_plan {
    struct transform_storage fft;
    /* DVSI's unvoiced subframes: the square-root triangular window and the
     * output high-pass at each bin (real, imaginary): the second-order filter
     * at 100 Hz (ProVoice's) and DVSI's third-order one at 75 Hz (D-STAR's,
     * P25's and rate 33's). The plan is thread-local and shared by every
     * codec, so it holds both, and each subframe names its own. */
    float subframe_window[MBE_SUBFRAME_WINDOW];
    float output_filter[2 * (MBE_FFT_SIZE / 2 + 1)];
    float dvsi_output_filter[2 * (MBE_FFT_SIZE / 2 + 1)];
    /* Rate 33's: the inverse of DVSI's filter over time (mbe_low_band.h),
     * which runs on the frame's output, at each bin: DVSI's shaping times it
     * is the analog filter's response over that filter's. */
    float dvsi_inverse_filter[2 * (MBE_FFT_SIZE / 2 + 1)];
};

struct mbe_acf_plan {
    struct transform_storage fft;
};

static MBE_THREAD_LOCAL uint32_t pending_noise_seed;
static MBE_THREAD_LOCAL int noise_seed_pending;

static void
release_transform(struct transform_storage* fft) {
    if (fft->setup != NULL) {
        pffft_destroy_setup(fft->setup);
    }
    if (fft->allocation != NULL) {
        pffft_aligned_free(fft->allocation);
    }
}

static int
prepare_transform(struct transform_storage* fft, int size) {
    fft->setup = pffft_new_setup(size, PFFFT_REAL);
    if (fft->setup == NULL) {
        return 0;
    }
    fft->allocation = pffft_aligned_malloc(4u * (size_t)size * sizeof(float));
    if (fft->allocation == NULL) {
        return 0;
    }
    fft->time = fft->allocation;
    fft->spectrum = fft->time + size;
    fft->shaped = fft->spectrum + size;
    fft->work = fft->shaped + size;
    return 1;
}

/* The subframe window, sqrt of a triangle over two subframes, and the two
 * output high-passes the synthesis renders (mbe_low_band_gain() and
 * mbe_low_band_phase(), ProVoice's; mbe_low_band_dvsi_gain() and
 * mbe_low_band_dvsi_phase(), D-STAR's, P25's and rate 33's) at the transform's
 * bins. */
static void
prepare_subframe_tables(mbe_fft_plan* plan) {
    for (int n = 0; n < MBE_SUBFRAME_WINDOW; ++n) {
        const int distance = (n < MBE_SUBFRAME) ? (MBE_SUBFRAME - n) : (n - MBE_SUBFRAME);
        plan->subframe_window[n] = sqrtf((float)(MBE_SUBFRAME - distance) / (float)MBE_SUBFRAME);
    }
    for (int k = 0; k <= MBE_FFT_SIZE / 2; ++k) {
        const float hz = (float)k * (8000.0f / (float)MBE_FFT_SIZE);
        const float gain = mbe_low_band_gain(hz);
        const double phase = (double)mbe_low_band_phase(hz);
        plan->output_filter[2u * (size_t)k] = gain * (float)cos(phase);
        plan->output_filter[2u * (size_t)k + 1u] = gain * (float)sin(phase);
    }
    /* DVSI's filter's table, in a loop of its own. Nothing requires that: one
     * loop for both tables left ProVoice's samples as they were in GCC's
     * fast-math LTO build too (tried once, on the differential harness's
     * streams). What moved them in that build was the unvoiced shaping written
     * as one body for both filters (shape_subframe(), shape_subframe_dvsi()). */
    for (int k = 0; k <= MBE_FFT_SIZE / 2; ++k) {
        const float hz = (float)k * (8000.0f / (float)MBE_FFT_SIZE);
        const float gain = mbe_low_band_dvsi_gain(hz);
        const double phase = (double)mbe_low_band_dvsi_phase(hz);
        plan->dvsi_output_filter[2u * (size_t)k] = gain * (float)cos(phase);
        plan->dvsi_output_filter[2u * (size_t)k + 1u] = gain * (float)sin(phase);
    }
    /* Rate 33's inverse of the filter over time, in a loop of its own too. */
    for (int k = 0; k <= MBE_FFT_SIZE / 2; ++k) {
        const float hz = (float)k * (8000.0f / (float)MBE_FFT_SIZE);
        mbe_highpass_inverse(hz, &plan->dvsi_inverse_filter[2u * (size_t)k],
                             &plan->dvsi_inverse_filter[2u * (size_t)k + 1u]);
    }
}

mbe_fft_plan*
mbe_fft_plan_alloc(void) {
    mbe_fft_plan* plan = calloc(1, sizeof(*plan));
    if (plan != NULL && !prepare_transform(&plan->fft, MBE_FFT_SIZE)) {
        mbe_fft_plan_free(plan);
        return NULL;
    }
    if (plan != NULL) {
        prepare_subframe_tables(plan);
    }
    return plan;
}

void
mbe_fft_plan_free(mbe_fft_plan* plan) {
    if (plan != NULL) {
        release_transform(&plan->fft);
        free(plan);
    }
}

mbe_acf_plan*
mbe_acf_plan_alloc(void) {
    mbe_acf_plan* plan = calloc(1, sizeof(*plan));
    if (plan != NULL && !prepare_transform(&plan->fft, MBE_ACF_SIZE)) {
        mbe_acf_plan_free(plan);
        return NULL;
    }
    return plan;
}

void
mbe_acf_plan_free(mbe_acf_plan* plan) {
    if (plan != NULL) {
        release_transform(&plan->fft);
        free(plan);
    }
}

int
mbe_fft_plan_lanes(const mbe_fft_plan* plan) {
    return pffft_setup_simd_size(plan->fft.setup);
}

int
mbe_fft_forward_real(mbe_fft_plan* plan, const float input[MBE_FFT_SIZE], float output[MBE_FFT_SIZE]) {
    if (plan == NULL || input == NULL || output == NULL) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    struct transform_storage* fft = &plan->fft;
    memcpy(fft->time, input, MBE_FFT_SIZE * sizeof(float));
    pffft_transform_ordered(fft->setup, fft->time, fft->spectrum, fft->work, PFFFT_FORWARD);
    memcpy(output, fft->spectrum, MBE_FFT_SIZE * sizeof(float));
    return 0;
}

int
mbe_acf_compute(mbe_acf_plan* plan, const float* x, int len, float* r, int lags) {
    if (plan == NULL || x == NULL || r == NULL || len < 0 || lags < 0 || len > MBE_ACF_SIZE || lags >= MBE_ACF_SIZE
        || len > MBE_ACF_SIZE - lags) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    struct transform_storage* fft = &plan->fft;
    memset(fft->time, 0, MBE_ACF_SIZE * sizeof(float));
    memcpy(fft->time, x, (size_t)len * sizeof(float));
    pffft_transform_ordered(fft->setup, fft->time, fft->spectrum, fft->work, PFFFT_FORWARD);
    fft->spectrum[0] *= fft->spectrum[0];
    fft->spectrum[1] *= fft->spectrum[1];
    for (int k = 1; k < MBE_ACF_SIZE / 2; ++k) {
        const float real = fft->spectrum[2u * (size_t)k];
        const float imag = fft->spectrum[2u * (size_t)k + 1u];
        fft->spectrum[2u * (size_t)k] = real * real + imag * imag;
        fft->spectrum[2u * (size_t)k + 1u] = 0.0f;
    }
    pffft_transform_ordered(fft->setup, fft->spectrum, fft->time, fft->work, PFFFT_BACKWARD);
    for (int lag = 0; lag <= lags; ++lag) {
        r[lag] = fft->time[lag] * (1.0f / MBE_ACF_SIZE);
    }
    return 0;
}

static uint32_t
usable_noise_seed(float seed) {
    uint32_t bits;
    memcpy(&bits, &seed, sizeof(bits));
    if (bits == UINT32_C(0x80000000)) {
        return 0;
    }
    /* Largest binary32 value below 2^32; reject before integer conversion. */
    if (bits > UINT32_C(0x4f7fffff)) {
        return (uint32_t)MBE_LCG_DEFAULT_SEED;
    }
    return (uint32_t)seed % 53125u;
}

void
mbe_generate_noise_lcg(float* buffer, int count, float* seed) {
    if (buffer == NULL || seed == NULL || count <= 0) {
        return;
    }
    uint32_t state = usable_noise_seed(*seed);
    for (int i = 0; i < count; ++i) {
        buffer[i] = (float)state;
        state = (171u * state + 11213u) % 53125u;
    }
    *seed = (float)state;
}

void
mbe_seedUnvoicedNoiseLcg(uint32_t seed) {
    if (seed == 0) {
        seed = UINT32_C(0x6d25357b);
    }
    pending_noise_seed = seed % 53125u;
    noise_seed_pending = 1;
}

/* MBE_SUBFRAME_STATE_MARK (-1.0f, 0xBF800000), by its bits. */
static int
subframe_mark_is_set(const float* slot) {
    uint32_t bits;
    memcpy(&bits, slot, sizeof(bits));
    return bits == UINT32_C(0xBF800000);
}

void
mbe_subframe_state_mark(mbe_parms* mp) {
    if (mp != NULL) {
        mp->noiseOverlap[MBE_SUBFRAME_STATE_SLOT] = MBE_SUBFRAME_STATE_MARK;
    }
}

int
mbe_subframe_state_is_marked(const mbe_parms* mp) {
    return mp != NULL && subframe_mark_is_set(&mp->noiseOverlap[MBE_SUBFRAME_STATE_SLOT]);
}

void
mbe_subframe_state_adopt(mbe_parms* mp) {
    if (mp == NULL || mbe_subframe_state_is_marked(mp)) {
        return;
    }
    /* The other rendering's noise overlap is no pulse train. */
    memset(mp->noiseOverlap, 0, sizeof(mp->noiseOverlap));
    mbe_subframe_state_mark(mp);
}

/*
 * A sample of the unvoiced overlap a frame carries into the next (previousUw,
 * in either rendering): as stored if it is a finite number, else 0. A
 * caller's state can hold anything there, and a sample that is not finite
 * would pass into the output (the output limit lets a NaN through). Read from
 * the bit pattern, which fast-math cannot fold (see subframe_mark_is_set()).
 */
static float
overlap_sample(const float* sample) {
    uint32_t bits;
    memcpy(&bits, sample, sizeof(bits));
    return ((bits & UINT32_C(0x7FFFFFFF)) < UINT32_C(0x7F800000)) ? *sample : 0.0f;
}

/* 53124.0f, the largest sample mbe_generate_noise_lcg() writes. */
#define LCG_LARGEST_SAMPLE_BITS UINT32_C(0x474F8400)

/*
 * A sample of the TIA-102.BABA rendering's noise overlap: as stored if it
 * lies in the range the generator writes, +0 to 53124, else 0. The test is of
 * that range, not of the generator's sequence: any value in it passes (0.5 or
 * a subnormal as well as the integers the generator writes). The library
 * leaves nothing else there: zeros (a fresh stream, the cold start) or the
 * generator's samples, and the subframe rendering's pulse train is cleared by
 * its mark before this reads it. A caller's state can hold anything, and a
 * huge finite sample (FLT_MAX) would overflow the transform of the noise
 * buffer into NaN. Read from the bit pattern: a negative value, -0 or a NaN
 * lies above the bound as an unsigned pattern, and fast-math cannot fold the
 * test.
 */
static float
noise_overlap_sample(const float* sample) {
    uint32_t bits;
    memcpy(&bits, sample, sizeof(bits));
    return (bits <= LCG_LARGEST_SAMPLE_BITS) ? *sample : 0.0f;
}

void
mbe_generate_noise_with_overlap(float* buffer, float* seed, float* overlap) {
    if (buffer == NULL || seed == NULL || overlap == NULL) {
        return;
    }
    if (*seed < 0.0f) {
        memset(buffer, 0, MBE_FFT_SIZE * sizeof(float));
        memset(overlap, 0, MBE_NOISE_OVERLAP * sizeof(float));
        *seed = noise_seed_pending ? (float)pending_noise_seed : MBE_LCG_DEFAULT_SEED;
        noise_seed_pending = 0;
        return;
    }
    /* What the subframe rendering left there is its pulse train, not noise. */
    if (subframe_mark_is_set(&overlap[MBE_SUBFRAME_STATE_SLOT])) {
        memset(overlap, 0, MBE_NOISE_OVERLAP * sizeof(float));
    }
    /* Copied first, as the buffers may overlap, then guarded in place. */
    memmove(buffer, overlap, MBE_NOISE_OVERLAP * sizeof(float));
    for (int i = 0; i < MBE_NOISE_OVERLAP; ++i) {
        buffer[i] = noise_overlap_sample(&buffer[i]);
    }
    mbe_generate_noise_lcg(buffer + MBE_NOISE_OVERLAP, MBE_FFT_SIZE - MBE_NOISE_OVERLAP, seed);
    memmove(overlap, buffer + MBE_FFT_SIZE - MBE_NOISE_OVERLAP, MBE_NOISE_OVERLAP * sizeof(float));
}

float
mbe_synthesisWindow(int n) {
    /* Annex I's taper samples, rounded separately to binary32. */
    static const float taper[51] = {0.00f, 0.02f, 0.04f, 0.06f, 0.08f, 0.10f, 0.12f, 0.14f, 0.16f, 0.18f, 0.20f,
                                    0.22f, 0.24f, 0.26f, 0.28f, 0.30f, 0.32f, 0.34f, 0.36f, 0.38f, 0.40f, 0.42f,
                                    0.44f, 0.46f, 0.48f, 0.50f, 0.52f, 0.54f, 0.56f, 0.58f, 0.60f, 0.62f, 0.64f,
                                    0.66f, 0.68f, 0.70f, 0.72f, 0.74f, 0.76f, 0.78f, 0.80f, 0.82f, 0.84f, 0.86f,
                                    0.88f, 0.90f, 0.92f, 0.94f, 0.96f, 0.98f, 1.00f};
    if (n <= -105 || n >= 105) {
        return 0.0f;
    }
    if (n < 0) {
        n = -n;
    }
    if (n <= 55) {
        return 1.0f;
    }
    return taper[105 - n];
}

void
mbe_wola_combine(float* output, const float* prevUw, const float* currUw, int N) {
    if (output == NULL || prevUw == NULL || currUw == NULL || N <= 0 || N > MBE_FFT_SIZE) {
        return;
    }
    for (int n = 0; n < N; ++n) {
        const float previous_window = mbe_synthesisWindow(n);
        const float current_window = mbe_synthesisWindow(n - N);
        const float weight = previous_window * previous_window + current_window * current_window;
        float sample = 0.0f;
        if (previous_window > 0.0f) {
            sample += previous_window * overlap_sample(&prevUw[128 + n]);
        }
        if (current_window > 0.0f) {
            sample += current_window * currUw[128 + n - N];
        }
        if (weight > 0.0f) {
            output[n] += sample / weight;
        }
    }
}

static int
valid_unvoiced_harmonics(const mbe_parms* mp) {
    return mp != NULL && mp->L >= 1 && mp->L <= 56;
}

static int
valid_unvoiced_model(const mbe_parms* mp) {
    if (!valid_unvoiced_harmonics(mp)) {
        return 0;
    }
    uint32_t bits;
    memcpy(&bits, &mp->w0, sizeof(bits));
    return bits <= UINT32_C(0x7f7fffff) || bits == UINT32_C(0x80000000);
}

static int
band_edge(float frequency) {
    if (frequency >= 128.0f) {
        return 128;
    }
    return (int)ceilf(frequency);
}

static float
band_power(const float* spectrum, int lower, int upper) {
    float power = 0.0f;
    for (int k = lower; k < upper; ++k) {
        const float real = spectrum[2u * (size_t)k];
        const float imag = k == 0 ? 0.0f : spectrum[2u * (size_t)k + 1u];
        power += real * real + imag * imag;
    }
    return power;
}

static void
shape_unvoiced(struct transform_storage* fft, const mbe_parms* mp) {
    memset(fft->shaped, 0, MBE_FFT_SIZE * sizeof(float));
    const float spacing = MBE_256_OVER_2PI * mp->w0;
    for (int l = 1; l <= mp->L; ++l) {
        if (mp->Vl[l] != 0) {
            continue;
        }
        const int lower = band_edge(((float)l - 0.5f) * spacing);
        const int upper = band_edge(((float)l + 0.5f) * spacing);
        const float power = band_power(fft->spectrum, lower, upper);
        if (upper <= lower || power <= 1.0e-10f) {
            continue;
        }
        const float scale = (MBE_UNVOICED_SCALE_COEFF * mp->Ml[l]) / sqrtf(power / (float)(upper - lower));
        for (int k = lower; k < upper; ++k) {
            fft->shaped[2u * (size_t)k] = fft->spectrum[2u * (size_t)k] * scale;
            if (k != 0) {
                fft->shaped[2u * (size_t)k + 1u] = fft->spectrum[2u * (size_t)k + 1u] * scale;
            }
        }
    }
}

uint32_t
mbe_dvsi_noise_next(uint32_t state) {
    return (MBE_DVSI_NOISE_MULTIPLIER * (state & 0xFFFFu) + MBE_DVSI_NOISE_INCREMENT) & 0xFFFFu;
}

uint32_t
mbe_dvsi_noise_skip(uint32_t state, int samples) {
    state &= 0xFFFFu;
    for (int i = 0; i < samples; ++i) {
        state = mbe_dvsi_noise_next(state);
    }
    return state;
}

/* Samples a frame draws: its own and one subframe more, which its own
 * subframe's window reaches. */
#define DVSI_FRAME_NOISE (MBE_VOICED_FRAME + MBE_SUBFRAME)

/* Lanes a frame's draw is spread over. x -> A x + C (mod 2^16) applied k times
 * is x -> A^k x + C (A^(k-1) + ... + 1), again mod 2^16, so a lane that holds
 * every k-th state can step k states at once, and the k lanes do not wait on
 * one another as the samples of one chain do. Unsigned 16-bit arithmetic gives
 * every state exactly. */
#define DVSI_NOISE_LANES 8
#if (DVSI_FRAME_NOISE % DVSI_NOISE_LANES) != 0
#error "a frame's noise samples must fill whole rounds of the generator's lanes"
#endif

uint32_t
mbe_dvsi_noise_frame(uint32_t state, float* noise) {
    uint16_t raw[DVSI_FRAME_NOISE];
    uint16_t lane[DVSI_NOISE_LANES] = {0};
    uint16_t multiplier = 1u;
    uint16_t increment = 0u;

    if (noise == NULL) {
        return mbe_dvsi_noise_skip(state, MBE_VOICED_FRAME);
    }
    /* The first round one state at a time, and with it the step that takes a
     * lane a whole round on. */
    for (int j = 0; j < DVSI_NOISE_LANES; ++j) {
        state = mbe_dvsi_noise_next(state);
        lane[j] = (uint16_t)state;
        increment = (uint16_t)((MBE_DVSI_NOISE_MULTIPLIER * increment) + MBE_DVSI_NOISE_INCREMENT);
        multiplier = (uint16_t)(MBE_DVSI_NOISE_MULTIPLIER * multiplier);
    }
    for (int i = 0; i < DVSI_FRAME_NOISE; i += DVSI_NOISE_LANES) {
        for (int j = 0; j < DVSI_NOISE_LANES; ++j) {
            raw[i + j] = lane[j];
            lane[j] = (uint16_t)(((uint32_t)multiplier * lane[j]) + increment);
        }
    }
    for (int i = 0; i < DVSI_FRAME_NOISE; ++i) {
        noise[i] = (float)(int16_t)raw[i];
    }
    return raw[MBE_VOICED_FRAME - 1];
}

/* The generator state a stream's noiseSeed holds. A negative value is a fresh
 * stream, which starts from 0 as every DVSI stream does (the thread seed of
 * mbe_setThreadRngSeed() is not used: DVSI's generator has none); anything
 * else that is not a 16-bit state restarts it likewise. The bit pattern is
 * read so that fast-math cannot fold the test. */
static uint32_t
dvsi_noise_state(const float* seed) {
    uint32_t bits;
    memcpy(&bits, seed, sizeof(bits));
    /* 65535.0f is 0x477FFF00: the largest state a float holds exactly. */
    return (bits <= UINT32_C(0x477FFF00)) ? (uint32_t)*seed : 0u;
}

static void
clear_subframe_tail(mbe_parms* mp) {
    memset(mp->previousUw, 0, sizeof(mp->previousUw));
}

void
mbe_dvsi_noise_skip_frame(mbe_parms* mp) {
    if (mp == NULL) {
        return;
    }
    mp->noiseSeed = (float)mbe_dvsi_noise_skip(dvsi_noise_state(&mp->noiseSeed), MBE_VOICED_FRAME);
    clear_subframe_tail(mp);
    mbe_subframe_state_adopt(mp);
}

static int
valid_subframe(const struct mbe_unvoiced_subframe* sub) {
    uint32_t bits;
    if (sub == NULL || sub->L < 1 || sub->L > 56) {
        return 0;
    }
    /* A positive, finite fundamental that is not subnormal (zero to the
     * arithmetic where the caller's environment flushes denormals). */
    memcpy(&bits, &sub->w0, sizeof(bits));
    return bits - UINT32_C(0x00800000) < UINT32_C(0x7F000000);
}

static int
subframe_band_edge(float frequency) {
    const int top = MBE_FFT_SIZE / 2;
    const float rounded = frequency + 0.5f;
    if (!(rounded >= 1.0f)) {
        return 0;
    }
    if (rounded >= (float)top) {
        return top;
    }
    /* 1 to 127; the bounds are restated for the analyzers, which do not
     * follow the float comparisons above into the conversion. */
    const int edge = (int)rounded;
    if (edge < 0) {
        return 0;
    }
    return (edge > top) ? top : edge;
}

/* Scale each band that carries noise against its own noise power and put it
 * through the output high-pass; a band's edges round to the nearest bin. The
 * second-order filter at 100 Hz and no cut: ProVoice's subframes, as before the
 * low-band change (shape_subframe_dvsi() is D-STAR's, P25's and rate 33's).
 * Kept apart from it, the body as it was: with the two in one loop GCC's
 * fast-math LTO build built ProVoice's arithmetic otherwise, and its samples
 * moved. */
static void
shape_subframe(mbe_fft_plan* plan, const struct mbe_unvoiced_subframe* sub) {
    struct transform_storage* fft = &plan->fft;
    const float spacing = MBE_256_OVER_2PI * sub->w0;
    memset(fft->shaped, 0, MBE_FFT_SIZE * sizeof(float));
    for (int l = 1; l <= sub->L; ++l) {
        const int lower = subframe_band_edge(((float)l - 0.5f) * spacing);
        const int upper = subframe_band_edge(((float)l + 0.5f) * spacing);
        if (!(sub->amplitude[l] > 0.0f) || upper <= lower) {
            continue;
        }
        const float power = band_power(fft->spectrum, lower, upper);
        if (power <= 1.0e-10f) {
            continue;
        }
        const float scale = sub->amplitude[l] / sqrtf(power / (float)(upper - lower));
        /* Bin 0 is real and the high-pass removes it. */
        for (int k = (lower == 0) ? 1 : lower; k < upper; ++k) {
            const float real = fft->spectrum[2u * (size_t)k] * scale;
            const float imag = fft->spectrum[2u * (size_t)k + 1u] * scale;
            const float filter_real = plan->output_filter[2u * (size_t)k];
            const float filter_imag = plan->output_filter[2u * (size_t)k + 1u];
            fft->shaped[2u * (size_t)k] = (real * filter_real) - (imag * filter_imag);
            fft->shaped[2u * (size_t)k + 1u] = (real * filter_imag) + (imag * filter_real);
        }
    }
}

/* The first bin the adaptive low cut keeps (mbe_low_band.h): the first whose
 * centre frequency, k 8000 / MBE_FFT_SIZE Hz (exact in float), is not under
 * the corner; 1 for no cut (bin 0 is real and the high-pass removes it). The
 * corner is one the renderer read (MBE_LOW_CUT_TRACK_MIN_HZ to
 * MBE_LOW_CUT_CEILING_HZ, from a stream's own tracker or a caller's stored
 * value) or 0, so the bin is 2 to 7 (50 Hz gives 2, 200 Hz 7) or 1; it starts
 * shape_subframe_dvsi()'s loop over a band no lower, and the loop stops at the
 * band's upper edge, at most MBE_FFT_SIZE / 2. Whatever the float held, the
 * result lies in 1 .. MBE_FFT_SIZE / 2 (the loop's own bound; a NaN compares
 * false and gives 1): a comparison of floats, so no conversion sees it. */
static int
first_kept_bin(float cut_hz) {
    int k = 1;
    while (k < MBE_FFT_SIZE / 2 && (float)k * (8000.0f / (float)MBE_FFT_SIZE) < cut_hz) {
        ++k;
    }
    return k;
}

/* shape_subframe() under DVSI's low band: DVSI's fixed high-pass (its table,
 * mbe_low_band_dvsi_gain(), mbe_low_band_dvsi_phase()), and the bins under the
 * adaptive low cut's corner (sub->cut_hz) left zero after the band's scale is
 * taken from its whole power, so the bins above keep the level they had. */
static void
shape_subframe_dvsi(mbe_fft_plan* plan, const struct mbe_unvoiced_subframe* sub) {
    struct transform_storage* fft = &plan->fft;
    const float spacing = MBE_256_OVER_2PI * sub->w0;
    const int first = first_kept_bin(sub->cut_hz);
    memset(fft->shaped, 0, MBE_FFT_SIZE * sizeof(float));
    for (int l = 1; l <= sub->L; ++l) {
        const int lower = subframe_band_edge(((float)l - 0.5f) * spacing);
        const int upper = subframe_band_edge(((float)l + 0.5f) * spacing);
        if (!(sub->amplitude[l] > 0.0f) || upper <= lower) {
            continue;
        }
        const float power = band_power(fft->spectrum, lower, upper);
        if (power <= 1.0e-10f) {
            continue;
        }
        const float scale = sub->amplitude[l] / sqrtf(power / (float)(upper - lower));
        for (int k = (lower < first) ? first : lower; k < upper; ++k) {
            const float real = fft->spectrum[2u * (size_t)k] * scale;
            const float imag = fft->spectrum[2u * (size_t)k + 1u] * scale;
            const float filter_real = plan->dvsi_output_filter[2u * (size_t)k];
            const float filter_imag = plan->dvsi_output_filter[2u * (size_t)k + 1u];
            fft->shaped[2u * (size_t)k] = (real * filter_real) - (imag * filter_imag);
            fft->shaped[2u * (size_t)k + 1u] = (real * filter_imag) + (imag * filter_real);
        }
    }
}

/* Rate 33's subframes: DVSI's shaping (shape_subframe_dvsi(), the analog
 * filter in each bin), then each bin up to the last band's upper edge times
 * the inverse of the filter over time that runs on the rate-33 output
 * (mbe_highpass_inverse()), so that the two in cascade give the analog
 * response; a bin the shaping left zero stays zero. A step of its own after
 * DVSI's, whose body and call stay as D-STAR's and P25's have them. */
static void
undo_highpass(mbe_fft_plan* plan, const struct mbe_unvoiced_subframe* sub) {
    struct transform_storage* fft = &plan->fft;
    const int top = subframe_band_edge(((float)sub->L + 0.5f) * (MBE_256_OVER_2PI * sub->w0));
    for (int k = 1; k < top; ++k) {
        const float real = fft->shaped[2u * (size_t)k];
        const float imag = fft->shaped[2u * (size_t)k + 1u];
        const float inverse_real = plan->dvsi_inverse_filter[2u * (size_t)k];
        const float inverse_imag = plan->dvsi_inverse_filter[2u * (size_t)k + 1u];
        fft->shaped[2u * (size_t)k] = (real * inverse_real) - (imag * inverse_imag);
        fft->shaped[2u * (size_t)k + 1u] = (real * inverse_imag) + (imag * inverse_real);
    }
}

/* One subframe: MBE_SUBFRAME_WINDOW noise samples in, as many windowed output samples out. */
static void
unvoiced_subframe(mbe_fft_plan* plan, const float* noise, const struct mbe_unvoiced_subframe* sub, float* out) {
    struct transform_storage* fft = &plan->fft;
    if (!valid_subframe(sub)) {
        memset(out, 0, MBE_SUBFRAME_WINDOW * sizeof(float));
        return;
    }
    for (int i = 0; i < MBE_SUBFRAME_WINDOW; ++i) {
        fft->time[i] = noise[i] * plan->subframe_window[i];
    }
    memset(fft->time + MBE_SUBFRAME_WINDOW, 0, (MBE_FFT_SIZE - MBE_SUBFRAME_WINDOW) * sizeof(float));
    pffft_transform_ordered(fft->setup, fft->time, fft->spectrum, fft->work, PFFFT_FORWARD);
    if (sub->dvsi_low_band) {
        shape_subframe_dvsi(plan, sub);
        if (sub->dvsi_low_band == MBE_LOW_BAND_DVSI_RATIO) {
            undo_highpass(plan, sub);
        }
    } else {
        shape_subframe(plan, sub);
    }
    pffft_transform_ordered(fft->setup, fft->shaped, fft->time, fft->work, PFFFT_BACKWARD);
    for (int i = 0; i < MBE_SUBFRAME_WINDOW; ++i) {
        out[i] = fft->time[i] * (1.0f / MBE_FFT_SIZE) * plan->subframe_window[i];
    }
}

void
mbe_synthesizeUnvoicedSubframes(float* output, mbe_parms* cur_mp, const mbe_parms* prev_mp, mbe_fft_plan* plan,
                                const struct mbe_unvoiced_subframe* mid, const struct mbe_unvoiced_subframe* own) {
    float noise[DVSI_FRAME_NOISE];
    float subframe[MBE_SUBFRAME_WINDOW];

    if (output == NULL || cur_mp == NULL || prev_mp == NULL || plan == NULL || mid == NULL || own == NULL) {
        return;
    }
    /* Output sample n of the frame is the state n + 1 steps on. */
    cur_mp->noiseSeed = (float)mbe_dvsi_noise_frame(dvsi_noise_state(&cur_mp->noiseSeed), noise);
    /* The last frame's own subframe plays out over the first half (read
     * before cur_mp's is written: a caller may pass one set as both), unless
     * the other rendering wrote that state: its overlap is not a subframe. */
    if (mbe_subframe_state_is_marked(prev_mp)) {
        for (int n = 0; n < MBE_SUBFRAME; ++n) {
            output[n] += overlap_sample(&prev_mp->previousUw[MBE_UNVOICED_TAIL_OFFSET + n]);
        }
    }
    /* Mid-frame subframe, centred on sample 80; then the frame's own, centred
     * on its end, whose second half the next frame plays. */
    unvoiced_subframe(plan, noise, mid, subframe);
    for (int n = 0; n < MBE_SUBFRAME_WINDOW; ++n) {
        output[n] += subframe[n];
    }
    unvoiced_subframe(plan, noise + MBE_SUBFRAME, own, subframe);
    for (int n = 0; n < MBE_SUBFRAME; ++n) {
        output[MBE_SUBFRAME + n] += subframe[n];
    }
    clear_subframe_tail(cur_mp);
    memcpy(cur_mp->previousUw + MBE_UNVOICED_TAIL_OFFSET, subframe + MBE_SUBFRAME, MBE_SUBFRAME * sizeof(float));
    mbe_subframe_state_adopt(cur_mp);
}

/* `subframe_overlap`: prev_mp's previousUw is the subframe rendering's, which
 * is one subframe's windowed half, not a transform output to window. */
static void
unvoiced_fft_with_noise(float* output, mbe_parms* cur_mp, const mbe_parms* prev_mp, mbe_fft_plan* plan,
                        const float* noise_buffer, int subframe_overlap) {
    static const float no_overlap[MBE_FFT_SIZE] = {0.0f};
    struct transform_storage* fft = &plan->fft;
    for (int i = 0; i < MBE_FFT_SIZE; ++i) {
        fft->time[i] = noise_buffer[i] * mbe_synthesisWindow(i - MBE_FFT_SIZE / 2);
    }
    pffft_transform_ordered(fft->setup, fft->time, fft->spectrum, fft->work, PFFFT_FORWARD);
    shape_unvoiced(fft, cur_mp);
    pffft_transform_ordered(fft->setup, fft->shaped, fft->time, fft->work, PFFFT_BACKWARD);
    for (int i = 0; i < MBE_FFT_SIZE; ++i) {
        fft->time[i] *= 1.0f / MBE_FFT_SIZE;
    }
    mbe_wola_combine(output, subframe_overlap ? no_overlap : prev_mp->previousUw, fft->time, 160);
    memcpy(cur_mp->previousUw, fft->time, sizeof(cur_mp->previousUw));
}

int
mbe_spec_frame_noise(float* noise, mbe_parms* cur_mp, const mbe_parms* prev_mp) {
    if (noise == NULL || cur_mp == NULL || prev_mp == NULL) {
        return 0;
    }
    /* Read before the draw, which replaces the mark where one state serves
     * as both frames. prev_mp itself is left as it is: a caller may render a
     * frame of its own from a codec path's state and go on with that path. */
    const int subframe_overlap = mbe_subframe_state_is_marked(prev_mp);
    /* What the subframe rendering left in cur_mp goes with its mark: the
     * pulse train in the draw, the overlap here, since a frame can be
     * rejected before it writes its own. */
    if (mbe_subframe_state_is_marked(cur_mp)) {
        memset(cur_mp->previousUw, 0, sizeof(cur_mp->previousUw));
    }
    mbe_generate_noise_with_overlap(noise, &cur_mp->noiseSeed, cur_mp->noiseOverlap);
    return subframe_overlap;
}

void
mbe_synthesizeUnvoicedFFTFrom(float* output, mbe_parms* cur_mp, const mbe_parms* prev_mp, mbe_fft_plan* plan,
                              const float* noise_buffer, int subframe_overlap) {
    if (output == NULL || !valid_unvoiced_model(cur_mp) || !valid_unvoiced_harmonics(prev_mp) || plan == NULL
        || noise_buffer == NULL) {
        return;
    }
    unvoiced_fft_with_noise(output, cur_mp, prev_mp, plan, noise_buffer, subframe_overlap);
}

void
mbe_synthesizeUnvoicedFFTWithNoise(float* output, mbe_parms* cur_mp, const mbe_parms* prev_mp, mbe_fft_plan* plan,
                                   const float* noise_buffer) {
    mbe_synthesizeUnvoicedFFTFrom(output, cur_mp, prev_mp, plan, noise_buffer, mbe_subframe_state_is_marked(prev_mp));
}

void
mbe_synthesizeUnvoicedFFT(float* output, mbe_parms* cur_mp, const mbe_parms* prev_mp, mbe_fft_plan* plan) {
    if (output == NULL || !valid_unvoiced_model(cur_mp) || !valid_unvoiced_harmonics(prev_mp) || plan == NULL) {
        return;
    }
    float noise[MBE_FFT_SIZE];
    const int subframe_overlap = mbe_spec_frame_noise(noise, cur_mp, prev_mp);
    unvoiced_fft_with_noise(output, cur_mp, prev_mp, plan, noise, subframe_overlap);
}
