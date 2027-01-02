// SPDX-License-Identifier: GPL-2.0-or-later
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 */

/**
 * @file
 * @brief MBE speech analysis for the encoders (private API).
 *
 * Pitch, per-harmonic voicing measures and spectral magnitudes following the
 * method of ANSI/TIA-102.BABA chapter 5, with the voicing-independent
 * magnitude estimate of US 5,701,390. All signals are on the 16-bit sample
 * scale the standard's thresholds assume.
 */
#ifndef MBELIB_NEO_INTERNAL_MBE_SPEECH_ANALYSIS_H
#define MBELIB_NEO_INTERNAL_MBE_SPEECH_ANALYSIS_H

#include "mbe_math.h"
#include "mbe_unvoiced_fft.h"

#define MBE_ANALYSIS_FRAME         160
#define MBE_ANALYSIS_PITCH_HALF    150 /* w_I spans -150..150 */
#define MBE_ANALYSIS_WR_HALF       110 /* w_R spans -110..110 */
#define MBE_ANALYSIS_LPF_HALF      10  /* pitch low-pass spans -10..10 */
/* Past samples kept so w_I plus the low-pass fit around the analysis centre,
 * one sample before the current frame: samples -161..159. */
#define MBE_ANALYSIS_HISTORY       (MBE_ANALYSIS_PITCH_HALF + MBE_ANALYSIS_LPF_HALF + 1)
#define MBE_ANALYSIS_BUFFER        (MBE_ANALYSIS_HISTORY + MBE_ANALYSIS_FRAME)
#define MBE_ANALYSIS_WTAB_STEPS    64 /* W_R samples per FFT bin, as eq (25) indexes it */
#define MBE_ANALYSIS_WTAB_BINS     7  /* |nu| below 7 bins covers every harmonic band */
#define MBE_ANALYSIS_WTAB_LEN      ((2 * MBE_ANALYSIS_WTAB_BINS * MBE_ANALYSIS_WTAB_STEPS) + 1)
#define MBE_ANALYSIS_PITCH_COUNT   217 /* P = 20, 20.5, ..., 128 */
#define MBE_ANALYSIS_HARMONICS     56
#define MBE_ANALYSIS_COLUMNS       8   /* 500 Hz voicing columns */
#define MBE_ANALYSIS_BANDS         12  /* three-harmonic voicing bands, eq (34) */
#define MBE_ANALYSIS_BINS          129 /* bins 0..128 of the 256-point analysis spectrum */
#define MBE_ANALYSIS_NOISE_WINDOWS 8   /* sub-windows of the noise minimum */

/** Constant tables, computed once per encoder context. */
struct mbe_analysis_tables {
    float w_i[(2 * MBE_ANALYSIS_PITCH_HALF) + 1];
    float w_r[(2 * MBE_ANALYSIS_WR_HALF) + 1];
    float lpf[(2 * MBE_ANALYSIS_LPF_HALF) + 1];
    float w_r_dtft[MBE_ANALYSIS_WTAB_LEN]; /* W_R(nu), nu in 1/64-bin steps */
    float w_i4_sum;                        /* sum of w_I^4 */
    float w_r_sum;                         /* W_R(0) */
    float w_r_sq_sum;                      /* sum of w_R^2 */
    float noise_cov[16];                   /* sum w_R^2 cos(2 pi d n / 256): white noise's bin covariance */
};

/** Noise-like frames of one kind, quiet or loud (mbe_speech_analysis.c, "Background noise"). */
struct mbe_analysis_noise {
    float min[MBE_ANALYSIS_NOISE_WINDOWS + 1][MBE_ANALYSIS_BINS]; /* sub-windows' minima, the open one first */
    float sum[MBE_ANALYSIS_NOISE_WINDOWS + 1][MBE_ANALYSIS_BINS]; /* and their sums */
    float lasting[MBE_ANALYSIS_BINS]; /* noise power estimate over all of them; quiet only */
    float recent[MBE_ANALYSIS_BINS];  /* and over the newest; 0 before ten frames */
    int count;                        /* noise-like frames in the open sub-window */
    int windows;                      /* finished sub-windows, at most 8 */
    int idle;                         /* frames since the last noise-like one */
};

/** Per-stream analysis state. */
struct mbe_analysis_state {
    float hp_in;                                      /* previous input of the eq (3) DC filter */
    float hp_out;                                     /* previous output of the eq (3) DC filter */
    float buf[MBE_ANALYSIS_BUFFER];                   /* DC-filtered samples; the newest frame at the end */
    float pitch_prev[2];                              /* look-back history P(-1), P(-2) */
    float error_prev[2];                              /* look-back history E(-1), E(-2) */
    int trusted;                                      /* previous frame gave a periodic pitch track */
    float xi_max;                                     /* eq (41) energy tracker */
    unsigned char columns_prev[MBE_ANALYSIS_COLUMNS]; /* last transmitted voicing per column */
    int voiced_prev;                                  /* the newest frame was speech with a voiced band */
    /* Background noise (mbe_speech_analysis.c, "Background noise"). */
    float gate_filter[6];                 /* states of the 100 Hz high-pass sections */
    float gate_buf[MBE_ANALYSIS_BUFFER];  /* buf high-passed at 100 Hz */
    float noise_power[MBE_ANALYSIS_BINS]; /* smoothed spectrum power */
    float noise_prev_total;               /* previous frame's total power */
    int noise_frames;                     /* frames analysed, saturating */
    struct mbe_analysis_noise noise_quiet;
    struct mbe_analysis_noise noise_loud;
};

/** The analysis window's spectrum, eq (29): bins 0..128 of the 256-point DFT. */
struct mbe_analysis_spectrum {
    float re[MBE_ANALYSIS_BINS];
    float im[MBE_ANALYSIS_BINS];
};

/** One frame's analysis. Arrays are indexed by harmonic number (1-based). */
struct mbe_analysis_result {
    float f0;                                           /* refined fundamental, cycles per sample */
    float pitch_error;                                  /* E at the tracked pitch */
    float error_before;                                 /* the same of the frame before */
    int harmonics;                                      /* harmonics below Nyquist at f0 */
    float magnitude[MBE_ANALYSIS_HARMONICS + 1];        /* voicing-independent M_l */
    float voiced_magnitude[MBE_ANALYSIS_HARMONICS + 1]; /* voiced M_l of eq (43) */
    float noise_magnitude[MBE_ANALYSIS_HARMONICS + 1];  /* unvoiced M_l of eq (44) */
    float fit_error[MBE_ANALYSIS_HARMONICS + 1];        /* normalized fit error D_l */
    float fit_energy[MBE_ANALYSIS_HARMONICS + 1];       /* sum |S_w(m)|^2 over the harmonic's band */
    float lasting_noise[MBE_ANALYSIS_HARMONICS + 1];    /* estimated lasting noise over the same bins */
    float recent_noise[MBE_ANALYSIS_HARMONICS + 1];     /* and recent noise */
    float noise_fit_error[MBE_ANALYSIS_HARMONICS + 1];  /* fit_error that white noise would give, expected */
    float energy_factor;                                /* M(xi) of eq (42) */
    int after_periodic;                                 /* the frame before had E up to 0.4 at about this pitch */
    int after_voiced;                                   /* the frame before was speech with a voiced band */
    struct mbe_analysis_spectrum spectrum;              /* the spectrum the harmonic measures were taken from */
};

void mbe_analysis_init_tables(struct mbe_analysis_tables* tables);
void mbe_analysis_reset(struct mbe_analysis_state* state);

/* DC-filter one frame (16-bit scale) into the history. */
void mbe_analysis_push(struct mbe_analysis_state* state, const float input[MBE_ANALYSIS_FRAME]);

/* Analyze the window centred one sample before the newest frame. Returns 0
 * or a negative MBE_STATUS_* value. */
int mbe_analysis_frame(const struct mbe_analysis_tables* tables, struct mbe_analysis_state* state, mbe_fft_plan* fft,
                       mbe_acf_plan* acf, struct mbe_analysis_result* result);

/*
 * The harmonic measures of an analysed frame taken again at fundamental f0
 * (cycles per sample) from the same spectrum: f0, harmonics, the magnitudes of
 * all three estimators, the fit errors and energies, and the background noise
 * over the new bands. pitch_error and energy_factor stay those of the tracked
 * pitch. state is only read, so this leaves the analysis state as it was; the
 * encoders use it to code a frame with no voiced band on a fixed grid.
 */
void mbe_analysis_measure_at(const struct mbe_analysis_tables* tables, const struct mbe_analysis_state* state, float f0,
                             struct mbe_analysis_result* result);

/*
 * Voicing threshold Theta(k, 0.1309) of eq (37) for 1-based column k, with
 * hysteresis from the previously transmitted column voicing, or 0 for every
 * column of a frame that does not pass the periodicity gate. The gate depends
 * on the frame before: E(P_I) at most 0.4 starts voicing, which below 68 Hz
 * also takes a frame before that passed 0.4 at about this pitch
 * (after_periodic); directly after a speech frame with any voiced band
 * (after_voiced) E(P_I) at most 0.6 keeps it going if it averages 0.4 or less
 * with that frame's (error_before)
 * (docs/dvsi-parity.md, "Encoder voicing over background noise").
 */
float mbe_analysis_column_threshold(const struct mbe_analysis_state* state, const struct mbe_analysis_result* result,
                                    int column);

/*
 * V/UV decisions of 5.2 for the three-harmonic bands of eq (34) over harmonics
 * 1..L: the band's fit error relative to its energy, eqs (35)-(36), against
 * Theta(k, omega0) of eq (37) at the analysed fundamental, with hysteresis
 * from prev (the previous frame's decisions, by band index). Writes and
 * returns K; harmonics beyond the analysed ones count as unvoiced.
 *
 * Eq (37) zeroes the threshold above the first band when E(P_I) > 0.5. Every
 * band passes one gate here instead, that of the 500 Hz columns: see
 * mbe_analysis_column_threshold().
 */
int mbe_analysis_band_voicing(const struct mbe_analysis_result* result, int L,
                              const unsigned char prev[MBE_ANALYSIS_BANDS], unsigned char bands[MBE_ANALYSIS_BANDS]);

/* Band (1-based) of harmonic l under eq (34): three harmonics per band, all
 * harmonics above the 36th in band 12. */
static inline int
mbe_analysis_band_of(int l) {
    return (l <= 36) ? (l + 2) / 3 : MBE_ANALYSIS_BANDS;
}

/* `length` samples of the DC-filtered history centred `offset` samples after
 * the analysis centre; offset + length / 2 must not exceed the newest frame. */
static inline const float*
mbe_analysis_span(const struct mbe_analysis_state* state, int length, int offset) {
    return state->buf + (MBE_ANALYSIS_HISTORY - 1) + offset - (length / 2);
}

/* The recent noise per bin (mbe_speech_analysis.c, "Background noise"): of loud noise while that counts, else of quiet. */
const float* mbe_analysis_recent_noise(const struct mbe_analysis_state* s);

/*
 * The largest fit error with which a frequency region may be voiced for the
 * background noise in it, applied to eq (37)'s threshold before the codecs
 * quantize their voicing. Sums over the region's harmonics (fit_energy
 * weights): energy (fit_energy), noise_error (noise_fit_error * fit_energy) and
 * the two noise estimates, lasting (lasting_noise) and recent (recent_noise). A
 * region that holds MBE_ANALYSIS_NOISE_MARGIN times an estimate is not limited
 * by it. The estimates lie 2 to 3.5 dB under the noise, so the margin is about
 * twice the noise.
 *
 * Under it the voicing test cannot tell noise from voice at low pitches: a
 * harmonic band spans few bins there, and noise itself fits. White noise leaves
 * a fit error of about 0.14 at 62 Hz, 0.28 at 90 Hz and 0.45 at 130 Hz,
 * against eq (37)'s threshold of 0.3 to 0.56. Where noise would fit to under
 * MBE_ANALYSIS_NOISE_FIT, nothing near the lasting noise is voiced, mains hum
 * included (#149). A voice near the recent noise has to fit clearly better than
 * noise would, to under MBE_ANALYSIS_NOISE_CAP of the error noise would leave
 * (#277); unvoicing there outright would cost speech that is no louder than the
 * noise. Where noise would leave under MBE_ANALYSIS_NOISE_LEAST, mostly below 85
 * Hz, the recent noise has no say: a clear voice can leave as much as that limit
 * would allow there, and an estimate that is wrong would mute it.
 * Judged over 500 Hz columns, whose sums are steady at any pitch.
 */
#define MBE_ANALYSIS_NOISE_MARGIN 4.0f
#define MBE_ANALYSIS_NOISE_FIT    0.3f
#define MBE_ANALYSIS_NOISE_CAP    0.4f
#define MBE_ANALYSIS_NOISE_LEAST  0.25f
#define MBE_ANALYSIS_NO_LIMIT     1.0f /* above every threshold of eq (37) */

static inline float
mbe_analysis_noise_limit(float energy, float noise_error, float lasting, float recent) {
    if (!(energy > 0.0f)) {
        return MBE_ANALYSIS_NO_LIMIT; /* nothing there to judge by */
    }
    /* Every product and the quotient is rounded to float by itself (those with 4 and 0.25 are exact), so that the same sums
     * give the same limit in every build. */
    if (energy < MBE_ANALYSIS_NOISE_MARGIN * lasting
        && noise_error < mbe_separate_product(MBE_ANALYSIS_NOISE_FIT, energy)) {
        return 0.0f;
    }
    if (energy < MBE_ANALYSIS_NOISE_MARGIN * recent && noise_error >= MBE_ANALYSIS_NOISE_LEAST * energy) {
        return mbe_separate_product(MBE_ANALYSIS_NOISE_CAP, mbe_separate_quotient(noise_error, energy));
    }
    return MBE_ANALYSIS_NO_LIMIT;
}

/*
 * Record that the newest frame was sent as speech and which of its `count` bands
 * the encoder voiced, for the next frame's after_voiced: D-STAR's columns as
 * sent, the band decisions of the other two (AMBE+2's before its V/UV codebook).
 * An encoder calls it once a speech frame is coded and not for a tone frame,
 * after which a voice has to start again.
 */
void mbe_analysis_commit_voiced(struct mbe_analysis_state* state, const unsigned char* bands, int count);

/* The same for D-STAR's columns, which are also kept for their hysteresis. */
void mbe_analysis_commit(struct mbe_analysis_state* state, const unsigned char columns[MBE_ANALYSIS_COLUMNS]);

#endif /* MBELIB_NEO_INTERNAL_MBE_SPEECH_ANALYSIS_H */
