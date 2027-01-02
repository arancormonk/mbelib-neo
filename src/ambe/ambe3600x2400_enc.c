// SPDX-License-Identifier: GPL-2.0-or-later AND ISC
/*
 * Copyright (C) 2026 Rhizomatica
 * Author: Rafael Diniz <rafael@rhizomatica.org>
 *
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 *
 * Portions from mbelib (https://github.com/szechyjs/mbelib), ISC license:
 * Copyright (C) 2010 mbelib Author
 * GPG Key ID: 0xEA5EFE2C (9E7A 5527 9CDC EBF7 BF1B  D772 4F98 E863 EA5E FE2C)
 * Permission notice and disclaimer: docs/upstream-mbelib-attribution.md
 */

/**
 * @file
 * @brief AMBE 3600x2400 (D-STAR DV) speech encoder.
 *
 * Performs the inverse of mbe_decodeAmbe2400Parms():
 *
 *  - Speech analysis (mbe_speech_analysis.c) follows the method of
 *    ANSI/TIA-102.BABA chapter 5: pitch from the E(P) error function with
 *    tracking and quarter-sample refinement, per-harmonic fit errors against
 *    the window spectrum, and voicing-independent spectral magnitudes
 *    (US 5,701,390).
 *  - Voicing is decided per 500 Hz column as soft decisions against the
 *    standard's frequency- and energy-dependent thresholds (US 8,595,002),
 *    then reduced to the four 1 kHz bits D-STAR transmits by an
 *    energy-weighted choice.
 *  - Every parameter is quantized against the exact pitch law, harmonic
 *    count, voicing rule (mbe_ambe2400_harmonic_voiced()) and tables the
 *    decoder dequantizes with (AmbePlusDg/AmbePlusPRBA24/AmbePlusPRBA58/
 *    AmbePlusHOCb5..b8), so the
 *    reconstructed frame is bit-compatible with this library's
 *    mbe_decodeAmbe2400Parms()/mbe_processAmbe3600x2400*() path and follows
 *    the D-STAR AMBE bit layout (interleave, scrambler and Golay parity
 *    cross-checked against the MMDVM tables). Reconstruction matches DVSI's
 *    AMBE-3000 D-STAR test vectors; on-air interoperability is not verified.
 *  - The six spectral vectors (b3..b8) start as the rows nearest their own
 *    targets and are then refined together against the amplitude-weighted
 *    error of the residual the decoder reconstructs (ambe_enc_search.c).
 *  - The prediction state (log2Ml, gamma) is advanced with the
 *    QUANTIZED values, mirroring the decoder state so the encoder and
 *    decoder never drift apart.
 *
 * As from DVSI's encoder, quiet and silent input is coded as low-level voice
 * rather than as a silence frame, and the decoded level follows the input
 * level (there is no AGC). DTMF, call-progress and single tones are sent as
 * tone frames (b0 126) in the layout DVSI's encoder uses. On every DTMF,
 * single, alert and call-progress vector, DVSI's D-STAR encoder sends a tone
 * frame exactly where its rate-33 encoder does, with the same tone, and sends
 * KNOX tones as voice; so the AMBE+2 encoder's detector (mbe_tone_detect.c)
 * decides here too.
 */

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "ambe3600x2400_const.h"
#include "ambe3600x2400_internal.h"
#include "ambe_encoder.h"
#include "mbe_encoder.h"
#include "mbe_result.h"
#include "mbe_speech_analysis.h"
#include "mbe_tone.h"
#include "mbe_tone_detect.h"
#include "mbe_validation.h"
#include "mbelib-neo/mbelib.h"

/*
 * Level: AMBE2400_ENC_MAG_SCALE maps the analysis magnitudes (A/2 for a
 * sinusoid of amplitude A on the 16-bit scale) into the codec's log2 amplitude
 * domain. DVSI's encoder keeps the input level: across its D-STAR test vectors
 * (-2 to -63 dBFS active level) its bits decode at the input level within
 * about 1 dB. The scale is the median, over the development vectors, of the
 * level that puts our encoding at DVSI's encoding of the same input, both
 * decoded by this library; the validation vectors then sit within about
 * 1 dB of DVSI's. It was re-derived so (from 1.02) with the joint choice of the
 * spectral vectors (ambe_enc_search.c), which fits the peaks better and so
 * raised the decoded level (docs/dvsi-parity.md, "Joint choice of the AMBE
 * spectral vectors"). That median rests on the decoder it was measured with:
 * DVSI's low band (docs/dvsi-parity.md, "DVSI's low band") moved it from
 * -0.0004 dB on the decoder before it to +0.0292 dB on the decoder with it.
 * The scale was left as it is (changing it changes the encoder's bits); no
 * measurement here says which scale is now best.
 * Measured again with DVSI's block lengths at 20 harmonics
 * (docs/dvsi-parity.md, "AMBE block lengths at 20 harmonics"), both encodings
 * decoded by that change's decoder: the development median +0.0316 dB (+0.0346
 * for the branch point's encodings under the same decoder, +0.0292 under the
 * branch point's own); the change moved it by -0.0029 dB, under the scale's
 * precision, and the scale stays.
 * Re-derived (from 1.075) with D-STAR's gain levels at odd indices
 * (docs/dvsi-parity.md, "D-STAR gain"), which this encoder quantizes against:
 * on the decoder with those levels, decoding both encodings, the development
 * median was +0.2244 dB at 1.075, and -0.0316, +0.0004 and +0.0321 dB at
 * 1.040, 1.045 and 1.050 (the scoreboard's encoder.vs_dvsi_bits.level_offset_db,
 * the 20 development vectors, aligned freely); 1.045 puts it nearest 0.
 * Encoder output is not bit-identical across builds: the analysis's floats
 * differ in their last places between builds (fast-math, x87), so a frame
 * whose gain target lies within those differences of a midpoint between two
 * levels can go out as either neighbour (the gain index decision itself is
 * pinned, mbe_ambe2400_enc_quantize_gain()); so can any other quantized field
 * near its own decision boundary.
 */
#define AMBE2400_ENC_MAG_SCALE 1.045f

/* Caller-owned encoder state: one context per stream. The analysis tables
 * are computed once at allocation and kept across resets. */
struct mbe_ambe2400_encoder {
    struct mbe_encoder_frontend fe;
    struct mbe_tone_tracker tones;
};

static const struct ambe_enc_tables ambe2400_enc_tables = {
    .dg = AmbePlusDg,
    .dg_count = 64,
    .dg_scale = MBE_AMBE2400_GAIN_SCALE,
    .dg_offset = MBE_AMBE2400_GAIN_OFFSET,
    .dg_history = 0.0f,
    .prba24 = AmbePlusPRBA24,
    .prba58 = AmbePlusPRBA58,
    .hoc = {AmbePlusHOCb5, AmbePlusHOCb6, AmbePlusHOCb7, AmbePlusHOCb8},
    .hoc_rows = {16, 16, 16, 16},
    .hoc_step = {1, 1, 1, 2}, /* block 4 carries only bits 3..1 */
    .lmprbl = AmbePlusLmprbl,
    .rho = MBE_AMBE2400_PREDICTION_RHO,
    .fit_floor_gain = 1,
};

const struct ambe_enc_tables*
mbe_ambe2400_enc_tables(void) {
    return &ambe2400_enc_tables;
}

void
mbe_ambe2400EncoderReset(mbe_ambe2400_encoder* enc) {
    if (enc == NULL) {
        return;
    }
    mbe_encoder_frontend_reset(&enc->fe);
    mbe_tone_tracker_reset(&enc->tones);
}

mbe_ambe2400_encoder*
mbe_ambe2400EncoderAlloc(void) {
    mbe_ambe2400_encoder* enc = calloc(1, sizeof(*enc));
    if (enc == NULL) {
        return NULL;
    }
    if (mbe_encoder_frontend_open(&enc->fe) != 0) {
        free(enc);
        return NULL;
    }
    mbe_tone_tracker_reset(&enc->tones);
    return enc;
}

void
mbe_ambe2400EncoderFree(mbe_ambe2400_encoder* enc) {
    if (enc != NULL) {
        mbe_encoder_frontend_close(&enc->fe);
        free(enc);
    }
}

static void
ambe2400_enc_quantize_pitch(struct ambe_enc_frame* q, float f0) {
    q->b[0] = (int)lroundf(((MBE_AMBE2400_LOG2_F0_OFFSET - log2f(f0)) / MBE_AMBE2400_LOG2_F0_SLOPE) - 0.5f);
    if (q->b[0] < 0) {
        q->b[0] = 0;
    }
    /* DVSI's encoder sends no voice frame above b0 123, and its decoder plays 125 as a lost frame. */
    if (q->b[0] > MBE_AMBE2400_MAX_VOICE_B0) {
        q->b[0] = MBE_AMBE2400_MAX_VOICE_B0;
    }

    q->f0q = mbe_ambe2400_f0(q->b[0]);
    q->L = mbe_ambe2400_harmonic_count(q->f0q);
}

/* The decoder's 500 Hz column for harmonic l at the transmitted pitch. */
static int
ambe2400_enc_column(const struct ambe_enc_frame* q, int l) {
    int jl = (int)((float)l * 16.0f * q->f0q);
    return (jl > 7) ? 7 : jl;
}

/* US 8,595,002 eq [3]: soft voicing from the energy-weighted fit error. */
static float
ambe2400_enc_soft_voicing(float energy, float error, float threshold) {
    if (energy <= 0.0f || threshold <= 0.0f) {
        return 0.0f;
    }
    if (error <= 0.0f) {
        return 1.0f;
    }
    float lv = 0.5f * (1.0f - log2f(error / (threshold * energy)));
    if (lv < 0.0f) {
        return 0.0f;
    }
    return (lv > 1.0f) ? 1.0f : lv;
}

/*
 * V/UV: soft voicing per 500 Hz column, then the four 1 kHz bits D-STAR sends
 * (each covers two columns) by the energy-weighted squared error of
 * US 8,595,002. Columns follow the decoder's floor(16 l f0) assignment, so a
 * decision lands on the harmonics it was measured from; ties and empty bands
 * are unvoiced. A column near the background noise is scored against the
 * limit the noise leaves it (mbe_analysis_noise_limit()); a 1 kHz bit still
 * voices such a column when the other one outweighs it.
 */
static void
ambe2400_enc_voicing(struct ambe_enc_frame* q, const struct mbe_analysis_state* state,
                     const struct mbe_analysis_result* res, unsigned char columns[MBE_ANALYSIS_COLUMNS]) {
    float energy[MBE_ANALYSIS_COLUMNS] = {0};
    float error[MBE_ANALYSIS_COLUMNS] = {0};
    float band_energy[MBE_ANALYSIS_COLUMNS] = {0};
    float lasting[MBE_ANALYSIS_COLUMNS] = {0};
    float recent[MBE_ANALYSIS_COLUMNS] = {0};
    float noise_error[MBE_ANALYSIS_COLUMNS] = {0};
    float lv[MBE_ANALYSIS_COLUMNS];
    for (int l = 1; l <= q->L && l <= res->harmonics; l++) {
        int column = ambe2400_enc_column(q, l);
        float e = res->magnitude[l] * res->magnitude[l];
        energy[column] += e;
        error[column] += res->fit_error[l] * e;
        band_energy[column] += res->fit_energy[l];
        lasting[column] += res->lasting_noise[l];
        recent[column] += res->recent_noise[l];
        noise_error[column] += res->noise_fit_error[l] * res->fit_energy[l];
    }
    for (int k = 0; k < MBE_ANALYSIS_COLUMNS; k++) {
        const float threshold = fminf(mbe_analysis_column_threshold(state, res, k + 1),
                                      mbe_analysis_noise_limit(band_energy[k], noise_error[k], lasting[k], recent[k]));
        lv[k] = ambe2400_enc_soft_voicing(energy[k], error[k], threshold);
    }
    q->b[1] = 0;
    for (int bit = 0; bit < 4; bit++) {
        int c0 = 2 * bit;
        int c1 = c0 + 1;
        float voiced_cost =
            (energy[c0] * (1.0f - lv[c0]) * (1.0f - lv[c0])) + (energy[c1] * (1.0f - lv[c1]) * (1.0f - lv[c1]));
        float unvoiced_cost = (energy[c0] * lv[c0] * lv[c0]) + (energy[c1] * lv[c1] * lv[c1]);
        int voiced = (energy[c0] + energy[c1] > 0.0f) && (voiced_cost < unvoiced_cost);
        columns[c0] = (unsigned char)voiced;
        columns[c1] = (unsigned char)voiced;
        q->b[1] |= voiced << (3 - bit);
    }
}

/*
 * A frame sent with no voiced band (b1 0) carries one fixed pitch code, b0 123
 * (56 harmonics), instead of the tracked pitch, and its magnitudes are measured
 * on that code's harmonic grid. This library's decoder reads the pitch code
 * of such a frame: b0 64..119 end the voicing of the frame before where the
 * frame starts (some carry their pitch into the next voiced frame), any other
 * code lets that voicing last through the frame's first 10 ms in the bands
 * whose 500 Hz column, or the column 250 Hz higher, it covers; DVSI's decoder is inferred to read b0 123 so from other codes outside
 * that range (a ThumbDV plays b0 120..123 at b1 0 as low-pitch voice, #106, but
 * whether b0 123 lets the voicing of the frame before last through its first
 * 10 ms has not been measured on hardware). The tracked pitch of noise is
 * arbitrary, so it said either at random; b0 123 always says
 * the latter, and the finest grid D-STAR sends codes the noise best
 * (docs/dvsi-parity.md, "Encoder pitch code of unvoiced frames").
 */
#define AMBE2400_ENC_UNVOICED_B0 MBE_AMBE2400_MAX_VOICE_B0

static void
ambe2400_enc_unvoiced_grid(const struct mbe_encoder_frontend* fe, struct ambe_enc_frame* q,
                           struct mbe_analysis_result* res) {
    if (q->b[1] != 0) {
        return;
    }
    q->b[0] = AMBE2400_ENC_UNVOICED_B0;
    q->f0q = mbe_ambe2400_f0(q->b[0]);
    q->L = mbe_ambe2400_harmonic_count(q->f0q);
    mbe_analysis_measure_at(&fe->tables, &fe->analysis, q->f0q, res);
}

static void
ambe2400_enc_magnitudes(struct ambe_enc_frame* q, const struct mbe_analysis_result* res) {
    for (int l = 1; l <= q->L; l++) {
        q->a[l] = log2f((res->magnitude[l] * AMBE2400_ENC_MAG_SCALE) + 1e-12f);
    }
    ambe_enc_mean_amplitude(q);
}

static void
ambe2400_enc_reconstruct_coefficients(struct ambe_enc_frame* q) {
    float Ri_q[9];
    mbe_ambe2400_reconstruct_prba(q->b[3], q->b[4], Ri_q);
    mbe_ambe2400_reconstruct_cik(Ri_q, q->b + 5, q->Ji, q->Cik_q);
}

static void
ambe2400_enc_pack(const struct ambe_enc_frame* q, char ambe_d[49]) {
    /* Pack the 49-bit AMBE word */
    memset(ambe_d, 0, 49);
    for (int i = 0; i < 6; i++) {
        ambe_d[i] = (char)((q->b[0] >> (6 - i)) & 1);
    }
    ambe_d[48] = (char)(q->b[0] & 1);

    ambe_d[38] = (char)((q->b[1] >> 3) & 1);
    ambe_d[39] = (char)((q->b[1] >> 2) & 1);
    ambe_d[40] = (char)((q->b[1] >> 1) & 1);
    ambe_d[41] = (char)(q->b[1] & 1);

    ambe_d[6] = (char)((q->b[2] >> 5) & 1);
    ambe_d[7] = (char)((q->b[2] >> 4) & 1);
    ambe_d[8] = (char)((q->b[2] >> 3) & 1);
    ambe_d[9] = (char)((q->b[2] >> 2) & 1);
    ambe_d[42] = (char)((q->b[2] >> 1) & 1);
    ambe_d[43] = (char)(q->b[2] & 1);

    ambe_d[10] = (char)((q->b[3] >> 8) & 1);
    ambe_d[11] = (char)((q->b[3] >> 7) & 1);
    ambe_d[12] = (char)((q->b[3] >> 6) & 1);
    ambe_d[13] = (char)((q->b[3] >> 5) & 1);
    ambe_d[14] = (char)((q->b[3] >> 4) & 1);
    ambe_d[15] = (char)((q->b[3] >> 3) & 1);
    ambe_d[16] = (char)((q->b[3] >> 2) & 1);
    ambe_d[44] = (char)((q->b[3] >> 1) & 1);
    ambe_d[45] = (char)(q->b[3] & 1);

    ambe_d[17] = (char)((q->b[4] >> 6) & 1);
    ambe_d[18] = (char)((q->b[4] >> 5) & 1);
    ambe_d[19] = (char)((q->b[4] >> 4) & 1);
    ambe_d[20] = (char)((q->b[4] >> 3) & 1);
    ambe_d[21] = (char)((q->b[4] >> 2) & 1);
    ambe_d[46] = (char)((q->b[4] >> 1) & 1);
    ambe_d[47] = (char)(q->b[4] & 1);

    ambe_d[22] = (char)((q->b[5] >> 3) & 1);
    ambe_d[23] = (char)((q->b[5] >> 2) & 1);
    ambe_d[25] = (char)((q->b[5] >> 1) & 1);
    ambe_d[26] = (char)(q->b[5] & 1);

    ambe_d[27] = (char)((q->b[6] >> 3) & 1);
    ambe_d[28] = (char)((q->b[6] >> 2) & 1);
    ambe_d[29] = (char)((q->b[6] >> 1) & 1);
    ambe_d[30] = (char)(q->b[6] & 1);

    ambe_d[31] = (char)((q->b[7] >> 3) & 1);
    ambe_d[32] = (char)((q->b[7] >> 2) & 1);
    ambe_d[33] = (char)((q->b[7] >> 1) & 1);
    ambe_d[34] = (char)(q->b[7] & 1);

    ambe_d[35] = (char)((q->b[8] >> 3) & 1);
    ambe_d[36] = (char)((q->b[8] >> 2) & 1);
    ambe_d[37] = (char)((q->b[8] >> 1) & 1);

    /* ambe_d[24] is the spare bit; filled by the FEC layer below. */
}

static void
ambe2400_enc_fill_parms(const struct ambe_enc_frame* q, mbe_parms* cur_mp) {
    /* Write quantized parameters to cur_mp (decoder-equivalent state): the
     * pitch the decoder stores for the code, the one it plays (the analysis
     * and the voicing read the code's nominal f0q). */
    float nominal;
    mbe_ambe2400_code_pitch(q->b[0], &nominal, &cur_mp->w0);
    cur_mp->L = q->L;
    cur_mp->K = 0;
    cur_mp->mutingThreshold = MBE_MUTING_THRESHOLD_AMBE;
    for (int l = 1; l <= q->L; l++) {
        cur_mp->Vl[l] = mbe_ambe2400_harmonic_voiced(q->b[1], l, q->f0q);
        if (cur_mp->Vl[l] == 1) {
            cur_mp->K++;
        }
    }
    cur_mp->gamma = q->gamma_q;
}

/*
 * 0.5 log2(L) for L 0..56 (0 unused), as floats: glibc's log2f() of each
 * whole L, correctly rounded, times 0.5. A table, so the decision below does
 * not depend on the platform's libm. test_dstar_gain_table checks it, through
 * mbe_ambe2400_enc_half_log2(), against the double log2() rounded to float in
 * every build, and against 0.5f * log2f((float)L) by bits under glibc (within
 * one float step elsewhere).
 */
static const float ambe2400_half_log2_L[57] = {
    0.0f,        0.0f,        0.5f,        0.792481244f, 1.0f,        1.16096401f, 1.2924813f,  1.40367746f,
    1.5f,        1.58496249f, 1.66096401f, 1.72971582f,  1.7924813f,  1.85021985f, 1.90367746f, 1.95344532f,
    2.0f,        2.04373145f, 2.08496261f, 2.12396383f,  2.16096401f, 2.19615865f, 2.22971582f, 2.26178098f,
    2.29248118f, 2.32192802f, 2.35021996f, 2.37744379f,  2.40367746f, 2.4289906f,  2.4534452f,  2.47709823f,
    2.5f,        2.52219701f, 2.54373145f, 2.56464148f,  2.58496261f, 2.60472679f, 2.62396383f, 2.64270115f,
    2.66096401f, 2.67877603f, 2.69615865f, 2.71313238f,  2.72971582f, 2.74592662f, 2.76178098f, 2.7772944f,
    2.79248118f, 2.80735493f, 2.82192802f, 2.83621264f,  2.85021996f, 2.86396027f, 2.87744379f, 2.89067984f,
    2.90367746f};

/* x stored as a float: under x87 excess precision a value's extra bits are
 * dropped here, and under fast-math no arithmetic is reassociated across it. */
static float
ambe2400_stored(float x) {
    volatile float stored = x;
    return stored;
}

/*
 * D-STAR's gain index, decided alike in every build for the same mean_a, L and
 * gamma(-1). ambe_enc_quantize_gain() (shared with AMBE+2, ambe_encoder.c)
 * compares float errors that x87 keeps in extended precision and fast-math may
 * reorder, so at a midpoint between two levels builds have sent either
 * neighbour (the 62/63 midpoint, new with the gain levels at odd indices,
 * among them). Here the target is formed as that function forms it in IEEE
 * float arithmetic, every step stored to a float, and the nearest level found
 * by errors that are exact in binary64 (the difference of two floats in the
 * table's range), ties to the lower index as the shared loop's strict < has
 * it. Decided by rule on the target's bit pattern: a NaN gives index 0 (the
 * shared loop in an IEEE build: no error compares lower than its start); a
 * negative target, -0 included, index 0; one above the last level, +infinity
 * included, 63 (the nearest level). The public encoder cannot form a NaN or
 * an infinite target: it rejects non-finite samples and a history beyond
 * +-2^20, and its log2 magnitudes are bounded. mean_a itself comes out of an
 * analysis whose floats can differ in their last places between builds, so a
 * frame within those differences of a midpoint can still go out as either
 * neighbour; this pins the decision, not its input.
 */
static int
ambe2400_enc_pinned_gain_index(float mean_a, int L, float prev_gamma) {
    const struct ambe_enc_tables* t = &ambe2400_enc_tables;
    const int count = mbe_clamp_harmonic_count(L);
    const float gamma_raw = ambe2400_stored(mean_a + ambe2400_half_log2_L[count]);
    const float base = ambe2400_stored(t->dg_offset + ambe2400_stored(t->dg_history * prev_gamma));
    const float target = ambe2400_stored(ambe2400_stored(gamma_raw - base) / t->dg_scale);
    uint32_t bits;
    memcpy(&bits, &target, sizeof(bits));
    if ((bits & 0x7FFFFFFFu) > 0x7F800000u || (bits & 0x80000000u) != 0u) {
        return 0; /* a NaN; a negative target */
    }
    const double x = (double)target;
    if ((bits >= 0x7F800000u) || x >= (double)t->dg[t->dg_count - 1]) {
        return t->dg_count - 1;
    }
    int best = 0;
    double best_err = x - (double)t->dg[0];
    for (int c = 1; c < t->dg_count; c++) {
        const double d = (double)t->dg[c] - x;
        const double err = (d < 0.0) ? -d : d;
        if (err < best_err) {
            best_err = err;
            best = c;
        }
    }
    return best;
}

float
mbe_ambe2400_enc_half_log2(int L) {
    return ambe2400_half_log2_L[mbe_clamp_harmonic_count(L)];
}

void
mbe_ambe2400_enc_quantize_gain(struct ambe_enc_frame* q, const mbe_parms* prev_mp) {
    const float mean_a = q->mean_a;
    ambe_enc_quantize_gain(q, &ambe2400_enc_tables, prev_mp);
    const int pinned = ambe2400_enc_pinned_gain_index(mean_a, q->L, prev_mp->gamma);
    if (pinned != q->b[2]) {
        /* gamma_q as ambe_enc_quantize_gain() forms it, from the pinned index. */
        const float base = ambe2400_enc_tables.dg_offset + (ambe2400_enc_tables.dg_history * prev_mp->gamma);
        q->b[2] = pinned;
        q->gamma_q = (ambe2400_enc_tables.dg_scale * ambe2400_enc_tables.dg[pinned]) + base;
    }
}

/* Quantize an analysed voice frame, reconstruct its predictor state, and pack
 * 49 bits. */
static int
ambe2400_encode_voice(mbe_ambe2400_encoder* enc, struct mbe_analysis_result* res, char ambe_d[49], mbe_parms* cur_mp,
                      const mbe_parms* prev_mp) {
    struct ambe_enc_frame q = {0};
    unsigned char columns[MBE_ANALYSIS_COLUMNS];
    /* Predict from the history the decoder predicts from; the caller's
     * predictor is not changed. */
    mbe_parms prediction_prev = *prev_mp;
    mbe_ambe2400_resolve_history(&prediction_prev);
    q.cache = mbe_ambe2400_get_dct_cache();
    ambe2400_enc_quantize_pitch(&q, res->f0);
    ambe2400_enc_voicing(&q, &enc->fe.analysis, res, columns);
    ambe2400_enc_unvoiced_grid(&enc->fe, &q, res);
    ambe2400_enc_magnitudes(&q, res);
    mbe_ambe2400_enc_quantize_gain(&q, &prediction_prev);
    ambe_enc_prediction(&q, &ambe2400_enc_tables, &prediction_prev);
    ambe_enc_quantize_residual(&q, &ambe2400_enc_tables);
    ambe2400_enc_reconstruct_coefficients(&q);
    mbe_ambe2400_inverse_dct_tl(q.Cik_q, q.Ji, q.Tl_q);
    ambe2400_enc_pack(&q, ambe_d);
    ambe2400_enc_fill_parms(&q, cur_mp);
    /* The decoder's frame mark for these bits, replacing the caller's. */
    mbe_ambe2400_mark_unvoiced_pitch(cur_mp, q.b[0]);
    mbe_ambe2400_update_spectral_amplitudes(cur_mp, &prediction_prev, q.Tl_q,
                                            MBE_AMBE2400_UNVOICED_SCALE / sqrtf(cur_mp->w0));
    /* A voice model's word, as the staged decode leaves it: nothing of the
     * caller's earlier frames (a held tone, its mute and history bits). */
    cur_mp->Vl[0] = 0;
    if (!mbe_encoder_model_valid(cur_mp)) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    mbe_analysis_commit(&enc->fe.analysis, columns);
    return 0;
}

/*
 * The D-STAR index of a TIA-102.BABA-1 Table 9 tone: the index of the same
 * frequencies under mbe_tone_lookup_dstar_freqs() (single tones keep theirs,
 * DTMF 128 + 4 * column + row, call progress 144..147), or -1 for a KNOX
 * tone, which DVSI's D-STAR encoder sends as voice.
 */
static int
ambe2400_enc_tone_index(int tone_id) {
    float f1, f2;
    if (tone_id <= 122) {
        return tone_id;
    }
    if (!mbe_tone_lookup_freqs(tone_id, &f1, &f2)) {
        return -1;
    }
    for (int index = 128; index <= 147; index++) {
        float g1, g2;
        if (mbe_tone_lookup_dstar_freqs(index, &g1, &g2) && fabsf(fminf(f1, f2) - fminf(g1, g2)) < 0.5f
            && fabsf(fmaxf(f1, f2) - fmaxf(g1, g2)) < 0.5f) {
            return index;
        }
    }
    return -1;
}

/* The 8-bit volume for a component amplitude (peak, 16-bit scale), from the
 * inverse of the level law the decoder plays D-STAR tone frames with
 * (mbe_tone_dstar_level_db). DVSI's encoder sends half a step more: on its
 * D-STAR tone vectors this rounding gives DVSI's volume on 88% of the tone
 * frames both send and is within one step on 97%. At least 1, so a detected
 * tone is never sent at the inaudible volume 0. */
static int
ambe2400_enc_tone_volume(float amplitude) {
    double rms_db = 20.0 * log10(fmax((double)amplitude, 1e-3) / (M_SQRT2 * 32768.0));
    long volume = lround(255.5 + ((rms_db - MBE_TONE_DSTAR_DB_AT_VOL255) / MBE_TONE_DSTAR_DB_PER_STEP));
    return (int)((volume < 1) ? 1 : ((volume > 255) ? 255 : volume));
}

/* b0 126 (bits 0..5 set, bit 48 clear), the tone index and the volume, every
 * other bit zero, as from DVSI's encoder. */
static void
ambe2400_enc_pack_tone(int index, int volume, char ambe_d[49]) {
    memset(ambe_d, 0, 49);
    for (int i = 0; i < 6; i++) {
        ambe_d[i] = 1;
    }
    mbe_ambe2400_set_tone_index(ambe_d, index);
    mbe_tone_dstar_set_volume(ambe_d, volume);
}

/* Pack a tone frame for a tone D-STAR can carry. Returns 1 for a tone frame,
 * 0 for voice, or a negative MBE_STATUS_* value from the FFT. */
static int
ambe2400_encode_tone(mbe_ambe2400_encoder* enc, char ambe_d[49]) {
    struct mbe_tone_detection tone;
    int status = mbe_tone_track(&enc->tones, enc->fe.fft,
                                mbe_analysis_span(&enc->fe.analysis, MBE_TONE_SPAN, MBE_TONE_OFFSET), &tone);
    if (status <= 0) {
        return status;
    }
    int index = ambe2400_enc_tone_index(tone.id);
    if (index < 0) {
        return 0;
    }
    ambe2400_enc_pack_tone(index, ambe2400_enc_tone_volume(tone.amplitude), ambe_d);
    return 1;
}

static int
ambe2400_encode(mbe_ambe2400_encoder* enc, const float* samples, char ambe_d[49], mbe_parms* cur_mp,
                const mbe_parms* prev_mp) {
    struct mbe_analysis_result res;
    int status = mbe_encoder_frontend_analyze(&enc->fe, samples, &res);
    if (status < 0) {
        return status;
    }
    status = ambe2400_encode_tone(enc, ambe_d);
    if (status < 0) {
        return status;
    }
    if (status > 0) {
        /* The decoder keeps its prediction history across a tone frame;
         * cur_mp mirrors that. */
        *cur_mp = *prev_mp;
        return mbe_encoder_model_valid(cur_mp) ? 0 : MBE_STATUS_INVALID_ARGUMENT;
    }
    return ambe2400_encode_voice(enc, &res, ambe_d, cur_mp, prev_mp);
}

int
mbe_encodeAmbe2400Parms(mbe_ambe2400_encoder* enc, const float* samples, char ambe_d[49], mbe_parms* cur_mp,
                        const mbe_parms* prev_mp) {
    if (enc == NULL || samples == NULL || ambe_d == NULL || cur_mp == NULL || prev_mp == NULL
        || !mbe_encoder_samples_valid(samples) || !mbe_encoder_history_valid(prev_mp)) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    /* A frame that fails (a history whose model would overflow) leaves no trace. */
    enc->fe.saved = enc->fe.analysis;
    const struct mbe_tone_tracker saved_tones = enc->tones;
    mbe_parms out = *cur_mp;
    int status = ambe2400_encode(enc, samples, ambe_d, &out, prev_mp);
    if (status < 0) {
        enc->fe.analysis = enc->fe.saved;
        enc->tones = saved_tones;
        return status;
    }
    *cur_mp = out;
    return 0;
}

/**
 * @brief Encode 160 samples (20 ms, 8 kHz) of 16-bit PCM into AMBE 2400
 *        parameter bits.
 *
 * @see mbe_encodeAmbe2400Parms for details.
 */
int
mbe_encodeAmbe2400ParmsShort(mbe_ambe2400_encoder* enc, const short* samples, char ambe_d[49], mbe_parms* cur_mp,
                             const mbe_parms* prev_mp) {
    float float_buf[MBE_ENCODER_SAMPLES];

    if (samples == NULL) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    mbe_encoder_short_to_float(samples, float_buf);
    return mbe_encodeAmbe2400Parms(enc, float_buf, ambe_d, cur_mp, prev_mp);
}

/**
 * @brief Encode 49 AMBE 2400 parameter bits into a 72-bit D-STAR DV
 *        data frame (FEC + interleave), in the same plane layout the
 *        decoder (mbe_decodeAmbe3600x2400Frame) consumes.
 *
 * ambe_d[24] is the spare bit; on output it carries the scrambled even
 * parity of the second Golay codeword. All other input bits round-trip
 * exactly.
 *
 * @param ambe_d  Input parameter bits (49).
 * @param ambe_fr Output frame as 4x24 bitplanes.
 * @return 0 on success.
 */
int
mbe_encodeAmbe3600x2400Frame(const char ambe_d[49], char ambe_fr[4][24]) {
    if (ambe_d == NULL || ambe_fr == NULL) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    int bit_status = mbe_validate_bits(ambe_d, 49u);
    if (bit_status < 0) {
        return bit_status;
    }
    /* The spare bit (ambe_d[24], fr[2][10] on air) carries C1's scrambled
     * parity instead. */
    ambe_fr[2][10] = (char)ambe_enc_fec(ambe_d, ambe_fr);
    return 0;
}
