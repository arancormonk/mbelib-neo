// SPDX-License-Identifier: GPL-2.0-or-later
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 *
 * Copyright (C) 2026 Rhizomatica
 * Author: Rafael Diniz <rafael@rhizomatica.org>
 */

/**
 * @file
 * @brief AMBE+2 3600x2450 (DMR, NXDN, YSF, P25 Phase 2) speech encoder.
 *
 * Quantizes the speech model of mbe_speech_analysis.c as TIA-102.BABA-1
 * clause 4 describes (clause numbers below refer to that addendum):
 *
 *  - b0: the code nearest the analysed fundamental in log2 on the calibrated
 *    pitch law the decoder plays (mbe_ambe2450_pitch_code(); 4.1 tabulates
 *    Annex A instead, docs/dvsi-parity.md "Rate 33: pitch"), except that a
 *    frame with V/UV vector 16 (no voiced band) goes out at b0 119.
 *  - b1: the V/UV vector among the first 17 of Annex B nearest the band
 *    decisions of TIA-102.BABA 5.2, weighted by the squared spectral
 *    amplitudes (4.2, eq 4).
 *  - Spectral amplitudes by the estimator of each band's decision
 *    (TIA-102.BABA 5.3, eqs 43 and 44), taken to the log domain with the
 *    transmitted voicing (eq 8), then the gain, prediction residual, PRBA and
 *    higher-order coefficients of 4.3 against the decoder's previous frame
 *    (ambe_encoder.c). 4.3.1 and 4.3.2 take each of the six vectors (b3..b8)
 *    nearest its own target; the encoder starts there and then refines the
 *    six together against the amplitude-weighted error of the residual the
 *    decoder reconstructs (ambe_enc_search.c), a departure from the text made
 *    for a measured gain (docs/dvsi-parity.md, "Joint choice of the AMBE
 *    spectral vectors").
 *  - DTMF, KNOX, call-progress and single tones are sent as tone frames (7.2).
 *
 * A frame whose gain falls below the first step is flattened toward the level
 * that step can play (mbe_encoder_fit_floor()), as D-STAR's are; the standard
 * leaves such frames to the nearest step, which plays a quiet tone far too
 * loud. cur_mp is what mbe_decodeAmbe2450Parms() decodes from the emitted bits
 * given prev_mp.
 */

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "ambe3600x2400_internal.h"
#include "ambe3600x2450_const.h"
#include "ambe3600x2450_internal.h"
#include "ambe_encoder.h"
#include "mbe_encoder.h"
#include "mbe_result.h"
#include "mbe_speech_analysis.h"
#include "mbe_tone.h"
#include "mbe_tone_detect.h"
#include "mbelib-neo/mbelib.h"

#define AMBE2450_VUV_CODES     17 /* 4.2: only the first 17 vectors are searched */
#define AMBE2450_VUV_UNVOICED  16 /* the last of them, the one without a voiced band */

/*
 * Level: AMBE2450_ENC_MAG_SCALE scales the analysis amplitudes so the decoded
 * level matches DVSI's encoding of the same input, both decoded by this
 * library: the median, over DVSI's rate-33 development vectors, of the level
 * that puts our encoding at DVSI's (as AMBE2400_ENC_MAG_SCALE for D-STAR),
 * re-derived (from 1.08) with the joint choice of the spectral vectors. The
 * median rests on the decoder it was measured with: DVSI's low band moved it
 * from -0.0175 to -0.0101 dB; the scale was left as it is (changing it changes
 * the encoder's bits).
 * Measured again with DVSI's block lengths at 20 harmonics, both encodings
 * decoded by that change's decoder: the development median +0.0034 dB
 * (-0.0112 for the branch point's encodings under the same decoder, -0.0101
 * under the branch point's own); the change moved it by +0.0146 dB, under the
 * scale's precision, and the scale stays.
 */
#define AMBE2450_ENC_MAG_SCALE 1.06f

struct mbe_ambe2450_encoder {
    struct mbe_encoder_frontend fe;
    unsigned char bands_prev[MBE_ANALYSIS_BANDS]; /* last voice frame's band decisions, eq 37 */
    struct mbe_tone_tracker tones;
};

static const struct ambe_enc_tables ambe2450_enc_tables = {
    .dg = AmbeDg,
    .dg_count = 32,
    .dg_scale = 1.0f,
    .dg_offset = 0.0f,
    .dg_history = 0.5f,
    .prba24 = AmbePRBA24,
    .prba58 = AmbePRBA58,
    .hoc = {AmbeHOCb5, AmbeHOCb6, AmbeHOCb7, AmbeHOCb8},
    .hoc_rows = {32, 16, 16, 8},
    .hoc_step = {1, 1, 1, 1},
    .lmprbl = AmbeLmprbl,
    .rho = 0.65f,
    .fit_floor_gain = 1, /* as D-STAR: see mbe_encoder_fit_floor() */
};

const struct ambe_enc_tables*
mbe_ambe2450_enc_tables(void) {
    return &ambe2450_enc_tables;
}

void
mbe_ambe2450EncoderReset(mbe_ambe2450_encoder* enc) {
    if (enc == NULL) {
        return;
    }
    mbe_encoder_frontend_reset(&enc->fe);
    memset(enc->bands_prev, 0, sizeof(enc->bands_prev));
    mbe_tone_tracker_reset(&enc->tones);
}

mbe_ambe2450_encoder*
mbe_ambe2450EncoderAlloc(void) {
    mbe_ambe2450_encoder* enc = calloc(1, sizeof(*enc));
    if (enc == NULL) {
        return NULL;
    }
    if (mbe_encoder_frontend_open(&enc->fe) != 0) {
        free(enc);
        return NULL;
    }
    mbe_ambe2450EncoderReset(enc);
    return enc;
}

void
mbe_ambe2450EncoderFree(mbe_ambe2450_encoder* enc) {
    if (enc != NULL) {
        mbe_encoder_frontend_close(&enc->fe);
        free(enc);
    }
}

int
mbe_ambe2450_pitch_code(float f0) {
    if (!(f0 > 0.0f)) {
        return MBE_AMBE2450_PITCH_CODES - 1;
    }
    long b0 = lroundf((MBE_AMBE2450_LOG2_F0_OFFSET - log2f(f0)) / MBE_AMBE2450_LOG2_F0_SLOPE);
    return (int)((b0 < 0) ? 0 : ((b0 >= MBE_AMBE2450_PITCH_CODES) ? MBE_AMBE2450_PITCH_CODES - 1 : b0));
}

int
mbe_ambe2450_quantize_vuv(int b0, const float m[57], const unsigned char bands[MBE_ANALYSIS_BANDS]) {
    /* 4.2 eq 4: the vector minimizing the squared-amplitude weighted
     * disagreement with the band decisions. The clause names no rule for ties,
     * which keep the lower index, except that a frame without a voiced band
     * takes the vector without one: in digital silence every amplitude is 0 and
     * all vectors weigh the same, and row 0 would voice every harmonic. */
    const float f0q = mbe_ambe2450_f0(b0);
    const int L = mbe_ambe2450_harmonic_count(b0);
    int any_voiced = 0;
    for (int l = 1; l <= L; l++) {
        any_voiced |= bands[mbe_analysis_band_of(l) - 1];
    }
    if (!any_voiced) {
        return AMBE2450_VUV_UNVOICED;
    }
    int best = 0;
    float best_distance = 0.0f;
    for (int n = 0; n < AMBE2450_VUV_CODES; n++) {
        float distance = 0.0f;
        for (int l = 1; l <= L; l++) {
            int voiced = bands[mbe_analysis_band_of(l) - 1];
            if (mbe_ambe2450_harmonic_voiced(AmbeVuv[n], l, f0q) != voiced) {
                distance += m[l] * m[l];
            }
        }
        if (n == 0 || distance < best_distance) {
            best_distance = distance;
            best = n;
        }
    }
    return best;
}

/* eq 8 less its 0.5 log2 L, which the gain adds: an unvoiced amplitude is
 * raised by the inverse of the decoder's unvoiced scale 0.2046 / sqrt(w0). */
static void
ambe2450_enc_log_amplitudes(int b0, int b1, const float m[57], float a[57]) {
    const float f0q = mbe_ambe2450_f0(b0);
    const float unvoiced_offset = (0.5f * log2f(f0q * 2.0f * (float)M_PI)) + 2.289f;
    for (int l = 1; l <= mbe_ambe2450_harmonic_count(b0); l++) {
        int voiced = mbe_ambe2450_harmonic_voiced(AmbeVuv[b1], l, f0q);
        a[l] = log2f(m[l] + 1e-12f) + (voiced ? 0.0f : unvoiced_offset);
    }
}

/* x stored as a float: under x87 excess precision a value's extra bits are
 * dropped here, and under fast-math no arithmetic is reassociated across it. */
static float
ambe2450_stored(float x) {
    volatile float stored = x;
    return stored;
}

static uint32_t
ambe2450_bits(float x) {
    uint32_t bits;
    memcpy(&bits, &x, sizeof(bits));
    return bits;
}

/*
 * Rate 33's gain step under the decoder's cap (docs/dvsi-parity.md, "Rate 33:
 * the gain cap"). The decoder plays P[i] = min(13, Dg[i] + 0.5 gamma(-1))
 * (mbe_ambe2450_capped_gain(), the decoder's own function, on the sum formed as
 * the decoder forms it), which the shared quantizer, pricing every index at its
 * uncapped level, does not know.
 *
 * Cap out of reach: the top level's sum Dg[31] + 0.5 gamma(-1) comes back from
 * the cap unchanged by its bits (a history at or under 12.251008987426758, or a
 * NaN): the shared ambe_enc_quantize_gain() and nothing else, as before the cap.
 *
 * Cap in reach: rate 33's own step, the shared quantizer not called. Index i is
 * capped from a history above 2 (13 - Dg[i]): 31 above 12.251009, 30 above
 * 14.444838, 29 above 15.347064, ... 0 above 30 (from a history of 14 only 31
 * is). The frame's gain x = mean_a + 0.5 log2 L, every step stored to a float
 * (0.5 log2 L from D-STAR's table of correctly rounded values,
 * mbe_ambe2400_enc_half_log2(), so that the platform's log2f() does not enter).
 * The index: a NaN x, 0; x at or above the highest played level P[31], the
 * lowest index that plays it; x at or under P[0], 0; otherwise the nearest
 * played level, ties to the lower index. With the ends decided first, x and
 * every level compared lie in [P[0], P[31]], within [4.125, 13] for every
 * history that reaches the cap (P[0] = -2 + 0.5 gamma(-1) is at least 4.125
 * there, and no level passes 13), where the difference of two floats is exact
 * in binary64: the decision is the same in every build for the same stored
 * inputs. gamma_q is the played level of the index sent, P[index], always. The
 * envelope is flattened (mbe_encoder_fit_floor()) only when x lies under the
 * lowest played level P[0], toward the mean that level plays, as the shared
 * step does it against its own lowest level: with a history of 30 or more every
 * index plays 13, and a frame whose gain is above 13 keeps its envelope. The
 * library's encoder follows its own rule here, the nearest level its decoder
 * plays.
 */
static void
ambe2450_enc_capped_gain(struct ambe_enc_frame* q, const float played[32]) {
    const struct ambe_enc_tables* t = &ambe2450_enc_tables;
    const float x = ambe2450_stored(q->mean_a + mbe_ambe2400_enc_half_log2(q->L));
    const int top = t->dg_count - 1;
    const int is_nan = (ambe2450_bits(x) & 0x7FFFFFFFu) > 0x7F800000u;
    int index = 0; /* a NaN gain, and a gain at or under P[0] (and under P[31]) */
    if (!is_nan && x >= played[top]) {
        index = top;
        while (index > 0 && ambe2450_bits(played[index - 1]) == ambe2450_bits(played[top])) {
            index--;
        }
    } else if (!is_nan && x > played[0]) {
        double best_err = (double)x - (double)played[0];
        for (int c = 1; c < t->dg_count; c++) {
            const double d = (double)played[c] - (double)x;
            const double err = (d < 0.0) ? -d : d;
            if (err < best_err) {
                best_err = err;
                index = c;
            }
        }
    }
    q->b[2] = index;
    q->gamma_q = played[index];
    if (t->fit_floor_gain && x < played[0]) {
        const float floor_mean = q->gamma_q - (0.5f * log2f((float)q->L));
        q->mean_a = mbe_encoder_fit_floor(q->a, q->L, q->mean_a, floor_mean);
    }
}

void
mbe_ambe2450_enc_quantize_gain(struct ambe_enc_frame* q, const mbe_parms* prev_mp) {
    const struct ambe_enc_tables* t = &ambe2450_enc_tables;
    const float half = ambe2450_stored(0.5f * prev_mp->gamma);
    const float top = ambe2450_stored(t->dg[t->dg_count - 1] + half);
    if (ambe2450_bits(mbe_ambe2450_capped_gain(top)) == ambe2450_bits(top)) {
        ambe_enc_quantize_gain(q, t, prev_mp);
        return;
    }
    float played[32];
    for (int c = 0; c < t->dg_count; c++) {
        played[c] = mbe_ambe2450_capped_gain(ambe2450_stored(t->dg[c] + half));
    }
    ambe2450_enc_capped_gain(q, played);
}

void
mbe_ambe2450_quantize_amplitudes(int b0, int b1, const float a[57], const mbe_parms* prev_mp, char ambe_d[49]) {
    struct ambe_enc_frame q = {0};
    q.cache = mbe_ambe2400_get_dct_cache();
    q.b[0] = b0;
    q.b[1] = b1;
    q.f0q = mbe_ambe2450_f0(b0);
    q.L = mbe_ambe2450_harmonic_count(b0);
    memcpy(q.a, a, sizeof(q.a));
    ambe_enc_mean_amplitude(&q);
    mbe_ambe2450_enc_quantize_gain(&q, prev_mp);
    ambe_enc_prediction(&q, &ambe2450_enc_tables, prev_mp);
    ambe_enc_quantize_residual(&q, &ambe2450_enc_tables);
    mbe_ambe2450_pack(q.b, ambe_d);
}

/*
 * A frame sent with no voiced band (V/UV row 16) carries one fixed pitch code,
 * b0 119 (56 harmonics), instead of the tracked pitch, with every amplitude the
 * unvoiced estimate of eq 44 on that code's harmonic grid. Clause 4.1 codes
 * every voice frame's own fundamental; the tracked pitch of noise is
 * arbitrary, so the grid such a frame was coded on was too. b0 119 is the code
 * DVSI's encoder sends most on row-16 frames (docs/dvsi-parity.md, "Encoder
 * pitch code of unvoiced frames").
 */
#define AMBE2450_ENC_UNVOICED_B0 (MBE_AMBE2450_PITCH_CODES - 1)

static int
ambe2450_enc_unvoiced_grid(const struct mbe_encoder_frontend* fe, struct mbe_analysis_result* res, float m[57]) {
    const int b0 = AMBE2450_ENC_UNVOICED_B0;
    mbe_analysis_measure_at(&fe->tables, &fe->analysis, mbe_ambe2450_f0(b0), res);
    for (int l = 1; l <= mbe_ambe2450_harmonic_count(b0); l++) {
        m[l] = AMBE2450_ENC_MAG_SCALE * res->noise_magnitude[l];
    }
    return b0;
}

/* Quantize and pack a voice frame; cur_mp is the decoder's model of it. */
static int
ambe2450_enc_voice(mbe_ambe2450_encoder* enc, struct mbe_analysis_result* res, char ambe_d[49], mbe_parms* cur_mp,
                   const mbe_parms* prev_mp) {
    unsigned char bands[MBE_ANALYSIS_BANDS];
    float m[57] = {0};
    float a[57] = {0};

    int b0 = mbe_ambe2450_pitch_code(res->f0);
    const int L = mbe_ambe2450_harmonic_count(b0);
    mbe_analysis_band_voicing(res, L, enc->bands_prev, bands);
    for (int l = 1; l <= L; l++) {
        int voiced = bands[mbe_analysis_band_of(l) - 1];
        m[l] = AMBE2450_ENC_MAG_SCALE * (voiced ? res->voiced_magnitude[l] : res->noise_magnitude[l]);
    }
    const int b1 = mbe_ambe2450_quantize_vuv(b0, m, bands);
    if (b1 == AMBE2450_VUV_UNVOICED) {
        b0 = ambe2450_enc_unvoiced_grid(&enc->fe, res, m);
    }
    ambe2450_enc_log_amplitudes(b0, b1, m, a);
    mbe_ambe2450_quantize_amplitudes(b0, b1, a, prev_mp, ambe_d);

    /* The decoder's update, on a private copy of the caller's history. */
    mbe_parms history = *prev_mp;
    int kind = mbe_decodeAmbe2450Parms(ambe_d, cur_mp, &history);
    if (kind != MBE_AMBE2450_FRAME_VOICE) {
        return (kind < 0) ? kind : MBE_STATUS_INVALID_ARGUMENT;
    }
    if (!mbe_encoder_model_valid(cur_mp)) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    memcpy(enc->bands_prev, bands, sizeof(enc->bands_prev));
    mbe_analysis_commit_voiced(&enc->fe.analysis, bands, MBE_ANALYSIS_BANDS);
    return MBE_AMBE2450_FRAME_VOICE;
}

/*
 * 7.2 Table 10: u0 = 63 then AD(6..1); the tone index four times from bit 12
 * (u1, u2 and u3 hold it whole or split, which also fills b0's low bits); AD(0)
 * at bit 44; the last four bits 0.
 */
static void
ambe2450_enc_pack_tone(int tone_id, int ad, char ambe_d[49]) {
    memset(ambe_d, 0, 49);
    for (int i = 0; i < 6; i++) {
        ambe_d[i] = 1;
        ambe_d[6 + i] = (char)((ad >> (6 - i)) & 1);
    }
    for (int i = 0; i < 32; i++) {
        ambe_d[12 + i] = (char)((tone_id >> (7 - (i % 8))) & 1);
    }
    ambe_d[44] = (char)(ad & 1);
}

/* AD for a component amplitude (peak, 16-bit scale) from the inverse of the
 * level law the decoder plays tone frames with (mbe_tone_ambe2450_level_db).
 * DVSI's encoder sends half a step more: on its rate-33 tone vectors this
 * rounding gives DVSI's AD on about 72% of tone frames and one step off on
 * nearly all others. */
static int
ambe2450_enc_tone_level(float amplitude) {
    double rms_db = 20.0 * log10(fmax((double)amplitude, 1e-3) / (M_SQRT2 * 32768.0));
    long ad = lround(127.5 + ((rms_db - MBE_TONE_AMBE2450_DB_AT_AD127) / MBE_TONE_AMBE2450_DB_PER_STEP));
    return (int)((ad < 0) ? 0 : ((ad > 127) ? 127 : ad));
}

static int
ambe2450_encode(mbe_ambe2450_encoder* enc, const float* samples, char ambe_d[49], mbe_parms* cur_mp,
                const mbe_parms* prev_mp) {
    struct mbe_analysis_result res;
    int status = mbe_encoder_frontend_analyze(&enc->fe, samples, &res);
    if (status < 0) {
        return status;
    }
    struct mbe_tone_detection tone;
    status = mbe_tone_track(&enc->tones, enc->fe.fft,
                            mbe_analysis_span(&enc->fe.analysis, MBE_TONE_SPAN, MBE_TONE_OFFSET), &tone);
    if (status < 0) {
        return status;
    }
    if (status > 0) {
        /* A tone frame carries no speech model and leaves the prediction
         * history alone (4.3); cur_mp mirrors that. */
        ambe2450_enc_pack_tone(tone.id, ambe2450_enc_tone_level(tone.amplitude), ambe_d);
        *cur_mp = *prev_mp;
        return mbe_encoder_model_valid(cur_mp) ? MBE_AMBE2450_FRAME_TONE : MBE_STATUS_INVALID_ARGUMENT;
    }
    return ambe2450_enc_voice(enc, &res, ambe_d, cur_mp, prev_mp);
}

int
mbe_encodeAmbe2450Parms(mbe_ambe2450_encoder* enc, const float* samples, char ambe_d[49], mbe_parms* cur_mp,
                        const mbe_parms* prev_mp) {
    if (enc == NULL || samples == NULL || ambe_d == NULL || cur_mp == NULL || prev_mp == NULL || cur_mp == prev_mp
        || !mbe_encoder_samples_valid(samples) || !mbe_encoder_history_valid(prev_mp)) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    /* A frame that fails (a history whose model would overflow) leaves no trace. */
    const struct mbe_analysis_state saved = enc->fe.analysis;
    const struct mbe_tone_tracker saved_tones = enc->tones;
    mbe_parms out = *cur_mp;
    int status = ambe2450_encode(enc, samples, ambe_d, &out, prev_mp);
    if (status < 0) {
        enc->fe.analysis = saved;
        enc->tones = saved_tones;
        return status;
    }
    *cur_mp = out;
    return status;
}

int
mbe_encodeAmbe2450ParmsShort(mbe_ambe2450_encoder* enc, const short* samples, char ambe_d[49], mbe_parms* cur_mp,
                             const mbe_parms* prev_mp) {
    float float_buf[MBE_ENCODER_SAMPLES];

    if (samples == NULL) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    mbe_encoder_short_to_float(samples, float_buf);
    return mbe_encodeAmbe2450Parms(enc, float_buf, ambe_d, cur_mp, prev_mp);
}

int
mbe_encodeAmbe3600x2450Frame(const char ambe_d[49], char ambe_fr[4][24]) {
    if (ambe_d == NULL || ambe_fr == NULL) {
        return MBE_STATUS_INVALID_ARGUMENT;
    }
    int bit_status = mbe_validate_bits(ambe_d, 49u);
    if (bit_status < 0) {
        return bit_status;
    }
    (void)ambe_enc_fec(ambe_d, ambe_fr);
    return 0;
}
