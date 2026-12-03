// SPDX-License-Identifier: GPL-2.0-or-later
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 */

/**
 * @file
 * @brief P25 tones sent as voice frames: the decoder's tone test and the tone
 * model the synthesis plays for a frame that passes it.
 *
 * DVSI's P25 encoder sends a tone as voice frames at the pitch code of the
 * tone's fundamental (Annex J's f0 for a dual tone, but DVSI's own for 145 and
 * 147; 31.25 ID / l for a single tone, l Annex J's harmonic number), with a
 * voicing word that is the same in every steady frame of the tone (12,555
 * steady frames compared; 112 frames at tone boundaries carry another pair)
 * and the tone's harmonics large; DVSI's decoder recognises such a frame and
 * plays a tone model. The frames here are built with the IMBE encoder's quantizer
 * (mbe_imbe4400_quantize_amplitudes()) from a pitch code, a voicing word and
 * log2 amplitudes, and decoded as the library decodes P25.
 */
#include <assert.h>
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "imbe4400_internal.h"
#include "mbe_adaptive.h"
#include "mbe_p25_tone_model.h"
#include "mbe_subframe.h"
#include "mbelib-neo/mbelib.h"
#include "running_extrema.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* The word the decoder leaves in Vl[0] for a tone frame (imbe7200x4400.c). */
#define TONE_FLAG (1 << 24)

static int
tone_word(int b0, int l1, int l2) {
    return TONE_FLAG | (b0 << 16) | (l2 << 8) | l1;
}

/* L and K of pitch code b0 as the decoder derives them (TIA-102.BABA eqs 46-48). */
static int
harmonics_of(int b0, int* K) {
    const float w0 = (float)(4 * M_PI) / (float)((float)b0 + 39.5);
    const int L = (int)(0.9254 * (int)((M_PI / w0) + 0.25));
    *K = (L < 37) ? (L + 2) / 3 : 12;
    return L;
}

/* A P25 voice frame at pitch code b0 with the K-bit voicing word `word` (band
 * 1 the most significant bit) and log2 amplitude logm[l], quantized against
 * the history `prev`. */
static void
build_frame(char imbe_d[88], int b0, unsigned word, const float logm[57], const mbe_parms* prev) {
    int K;
    (void)harmonics_of(b0, &K);
    unsigned char bands[12] = {0};
    for (int band = 1; band <= K; ++band) {
        bands[band - 1] = (unsigned char)((word >> (K - band)) & 1u);
    }
    mbe_imbe4400_quantize_amplitudes(b0, bands, logm, prev, 0, imbe_d);
}

/* log2 amplitudes: `tone` at the harmonics l1 and l2, `rest` elsewhere. */
static void
tone_amplitudes(float logm[57], int L, int l1, int l2, float tone, float rest) {
    for (int l = 0; l < 57; ++l) {
        logm[l] = (l >= 1 && l <= L && (l == l1 || l == l2)) ? tone : rest;
    }
}

/* The rms of the decoded magnitudes off the tone over that of the tone's. */
static double
others_over_tone(const mbe_parms* mp, int l1, int l2) {
    double tone = 0.0, others = 0.0;
    int tones = 0;
    for (int l = 1; l <= mp->L; ++l) {
        const double power = (double)mp->Ml[l] * (double)mp->Ml[l];
        if (l == l1 || l == l2) {
            tone += power;
            ++tones;
        } else {
            others += power;
        }
    }
    return sqrt((others / (double)(mp->L - tones)) / (tone / (double)tones));
}

/* Decode one frame as P25 from a stream's history (left unchanged). */
static mbe_parms
decode(const char imbe_d[88], const mbe_parms* history) {
    mbe_parms cur, prev = *history;
    memset(&cur, 0, sizeof(cur));
    const int rc = mbe_decodeImbe4400Parms(imbe_d, &cur, &prev);
    assert(rc == 0);
    (void)rc;
    return cur;
}

static mbe_parms
fresh_history(void) {
    mbe_parms cur, prev, enhanced;
    mbe_initMbeParms(&cur, &prev, &enhanced);
    return prev;
}

/* A frame's bits and decoded model after eight frames of the same target: the
 * prediction then carries most of the spread, so the decoded magnitudes come
 * near the target's. */
static mbe_parms
settled(char imbe_d[88], int b0, unsigned word, const float logm[57]) {
    mbe_parms history = fresh_history(), frame;
    for (int f = 0; f < 8; ++f) {
        build_frame(imbe_d, b0, word, logm, &history);
        frame = decode(imbe_d, &history);
        history = frame;
    }
    return frame;
}

/* sinc^2(pi l / 256). */
static double
droop(int l) {
    const double x = M_PI * (double)l / 256.0;
    return (sin(x) / x) * (sin(x) / x);
}

/* The tone model's pitch for b0: eq 46's fundamental on a 2^-19 grid of cycles
 * per sample, rounded to float once. */
static float
tone_pitch(int b0) {
    return (float)(2.0 * M_PI * floor(2097152.0 / (double)((2 * b0) + 79)) / 524288.0);
}

/* assert() on a value computed outside it: the production calls a check needs
 * run whether or not NDEBUG is defined. */
static void
require(int condition) {
    assert(condition);
    (void)condition;
}

static int
same_float(float a, float b) {
    uint32_t x, y;
    memcpy(&x, &a, sizeof(x));
    memcpy(&y, &b, sizeof(y));
    return x == y;
}

/* Two subframe models alike, every float by its bits. */
static int
same_subframe_model(const struct mbe_subframe_model* a, const struct mbe_subframe_model* b) {
    if (a->L != b->L || a->any_voiced != b->any_voiced || !same_float(a->w0, b->w0)) {
        return 0;
    }
    for (int l = 1; l <= a->L; ++l) {
        if (a->voiced[l] != b->voiced[l] || !same_float(a->magnitude[l], b->magnitude[l])
            || !same_float(a->phase[l], b->phase[l])) {
            return 0;
        }
    }
    return 1;
}

/*
 * The tone test on frames built from the table's pairs: DTMF 1 (b0 53, word
 * 1110000, harmonics 4 and 7) passes; the same amplitudes with another voicing
 * word do not; with a third harmonic raised, the frame passes exactly while
 * the others' rms stays under 0.375 of the tone's (passing near 0.3, failing
 * under 0.45); a call-progress pair (162: b0 92, 0100000000, harmonics 4 and
 * 5) passes too (test_call_progress_rows()); a single tone (30: b0 12, 1100,
 * harmonic 3) passes, and where
 * several single tones share a pair (b0 17, 1000: harmonics 1, 2 and 3) the
 * dominant harmonic's row is taken; with the other harmonics raised, a single
 * tone passes exactly while their rms stays under 0.0235 of the tone's
 * (passing just under it and failing just over it).
 */
static void
test_tone_test(void) {
    char imbe_d[88];
    float logm[57];
    int K;

    const int L = harmonics_of(53, &K);
    assert(L == 21 && K == 7);
    tone_amplitudes(logm, L, 4, 7, 11.0f, 2.0f);
    mbe_parms frame = settled(imbe_d, 53, 0x70u, logm);
    assert(others_over_tone(&frame, 4, 7) < 0.05);
    assert(frame.Vl[0] == tone_word(53, 4, 7));

    frame = settled(imbe_d, 53, 0x78u, logm);
    assert(others_over_tone(&frame, 4, 7) < 0.05);
    assert(frame.Vl[0] == 0);

    /* The tone harmonics lower, the third raised past where the share crosses. */
    double highest_pass = 0.0, lowest_fail = 1.0e9;
    tone_amplitudes(logm, L, 4, 7, 8.0f, 2.0f);
    for (int step = 0; step <= 40; ++step) {
        logm[10] = 6.0f + (0.125f * (float)step);
        frame = settled(imbe_d, 53, 0x70u, logm);
        const double share = others_over_tone(&frame, 4, 7);
        const int passes = share < 0.375;
        assert((frame.Vl[0] == tone_word(53, 4, 7)) == passes);
        highest_pass = passes ? running_max(highest_pass, share) : highest_pass;
        lowest_fail = passes ? lowest_fail : running_min(lowest_fail, share);
    }
    assert(highest_pass > 0.3 && lowest_fail < 0.45);

    const int cp_L = harmonics_of(92, &K);
    assert(K == 10);
    tone_amplitudes(logm, cp_L, 4, 5, 11.0f, 2.0f);
    frame = settled(imbe_d, 92, 0x100u, logm);
    assert(others_over_tone(&frame, 4, 5) < 0.05 && frame.Vl[0] == tone_word(92, 4, 5));

    const int single_L = harmonics_of(12, &K);
    assert(K == 4);
    tone_amplitudes(logm, single_L, 3, 3, 11.0f, 2.0f);
    frame = settled(imbe_d, 12, 0xCu, logm);
    assert(frame.Vl[0] == tone_word(12, 3, 3));

    const int shared_L = harmonics_of(17, &K);
    for (int l = 1; l <= 3; ++l) {
        tone_amplitudes(logm, shared_L, l, l, 11.0f, 2.0f);
        frame = settled(imbe_d, 17, 0x8u, logm);
        assert(frame.Vl[0] == tone_word(17, l, l));
    }
    /* A single tone holds the other harmonics far lower: raised together. */
    highest_pass = 0.0;
    lowest_fail = 1.0e9;
    for (int step = 0; step <= 64; ++step) {
        tone_amplitudes(logm, single_L, 3, 3, 11.0f, 3.0f + (0.0625f * (float)step));
        frame = settled(imbe_d, 12, 0xCu, logm);
        const double share = others_over_tone(&frame, 3, 3);
        const int passes = share < 0.0235;
        assert((frame.Vl[0] == tone_word(12, 3, 3)) == passes);
        highest_pass = passes ? running_max(highest_pass, share) : highest_pass;
        lowest_fail = passes ? lowest_fail : running_min(lowest_fail, share);
    }
    assert(highest_pass > 0.021 && lowest_fail < 0.026);
    puts("p25 tones: the table's pairs, the voicing word, the 0.375 and 0.0235 shares and the call-progress pairs");
}

/* A stream's three states. */
struct stream {
    mbe_parms cur, prev, enhanced;
};

static void
stream_init(struct stream* s) {
    mbe_initMbeParms(&s->cur, &s->prev, &s->enhanced);
}

/* Play one frame of parameter bits through the P25 (or, with `provoice`, the
 * ProVoice) data path. */
static void
play(float out[160], struct stream* s, const char imbe_d[88], int provoice) {
    mbe_process_result result;
    mbe_initProcessResult(&result);
    if (provoice) {
        result.flags |= MBE_PROCESS_FLAG_PROVOICE;
    }
    const int rc = mbe_processImbe4400Dataf(out, &result, imbe_d, &s->cur, &s->prev, &s->enhanced);
    assert(rc >= 0);
    (void)rc;
}

/*
 * A tone frame's synthesis model is the tone model: the 2^-19 pitch of its
 * code, the tone's harmonics voiced at one amplitude (0.988 times the rms of
 * their decoded magnitudes, times sinc^2(pi l / 256)), every other harmonic
 * unvoiced at 0, L and the decoded log2Ml kept, marked as a tone, the
 * low cut's tracker left as it stood; the prediction history keeps the
 * decoded frame. The mid-frame model of a marked
 * frame is its own, and advancing it unrendered leaves the pulse train and the
 * noise generator where rendering it does. A repeat of the tone frame plays the tone model again. The
 * same bits through the ProVoice path play the decoded model.
 */
static void
test_tone_model(void) {
    struct stream s;
    char imbe_d[88];
    float logm[57], out[160];
    int K;
    stream_init(&s);
    const int L = harmonics_of(53, &K);
    tone_amplitudes(logm, L, 4, 7, 11.0f, 2.0f);
    logm[7] = 10.2f; /* the two decoded tone magnitudes unequal */
    build_frame(imbe_d, 53, 0x70u, logm, &s.prev);
    const mbe_parms decoded = decode(imbe_d, &s.prev);
    const mbe_parms last = s.enhanced;
    play(out, &s, imbe_d, 0);

    const mbe_parms* model = &s.enhanced;
    assert(mbe_frame_mark(model) == MBE_FRAME_MARK_TONE);
    /* The tone model leaves DVSI's low-cut tracker where a fresh stream has
     * it, 110 Hz (its mark, and two voiced bands only). */
    assert(same_float(model->noiseOverlap[MBE_LOW_CUT_TRACK_SLOT], 110.0f));
    assert(same_float(model->w0, tone_pitch(53)) && model->L == decoded.L && model->K == decoded.K);
    const double rms = sqrt(0.5 * (((double)decoded.Ml[4] * decoded.Ml[4]) + ((double)decoded.Ml[7] * decoded.Ml[7])));
    assert(fabs((double)decoded.Ml[4] / (double)decoded.Ml[7] - 1.0) > 0.2);
    for (int l = 1; l <= model->L; ++l) {
        const int tone = (l == 4) || (l == 7);
        assert(model->Vl[l] == tone);
        if (tone) {
            assert(fabs((double)model->Ml[l] / (0.988 * rms * droop(l)) - 1.0) < 1e-6);
        } else {
            assert(same_float(model->Ml[l], 0.0f));
        }
        assert(same_float(model->log2Ml[l], decoded.log2Ml[l]));
    }
    /* The prediction history is the decoded frame. */
    for (int l = 1; l <= decoded.L; ++l) {
        assert(same_float(s.prev.Ml[l], decoded.Ml[l]) && same_float(s.prev.log2Ml[l], decoded.log2Ml[l]));
        assert(s.prev.Vl[l] == decoded.Vl[l]);
    }
    assert(same_float(s.prev.w0, decoded.w0));

    /* The mid-frame model of a marked frame is its own. */
    struct mbe_subframe_model mid, own;
    mbe_subframe_mid_model(&last, model, 0, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI_IMBE, &mid);
    mbe_subframe_own_model(model, &own);
    assert(same_subframe_model(&mid, &own));
    /* Advancing the marked frame unrendered leaves the train rendering it leaves. */
    mbe_parms rendered = *model, advanced = *model;
    float scratch[160] = {0.0f};
    mbe_synthesize_subframes(scratch, &rendered, &last, NULL, 1.0f, MBE_SYNTHESIS_CONTINUES,
                             MBE_VOICED_SYNTHESIS_DVSI_IMBE);
    mbe_advance_subframes(&advanced, &last, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI_IMBE);
    for (int i = 0; i < 96; ++i) {
        assert(same_float(rendered.noiseOverlap[i], advanced.noiseOverlap[i]));
    }
    for (int l = 0; l <= 56; ++l) {
        assert(same_float(rendered.PSIl[l], advanced.PSIl[l]) && same_float(rendered.PHIl[l], advanced.PHIl[l]));
    }
    assert(same_float(rendered.noiseSeed, advanced.noiseSeed));

    /* A frame the repeat criteria reject repeats it: the history's tone model
     * again, not the rejected frame's, itself a valid tone frame of another
     * tone (KNOX: b0 56, word 01100000, harmonics 4 and 7). */
    const int other_L = harmonics_of(56, &K);
    tone_amplitudes(logm, other_L, 4, 7, 11.0f, 2.0f);
    char rejected[88];
    build_frame(rejected, 56, 0x60u, logm, &s.prev);
    const mbe_parms rejected_model = decode(rejected, &s.prev);
    assert(rejected_model.Vl[0] == tone_word(56, 4, 7) && rejected_model.L != decoded.L);
    mbe_process_result result;
    mbe_initProcessResult(&result);
    result.total_errors = 6; /* past the parameter-bit API's repeat criterion */
    const int rc = mbe_processImbe4400Dataf(out, &result, rejected, &s.cur, &s.prev, &s.enhanced);
    assert(rc >= 0);
    (void)rc;
    assert((result.flags & MBE_PROCESS_FLAG_REPEAT) != 0u);
    assert(mbe_frame_mark(&s.enhanced) == MBE_FRAME_MARK_TONE && same_float(s.enhanced.w0, tone_pitch(53)));
    assert(s.enhanced.L == decoded.L && s.enhanced.Vl[0] == tone_word(53, 4, 7));
    for (int l = 1; l <= s.enhanced.L; ++l) {
        assert(s.enhanced.Vl[l] == ((l == 4) || (l == 7)));
    }

    /* ProVoice: the decoded model, at the nominal pitch. */
    struct stream pv;
    stream_init(&pv);
    play(out, &pv, imbe_d, 1);
    assert(mbe_frame_mark(&pv.enhanced) != MBE_FRAME_MARK_TONE && pv.enhanced.Vl[0] == 0);
    assert(same_float(pv.enhanced.w0, (float)(4 * M_PI) / (float)(53.0f + 39.5)));
    assert(pv.enhanced.Ml[1] > 0.0f);
    puts("p25 tones: the tone model, the history kept, the own model at mid-frame, repeats, ProVoice untouched");
}

/* A fit of two components: x[i] ~ the sum over k of cosine[k] cos(2 pi
 * cycles[k] i) + sine[k] sin(2 pi cycles[k] i). */
struct components {
    double cosine[2];
    double sine[2];
};

/* Basis function j of the fit at sample i: component j / 2, its cosine for an
 * even j and its sine for an odd one. */
static double
basis_value(const double cycles[2], int j, int i) {
    const double angle = 2.0 * M_PI * cycles[j / 2] * (double)i;
    return (j % 2 == 0) ? cos(angle) : sin(angle);
}

static double
component_amplitude(const struct components* c, int k) {
    return hypot(c->cosine[k], c->sine[k]);
}

/* The fitted components at sample i (counted as the fit counted them). */
static double
components_at(const struct components* c, const double cycles[2], int i) {
    double y = 0.0;
    for (int k = 0; k < 2; ++k) {
        const double angle = 2.0 * M_PI * cycles[k] * (double)i;
        y += (c->cosine[k] * cos(angle)) + (c->sine[k] * sin(angle));
    }
    return y;
}

/* Least-squares fit of components at `cycles[k]` cycles per sample over
 * x[0..n), by Gaussian elimination on the 4x4 normal equations; returns the
 * residual's share of the energy. */
static double
fit_components(const float* x, int n, const double cycles[2], struct components* fit) {
    double a[4][4] = {{0.0}}, b[4] = {0.0}, c[4] = {0.0};
    for (int i = 0; i < n; ++i) {
        for (int r = 0; r < 4; ++r) {
            b[r] += basis_value(cycles, r, i) * (double)x[i];
            for (int q = 0; q < 4; ++q) {
                a[r][q] += basis_value(cycles, r, i) * basis_value(cycles, q, i);
            }
        }
    }
    for (int p = 0; p < 4; ++p) {
        for (int r = p + 1; r < 4; ++r) {
            const double m = a[r][p] / a[p][p];
            for (int q = p; q < 4; ++q) {
                a[r][q] -= m * a[p][q];
            }
            b[r] -= m * b[p];
        }
    }
    for (int p = 3; p >= 0; --p) {
        double sum = b[p];
        for (int q = p + 1; q < 4; ++q) {
            sum -= a[p][q] * c[q];
        }
        c[p] = sum / a[p][p];
    }
    fit->cosine[0] = c[0];
    fit->sine[0] = c[1];
    fit->cosine[1] = c[2];
    fit->sine[1] = c[3];
    double energy = 0.0, left = 0.0;
    for (int i = 0; i < n; ++i) {
        const double y = components_at(fit, cycles, i);
        energy += (double)x[i] * (double)x[i];
        left += ((double)x[i] - y) * ((double)x[i] - y);
    }
    return left / energy;
}

/*
 * Three tone frames of one DTMF tone render, in the last frame, two steady
 * components at harmonics 4 and 7 of the 2^-19 pitch, nothing else, at one
 * model amplitude (each component over its droop and the output high-pass's
 * gain at it, within 1%). The frame after them, a quiet unvoiced one, holds
 * the tone fading out over its first 80 samples: the tone of the frame before,
 * continued, times 1 - n / 80 (within 3% of its peak), and under 3% of it after.
 */
static void
test_tone_run_renders(void) {
    struct stream s;
    char imbe_d[88];
    float logm[57], out[4][160];
    int K;
    stream_init(&s);
    const int L = harmonics_of(53, &K);
    for (int f = 0; f < 3; ++f) {
        tone_amplitudes(logm, L, 4, 7, 11.0f, 2.0f);
        logm[7] = 10.5f;
        build_frame(imbe_d, 53, 0x70u, logm, &s.prev);
        play(out[f], &s, imbe_d, 0);
        assert(mbe_frame_mark(&s.enhanced) == MBE_FRAME_MARK_TONE);
    }
    const double fundamental = floor(2097152.0 / (2.0 * 53.0 + 79.0)) / 524288.0;
    const double cycles[2] = {4.0 * fundamental, 7.0 * fundamental};
    struct components steady;
    /* The second half, where the frame's own model plays alone. */
    const double residual = fit_components(&out[2][80], 80, cycles, &steady);
    assert(residual < 1e-4);
    double model[2];
    for (int k = 0; k < 2; ++k) {
        const int l = (k == 0) ? 4 : 7;
        model[k] =
            component_amplitude(&steady, k) / (droop(l) * (double)mbe_low_band_gain((float)(cycles[k] * 8000.0)));
    }
    assert(fabs(model[0] / model[1] - 1.0) < 0.01);

    /* The frame after: unvoiced and quiet (b0 150, which marks nothing). */
    int unvoiced_K;
    const int unvoiced_L = harmonics_of(150, &unvoiced_K);
    tone_amplitudes(logm, unvoiced_L, 0, 0, 0.0f, -6.0f);
    build_frame(imbe_d, 150, 0u, logm, &s.prev);
    play(out[3], &s, imbe_d, 0);
    assert(mbe_frame_mark(&s.enhanced) != MBE_FRAME_MARK_TONE);
    /* The tone of the last tone frame, as fitted, continued: it fades out over
     * the first 80 samples, under the quiet frame's noise. */
    double peak = 0.0, worst = 0.0;
    for (int n = 0; n < 160; ++n) {
        const double tone = components_at(&steady, cycles, n + 80);
        peak = running_max(peak, fabs(tone));
        if (n < 80) {
            worst = running_max(worst, fabs((double)out[3][n] - ((1.0 - (double)n / 80.0) * tone)));
        }
    }
    assert(worst < 0.03 * peak);
    /* After them nothing of the tone is left, beyond the narrow noise the
     * mid-frame model's unvoiced bands put near it (the log-domain mean of the
     * tone's magnitudes and the quiet frame's). */
    struct components left;
    (void)fit_components(&out[3][80], 80, cycles, &left);
    for (int k = 0; k < 2; ++k) {
        assert(component_amplitude(&left, k) < 0.03 * component_amplitude(&steady, k));
    }
    puts("p25 tones: a tone run renders its two components at one level; the frame after fades it out");
}

/* Two frames' samples alike, bit for bit. */
static int
same_samples(const float* a, const float* b, int n) {
    for (int i = 0; i < n; ++i) {
        if (!same_float(a[i], b[i])) {
            return 0;
        }
    }
    return 1;
}

/* Parameter bits no pitch code reads as a voice frame (b0 255): the data path
 * repeats the last frame. */
static void
special_frame(char imbe_d[88]) {
    memset(imbe_d, 1, 88);
}

/* A stream after one frame at pitch code b0 with voicing word `word`, log2
 * amplitude `tone` at harmonics l1 and l2 and `rest` elsewhere, played through
 * the P25 data path: its history holds the decoded frame. */
static void
stream_after_frame(struct stream* s, int b0, unsigned word, int l1, int l2, float tone, float rest) {
    char imbe_d[88];
    float logm[57], out[160];
    int K;
    stream_init(s);
    tone_amplitudes(logm, harmonics_of(b0, &K), l1, l2, tone, rest);
    build_frame(imbe_d, b0, word, logm, &s->prev);
    play(out, s, imbe_d, 0);
}

/* A stream after one DTMF 1 frame (b0 53, word 1110000, harmonics 4 and 7):
 * its history holds the decoded frame and the tone word. */
static void
stream_after_tone(struct stream* s) {
    stream_after_frame(s, 53, 0x70u, 4, 7, 11.0f, 2.0f);
    assert(s->prev.Vl[0] == tone_word(53, 4, 7) && mbe_frame_mark(&s->enhanced) == MBE_FRAME_MARK_TONE);
}

/* The frame a repeat of `s` plays, through the P25 or ProVoice data path. */
static void
play_repeat(float out[160], struct stream* s, int provoice) {
    char imbe_d[88];
    special_frame(imbe_d);
    play(out, s, imbe_d, provoice);
}

/*
 * A word in Vl[0] counts as a tone only as a decode leaves it (the decode's
 * test run again on the model gives it: a pitch code with rows, the model at
 * that code's pitch, harmonics that are one of that code's rows, tone
 * magnitudes positive, finite and normal). A repeat of a history holding any
 * other word plays as the same history without it: a code past the table
 * (207, with a loud harmonic 1),
 * a code inside the table without rows (11), a row of another code (harmonics
 * 7 and 9 at b0 53), the word of another code's row in this code's model (b0
 * 56's 4 and 7), the real word in the model of another pitch code (b0 60), and
 * the real word with a tone magnitude negative, zero, subnormal, infinite or
 * not a number. The real word itself plays the tone.
 */
static void
test_impossible_tone_words(void) {
    static const uint32_t magnitudes[] = {0xC4FA0000u /* -2000 */, 0x00000000u, 0x00000001u, 0x7F800000u, 0x7FC00000u};
    struct stream base;
    float with_word[160], without[160];
    stream_after_tone(&base);

    struct stream s = base;
    play_repeat(with_word, &s, 0);
    assert(mbe_frame_mark(&s.enhanced) == MBE_FRAME_MARK_TONE && same_float(s.enhanced.w0, tone_pitch(53)));

    /* The model of another pitch code (b0 60, harmonics 4 and 7 loud, a voicing word no row has). */
    struct stream other;
    char imbe_d[88];
    float logm[57], out[160];
    int K;
    stream_init(&other);
    tone_amplitudes(logm, harmonics_of(60, &K), 4, 7, 11.0f, 2.0f);
    build_frame(imbe_d, 60, 0x7Fu, logm, &other.prev);
    play(out, &other, imbe_d, 0);
    assert(other.prev.Vl[0] == 0 && other.prev.L != base.prev.L);

    const int words = 4 + (int)(sizeof(magnitudes) / sizeof(magnitudes[0])) + 1;
    for (int c = 0; c < words; ++c) {
        struct stream forged = (c == words - 1) ? other : base;
        if (c == 0) {
            forged.prev.Vl[0] = tone_word(207, 1, 1);
            forged.prev.Ml[1] = 2000.0f;
        } else if (c == 1) {
            forged.prev.Vl[0] = tone_word(11, 3, 3);
        } else if (c == 2) {
            forged.prev.Vl[0] = tone_word(53, 7, 9);
        } else if (c == 3) {
            forged.prev.Vl[0] = tone_word(56, 4, 7);
        } else if (c < words - 1) {
            memcpy(&forged.prev.Ml[4], &magnitudes[c - 4], sizeof(float));
        } else {
            forged.prev.Vl[0] = tone_word(53, 4, 7);
        }
        struct stream plain = forged;
        plain.prev.Vl[0] = 0;
        play_repeat(with_word, &forged, 0);
        play_repeat(without, &plain, 0);
        assert(mbe_frame_mark(&forged.enhanced) != MBE_FRAME_MARK_TONE);
        assert(same_samples(with_word, without, 160));
        assert(same_float(forged.enhanced.w0, plain.enhanced.w0));
    }
    puts("p25 tones: a word counts only as a decode leaves it");
}

/* A repeat of `s` with the word `word` in its history plays as the same
 * history without a word: unmarked, sample for sample alike. */
static void
assert_word_plays_as_none(const struct stream* s, int word) {
    float with_word[160], without[160];
    struct stream forged = *s, plain = *s;
    forged.prev.Vl[0] = word;
    plain.prev.Vl[0] = 0;
    play_repeat(with_word, &forged, 0);
    play_repeat(without, &plain, 0);
    assert(mbe_frame_mark(&forged.enhanced) != MBE_FRAME_MARK_TONE);
    assert(same_samples(with_word, without, 160));
    assert(same_float(forged.enhanced.w0, plain.enhanced.w0));
}

/*
 * A word counts only if the decode's own test, run again on the model it sits
 * in, gives exactly that word: the model at the pitch its code decodes to
 * (w0 by its bits, L and K), and the tone test on its voicing and decoded
 * magnitudes. Codes 1 and 2 have the same L (9), K (3) and a row at harmonic 7
 * with the voicing word 001: code 1's word in a real code-2 tone frame's
 * history plays as no word, and so does code 1's word in a real code-1 frame
 * of that voicing whose other magnitudes are too large for a single tone (no
 * word decoded). The real words play the tone.
 */
static void
test_word_from_the_model(void) {
    int K1, K2;
    const int L1 = harmonics_of(1, &K1);
    const int L2 = harmonics_of(2, &K2);
    assert(L1 == 9 && L2 == 9 && K1 == 3 && K2 == 3);
    (void)L1;
    (void)L2;

    struct stream code2;
    stream_after_frame(&code2, 2, 0x001u, 7, 7, 11.0f, 2.0f);
    assert(code2.prev.Vl[0] == tone_word(2, 7, 7) && mbe_frame_mark(&code2.enhanced) == MBE_FRAME_MARK_TONE);
    assert_word_plays_as_none(&code2, tone_word(1, 7, 7));

    struct stream speech;
    stream_after_frame(&speech, 1, 0x001u, 7, 7, 11.0f, 8.0f);
    assert(speech.prev.Vl[0] == 0 && others_over_tone(&speech.prev, 7, 7) > 0.0235);
    assert(mbe_frame_mark(&speech.enhanced) != MBE_FRAME_MARK_TONE);
    assert_word_plays_as_none(&speech, tone_word(1, 7, 7));

    /* The real words: a code-1 tone frame plays the tone, and its repeat. */
    struct stream code1;
    float out[160];
    stream_after_frame(&code1, 1, 0x001u, 7, 7, 11.0f, 2.0f);
    assert(code1.prev.Vl[0] == tone_word(1, 7, 7) && mbe_frame_mark(&code1.enhanced) == MBE_FRAME_MARK_TONE);
    play_repeat(out, &code1, 0);
    assert(mbe_frame_mark(&code1.enhanced) == MBE_FRAME_MARK_TONE && same_float(code1.enhanced.w0, tone_pitch(1)));
    play_repeat(out, &code2, 0);
    assert(mbe_frame_mark(&code2.enhanced) == MBE_FRAME_MARK_TONE && same_float(code2.enhanced.w0, tone_pitch(2)));
    puts("p25 tones: a word counts only if the model's own test gives it");
}

/*
 * Every row of the table through a real decode: ten frames of the row's pitch
 * code and voicing word with its tone harmonics loud play the tone model once
 * the prediction has settled (from the fourth), and three repeats after them
 * play it again, at the row's tone pitch and harmonics.
 */
static void
test_every_row_plays(void) {
    int i = 0, b0, b1, l1, l2;
    while (mbe_imbe4400_tone_row(i, &b0, &b1, &l1, &l2)) {
        struct stream s;
        char imbe_d[88];
        float logm[57], out[160];
        int K;
        stream_init(&s);
        tone_amplitudes(logm, harmonics_of(b0, &K), l1, l2, 11.0f, 2.0f);
        for (int f = 0; f < 13; ++f) {
            if (f < 10) {
                build_frame(imbe_d, b0, (unsigned)b1, logm, &s.prev);
                play(out, &s, imbe_d, 0);
            } else {
                play_repeat(out, &s, 0);
            }
            if (f >= 3) {
                assert(mbe_frame_mark(&s.enhanced) == MBE_FRAME_MARK_TONE);
                assert(s.prev.Vl[0] == tone_word(b0, l1, l2) && same_float(s.enhanced.w0, tone_pitch(b0)));
            }
        }
        ++i;
    }
    assert(i == 120);
    puts("p25 tones: every row plays the tone through a real decode and three repeats");
}

/*
 * Only the tone model is marked MBE_FRAME_MARK_TONE, by the synthesis of the
 * frame that plays it: a history whose mark says tone but which holds no
 * tone word plays its repeat as the same history unmarked, through the P25
 * and the ProVoice data paths. A voiced model then carries the mark a voiced
 * model rendered carries (MBE_FRAME_MARK_ONSET_COLUMNS); a model with no voiced
 * band carries none, in all three states, where its decode had left
 * MBE_FRAME_MARK_PITCH_ABSENT (a frame with no voiced band at b0 60): the
 * decoded mark the caller's state overwrote is not recovered. The decoders' own
 * marks reach the history untouched.
 */
static void
test_forged_tone_mark(void) {
    char imbe_d[88];
    float logm[57], out[160], forged_out[160], plain_out[160];
    int K;
    for (int provoice = 0; provoice < 2; ++provoice) {
        struct stream s;
        stream_init(&s);
        const int L = harmonics_of(60, &K);
        tone_amplitudes(logm, L, 0, 0, 0.0f, 6.0f);
        build_frame(imbe_d, 60, 0x7Fu, logm, &s.prev);
        play(out, &s, imbe_d, provoice);
        assert(mbe_frame_mark(&s.prev) == MBE_FRAME_MARK_ONSET_COLUMNS && s.prev.Vl[0] == 0);

        struct stream forged = s, plain = s;
        mbe_set_frame_mark(&forged.prev, MBE_FRAME_MARK_TONE);
        play_repeat(forged_out, &forged, provoice);
        play_repeat(plain_out, &plain, provoice);
        assert(same_samples(forged_out, plain_out, 160));
        /* The forged mark gives way to the one a decode leaves a voiced model. */
        assert(mbe_frame_mark(&forged.enhanced) == MBE_FRAME_MARK_ONSET_COLUMNS);
        assert(mbe_frame_mark(&forged.prev) == MBE_FRAME_MARK_ONSET_COLUMNS);
        assert(mbe_frame_mark(&plain.enhanced) == MBE_FRAME_MARK_ONSET_COLUMNS);

        /* The decoder's own mark: no voiced band at a code outside 128..183. */
        build_frame(imbe_d, 60, 0x00u, logm, &s.prev);
        play(out, &s, imbe_d, provoice);
        assert(mbe_frame_mark(&s.prev) == MBE_FRAME_MARK_PITCH_ABSENT);
        assert(mbe_frame_mark(&s.enhanced) == MBE_FRAME_MARK_PITCH_ABSENT);

        /* That history marked as a tone: a repeat plays it as unmarked. */
        struct stream unvoiced_forged = s, unvoiced_plain = s;
        mbe_set_frame_mark(&unvoiced_forged.prev, MBE_FRAME_MARK_TONE);
        mbe_set_frame_mark(&unvoiced_plain.prev, MBE_FRAME_MARK_NONE);
        play_repeat(forged_out, &unvoiced_forged, provoice);
        play_repeat(plain_out, &unvoiced_plain, provoice);
        assert(same_samples(forged_out, plain_out, 160));
        assert(mbe_frame_mark(&unvoiced_forged.cur) == MBE_FRAME_MARK_NONE);
        assert(mbe_frame_mark(&unvoiced_forged.prev) == MBE_FRAME_MARK_NONE);
        assert(mbe_frame_mark(&unvoiced_forged.enhanced) == MBE_FRAME_MARK_NONE);
        /* Left alone, the repeat keeps the decoded mark. */
        struct stream decoded = s;
        play_repeat(out, &decoded, provoice);
        assert(mbe_frame_mark(&decoded.prev) == MBE_FRAME_MARK_PITCH_ABSENT);
        assert(mbe_frame_mark(&decoded.enhanced) == MBE_FRAME_MARK_PITCH_ABSENT);
    }
    puts("p25 tones: the tone mark is the tone model's alone");
}

/*
 * The public parameter decoder leaves 0 in Vl[0] on every frame that is not a
 * tone: a special frame (b0 255, return 1) decoded into a state that held a
 * tone word clears it there, and leaves the history it is given untouched (its
 * word included: the process API's repeat takes the tone from it).
 */
static void
test_public_decoder_clears_the_word(void) {
    char imbe_d[88];
    float logm[57];
    int K;
    mbe_parms history = fresh_history();
    tone_amplitudes(logm, harmonics_of(53, &K), 4, 7, 11.0f, 2.0f);
    build_frame(imbe_d, 53, 0x70u, logm, &history);
    mbe_parms cur = decode(imbe_d, &history);
    assert(cur.Vl[0] == tone_word(53, 4, 7));
    mbe_parms prev = cur;
    const mbe_parms before = prev;

    special_frame(imbe_d);
    const int rc = mbe_decodeImbe4400Parms(imbe_d, &cur, &prev);
    assert(rc == 1);
    (void)rc;
    assert(cur.Vl[0] == 0);
    assert(prev.Vl[0] == before.Vl[0] && prev.L == before.L && same_float(prev.w0, before.w0));
    for (int l = 0; l <= 56; ++l) {
        assert(prev.Vl[l] == before.Vl[l] && same_float(prev.Ml[l], before.Ml[l])
               && same_float(prev.log2Ml[l], before.log2Ml[l]));
    }
    puts("p25 tones: the public decoder clears the word on a special frame");
}

/* Two states alike byte for byte (copied to bytes, not compared as floats). */
static int
same_state(const mbe_parms* a, const mbe_parms* b) {
    unsigned char x[sizeof(mbe_parms)], y[sizeof(mbe_parms)];
    memcpy(x, a, sizeof(x));
    memcpy(y, b, sizeof(y));
    for (size_t i = 0; i < sizeof(x); ++i) {
        if (x[i] != y[i]) {
            return 0;
        }
    }
    return 1;
}

/*
 * A status error is not a frame: the public parameter decoder given a bit that
 * is not 0 or 1 after a tone frame returns MBE_STATUS_INVALID_BITS and writes
 * nothing, so cur_mp keeps the tone word it held and both states are
 * unchanged byte for byte; given no state it returns
 * MBE_STATUS_INVALID_ARGUMENT and writes nothing either.
 */
static void
test_public_decoder_status_error(void) {
    char imbe_d[88];
    float logm[57];
    int K;
    mbe_parms history = fresh_history();
    tone_amplitudes(logm, harmonics_of(53, &K), 4, 7, 11.0f, 2.0f);
    build_frame(imbe_d, 53, 0x70u, logm, &history);
    mbe_parms cur = decode(imbe_d, &history);
    assert(cur.Vl[0] == tone_word(53, 4, 7));
    mbe_parms prev = cur;
    const mbe_parms cur_before = cur, prev_before = prev;

    imbe_d[5] = 2;
    int rc = mbe_decodeImbe4400Parms(imbe_d, &cur, &prev);
    assert(rc == MBE_STATUS_INVALID_BITS);
    assert(same_state(&cur, &cur_before) && same_state(&prev, &prev_before) && cur.Vl[0] == tone_word(53, 4, 7));
    imbe_d[5] = 0;
    rc = mbe_decodeImbe4400Parms(imbe_d, &cur, NULL);
    assert(rc == MBE_STATUS_INVALID_ARGUMENT);
    assert(same_state(&cur, &cur_before));
    (void)rc;
    puts("p25 tones: a status error of the public decoder writes nothing");
}

/*
 * ProVoice keeps no tone word: Vl[0] reads 0 in all three states after its
 * frames, a repeat of a history that holds a P25 tone word included (a stream
 * moved between the codecs' entry points, outside the stream contract), which
 * plays no tone model either. A P25 repeat after that frame plays the repeated
 * model as speech: the decoded tone frame's own voicing at its P25 pitch,
 * unmarked, no word anywhere.
 */
static void
test_provoice_keeps_no_word(void) {
    struct stream pv;
    float out[160];
    stream_after_tone(&pv);
    const mbe_parms decoded = pv.prev;
    play_repeat(out, &pv, 1);
    assert(mbe_frame_mark(&pv.enhanced) != MBE_FRAME_MARK_TONE);
    assert(pv.cur.Vl[0] == 0 && pv.prev.Vl[0] == 0 && pv.enhanced.Vl[0] == 0);

    play_repeat(out, &pv, 0);
    assert(mbe_frame_mark(&pv.enhanced) != MBE_FRAME_MARK_TONE);
    assert(pv.cur.Vl[0] == 0 && pv.prev.Vl[0] == 0 && pv.enhanced.Vl[0] == 0);
    /* Speech plays the code's pitch, eq 46 on the 2^-19 grid, which is the
     * tone model's too: the voicing and the mark tell the two apart. */
    assert(same_float(pv.enhanced.w0, decoded.w0) && same_float(pv.enhanced.w0, tone_pitch(53)));
    assert(pv.enhanced.L == decoded.L);
    for (int l = 1; l <= decoded.L; ++l) {
        assert(pv.enhanced.Vl[l] == decoded.Vl[l]);
    }
    puts("p25 tones: ProVoice keeps no word; a P25 repeat after it plays speech");
}

/*
 * A tone across the repeat limit: three repeats of a tone frame play the tone
 * model (marked, at the tone pitch, not muted), the fourth mutes (the noise
 * generator still runs), and the fifth resets the model, which clears the word
 * and the mark.
 */
static void
test_tone_repeat_limit(void) {
    struct stream s;
    char imbe_d[88];
    float out[160];
    mbe_process_result result;
    stream_after_tone(&s);
    special_frame(imbe_d);
    for (int r = 1; r <= 5; ++r) {
        const float seed = s.enhanced.noiseSeed;
        mbe_initProcessResult(&result);
        const int rc = mbe_processImbe4400Dataf(out, &result, imbe_d, &s.cur, &s.prev, &s.enhanced);
        assert(rc >= 0);
        (void)rc;
        assert((result.flags & MBE_PROCESS_FLAG_REPEAT) != 0u);
        const int muted = (result.flags & MBE_PROCESS_FLAG_MUTE) != 0u;
        if (r <= 3) {
            assert(!muted && s.enhanced.Vl[0] == tone_word(53, 4, 7));
            assert(mbe_frame_mark(&s.enhanced) == MBE_FRAME_MARK_TONE && same_float(s.enhanced.w0, tone_pitch(53)));
        } else if (r == 4) {
            assert(muted && s.enhanced.repeatCount == 4);
            assert(!same_float(s.enhanced.noiseSeed, seed));
        } else {
            assert(s.cur.Vl[0] == 0 && s.prev.Vl[0] == 0 && s.enhanced.Vl[0] == 0);
            assert(mbe_frame_mark(&s.enhanced) == MBE_FRAME_MARK_NONE);
        }
    }
    puts("p25 tones: three repeats play the tone, the fourth mutes, the reset clears the word and the mark");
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
 * The P25 tone table pinned: its 120 rows (b0, b1, l1, l2 and kind), sorted by
 * b0, each with 1 <= l1 <= l2 <= L of b0 and a voicing word of b0's K bits, the
 * rows of one (b0, b1) pair all dual or all single tones, the rows of one code
 * that name the same two harmonics all of one kind (the four call-progress rows
 * dual tones of their own kind, the others of one amplitude); the index derived
 * from the rows (the first row of each code 0..197 and the end); and an FNV-1a
 * hash of the rows' fields in order and then of the 199 index entries
 * (P25_TONE_TABLE_HASH): every one-unit change of a field or an entry was
 * checked to move it.
 */
#define P25_TONE_TABLE_HASH UINT32_C(0x0C608443)

static void
test_tone_table_pinned(void) {
    uint32_t hash = UINT32_C(2166136261);
    int rows = 0, last_b0 = -1;
    int b0, b1, l1, l2;
    while (mbe_imbe4400_tone_row(rows, &b0, &b1, &l1, &l2)) {
        int K;
        const int L = harmonics_of(b0, &K);
        assert(b0 >= last_b0 && b0 <= 197);
        assert(l1 >= 1 && l1 <= l2 && l2 <= L && b1 > 0 && b1 < (1 << K));
        for (int other = 0; other < rows; ++other) {
            int ob0, ob1, ol1, ol2;
            const int found = mbe_imbe4400_tone_row(other, &ob0, &ob1, &ol1, &ol2);
            assert(found);
            assert(ob0 != b0 || ob1 != b1 || ((ol1 == ol2) == (l1 == l2)));
            assert(ob0 != b0 || ob1 != b1 || ol1 != l1 || ol2 != l2);
            assert(ob0 != b0 || ol1 != l1 || ol2 != l2
                   || mbe_imbe4400_tone_row_progress(other) == mbe_imbe4400_tone_row_progress(rows));
        }
        const int kind = mbe_imbe4400_tone_row_progress(rows);
        assert(kind == 0 || (kind == 1 && l1 != l2));
        hash = fnv1a_add(hash, (uint32_t)b0);
        hash = fnv1a_add(hash, (uint32_t)b1);
        hash = fnv1a_add(hash, (uint32_t)l1);
        hash = fnv1a_add(hash, (uint32_t)l2);
        hash = fnv1a_add(hash, (uint32_t)kind);
        last_b0 = b0;
        ++rows;
    }
    assert(rows == 120 && mbe_imbe4400_tone_row_progress(rows) == -1);
    for (int code = 0; code <= 198; ++code) {
        int below = 0;
        for (int i = 0; i < rows; ++i) {
            const int found = mbe_imbe4400_tone_row(i, &b0, NULL, NULL, NULL);
            assert(found);
            below += (b0 < code) ? 1 : 0;
        }
        const int entry = mbe_imbe4400_tone_first_row(code);
        assert(entry == below);
        hash = fnv1a_add(hash, (uint32_t)entry);
    }
    assert(mbe_imbe4400_tone_first_row(-1) == -1 && mbe_imbe4400_tone_first_row(199) == -1);
    /* The rows tested at a code (its own, and the call-progress rows of its
     * group of four) that name the same two harmonics are of one kind, so a
     * word's harmonics tell its kind. */
    for (int code = 0; code < 208; ++code) {
        for (int x = 0; x < rows; ++x) {
            for (int y = 0; y < rows; ++y) {
                /* Zero-initialised: MSVC (C4701) cannot see that the &&
                 * short-circuit leaves the y fields unread when x fails. */
                int xb0 = 0, xl1 = 0, xl2 = 0, yb0 = 0, yl1 = 0, yl2 = 0, xb1 = 0, yb1 = 0;
                const int found = mbe_imbe4400_tone_row(x, &xb0, &xb1, &xl1, &xl2)
                                  && mbe_imbe4400_tone_row(y, &yb0, &yb1, &yl1, &yl2);
                assert(found);
                const int xk = mbe_imbe4400_tone_row_progress(x), yk = mbe_imbe4400_tone_row_progress(y);
                const int xt = xb0 == code || (xk == 1 && (xb0 + 40) / 4 == (code + 40) / 4);
                const int yt = yb0 == code || (yk == 1 && (yb0 + 40) / 4 == (code + 40) / 4);
                assert(!(xt && yt && xl1 == yl1 && xl2 == yl2) || xk == yk);
                /* Rows that fit one model together (one code, one word) are
                 * single tones, so at most one of them passes the tone test
                 * (imbe_tone_word()). */
                assert(x == y || !(xt && yt && xb1 == yb1) || (xl1 == xl2 && yl1 == yl2));
            }
        }
    }
    printf("p25 tones: the table's 120 rows and index pinned (hash 0x%08X)\n", (unsigned)hash);
    assert(hash == P25_TONE_TABLE_HASH);
}

/* Whether two states are alike but for the tone word in Vl[0]. */
static int
same_state_but_word(const mbe_parms* a, const mbe_parms* b) {
    mbe_parms x = *a, y = *b;
    x.Vl[0] = 0;
    y.Vl[0] = 0;
    return same_state(&x, &y);
}

/* `s` with the tone harmonics' history magnitudes at `level` and every other
 * magnitude 1..L at 0. */
static void
history_at_level(struct stream* s, int l1, int l2, float level) {
    for (int l = 1; l <= s->prev.L; ++l) {
        s->prev.Ml[l] = (l == l1 || l == l2) ? level : 0.0f;
    }
}

/*
 * The levels the tone player writes are decided where the tone is taken: a
 * repeat of a real DTMF 1 history (b0 53, harmonics 4 and 7) whose two tone
 * magnitudes a caller set to FLT_MIN, the others 0, would be played at
 * subnormal levels (0.988 FLT_MIN times each droop, about 0.987 FLT_MIN),
 * which the predicate refuses: the tone is not taken, and the repeat plays
 * as the same history with the tone word cleared, sample for sample, the
 * three returned states alike but for the word itself (which a repeat
 * carries), unmarked. The rows' levels across their ranges are
 * test_progress_levels_ladder()'s (call progress, two different levels a row)
 * and test_one_amplitude_rows_keep_the_mark()'s.
 */
static void
test_tone_levels_decided_once(void) {
    struct stream base;
    stream_after_tone(&base);
    struct stream forged = base;
    history_at_level(&forged, 4, 7, FLT_MIN);
    struct stream plain = forged;
    plain.prev.Vl[0] = 0;
    float with_word[160], without[160];
    play_repeat(with_word, &forged, 0);
    play_repeat(without, &plain, 0);
    assert(mbe_frame_mark(&forged.enhanced) != MBE_FRAME_MARK_TONE);
    assert(same_samples(with_word, without, 160));
    assert(same_state_but_word(&forged.cur, &plain.cur) && same_state_but_word(&forged.prev, &plain.prev)
           && same_state_but_word(&forged.enhanced, &plain.enhanced));

    puts("p25 tones: the levels decided once (a DTMF history at FLT_MIN plays as speech)");
}

/* Whether the mid-frame model P25's rendering builds for `cur` after `prev`
 * (the last frame played) is cur's own model, as P25's rendering renders it. */
static int
mid_is_own(const mbe_parms* prev, const mbe_parms* cur, enum mbe_voiced_synthesis rendering) {
    struct mbe_subframe_model mid, own;
    mbe_subframe_mid_model(prev, cur, 0, MBE_SYNTHESIS_CONTINUES, rendering, &mid);
    mbe_subframe_rendered_own_model(cur, rendering, &own);
    return same_subframe_model(&mid, &own);
}

/* Two mid-frame models of `cur`, after `a` and after `b`, alike by their bits. */
static int
same_mid_model(const mbe_parms* a, const mbe_parms* b, const mbe_parms* cur, enum mbe_voiced_synthesis rendering) {
    struct mbe_subframe_model x, y;
    mbe_subframe_mid_model(a, cur, 0, MBE_SYNTHESIS_CONTINUES, rendering, &x);
    mbe_subframe_mid_model(b, cur, 0, MBE_SYNTHESIS_CONTINUES, rendering, &y);
    return same_subframe_model(&x, &y);
}

/* The state the data path hands the synthesis for the frame `played` left
 * (after `prev`): the frame's model as rendered (pitch, harmonics, voicing,
 * magnitudes, log2Ml, mark), with everything the synthesis writes cleared (the
 * train, pulsed and low-cut slots, the unvoiced overlap, the phases 1..56) and
 * the generator where the frame before left it. From that state, rendering the
 * frame and advancing it unrendered leave the same train, slots, phases and
 * generator, and those the data path left (`played`). */
static void
assert_advance_as_render(const mbe_parms* prev, const mbe_parms* played) {
    mbe_parms before = *played;
    memset(before.noiseOverlap, 0, sizeof(before.noiseOverlap));
    memset(before.previousUw, 0, sizeof(before.previousUw));
    memset(before.PSIl, 0, sizeof(before.PSIl));
    for (int l = 1; l <= 56; ++l) {
        before.PHIl[l] = 0.0f;
    }
    before.noiseSeed = prev->noiseSeed;
    mbe_parms rendered = before, advanced = before;
    float scratch[160] = {0.0f};
    mbe_synthesize_subframes(scratch, &rendered, prev, NULL, 1.0f, MBE_SYNTHESIS_CONTINUES,
                             MBE_VOICED_SYNTHESIS_DVSI_IMBE);
    mbe_advance_subframes(&advanced, prev, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI_IMBE);
    for (int i = 0; i < 96; ++i) {
        assert(same_float(rendered.noiseOverlap[i], advanced.noiseOverlap[i]));
        assert(same_float(rendered.noiseOverlap[i], played->noiseOverlap[i]));
    }
    for (int l = 0; l <= 56; ++l) {
        assert(same_float(rendered.PSIl[l], advanced.PSIl[l]) && same_float(rendered.PHIl[l], advanced.PHIl[l]));
        assert(same_float(rendered.PSIl[l], played->PSIl[l]) && same_float(rendered.PHIl[l], played->PHIl[l]));
    }
    assert(same_float(rendered.noiseSeed, advanced.noiseSeed) && same_float(rendered.noiseSeed, played->noiseSeed));
}

/* One frame of a stream at pitch code b0, voicing word `word`, log2 amplitude
 * `rest` at every harmonic (a loud voiced or unvoiced frame, above the quiet
 * gain's knee), with the result `result` (NULL: a clean frame); returns the
 * result's flags. */
static unsigned
play_frame(struct stream* s, int b0, unsigned word, float rest, mbe_process_result* result) {
    char imbe_d[88];
    float logm[57], out[160];
    int K;
    tone_amplitudes(logm, harmonics_of(b0, &K), 0, 0, 0.0f, rest);
    build_frame(imbe_d, b0, word, logm, &s->prev);
    mbe_process_result clean;
    mbe_process_result* r = result ? result : &clean;
    if (result == NULL) {
        mbe_initProcessResult(&clean);
    }
    const int rc = mbe_processImbe4400Dataf(out, r, imbe_d, &s->cur, &s->prev, &s->enhanced);
    assert(rc >= 0);
    (void)rc;
    return r->flags;
}

/*
 * The frame after a P25 tone model takes its own model at mid-frame, in P25's
 * rendering (as a tone frame takes its own: DVSI's decoder plays the frame's
 * own model from mid-frame on, the tone fading out under it over the first
 * subframe). A stream plays a real DTMF 1 frame (b0 53, harmonics 4 and 7),
 * whose last frame played is then a tone model by the decoder's own test, and
 * then, through the P25 data path, one frame of each kind that can follow it:
 * a voiced frame (b0 80, word 111110000), a frame with no voiced band at a
 * code that lacks a pitch (b0 25, marked MBE_FRAME_MARK_PITCH_ABSENT, whose
 * columns' hold would otherwise keep the tone's bands to mid-frame), a frame
 * with no voiced band at a reserved code (b0 150, the pulsed state, read: the
 * validity counter the tone model left at 0 rises to 1, the code read), and a
 * voiced frame the error rate mutes (advanced unrendered). For each, the
 * mid-frame model the rendering builds after the tone model is the frame's own
 * model, bit for bit; after the same state with the tone's mark and word
 * cleared (no tone model) it is the ordinary one, which for the voiced frame
 * differs from it; in D-STAR's, rate 33's and ProVoice's renderings the tone
 * state changes nothing (the same mid-frame model as after the cleared state);
 * rendering the frame and advancing it leave the same state, and so does the
 * data path (the muted frame's advance included). The frame after those (a
 * voiced frame at b0 86) takes the ordinary mid-frame model, not its own.
 * Another tone frame and the lost frames that repeat the tone (the first
 * three played, the fourth muted and advanced) are tone frames themselves and
 * take their own model by their mark; the repeat limit's reset model after
 * them (the fifth lost frame, its word cleared) follows the tone model the
 * fourth left and takes its own model at mid-frame too.
 */
static void
test_frame_after_tone_model(void) {
    struct kind {
        int b0;
        unsigned word;
        int muted;
    };
    static const struct kind kinds[] = {{80, 0x1F0u, 0}, {25, 0u, 0}, {150, 0u, 0}, {80, 0x1F0u, 1}};

    static const enum mbe_voiced_synthesis others[] = {MBE_VOICED_SYNTHESIS_DVSI, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450,
                                                       MBE_VOICED_SYNTHESIS_DVSI_PROVOICE};

    for (size_t k = 0; k < sizeof(kinds) / sizeof(kinds[0]); ++k) {
        struct stream s;
        stream_after_tone(&s);
        const mbe_parms tone = s.enhanced;
        require(mbe_imbe4400_tone_model(&tone));
        mbe_parms plain = tone;
        mbe_set_frame_mark(&plain, MBE_FRAME_MARK_NONE);
        plain.Vl[0] = 0;
        require(!mbe_imbe4400_tone_model(&plain));

        mbe_process_result result;
        mbe_initProcessResult(&result);
        if (kinds[k].muted) {
            /* A clean frame (C0 decoded, no repeat) on a history whose error
             * rate (caller state) is past the muting threshold. */
            result.flags |= MBE_PROCESS_FLAG_C0_VALID;
            s.prev.errorRate = 0.2f;
        }
        const unsigned flags = play_frame(&s, kinds[k].b0, kinds[k].word, 3.0f, &result);
        assert(((flags & MBE_PROCESS_FLAG_MUTE) != 0u) == (kinds[k].muted != 0));
        assert((flags & MBE_PROCESS_FLAG_REPEAT) == 0u);
        const mbe_parms after = s.enhanced;
        assert(mbe_frame_mark(&after) != MBE_FRAME_MARK_TONE);
        require(mid_is_own(&tone, &after, MBE_VOICED_SYNTHESIS_DVSI_IMBE));
        require(kinds[k].b0 != 80 || !mid_is_own(&plain, &after, MBE_VOICED_SYNTHESIS_DVSI_IMBE));
        assert(kinds[k].b0 != 25 || mbe_frame_mark(&after) == MBE_FRAME_MARK_PITCH_ABSENT);
        for (size_t r = 0; r < sizeof(others) / sizeof(others[0]); ++r) {
            require(same_mid_model(&tone, &plain, &after, others[r]));
        }
        assert_advance_as_render(&tone, &after);
        if (kinds[k].b0 == 150) {
            assert(same_float(after.noiseOverlap[MBE_PULSED_READ_SLOT], MBE_PULSED_READ));
            assert(same_float(after.noiseOverlap[MBE_PULSED_COUNT_SLOT], 1.0f));
        }
        /* The frame after it: the ordinary mid-frame model. */
        (void)play_frame(&s, 86, 0x3C0u, 3.0f, NULL);
        require(!mid_is_own(&after, &s.enhanced, MBE_VOICED_SYNTHESIS_DVSI_IMBE));
    }

    /* Another tone frame: its own model by its mark (and after a tone model). */
    struct stream s;
    char imbe_d[88];
    float logm[57], out[160];
    int K;
    stream_after_tone(&s);
    mbe_parms before = s.enhanced;
    tone_amplitudes(logm, harmonics_of(53, &K), 4, 7, 11.0f, 2.0f);
    build_frame(imbe_d, 53, 0x70u, logm, &s.prev);
    play(out, &s, imbe_d, 0);
    require(mbe_imbe4400_tone_model(&s.enhanced) && mid_is_own(&before, &s.enhanced, MBE_VOICED_SYNTHESIS_DVSI_IMBE));

    /* The lost frames: three repeats play the tone model, the fourth mutes, the
     * fifth is the repeat limit's reset model. */
    for (int r = 1; r <= 5; ++r) {
        before = s.enhanced;
        mbe_process_result result;
        mbe_initProcessResult(&result);
        special_frame(imbe_d);
        const int rc = mbe_processImbe4400Dataf(out, &result, imbe_d, &s.cur, &s.prev, &s.enhanced);
        assert(rc >= 0 && (result.flags & MBE_PROCESS_FLAG_REPEAT) != 0u);
        (void)rc;
        require(mbe_imbe4400_tone_model(&before));
        require(mid_is_own(&before, &s.enhanced, MBE_VOICED_SYNTHESIS_DVSI_IMBE));
        require(mbe_imbe4400_tone_model(&s.enhanced) == (r <= 4));
        assert(r <= 4 || (s.enhanced.Vl[0] == 0 && mbe_frame_mark(&s.enhanced) == MBE_FRAME_MARK_NONE));
        assert_advance_as_render(&before, &s.enhanced);
    }
    puts("p25 tones: the frame after a tone model takes its own model at mid-frame, each kind of frame");
}

/* Exact comparison of the library's float arithmetic with the test's: an IEEE
 * library and test, no excess precision, contraction off (the Debug builds of
 * GCC and Clang); elsewhere within IMBE_TEST_LEVEL_TOLERANCE. */
#if FLT_EVAL_METHOD == 0 && !defined(MBELIB_TEST_LIBRARY_FAST_MATH) && defined(MBELIB_TEST_FP_CONTRACT_OFF)
#define EXACT_LEVELS 1
#else
#define EXACT_LEVELS 0
#endif
#define LEVEL_TOLERANCE 1e-6

/* A call-progress tone level as the test forms it: the library's spectral
 * enhancement (mbe_spectralAmpEnhanceWithRm0(), P25's high-band gain) run on a
 * copy of the decoded model, the magnitude it leaves at l, divided by the
 * unvoiced factor 0.2046 / sqrt(w0) (a float, as the synthesis forms it) where
 * the decoded model holds l unvoiced, times 0.988 and sinc^2(pi l / 256), in
 * double, rounded to float. */
static float
progress_level(const mbe_parms* decoded, int l) {
    mbe_parms enhanced = *decoded;
    (void)mbe_spectralAmpEnhanceWithRm0(&enhanced, MBE_HIGH_BAND_GAIN_IMBE);
    const float factor = 0.2046f / sqrtf(decoded->w0);
    const double across = (decoded->Vl[l] == 0) ? (double)factor : 1.0;
    return (float)(0.988 * droop(l) * ((double)enhanced.Ml[l] / across));
}

static int
level_matches(float played, float reference) {
    if (EXACT_LEVELS) {
        return same_float(played, reference);
    }
    return fabs((double)played / (double)reference - 1.0) < LEVEL_TOLERANCE;
}

/*
 * The four call-progress rows (dial 143, ring 186, busy 92 and 163 at 189), by
 * frames built as DVSI's encoder builds a tone (the IMBE encoder's quantizer,
 * the row's code and word, the two tone harmonics loud, the decoded tone
 * magnitudes unequal): with the row's word the frame passes (the public
 * decoder returns the word), with a word one band off it does not; with the
 * other harmonics raised together the frame passes exactly while their rms stays
 * under 0.33 of the tone's (passing above 0.31, failing under 0.35); a frame
 * that passes plays a tone model at the code's pitch whose two harmonics keep
 * levels of their own, each the magnitude the frame's spectral enhancement
 * leaves there, across the unvoiced factor where the frame decodes the
 * harmonic unvoiced (ring's harmonic 6, whose band its word leaves unvoiced),
 * times 0.988 and its droop (bit for bit where the arithmetic is exact, within
 * 1e-6 elsewhere), in a ratio that is not the droops', every other harmonic
 * unvoiced at 0, marked as a tone; the model passes the decoder's own test of
 * a tone model, with any two positive normal levels at the tone harmonics and
 * with none that is 0, subnormal, negative, infinite or not a number, and a
 * repeat of the history plays it again. A history whose
 * word a caller set where the decode leaves none (the other magnitudes too
 * large) plays as no word. Every row of the table has a kind, the four these
 * and the 116 others of one amplitude.
 */
static void
test_call_progress_rows(void) {
    int i = 0, b0, b1, l1, l2, progress = 0;
    while (mbe_imbe4400_tone_row(i, &b0, &b1, &l1, &l2)) {
        const int kind = mbe_imbe4400_tone_row_progress(i++);
        assert(kind == 0 || kind == 1);
        if (!kind) {
            continue;
        }
        ++progress;
        char imbe_d[88];
        float logm[57], out[160];
        int K;
        const int L = harmonics_of(b0, &K);
        tone_amplitudes(logm, L, l1, l2, 11.0f, 2.0f);
        logm[l2] = 10.2f;
        mbe_parms frame = settled(imbe_d, b0, (unsigned)b1, logm);
        assert(frame.Vl[0] == tone_word(b0, l1, l2));
        const mbe_parms off_band = settled(imbe_d, b0, (unsigned)b1 ^ 1u, logm);
        assert(off_band.Vl[0] == 0);

        /* The share: the other harmonics raised together past where it crosses 0.33. */
        double highest_pass = 0.0, lowest_fail = 1.0e9;
        for (int step = 0; step < 96; ++step) {
            tone_amplitudes(logm, L, l1, l2, 11.0f, 8.9f + ((float)step / 64.0f));
            frame = settled(imbe_d, b0, (unsigned)b1, logm);
            const double share = others_over_tone(&frame, l1, l2);
            const int passes = share < 0.33;
            assert((frame.Vl[0] == tone_word(b0, l1, l2)) == passes);
            highest_pass = passes ? running_max(highest_pass, share) : highest_pass;
            lowest_fail = passes ? lowest_fail : running_min(lowest_fail, share);
        }
        assert(highest_pass > 0.31 && lowest_fail < 0.35);

        /* The model played. */
        struct stream s;
        stream_init(&s);
        tone_amplitudes(logm, L, l1, l2, 11.0f, 2.0f);
        logm[l2] = 10.2f;
        for (int f = 0; f < 4; ++f) {
            build_frame(imbe_d, b0, (unsigned)b1, logm, &s.prev);
            play(out, &s, imbe_d, 0);
        }
        const mbe_parms decoded = s.prev;
        const mbe_parms* model = &s.enhanced;
        assert(decoded.Vl[0] == tone_word(b0, l1, l2) && mbe_frame_mark(model) == MBE_FRAME_MARK_TONE);
        assert(same_float(model->w0, tone_pitch(b0)) && model->L == decoded.L && model->K == decoded.K);
        for (int l = 1; l <= model->L; ++l) {
            const int tone = l == l1 || l == l2;
            assert(model->Vl[l] == tone);
            require(tone ? level_matches(model->Ml[l], progress_level(&decoded, l)) : same_float(model->Ml[l], 0.0f));
        }
        const double ratio = ((double)model->Ml[l2] / (double)model->Ml[l1]) / (droop(l2) / droop(l1));
        assert(fabs(ratio - 1.0) > 0.01);
        require(mbe_imbe4400_tone_model(model));
        /* What the predicate leaves free on a call-progress model: the ratio
         * of its two levels, each anywhere in [2^-64, 2^30] (the range every
         * played level lies inside: the state of a stream that played the tone
         * at those levels); a level outside it (FLT_MIN, 2^-64 less an ulp,
         * 2^30 plus an ulp, FLT_MAX), 0, subnormal, negative, infinite or not
         * a number is no tone model. */
        static const uint32_t free_levels[][2] = {{0x1F800000u, 0x4E800000u},
                                                  {0x41F00000u, 0x428C0000u},
                                                  {0x3F800000u, 0x3F800000u},
                                                  {0x4E800000u, 0x1F800000u}};
        static const uint32_t no_level[] = {0x00000000u, 0x00000001u, 0xBF800000u, 0x7FC00000u, 0x7F800000u,
                                            0x00800000u, 0x1F7FFFFFu, 0x4E800001u, 0x7F7FFFFFu};
        for (size_t k = 0; k < sizeof(free_levels) / sizeof(free_levels[0]); ++k) {
            mbe_parms forged = *model;
            memcpy(&forged.Ml[l1], &free_levels[k][0], sizeof(float));
            memcpy(&forged.Ml[l2], &free_levels[k][1], sizeof(float));
            require(mbe_imbe4400_tone_model(&forged));
        }
        for (size_t k = 0; k < sizeof(no_level) / sizeof(no_level[0]); ++k) {
            mbe_parms forged = *model;
            memcpy(&forged.Ml[(k % 2) ? l2 : l1], &no_level[k], sizeof(float));
            require(!mbe_imbe4400_tone_model(&forged));
        }
        play_repeat(out, &s, 0);
        require(mbe_frame_mark(&s.enhanced) == MBE_FRAME_MARK_TONE && mbe_imbe4400_tone_model(&s.enhanced));

        /* The row's word on a history the decode leaves none in. */
        struct stream speech;
        stream_after_frame(&speech, b0, (unsigned)b1, l1, l2, 11.0f, 10.5f);
        assert(speech.prev.Vl[0] == 0);
        assert_word_plays_as_none(&speech, tone_word(b0, l1, l2));
    }
    assert(i == 120 && progress == 4);
    puts("p25 tones: the call-progress rows, their own two levels and their 0.33 share");
}

/* Whether a frame at pitch code b0 with word `word` and the row's harmonics
 * loud passes as that row: its decoded word, after eight frames. */
static int
passes_at(int b0, unsigned word, int l1, int l2, char imbe_d[88]) {
    float logm[57];
    int K;
    tone_amplitudes(logm, harmonics_of(b0, &K), l1, l2, 11.0f, 2.0f);
    /* A named copy: an array member of a struct returned by value is no lvalue (MSVC's C4223). */
    const mbe_parms frame = settled(imbe_d, b0, word, logm);
    return frame.Vl[0] == tone_word(b0, l1, l2);
}

/*
 * A call-progress row passes at any pitch code of its group of four (the
 * codes 4k - 40 .. 4k - 37 of its own code, of one harmonic and one band
 * count, so that its voicing word means the same bands), with the row's own
 * word; the word a passing frame carries holds the frame's code, and the tone
 * model plays at that code's pitch, at the row's harmonics. Built as DVSI's
 * encoder builds a tone: each of the four rows at each code of its group
 * passes (the public decoder returns the frame's code's word), with a word one
 * band off it does not, and at the codes just outside the group (one below its
 * first, one above its last) it does not: those frames play as speech. A
 * DTMF row passes at its own code only (DTMF 1, b0 53, at 52, 54 and 55 of
 * its group, word 1110000: no word). A repeat of a history holding a word the
 * decode's own test does not give on that model plays as no word: another
 * code of the group in the word (a frame at 141 with code 143's word), a
 * call-progress word on a model of another group (the dial tone's word with
 * code 144, the next group's first, on a code-144 frame), and a DTMF row's
 * word at a neighbouring code of its group (code 55's word for harmonics 4
 * and 7 on a code-55 frame).
 */
static void
test_call_progress_groups(void) {
    int i = 0, b0, b1, l1, l2;
    char imbe_d[88];
    while (mbe_imbe4400_tone_row(i, &b0, &b1, &l1, &l2)) {
        if (mbe_imbe4400_tone_row_progress(i++) != 1) {
            continue;
        }
        const int first = 4 * ((b0 + 40) / 4) - 40;
        int K0;
        const int L0 = harmonics_of(b0, &K0);
        for (int code = first - 1; code <= first + 4; ++code) {
            int K;
            const int L = harmonics_of(code, &K);
            const int inside = code >= first && code <= first + 3;
            assert(!inside || (L == L0 && K == K0));
            const int passes = passes_at(code, (unsigned)b1, l1, l2, imbe_d);
            assert(passes == inside);
            if (!inside) {
                continue;
            }
            const int passes_off = passes_at(code, (unsigned)b1 ^ 1u, l1, l2, imbe_d);
            assert(!passes_off);
            struct stream s;
            float logm[57], out[160];
            stream_init(&s);
            tone_amplitudes(logm, L, l1, l2, 11.0f, 2.0f);
            for (int f = 0; f < 4; ++f) {
                build_frame(imbe_d, code, (unsigned)b1, logm, &s.prev);
                play(out, &s, imbe_d, 0);
            }
            assert(s.prev.Vl[0] == tone_word(code, l1, l2) && mbe_frame_mark(&s.enhanced) == MBE_FRAME_MARK_TONE);
            require(same_float(s.enhanced.w0, tone_pitch(code)) && mbe_imbe4400_tone_model(&s.enhanced));
            for (int l = 1; l <= s.enhanced.L; ++l) {
                assert(s.enhanced.Vl[l] == (l == l1 || l == l2));
            }
        }
    }
    for (int code = 52; code <= 55; ++code) {
        const int passes = passes_at(code, 0x70u, 4, 7, imbe_d);
        assert(passes == (code == 53));
    }

    /* Words the decode's own test does not give on the model they sit in. */
    struct stream at141, at144, at55;
    stream_after_frame(&at141, 141, 0xE00u, 4, 5, 11.0f, 2.0f);
    assert(at141.prev.Vl[0] == tone_word(141, 4, 5));
    assert_word_plays_as_none(&at141, tone_word(143, 4, 5));
    stream_after_frame(&at144, 144, 0xE00u, 4, 5, 11.0f, 2.0f);
    assert(at144.prev.Vl[0] == 0);
    assert_word_plays_as_none(&at144, tone_word(144, 4, 5));
    stream_after_frame(&at55, 55, 0x70u, 4, 7, 11.0f, 2.0f);
    assert(at55.prev.Vl[0] == 0);
    assert_word_plays_as_none(&at55, tone_word(55, 4, 7));
    puts("p25 tones: a call-progress row passes at every code of its group, and only there");
}

/*
 * P25's quiet-frame gain on the tone models: a call-progress tone model takes
 * it, a tone model of one amplitude does not. Frames built as DVSI's encoder
 * builds a tone, quiet (the two tone harmonics at log2 5, every other at -3.5,
 * so that the decoded mean lies under the knee and the gain, by the library's
 * mbe_imbe4400_quiet_gain() on the decoded model, is under 1): the dial tone
 * (b0 143, harmonics 4 and 5) plays a tone model whose two levels are the
 * call-progress levels (progress_level()) times that gain, bit for bit where
 * the arithmetic is exact and within 1e-6 elsewhere, and the model still
 * passes the decoder's own test of a tone model, whose call-progress levels
 * are free, both as the frame rendered and as the last model the next frame
 * reads: that frame (a loud voiced one, b0 80) takes its own model at
 * mid-frame. DTMF 1 (b0 53, harmonics 4 and 7), as quiet, plays at its one
 * amplitude, 0.988 times the rms of its decoded tone magnitudes times each
 * droop, with no gain, and the frame after it takes its own model at
 * mid-frame too.
 */
static void
test_tone_models_and_the_quiet_gain(void) {
    static const struct {
        int b0;
        unsigned word;
        int l1, l2, progress;
    } tones[] = {{143, 0xE00u, 4, 5, 1}, {53, 0x70u, 4, 7, 0}};

    for (size_t t = 0; t < sizeof(tones) / sizeof(tones[0]); ++t) {
        struct stream s;
        char imbe_d[88];
        float logm[57], out[160];
        int K;
        stream_init(&s);
        tone_amplitudes(logm, harmonics_of(tones[t].b0, &K), tones[t].l1, tones[t].l2, 5.0f, -3.5f);
        for (int f = 0; f < 8; ++f) {
            build_frame(imbe_d, tones[t].b0, tones[t].word, logm, &s.prev);
            play(out, &s, imbe_d, 0);
        }
        const mbe_parms decoded = s.prev, model = s.enhanced;
        double gain = 1.0;
        const int quiet = mbe_imbe4400_quiet_gain(&decoded, &gain);
        assert(quiet == 1 && gain < 0.9);
        assert(decoded.Vl[0] == tone_word(tones[t].b0, tones[t].l1, tones[t].l2));
        require(mbe_frame_mark(&model) == MBE_FRAME_MARK_TONE && mbe_imbe4400_tone_model(&model));
        const double rms = sqrt(0.5
                                * (((double)decoded.Ml[tones[t].l1] * decoded.Ml[tones[t].l1])
                                   + ((double)decoded.Ml[tones[t].l2] * decoded.Ml[tones[t].l2])));
        for (int k = 0; k < 2; ++k) {
            const int l = k ? tones[t].l2 : tones[t].l1;
            if (tones[t].progress) {
                const float want = (float)((double)progress_level(&decoded, l) * gain);
                assert(level_matches(model.Ml[l], want));
            } else {
                assert(fabs((double)model.Ml[l] / (0.988 * rms * droop(l)) - 1.0) < 1e-6);
            }
        }
        (void)play_frame(&s, 80, 0x1F0u, 3.0f, NULL);
        require(mid_is_own(&model, &s.enhanced, MBE_VOICED_SYNTHESIS_DVSI_IMBE));
    }
    puts("p25 tones: a call-progress tone model takes the quiet-frame gain, a tone of one amplitude does not");
}

/* A stream whose history (prev_mp) is a real decoded frame of pitch code b0
 * and voicing word `word`, carrying the tone word of harmonics l1 and l2 (as
 * the decode leaves it on a tone frame), with every magnitude
 * 1..L set from `ml` (by bits), every log2Ml to `log2m`, and its last frame
 * played the decoded one. */
static void
history_with(struct stream* s, int b0, unsigned word, int l1, int l2, const uint32_t ml[57], float log2m) {
    stream_after_frame(s, b0, word, l1, l2, 11.0f, 2.0f);
    s->prev.Vl[0] = tone_word(b0, l1, l2);
    for (int l = 1; l <= s->prev.L; ++l) {
        memcpy(&s->prev.Ml[l], &ml[l], sizeof(float));
        s->prev.log2Ml[l] = log2m;
    }
}

/* Whether a repeat of `s` plays a tone model: the last frame played marked as
 * one; and then that the mark and the decoder's own test agree. */
static int
repeat_plays_tone(struct stream* s, float out[160]) {
    play_repeat(out, s, 0);
    const int marked = mbe_frame_mark(&s->enhanced) == MBE_FRAME_MARK_TONE;
    require(marked == mbe_imbe4400_tone_model(&s->enhanced));
    return marked;
}

/* The repeat of `s` against the repeat of the same history with its word
 * cleared: the samples bit for bit alike (the frame plays as the speech it
 * is). */
static void
assert_repeat_is_speech(const struct stream* s) {
    struct stream with = *s, without = *s;
    float a[160], b[160];
    without.prev.Vl[0] = 0;
    const int tone = repeat_plays_tone(&with, a);
    assert(!tone);
    play_repeat(b, &without, 0);
    assert(same_samples(a, b, 160));
}

/*
 * The call-progress path on untrusted state: the review's inputs, through the
 * public repeat path. Taking a call-progress tone is decided on the history's
 * stored values: each of these plays as the speech it is, unmarked, sample for
 * sample as the same history without its word, in every build: a ring
 * history (b0 186, harmonics 6 and 7) with harmonic 6 at bits 0x0186f74d,
 * under 2^-20 (the scalar Debug build played it as a tone and four others as
 * speech when the decision was on computed levels); a dial history (b0 143,
 * 4 and 5) with 2^34 and 2^-120 (which smoothing and the quiet gain left
 * subnormal, a marked model the predicate refused), with levels 10 and 20 and
 * log2Ml[1] a NaN, with harmonic 5's own voicing cleared in a band the word
 * reads as voiced, with harmonic 4's voicing 2, with harmonic 9 at -0, with
 * other magnitudes of -0.2
 * (in an IEEE build the enhancement's NaN refuses it too: the stored test is
 * what refuses it in every build), with the tone at 2^20 and harmonic 9 at
 * 2^20 and an ulp (at 2^20 itself the tone plays), with another magnitude at
 * 2^20 and an ulp and one subnormal; a ring history with FLT_MAX at harmonic 6.
 * The same dial history with levels 10 and 20 and nothing else changed plays
 * the tone. A genuine dial model in the last frame played with its levels
 * replaced by FLT_MIN and FLT_MAX is no tone model: the next frame plays as
 * after the same state with its mark and word cleared.
 * The data path's post-render check (the mark kept only on a model the
 * predicate accepts) is not reached by any of these: every one is refused at
 * the take test, and no input is known that the take test passes and the
 * predicate then refuses (the derivation at IMBE_PROGRESS_LO_BITS); removing
 * the check survives these tests for that reason, and the review could make it
 * act only by corrupting the model just before it.
 */
static void
test_untrusted_call_progress_states(void) {
    uint32_t ml[57];
    float out[160];
    struct stream s;
    /* The ring history: 0.1 at multiples of three, 0 elsewhere. */
    for (int l = 0; l < 57; ++l) {
        ml[l] = (l % 3 == 0) ? 0x3DCCCCCDu : 0u;
    }
    ml[6] = 0x0186f74du;
    ml[7] = 0x41A00000u; /* 20 */
    history_with(&s, 186, 0x3C0u, 6, 7, ml, -4.0f);
    assert_repeat_is_speech(&s);
    ml[6] = 0x7F7FFFFFu; /* FLT_MAX */
    ml[7] = 0x42480000u; /* 50 */
    for (int l = 1; l < 57; ++l) {
        ml[l] = (l == 6 || l == 7) ? ml[l] : 0u;
    }
    history_with(&s, 186, 0x3C0u, 6, 7, ml, -4.0f);
    assert_repeat_is_speech(&s);

    /* The dial history. */
    memset(ml, 0, sizeof(ml));
    ml[4] = 0x50800000u; /* 2^34 */
    ml[5] = 0x03800000u; /* 2^-120 */
    history_with(&s, 143, 0xE00u, 4, 5, ml, -4.0f);
    assert_repeat_is_speech(&s);
    ml[4] = 0x41200000u; /* 10 */
    ml[5] = 0x41A00000u; /* 20 */
    history_with(&s, 143, 0xE00u, 4, 5, ml, -4.0f);
    struct stream good = s;
    const int tone = repeat_plays_tone(&good, out);
    assert(tone);
    s.prev.log2Ml[1] = NAN;
    assert_repeat_is_speech(&s);
    history_with(&s, 143, 0xE00u, 4, 5, ml, -4.0f);
    assert(s.prev.Vl[4] == 1 && s.prev.Vl[5] == 1);
    s.prev.Vl[5] = 0;
    assert_repeat_is_speech(&s);
    history_with(&s, 143, 0xE00u, 4, 5, ml, -4.0f);
    s.prev.Vl[4] = 2; /* the word reads it as voiced; no decode leaves it */
    assert_repeat_is_speech(&s);
    for (int l = 1; l < 57; ++l) {
        if (l != 4 && l != 5) {
            ml[l] = (l % 3 == 0) ? 0xBE4CCCCDu : 0u; /* -0.2 */
        }
    }
    history_with(&s, 143, 0xE00u, 4, 5, ml, -4.0f);
    assert_repeat_is_speech(&s);
    static const uint32_t others[] = {0x49800001u /* 2^20 and an ulp */, 0x00000001u /* subnormal */};
    for (size_t k = 0; k < sizeof(others) / sizeof(others[0]); ++k) {
        for (int l = 1; l < 57; ++l) {
            if (l != 4 && l != 5) {
                ml[l] = (l == 9) ? others[k] : 0u;
            }
        }
        history_with(&s, 143, 0xE00u, 4, 5, ml, -4.0f);
        assert_repeat_is_speech(&s);
    }

    /* The other magnitudes' upper bound, 2^20: the tone at 2^20 at both
     * harmonics and harmonic 9 at 2^20 plays the tone (the decode's own test
     * passes: harmonic 9 alone is about 0.16 of the tone's rms), at 2^20 and
     * an ulp it plays as speech. */
    for (int l = 1; l < 57; ++l) {
        ml[l] = (l == 4 || l == 5 || l == 9) ? 0x49800000u : 0u;
    }
    history_with(&s, 143, 0xE00u, 4, 5, ml, -4.0f);
    const int at_bound = repeat_plays_tone(&s, out);
    assert(at_bound);
    ml[9] = 0x49800001u;
    history_with(&s, 143, 0xE00u, 4, 5, ml, -4.0f);
    assert_repeat_is_speech(&s);

    /* Another magnitude at -0 (the take test's +0 is by bit pattern): the
     * dial history at 10 and 20 with harmonic 9 at -0 plays as speech, with
     * +0 there the tone (good, above). */
    for (int l = 1; l < 57; ++l) {
        ml[l] = (l == 4) ? 0x41200000u : ((l == 5) ? 0x41A00000u : ((l == 9) ? 0x80000000u : 0u));
    }
    history_with(&s, 143, 0xE00u, 4, 5, ml, -4.0f);
    assert_repeat_is_speech(&s);

    /* A genuine dial model, its levels replaced by FLT_MIN and FLT_MAX. */
    struct stream forged = good, plain = good;
    forged.enhanced.Ml[4] = FLT_MIN;
    forged.enhanced.Ml[5] = FLT_MAX;
    require(!mbe_imbe4400_tone_model(&forged.enhanced));
    plain.enhanced = forged.enhanced;
    mbe_set_frame_mark(&plain.enhanced, MBE_FRAME_MARK_NONE);
    plain.enhanced.Vl[0] = 0;
    float a[160], b[160];
    char imbe_d[88];
    float logm[57];
    int K;
    tone_amplitudes(logm, harmonics_of(80, &K), 0, 0, 0.0f, 3.0f);
    build_frame(imbe_d, 80, 0x1F0u, logm, &forged.prev);
    play(a, &forged, imbe_d, 0);
    play(b, &plain, imbe_d, 0);
    assert(same_samples(a, b, 160));
    puts("p25 tones: a call-progress tone is taken on its stored values; the mark and the predicate agree");
}

/*
 * The levels a call-progress tone is taken at, and the model it leaves: for
 * each of the four call-progress rows, its two decoded magnitudes set to
 * different values of a ladder across the stored range [2^-20, 2^20] (2^-21,
 * 2^-20, 2^-19, 2^-5, 1, 2^7, 2^19, 2^20, 2^21, each against another value
 * three rungs on), every other magnitude 0, and every log2Ml at 0 (no quiet
 * gain), -2 (an intermediate gain) and -4 (the gain's floor, 1/4): the repeat
 * plays the tone exactly when both magnitudes lie in the range, and every
 * model that leaves the data path marked passes the decoder's own test, as the
 * frame played and as the next frame's previous model, whose own model then
 * stands at mid-frame.
 */
static void
test_progress_levels_ladder(void) {
    static const uint32_t ladder[] = {0x35000000u, 0x35800000u, 0x36000000u, 0x3D000000u, 0x3F800000u,
                                      0x43000000u, 0x49000000u, 0x49800000u, 0x4A000000u};
    static const float logs[] = {0.0f, -2.0f, -4.0f};
    const size_t rungs = sizeof(ladder) / sizeof(ladder[0]);
    int i = 0, b0, b1, l1, l2, taken = 0, refused = 0;
    while (mbe_imbe4400_tone_row(i, &b0, &b1, &l1, &l2)) {
        if (mbe_imbe4400_tone_row_progress(i++) != 1) {
            continue;
        }
        for (size_t r = 0; r < rungs; ++r) {
            for (size_t g = 0; g < sizeof(logs) / sizeof(logs[0]); ++g) {
                uint32_t ml[57] = {0};
                ml[l1] = ladder[r];
                ml[l2] = ladder[(r + 3) % rungs];
                struct stream s;
                float out[160];
                history_with(&s, b0, (unsigned)b1, l1, l2, ml, logs[g]);
                const int inside =
                    ml[l1] >= 0x35800000u && ml[l1] <= 0x49800000u && ml[l2] >= 0x35800000u && ml[l2] <= 0x49800000u;
                const int tone = repeat_plays_tone(&s, out);
                assert(tone == inside);
                taken += tone;
                refused += !tone;
                if (tone) {
                    const mbe_parms last = s.enhanced;
                    (void)play_frame(&s, 80, 0x1F0u, 3.0f, NULL);
                    require(mid_is_own(&last, &s.enhanced, MBE_VOICED_SYNTHESIS_DVSI_IMBE));
                }
            }
        }
    }
    assert(taken > 0 && refused > 0);
    printf("p25 tones: call-progress levels across the stored range (%d taken, %d refused)\n", taken, refused);
}

/*
 * The one-amplitude rows (DTMF, KNOX, single tones) cannot leave a marked model
 * the predicate refuses: their two levels are one amplitude times the two
 * droops, taken only if positive and normal; adaptive smoothing scales the
 * model by one float factor, and only when the magnitudes' sum (in double)
 * passes 1e9 (which a rendered sum can exceed by a rounding: equal magnitudes
 * of bits 0x50001027 at code 53 render as 500414304 and 499585728, a sum of
 * 1,000,000,032), which keeps both levels normal and their ratio within the
 * 2^-20 the predicate allows (equal magnitudes of bits 0x50038efe leave the
 * ratio 1.608e-7 off the player's, above 2^-23); the quiet-frame gain does not
 * apply to them; and the other harmonics stay unvoiced at 0. Over every
 * one-amplitude row and both tone magnitudes at 2^-126, 2^-100, 1, 2^60 and
 * 2^126 (every other magnitude 0, log2Ml -4 and 0), a repeat that leaves the
 * data path marked leaves a model the predicate accepts (repeat_plays_tone()
 * asserts it), and the extremes are taken (1 and 2^126) and refused (2^-126,
 * whose level is subnormal) alike in every row.
 */
static void
test_one_amplitude_rows_keep_the_mark(void) {
    static const uint32_t levels[] = {0x00800000u, 0x0D800000u, 0x3F800000u, 0x5D800000u, 0x7E800000u};
    static const float logs[] = {-4.0f, 0.0f};
    int i = 0, b0, b1, l1, l2, taken = 0, refused = 0;
    while (mbe_imbe4400_tone_row(i, &b0, &b1, &l1, &l2)) {
        if (mbe_imbe4400_tone_row_progress(i++) == 1) {
            continue;
        }
        for (size_t r = 0; r < sizeof(levels) / sizeof(levels[0]); ++r) {
            for (size_t g = 0; g < sizeof(logs) / sizeof(logs[0]); ++g) {
                uint32_t ml[57] = {0};
                ml[l1] = levels[r];
                ml[l2] = levels[r];
                struct stream s;
                float out[160];
                history_with(&s, b0, (unsigned)b1, l1, l2, ml, logs[g]);
                const int tone = repeat_plays_tone(&s, out);
                if (levels[r] == 0x3F800000u || levels[r] == 0x7E800000u) {
                    assert(tone);
                } else if (levels[r] == 0x00800000u) {
                    assert(!tone);
                }
                taken += tone;
                refused += !tone;
            }
        }
    }
    printf("p25 tones: one-amplitude rows keep the mark only on models the predicate takes (%d taken, %d refused)\n",
           taken, refused);
}

/*
 * After a genuine tone model, the current model's marks in P25's rendering: a
 * frame with no voiced band (b0 25's model) marked MBE_FRAME_MARK_PREVIOUS_HELD,
 * MBE_FRAME_MARK_PITCH_ABSENT, MBE_FRAME_MARK_PITCH_CARRIES or
 * MBE_FRAME_MARK_TONE takes its own model at mid-frame (the previous-tone
 * test comes first), and renders bit for bit as with no mark, the pulse train
 * and the generator alike; in D-STAR's, rate 33's and ProVoice's renderings
 * the marks act as before: PREVIOUS_HELD holds the tone model at mid-frame,
 * TONE takes the frame's own, and the others the ordinary mid-frame model
 * (which a previous model the decoder takes for a tone does not change).
 */
static void
test_current_marks_after_tone_model(void) {
    static const enum mbe_frame_mark marks[] = {MBE_FRAME_MARK_PREVIOUS_HELD, MBE_FRAME_MARK_PITCH_ABSENT,
                                                MBE_FRAME_MARK_PITCH_CARRIES, MBE_FRAME_MARK_TONE};

    static const enum mbe_voiced_synthesis others[] = {MBE_VOICED_SYNTHESIS_DVSI, MBE_VOICED_SYNTHESIS_DVSI_AMBE2450,
                                                       MBE_VOICED_SYNTHESIS_DVSI_PROVOICE};
    struct stream s;
    stream_after_tone(&s);
    const mbe_parms tone = s.enhanced;
    (void)play_frame(&s, 25, 0u, 3.0f, NULL);
    const mbe_parms frame = s.enhanced;
    struct stream next = s;
    (void)play_frame(&next, 80, 0x1F0u, 3.0f, NULL);
    const mbe_parms following = next.enhanced;
    for (size_t m = 0; m < sizeof(marks) / sizeof(marks[0]); ++m) {
        mbe_parms marked = frame, plain = frame;
        mbe_set_frame_mark(&marked, marks[m]);
        mbe_set_frame_mark(&plain, MBE_FRAME_MARK_NONE);
        require(mid_is_own(&tone, &marked, MBE_VOICED_SYNTHESIS_DVSI_IMBE));
        float a[160] = {0.0f}, b[160] = {0.0f};
        mbe_synthesize_subframes(a, &marked, &tone, NULL, 1.0f, MBE_SYNTHESIS_CONTINUES,
                                 MBE_VOICED_SYNTHESIS_DVSI_IMBE);
        mbe_synthesize_subframes(b, &plain, &tone, NULL, 1.0f, MBE_SYNTHESIS_CONTINUES, MBE_VOICED_SYNTHESIS_DVSI_IMBE);
        assert(same_samples(a, b, 160));
        for (int k = 0; k < 96; ++k) {
            assert(same_float(marked.noiseOverlap[k], plain.noiseOverlap[k]));
        }
        assert(same_float(marked.noiseSeed, plain.noiseSeed));
        /* The frame after: a voiced P25 frame (its model as the data path
         * renders it), after the marked frame against after the same frame
         * unmarked. After a tone model the frame with no voiced band takes its
         * own model at mid-frame, so its second subframe has no voiced band at
         * either end and the train it stores is empty (count 0, phase 0): the
         * marks that let a train run on (PREVIOUS_HELD, PITCH_ABSENT) load
         * nothing and the frame after plays as after the unmarked frame, as it
         * does after TONE (on a model the decoder's test refuses); PITCH_CARRIES
         * carries the pitch into the frame after's first subframe, so that frame
         * differs. */
        {
            assert(same_float(marked.noiseOverlap[0], 0.0f) && same_float(marked.noiseOverlap[33], 0.0f));
            mbe_parms next_a = following, next_b = following;
            float c[160] = {0.0f}, d[160] = {0.0f};
            mbe_synthesize_subframes(c, &next_a, &marked, NULL, 1.0f, MBE_SYNTHESIS_CONTINUES,
                                     MBE_VOICED_SYNTHESIS_DVSI_IMBE);
            mbe_synthesize_subframes(d, &next_b, &plain, NULL, 1.0f, MBE_SYNTHESIS_CONTINUES,
                                     MBE_VOICED_SYNTHESIS_DVSI_IMBE);
            const int alike = same_samples(c, d, 160);
            assert(alike == (marks[m] != MBE_FRAME_MARK_PITCH_CARRIES));
        }
        for (size_t r = 0; r < sizeof(others) / sizeof(others[0]); ++r) {
            mbe_parms m2 = frame;
            mbe_set_frame_mark(&m2, marks[m]);
            struct mbe_subframe_model mid, want;
            mbe_subframe_mid_model(&tone, &m2, 0, MBE_SYNTHESIS_CONTINUES, others[r], &mid);
            if (marks[m] == MBE_FRAME_MARK_PREVIOUS_HELD) {
                mbe_subframe_rendered_own_model(&tone, others[r], &want);
            } else if (marks[m] == MBE_FRAME_MARK_TONE) {
                mbe_subframe_rendered_own_model(&m2, others[r], &want);
            } else {
                mbe_parms untone = tone;
                mbe_set_frame_mark(&untone, MBE_FRAME_MARK_NONE);
                untone.Vl[0] = 0;
                mbe_subframe_mid_model(&untone, &m2, 0, MBE_SYNTHESIS_CONTINUES, others[r], &want);
            }
            assert(same_subframe_model(&mid, &want));
            /* and the samples: the marked frame after the tone model as after
             * the same model with its mark and word cleared (these renderings
             * read no previous-tone test), the generator alike */
            mbe_parms untone = tone, after_tone = m2, after_untone = m2;
            mbe_set_frame_mark(&untone, MBE_FRAME_MARK_NONE);
            untone.Vl[0] = 0;
            float e[160] = {0.0f}, f[160] = {0.0f};
            mbe_synthesize_subframes(e, &after_tone, &tone, NULL, 1.0f, MBE_SYNTHESIS_CONTINUES, others[r]);
            mbe_synthesize_subframes(f, &after_untone, &untone, NULL, 1.0f, MBE_SYNTHESIS_CONTINUES, others[r]);
            assert(same_samples(e, f, 160) && same_float(after_tone.noiseSeed, after_untone.noiseSeed));
        }
    }
    puts("p25 tones: after a tone model the current model's marks do not hold it at mid-frame");
}

/* An 88-bit P25 frame from 22 hex digits, each digit most significant bit
 * first. */
static void
frame_from_hex(char imbe_d[88], const char* hex) {
    for (int i = 0; i < 22; ++i) {
        const char c = hex[i];
        const int v = (c >= '0' && c <= '9') ? c - '0' : c - 'a' + 10;
        for (int b = 0; b < 4; ++b) {
            imbe_d[(4 * i) + b] = (char)((v >> (3 - b)) & 1);
        }
    }
}

/*
 * A decode's own call-progress word outside the take test's stored range:
 * three clean frames from an initialised state (the review's, hex digits most
 * significant bit first) decode on the third to the word of code 92's row,
 * harmonics 4 and 5 (0x015c0504), with tone magnitudes over 2^20 (about
 * 1,227,240 and 2,183,160). The frame plays as the speech it is, unmarked, as
 * before the call-progress rows existed; a repeat of its history plays sample
 * for sample as the same history with the word cleared.
 */
static void
test_decoded_progress_word_past_the_range(void) {
    static const char* const frames[] = {"5fffb7f6627f4036546228", "5fffa9f69d9f4036ab9dd8", "5fffb7e6626f4036546228"};
    struct stream s;
    float out[160];
    char imbe_d[88];
    stream_init(&s);
    for (int f = 0; f < 3; ++f) {
        frame_from_hex(imbe_d, frames[f]);
        play(out, &s, imbe_d, 0);
    }
    assert(s.prev.Vl[0] == 0x015c0504);
    assert(s.prev.Ml[4] > 0x1p20f && s.prev.Ml[5] > 0x1p20f);
    const int tone = mbe_frame_mark(&s.enhanced) == MBE_FRAME_MARK_TONE;
    const int model = mbe_imbe4400_tone_model(&s.enhanced);
    assert(!tone && !model);
    assert_repeat_is_speech(&s);
    puts("p25 tones: a decode's own call-progress word past the stored range plays as speech");
}

/*
 * A decision on stored magnitudes by their bits still sees a caller's value
 * that the spectral enhancement takes as none (docs/dvsi-parity.md,
 * "Untrusted magnitudes"): a dial history (b0 143, harmonics 4 and 5 at 10
 * and 20) whose off-tone magnitudes are a negative value (-6553.6 at every
 * third harmonic) or -0 plays as speech, sample for sample as the same
 * history without its word, while its zeroed twin, the off-tone magnitudes at
 * +0, plays the tone: the take test refuses any off-tone magnitude that is
 * not +0 or positive normal, in every build.
 */
static void
test_tone_tests_see_untrusted_magnitudes(void) {
    static const uint32_t off_tone[] = {0xC5CCCCCDu /* -6553.6 */, 0x80000000u /* -0 */};
    uint32_t ml[57];
    float out[160];
    struct stream s;
    for (size_t k = 0; k < sizeof(off_tone) / sizeof(off_tone[0]); ++k) {
        for (int l = 0; l < 57; ++l) {
            ml[l] = (l == 4) ? 0x41200000u : (l == 5) ? 0x41A00000u : ((l % 3) == 0) ? off_tone[k] : 0u;
        }
        history_with(&s, 143, 0xE00u, 4, 5, ml, -4.0f);
        assert_repeat_is_speech(&s);
        for (int l = 0; l < 57; ++l) {
            ml[l] = (l == 4) ? 0x41200000u : (l == 5) ? 0x41A00000u : 0u;
        }
        history_with(&s, 143, 0xE00u, 4, 5, ml, -4.0f);
        const int tone = repeat_plays_tone(&s, out);
        assert(tone);
        (void)tone;
    }
    puts("p25 tones: a dial history with negative or -0 off-tone magnitudes plays as speech, its zeroed twin the tone");
}

/* The bits of the integer m (under 2^25) times 2^-18 as a binary32, built
 * in integers: m must fit the 24-bit significand. */
static uint32_t
scaled_bits(uint32_t m) {
    if (m == 0u) {
        return 0u;
    }
    int top = 0;
    while ((m >> (top + 1)) != 0u) {
        ++top;
    }
    require(top <= 24);
    const uint32_t mantissa = (top <= 23) ? (m << (23 - top)) : (m >> (top - 23));
    require(top <= 23 || (m & ((UINT32_C(1) << (top - 23)) - 1u)) == 0u);
    return ((uint32_t)(top - 18 + 127) << 23) | (mantissa & UINT32_C(0x007FFFFF));
}

/* A history at DTMF row b0 195, word 1111110100, harmonics 12 and 17, with
 * the magnitudes `ml` (bit patterns, harmonics 1 to 53): whether its repeat
 * plays the tone, and what the tone test's integer bounds decide on it
 * (mbe_imbe4400_tone_bounded(): 1 passes, 0 fails, -1 left to the exact
 * test). */
static int
dial_bits_play(const uint32_t ml[57], int* bounded) {
    float out[160];
    struct stream s;
    history_with(&s, 195, 0x3F4u, 12, 17, ml, -4.0f);
    require(s.prev.L == 53);
    *bounded = mbe_imbe4400_tone_bounded(&s.prev, 12, 17, 0);
    return repeat_plays_tone(&s, out);
}

/* The same history with harmonics 12 and 17 at `tone`, harmonic 1 at `first`
 * and every other harmonic at `rest`, in units of 2^-18. */
static int
dial_history_plays(uint32_t tone, uint32_t rest, uint32_t first, int* bounded) {
    uint32_t ml[57];
    for (int l = 0; l < 57; ++l) {
        ml[l] = scaled_bits(rest);
    }
    ml[1] = scaled_bits(first);
    ml[12] = scaled_bits(tone);
    ml[17] = ml[12];
    return dial_bits_play(ml, bounded);
}

/*
 * The tone test compares the stored magnitudes exactly, by their bits, in
 * every build: integer bounds on the squares first, and the exact sums of the
 * squares where the bounds leave the row open. A share on the limit plays
 * speech, one unit under it the tone.
 * - Harmonics 12 and 17 at 16 and 2^-40, harmonics 1 to 3 at 30, 3 and 3, the
 *   rest 0: the others' power is 918 and the tone's 256 + 2^-80, and
 *   128 x 918 = 459 x 256, so the small component alone passes the test. The
 *   bounds leave it open, and the exact sums play the tone; the shares
 *   computed in double (sums and a division; 0.375^2 is exact in double)
 *   played speech in every build.
 * - A dual row's others at 3k and its tone at 8k (k = 2,097,153, the tone
 *   2^24 + 8 in units of 2^-18) is a share of exactly 0.375, also left open
 *   by the bounds: speech, where squares floored on a common scale played
 *   the tone; harmonic 1 one unit lower plays the tone.
 * - The others at 363k and the tone at 1000k (k = 16,779) are a share of
 *   exactly 0.363, under the limit: the bounds pass it.
 * - Others at 3/8 of the tone at both ends of the exponent range, subnormal
 *   others (bits 0x00600000 against 0x01000000) and the top limb (0x7E400000
 *   against 0x7F000000): left open, speech; harmonic 1 one binary32 unit in
 *   the last place lower plays the tone.
 * - The history whose share lies 6.6e-17 (relative) under 0.375^2 (harmonics
 *   12 and 17 at 15,078,047 and 11,535,776, harmonics 1 to 9 at 16,777,215
 *   four times, 12,905,412, 2,155, 53, 9 and 3, the rest 0) plays the tone;
 *   the shares computed in double played it as speech in the Debug builds and
 *   consumer Release and as the tone in the release builds with fast-math or
 *   x87 arithmetic.
 * - Subnormal others (0x00700000) under a tone of 0x01000000 are a share of
 *   exactly 0.4375: speech, also where the processor reads subnormal inputs as
 *   0 (x86 denormals-are-zero), under which the double sums played the tone.
 * - Two single-tone rows of one code and word (b0 17, word 1000, harmonics 1
 *   and 2) at equal magnitudes: each one's share is at least 1 / sqrt(L - 1)
 *   (the other's power alone), so neither passes and the repeat plays speech
 *   under either word. The row whose magnitude is not the larger fails on
 *   the integer bounds alone, so at most one row of a model needs the exact
 *   sums: at equal magnitudes both rows, and with harmonic 1 at 1000 and
 *   harmonic 2 at 77.94068 (the rest 0), harmonic 2's row, while harmonic
 *   1's lies near its limit and is left open.
 */
static void
test_exact_tone_share(void) {
    int bounded = 0;
    {
        uint32_t ml[57] = {0u};
        ml[1] = 0x41F00000u;  /* 30 */
        ml[2] = 0x40400000u;  /* 3 */
        ml[3] = 0x40400000u;  /* 3 */
        ml[12] = 0x41800000u; /* 16 */
        ml[17] = 0x2B800000u; /* 2^-40 */
        require(dial_bits_play(ml, &bounded));
        assert(bounded == -1);
    }
    require(!dial_history_plays(8u * 2097153u, 3u * 2097153u, 3u * 2097153u, &bounded));
    assert(bounded == -1);
    require(dial_history_plays(8u * 2097153u, 3u * 2097153u, (3u * 2097153u) - 1u, &bounded));
    assert(bounded == -1);
    require(dial_history_plays(1000u * 16779u, 363u * 16779u, 363u * 16779u, &bounded));
    assert(bounded == 1);
    {
        /* (tone, other) at both ends of the exponent range, a share of
         * exactly 3/8: subnormal others (2^-125 against 0.375 x 2^-125) and
         * the largest squares, in the top limb (2^127 against 0.375 x
         * 2^127). */
        static const uint32_t ends[2][2] = {{0x01000000u, 0x00600000u}, {0x7F000000u, 0x7E400000u}};
        for (int e = 0; e < 2; ++e) {
            for (uint32_t lower = 0u; lower <= 1u; ++lower) {
                uint32_t ml[57];
                for (int l = 0; l < 57; ++l) {
                    ml[l] = (l == 12 || l == 17) ? ends[e][0] : ends[e][1];
                }
                ml[1] -= lower;
                require(dial_bits_play(ml, &bounded) == (lower == 1u));
                assert(bounded == -1);
            }
        }
    }
    {
        static const uint32_t low[10] = {0u, 16777215u, 16777215u, 16777215u, 16777215u, 12905412u, 2155u, 53u, 9u, 3u};
        uint32_t ml[57];
        for (int l = 0; l < 57; ++l) {
            ml[l] = scaled_bits((l < 10) ? low[l] : 0u);
        }
        ml[12] = scaled_bits(15078047u);
        ml[17] = scaled_bits(11535776u);
        require(dial_bits_play(ml, &bounded));
        assert(bounded == -1);
    }
    {
        uint32_t ml[57];
        struct stream s;
        for (int l = 0; l < 57; ++l) {
            ml[l] = (l == 12 || l == 17) ? 0x01000000u : 0x00700000u;
        }
        history_with(&s, 195, 0x3F4u, 12, 17, ml, -4.0f);
        assert(mbe_imbe4400_tone_bounded(&s.prev, 12, 17, 0) == 0);
        assert_repeat_is_speech(&s);
    }
    for (int l = 1; l <= 2; ++l) {
        uint32_t ml[57];
        struct stream s;
        for (int h = 0; h < 57; ++h) {
            ml[h] = (h == 1 || h == 2) ? 0x447A0000u /* 1000 */ : 0x3A83126Fu /* 0.001 */;
        }
        history_with(&s, 17, 0x8u, l, l, ml, -4.0f);
        assert(mbe_imbe4400_tone_bounded(&s.prev, l, l, 0) == 0);
        assert_repeat_is_speech(&s);
    }
    {
        uint32_t ml[57] = {0u};
        struct stream s;
        ml[1] = 0x447A0000u; /* 1000 */
        ml[2] = 0x429BE1A1u; /* 77.94068, near 1000 x 0.0235 sqrt(L - 1) */
        history_with(&s, 17, 0x8u, 2, 2, ml, -4.0f);
        require(s.prev.L == 12);
        assert(mbe_imbe4400_tone_bounded(&s.prev, 1, 1, 0) == -1);
        assert(mbe_imbe4400_tone_bounded(&s.prev, 2, 2, 0) == 0);
        assert_repeat_is_speech(&s);
    }
    puts("p25 tones: the tone test on the stored magnitudes exactly: equality plays speech, one unit under the tone");
}

/* A history of row b0 / word / l1, l2 whose tone harmonics are at `tone` and
 * every other harmonic at `rest` (units of 2^-18), harmonic 1 at `rest`
 * lowered by `lower` binary32 units in the last place: whether its repeat
 * plays the tone, and what the tone test's integer bounds decide on it. */
static int
row_history_plays(int b0, unsigned word, int l1, int l2, int progress, uint32_t tone, uint32_t rest, uint32_t lower,
                  int* bounded) {
    uint32_t ml[57];
    float out[160];
    struct stream s;
    for (int l = 0; l < 57; ++l) {
        ml[l] = (l == l1 || l == l2) ? scaled_bits(tone) : scaled_bits(rest);
    }
    ml[1] -= lower;
    history_with(&s, b0, word, l1, l2, ml, -4.0f);
    *bounded = mbe_imbe4400_tone_bounded(&s.prev, l1, l2, progress);
    return repeat_plays_tone(&s, out);
}

/*
 * The exact test at the single-tone and the call-progress limits, through the
 * public repeat path. With the tone at den and every other harmonic at num
 * (the limit num / den), others / n_o = num^2 and tone / n_t = den^2: the
 * share is exactly the limit, which the bounds leave open; it plays speech,
 * and with harmonic 1 one binary32 unit in the last place lower the tone.
 * - A single tone, b0 12, word 1100, harmonic 3, at 2000 against 47.
 * - A call-progress tone, b0 143, word 111000000000, harmonics 4 and 5, at
 *   100 against 33.
 */
static void
test_exact_share_at_each_limit(void) {
    int bounded = 0;
    require(!row_history_plays(12, 0xCu, 3, 3, 0, 2000u, 47u, 0u, &bounded));
    assert(bounded == -1);
    require(row_history_plays(12, 0xCu, 3, 3, 0, 2000u, 47u, 1u, &bounded));
    assert(bounded == -1);
    require(!row_history_plays(143, 0xE00u, 4, 5, 1, 100u, 33u, 0u, &bounded));
    assert(bounded == -1);
    require(row_history_plays(143, 0xE00u, 4, 5, 1, 100u, 33u, 1u, &bounded));
    assert(bounded == -1);
    puts("p25 tones: a single and a call-progress tone exactly on the limit play speech, one unit under it the tone");
}

/*
 * The integer bounds reject a row with an off-tone magnitude that is not
 * finite (+-infinity, a NaN of either sign), before any exact sum, and the
 * repeat plays the speech it is; the bounds hook refuses what the decoder
 * never bounds (L out of range, harmonics out of order or past L, a tone
 * magnitude that is not a positive normal float).
 */
static void
test_bounds_reject_non_finite(void) {
    static const uint32_t not_finite[] = {0x7F800000u, 0xFF800000u, 0x7FC00000u, 0xFFC00001u};
    /* Tone magnitudes at 16, and at 2^127 (biased exponent 254), where the
     * cutoff top + 3 is clamped to 255: a magnitude that is not finite is cut
     * off there too. */
    static const uint32_t tones[] = {0x41800000u, 0x7F000000u};
    uint32_t ml[57];
    struct stream s;
    for (size_t t = 0; t < sizeof(tones) / sizeof(tones[0]); ++t) {
        for (size_t k = 0; k < sizeof(not_finite) / sizeof(not_finite[0]); ++k) {
            for (int l = 0; l < 57; ++l) {
                ml[l] = (l == 12 || l == 17) ? tones[t] : 0u;
            }
            ml[30] = not_finite[k];
            history_with(&s, 195, 0x3F4u, 12, 17, ml, -4.0f);
            assert(mbe_imbe4400_tone_bounded(&s.prev, 12, 17, 0) == 0);
            assert_repeat_is_speech(&s);
        }
    }
    for (int l = 0; l < 57; ++l) {
        ml[l] = (l == 12 || l == 17) ? 0x41800000u : 0u;
    }
    history_with(&s, 195, 0x3F4u, 12, 17, ml, -4.0f);
    assert(mbe_imbe4400_tone_bounded(&s.prev, 12, 17, 0) == 1);
    assert(mbe_imbe4400_tone_bounded(NULL, 12, 17, 0) == -2);
    assert(mbe_imbe4400_tone_bounded(&s.prev, 17, 12, 0) == -2);
    assert(mbe_imbe4400_tone_bounded(&s.prev, 0, 17, 0) == -2);
    assert(mbe_imbe4400_tone_bounded(&s.prev, 12, s.prev.L + 1, 0) == -2);
    assert(mbe_imbe4400_tone_bounded(&s.prev, 12, 13, 0) == -2);
    mbe_parms wide = s.prev;
    wide.L = 57;
    assert(mbe_imbe4400_tone_bounded(&wide, 12, 17, 0) == -2);
    puts("p25 tones: the bounds reject a magnitude that is not finite; the hook refuses what the decoder never bounds");
}

int
main(void) {
    test_decoded_progress_word_past_the_range();
    test_untrusted_call_progress_states();
    test_tone_tests_see_untrusted_magnitudes();
    test_exact_tone_share();
    test_exact_share_at_each_limit();
    test_bounds_reject_non_finite();
    test_progress_levels_ladder();
    test_one_amplitude_rows_keep_the_mark();
    test_current_marks_after_tone_model();
    test_tone_models_and_the_quiet_gain();
    test_call_progress_groups();
    test_call_progress_rows();
    test_frame_after_tone_model();
    test_tone_levels_decided_once();
    test_tone_test();
    test_tone_model();
    test_tone_run_renders();
    test_impossible_tone_words();
    test_word_from_the_model();
    test_every_row_plays();
    test_forged_tone_mark();
    test_public_decoder_clears_the_word();
    test_public_decoder_status_error();
    test_provoice_keeps_no_word();
    test_tone_repeat_limit();
    test_tone_table_pinned();
    return 0;
}
