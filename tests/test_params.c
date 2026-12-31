// SPDX-License-Identifier: GPL-2.0-or-later AND ISC
/*
 * Copyright (C) 2025 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 *
 * D-STAR parameter bit positions from mbelib (https://github.com/szechyjs/mbelib), ISC license:
 * Copyright (C) 2010 mbelib Author
 * GPG Key ID: 0xEA5EFE2C (9E7A 5527 9CDC EBF7 BF1B  D772 4F98 E863 EA5E FE2C)
 * Permission notice and disclaimer: docs/upstream-mbelib-attribution.md
 */

/**
 * @file
 * @brief Targeted parameter-derivation tests for IMBE/AMBE paths.
 */

#include <assert.h>
#include <fenv.h>
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include <string.h>

#include "ambe3600x2400_const.h"
#include "ambe3600x2400_internal.h"
#include "ambe3600x2450_const.h"
#include "ambe3600x2450_internal.h"
#include "ambe_common.h"
#include "error_state_reference.h"
#include "mbe_adaptive.h"
#include "mbe_low_band.h"
#include "mbe_math.h"
#include "mbe_pulsed.h"
#include "mbe_subframe.h"
#include "mbe_tone.h"
#include "mbe_unvoiced_fft.h"
#include "mbelib-neo/mbelib.h"
#include "running_extrema.h"

/* A call's status, at least 0: the call is made by the caller, outside assert(). */
static void
expect_ok(int status) {
    assert(status >= 0);
}

/* A call's status, `want`: the call is made by the caller, outside assert(). */
static void
expect_status(int status, int want) {
    assert(status == want);
}

/**
 * @brief Zero-initialize a bit array of length n.
 * @param bits Pointer to bit array (0/1 chars) to clear.
 * @param n    Number of entries to set to zero.
 */
static void
set_bits_zero(char* bits, int n) {
    memset(bits, 0, (size_t)n);
}

static void
init_result_total(mbe_process_result* result, int total_errors) {
    mbe_initProcessResult(result);
    result->total_errors = total_errors;
}

static int
result_has_marker(const mbe_process_result* result, char marker) {
    char status[96];
    mbe_formatProcessResult(status, sizeof(status), result);
    return strchr(status, marker) != NULL;
}

/**
 * @brief Compose IMBE 7200x4400 b0 into the imbe_d vector.
 *
 * Matches the extraction in `mbe_decodeImbe4400Parms`, where b0 is formed
 * from `imbe_d[0..5], imbe_d[85], imbe_d[86]` (MSB-first).
 *
 * @param imbe_d IMBE parameter bit vector (88 entries), modified in-place.
 * @param b0     8-bit value to encode into the proper positions.
 */
static void
set_imbe7200_b0(char imbe_d[88], int b0) {
    for (int i = 0; i < 8; ++i) {
        int bit = (b0 >> (7 - i)) & 1; // MSB-first
        if (i < 6) {
            imbe_d[i] = (char)bit;
        } else if (i == 6) {
            imbe_d[85] = (char)bit;
        } else { // i == 7
            imbe_d[86] = (char)bit;
        }
    }
}

/**
 * @brief Compose AMBE 3600x2450 b0 into the ambe_d vector.
 *
 * Matches the extraction in `mbe_decodeAmbe2450Parms`, mapping
 * `b0 = d0<<6 | d1<<5 | d2<<4 | d3<<3 | d37<<2 | d38<<1 | d39`.
 *
 * @param ambe_d AMBE parameter bit vector (49 entries), modified in-place.
 * @param b0     7-bit value to encode into the proper positions.
 */
static void
set_ambe2450_b0(char ambe_d[49], int b0) {
    ambe_d[0] = (char)((b0 >> 6) & 1);
    ambe_d[1] = (char)((b0 >> 5) & 1);
    ambe_d[2] = (char)((b0 >> 4) & 1);
    ambe_d[3] = (char)((b0 >> 3) & 1);
    ambe_d[37] = (char)((b0 >> 2) & 1);
    ambe_d[38] = (char)((b0 >> 1) & 1);
    ambe_d[39] = (char)((b0 >> 0) & 1);
}

/* AMBE 2450 V/UV row b1 (5 bits): `b1 = d4<<4 | d5<<3 | d6<<2 | d7<<1 | d35`. */
static void
set_ambe2450_b1(char ambe_d[49], int b1) {
    ambe_d[4] = (char)((b1 >> 4) & 1);
    ambe_d[5] = (char)((b1 >> 3) & 1);
    ambe_d[6] = (char)((b1 >> 2) & 1);
    ambe_d[7] = (char)((b1 >> 1) & 1);
    ambe_d[35] = (char)(b1 & 1);
}

/**
 * @brief Set AMBE 2450 tone signature bits used by tone classification.
 *
 * This sets U0 tone-check bits to 63 and keeps U3 tone-check nibble at 0.
 *
 * @param ambe_d AMBE parameter bit vector (49 entries), modified in-place.
 */
static void
set_ambe2450_tone_signature(char ambe_d[49]) {
    ambe_d[0] = 1;
    ambe_d[1] = 1;
    ambe_d[2] = 1;
    ambe_d[3] = 1;
    ambe_d[4] = 1;
    ambe_d[5] = 1;
    ambe_d[45] = 0;
    ambe_d[46] = 0;
    ambe_d[47] = 0;
    ambe_d[48] = 0;
}

/**
 * @brief Compose AMBE 2450 tone ID1 and the U1 low nibble.
 *
 * Tone ID1 is U1[0..7] (ambe_d[12..19]). U1[8..11] (ambe_d[20..23]) carries a
 * redundant copy of ID(7..4) (TIA-102.BABA-1 Table 10) and does not change the
 * decoded ID.
 *
 * @param ambe_d      AMBE parameter bit vector (49 entries), modified in-place.
 * @param id1         8-bit tone ID value.
 * @param low_nibble  4-bit U1 low nibble value.
 */
static void
set_ambe2450_tone_id1_and_u1_low_nibble(char ambe_d[49], int id1, int low_nibble) {
    for (int i = 0; i < 8; ++i) {
        ambe_d[12 + i] = (char)((id1 >> (7 - i)) & 1);
    }
    for (int i = 0; i < 4; ++i) {
        ambe_d[20 + i] = (char)((low_nibble >> (3 - i)) & 1);
    }
}

/** Every harmonic 1..L of the model lies below Nyquist (L * w0 < pi). */
static int
harmonics_below_nyquist(const mbe_parms* mp) {
    return (mp->w0 > 0.0f) && (mp->L >= 1) && ((float)mp->L * mp->w0 < (float)M_PI);
}

/**
 * @brief Seed synthetic voiced/unvoiced parameters for synthesis behavior tests.
 *
 * @param cur  Output current parameter set.
 * @param prev Output previous parameter set (copy of cur).
 */
static void
seed_speech_params(mbe_parms* cur, mbe_parms* prev) {
    mbe_parms dummy;
    mbe_initMbeParms(cur, prev, &dummy);
    cur->w0 = 0.10f;
    cur->L = 12;
    for (int l = 1; l <= cur->L; ++l) {
        cur->Vl[l] = (l % 3) ? 1 : 0;
        cur->Ml[l] = 0.03f + (0.001f * (float)l);
        cur->PHIl[l] = 0.0f;
        cur->PSIl[l] = 0.0f;
    }
    *prev = *cur;
}

/**
 * @brief Compare two floats for approximate equality.
 * @param a   First value.
 * @param b   Second value.
 * @param eps Absolute tolerance.
 * @return 1 if |a - b| <= eps, else 0.
 */
static int
approx_equal(float a, float b, float eps) {
    float diff = a - b;
    if (diff < 0) {
        diff = -diff;
    }
    return diff <= eps;
}

/**
 * @brief Check whether two float arrays are exactly element-wise equal.
 * @param a First array.
 * @param b Second array.
 * @param n Number of elements.
 * @return 1 if all elements match exactly, else 0.
 */
static int
float_bits_equal(float a, float b) {
    uint32_t a_bits;
    uint32_t b_bits;
    memcpy(&a_bits, &a, sizeof(a_bits));
    memcpy(&b_bits, &b, sizeof(b_bits));
    return a_bits == b_bits;
}

/**
 * @brief Check whether two float arrays are exactly element-wise equal.
 * @param a First array.
 * @param b Second array.
 * @param n Number of elements.
 * @return 1 if all elements match exactly, else 0.
 */
static int
float_array_equal_exact(const float* a, const float* b, size_t n) {
    for (size_t i = 0; i < n; ++i) {
        if (!float_bits_equal(a[i], b[i])) {
            return 0;
        }
    }
    return 1;
}

static int
float_bits_differ(float a, float b) {
    return !float_bits_equal(a, b);
}

/* Byte identity of two parameter sets, for exact reproducibility. */
static int
parms_identical(const mbe_parms* a, const mbe_parms* b) {
    unsigned char x[sizeof(mbe_parms)];
    unsigned char y[sizeof(mbe_parms)];
    memcpy(x, a, sizeof(x));
    memcpy(y, b, sizeof(y));
    return memcmp(x, y, sizeof(x)) == 0;
}

/**
 * @brief Check whether two float arrays differ in at least one element.
 * @param a First array.
 * @param b Second array.
 * @param n Number of elements.
 * @return 1 if any element differs, else 0.
 */
static int
float_array_differs(const float* a, const float* b, size_t n) {
    for (size_t i = 0; i < n; ++i) {
        if (float_bits_differ(a[i], b[i])) {
            return 1;
        }
    }
    return 0;
}

/* A flat, fully voiced 100 Hz model with harmonics to 3.6 kHz. */
static void
flat_model(mbe_parms* mp) {
    mbe_parms prev, enhanced;
    mbe_initMbeParms(mp, &prev, &enhanced);
    mp->w0 = (float)(2.0 * M_PI * 100.0 / 8000.0);
    mp->L = 36;
    for (int l = 1; l <= mp->L; ++l) {
        mp->Vl[l] = 1;
        mp->Ml[l] = 1.0f;
        mp->log2Ml[l] = 0.0f;
    }
}

/* A 130 Hz model with a formant-like envelope whose weights cover every
 * branch of the enhancement (kept, capped at 1.2, floored at 0.5, scaled). */
static void
shaped_model(mbe_parms* mp, float scale) {
    flat_model(mp);
    mp->w0 = (float)(2.0 * M_PI * 130.0 / 8000.0);
    mp->L = 30;
    for (int l = 1; l <= mp->L; ++l) {
        double envelope = 0.05 + exp(-0.5 * pow((l - 5.0) / 2.0, 2.0)) + (0.6 * exp(-0.5 * pow((l - 18.0) / 3.0, 2.0)));
        mp->Ml[l] = (float)envelope * scale;
    }
}

/* The enhancement of shaped_model(), from the equations in double precision;
 * counts the harmonics whose weight is capped and floored. */
static void
reference_enhancement(const mbe_parms* mp, double want[57], int* capped, int* floored) {
    double rm0 = 0.0, rm1 = 0.0, sum = 0.0;
    for (int l = 1; l <= mp->L; ++l) {
        rm0 += (double)mp->Ml[l] * mp->Ml[l];
        rm1 += (double)mp->Ml[l] * mp->Ml[l] * cos((double)mp->w0 * l);
    }
    for (int l = 1; l <= mp->L; ++l) {
        double c = cos((double)mp->w0 * l);
        double w = sqrt((double)mp->Ml[l])
                   * pow((0.96 * M_PI * ((rm0 * rm0) + (rm1 * rm1) - (2.0 * rm0 * rm1 * c)))
                             / (mp->w0 * rm0 * ((rm0 * rm0) - (rm1 * rm1))),
                         0.25);
        double gain = w;
        if (8 * l <= mp->L) {
            gain = 1.0;
        } else if (w > 1.2) {
            gain = 1.2;
            ++*capped;
        } else if (w < 0.5) {
            gain = 0.5;
            ++*floored;
        }
        want[l] = gain * mp->Ml[l];
        sum += want[l] * want[l];
    }
    for (int l = 1; l <= mp->L; ++l) {
        want[l] *= sqrt(rm0 / sum);
    }
}

/* The weights depend on the envelope's shape, not its level: the same model
 * 2^40 times louder (whose Rm0^3 overflows float; a D-STAR frame held at b2 63
 * played silence, #158) or 2^40 times quieter (Rm0^3 underflows), or 2^100
 * times louder or quieter (Rm0 itself overflows or underflows), enhances to
 * the same model at that level. */
static void
test_spectral_enhancement_any_level(void) {
    static const float scales[] = {1.0f, 0x1p40f, 0x1p-40f, 0x1p100f, 0x1p-100f};
    mbe_parms unit;
    double want[57];
    int capped = 0, floored = 0;
    shaped_model(&unit, 1.0f);
    reference_enhancement(&unit, want, &capped, &floored);
    assert(capped > 0 && floored > 0 && capped + floored < unit.L - 3);
    for (size_t i = 0; i < sizeof(scales) / sizeof(scales[0]); ++i) {
        mbe_parms mp;
        shaped_model(&mp, scales[i]);
        const float rm0 = mbe_spectralAmpEnhanceWithRm0(&mp, 1.0f);
        for (int l = 1; l <= mp.L; ++l) {
            assert(approx_equal(mp.Ml[l] / scales[i], (float)want[l], 1e-5f));
        }
        /* The energy before enhancement, at the model's level, within float range. */
        double rm0_want = 0.0;
        for (int l = 1; l <= unit.L; ++l) {
            rm0_want += (double)unit.Ml[l] * unit.Ml[l];
        }
        rm0_want *= (double)scales[i] * (double)scales[i];
        if (rm0_want > (double)FLT_MAX) {
            assert(rm0 <= FLT_MAX && rm0 > 0x1p127f);
        } else if (rm0_want < (double)FLT_MIN) {
            assert(rm0 >= 0.0f && rm0 < FLT_MIN);
        } else {
            assert(fabs((double)rm0 - rm0_want) <= 1e-5 * rm0_want);
        }
    }
}

/* A model with all its energy in its top harmonic at w0 L within a few
 * hundred ulps of pi: where cos(w0 L) rounds to -1, |Rm1| = Rm0 and the
 * weight has no finite value. It takes the cap, so the enhancement leaves the
 * one harmonic as it is, where the weights used to be 0 / 0 (on about 6% of
 * these models). */
static void
test_spectral_enhancement_singular(void) {
    for (int L = 9; L <= 56; L += 7) {
        float w0 = (float)(M_PI / L);
        for (int k = 0; k < 400; ++k) {
            w0 = nextafterf(w0, (k < 200) ? 1.0f : 0.0f);
            mbe_parms mp;
            flat_model(&mp);
            mp.L = L;
            mp.w0 = (k == 200) ? (float)(M_PI / L) : w0;
            for (int l = 1; l <= L; ++l) {
                mp.Ml[l] = (l == L) ? 3.0f : 0.0f;
            }
            (void)mbe_spectralAmpEnhanceWithRm0(&mp, 1.0f);
            assert(approx_equal(mp.Ml[L], 3.0f, 1e-5f));
        }
    }
}

/* Amplitudes anywhere in float's range, and a model spanning 2^160 between
 * its harmonics, enhance as the equations give in double precision: no
 * harmonic is lost or overflows, and the energy returned stays in range. */
static void
test_spectral_enhancement_extremes(void) {
    static const float singles[] = {0x1p127f, 0x1p-129f, 0x1p-149f};
    /* The subnormal inputs need an FPU that keeps subnormals (no flush to zero). */
    volatile float smallest_normal = 0x1p-126f, subnormal = 0x1p-149f;
    const int subnormals = (smallest_normal * 0.5f > 0.0f) && (subnormal * 2.0f > 0.0f);
    for (size_t i = 0; i < (subnormals ? sizeof(singles) / sizeof(singles[0]) : 1u); ++i) {
        mbe_parms mp;
        flat_model(&mp);
        mp.L = 9;
        mp.w0 = 0.1f;
        for (int l = 1; l <= mp.L; ++l) {
            mp.Ml[l] = (l == mp.L) ? singles[i] : 0.0f;
        }
        const float rm0 = mbe_spectralAmpEnhanceWithRm0(&mp, 1.0f);
        assert(fabs((double)mp.Ml[mp.L] / (double)singles[i] - 1.0) < 1e-6);
        assert(rm0 >= 0.0f && rm0 <= FLT_MAX);
    }
    mbe_parms wide, unit;
    double want[57];
    int capped = 0, floored = 0;
    shaped_model(&wide, 0x1p100f);
    wide.Ml[1] = 0x1p-60f;
    unit = wide;
    reference_enhancement(&unit, want, &capped, &floored);
    (void)mbe_spectralAmpEnhanceWithRm0(&wide, 1.0f);
    for (int l = 1; l <= wide.L; ++l) {
        assert(wide.Ml[l] > 0.0f);
        assert(fabs((double)wide.Ml[l] / want[l] - 1.0) < 1e-5);
    }
}

static void near_singular_run(float w0);

/* A weighted harmonic whose numerator 1 + r^2 - 2 r cos(w0 l) is far below the
 * float cosines' error (Ml[46] 1/8 of Ml[47], w0 47 near pi) enhances as the
 * equations give in double precision, at any level. */
static void
test_spectral_enhancement_small_numerator(void) {
    static const float levels[] = {1.0f, 0x1p61f};
    mbe_parms unit;
    double want[57];
    int capped = 0, floored = 0;
    flat_model(&unit);
    unit.L = 47;
    unit.w0 = 0x1.11c956p-4f;
    for (int l = 1; l <= unit.L; ++l) {
        unit.Ml[l] = (l == 47) ? 1.0f : ((l == 46) ? 0.125f : 0.0f);
    }
    reference_enhancement(&unit, want, &capped, &floored);
    for (size_t i = 0; i < sizeof(levels) / sizeof(levels[0]); ++i) {
        mbe_parms mp = unit;
        for (int l = 1; l <= mp.L; ++l) {
            mp.Ml[l] *= levels[i];
        }
        (void)mbe_spectralAmpEnhanceWithRm0(&mp, 1.0f);
        for (int l = 46; l <= 47; ++l) {
            assert(fabs((double)mp.Ml[l] / (double)levels[i] / want[l] - 1.0) < 1e-4);
        }
    }
}

/* A spectrum where float rounds r to -1 though a weak harmonic is present
 * (Ml[8] 2^-14 of Ml[9] at w0 9 near pi) enhances to the same shape at every
 * level, as the equations give in double precision, where the float weights
 * would have no denominator. */
static void
test_spectral_enhancement_near_singular(void) {
    /* w0 9 within a few ulps of pi, on both sides of where float's cos(w0 9)
     * rounds to -1 or past it. */
    for (int step = -4; step <= 4; ++step) {
        float w0 = 0x1.65717ap-2f;
        for (int k = 0; k < (step < 0 ? -step : step); ++k) {
            w0 = nextafterf(w0, step < 0 ? 0.0f : 1.0f);
        }
        near_singular_run(w0);
    }
}

static void
near_singular_run(float w0) {
    static const float levels[] = {1.0f, 0x1p60f, 0x1p61f, 0x1p-61f};
    mbe_parms unit;
    double want[57];
    int capped = 0, floored = 0;
    flat_model(&unit);
    unit.L = 9;
    unit.w0 = w0;
    for (int l = 1; l <= unit.L; ++l) {
        unit.Ml[l] = (l == 9) ? 1.0f : ((l == 8) ? 0x1p-14f : 0.0f);
    }
    reference_enhancement(&unit, want, &capped, &floored);
    for (size_t i = 0; i < sizeof(levels) / sizeof(levels[0]); ++i) {
        mbe_parms mp = unit;
        for (int l = 1; l <= mp.L; ++l) {
            mp.Ml[l] *= levels[i];
        }
        (void)mbe_spectralAmpEnhanceWithRm0(&mp, 1.0f);
        for (int l = 8; l <= 9; ++l) {
            assert(fabs((double)mp.Ml[l] / (double)levels[i] / want[l] - 1.0) < 1e-4);
        }
    }
}

/* The adaptive smoothing scales loud amplitudes down to its threshold rather
 * than silencing them when their sum passes float's range. */
static void
test_adaptive_smoothing_loud_model(void) {
    mbe_parms cur, prev, enh;
    mbe_initMbeParms(&cur, &prev, &enh);
    cur.w0 = (float)(2.0 * M_PI * 70.0 / 8000.0);
    cur.L = 56;
    for (int l = 1; l <= cur.L; ++l) {
        cur.Vl[l] = 1;
        cur.Ml[l] = 0x1p123f;
    }
    cur.errorRate = 0.05f;
    cur.errorCountTotal = 8;
    prev.L = 56;
    mbe_applyAdaptiveSmoothingWithRm0(&cur, &prev, FLT_MAX);
    double sum = 0.0;
    for (int l = 1; l <= cur.L; ++l) {
        assert(cur.Ml[l] > 0.0f && cur.Ml[l] < 0x1p123f);
        sum += (double)cur.Ml[l];
    }
    assert(fabs(sum - (double)cur.amplitudeThreshold) <= 1e-4 * (double)cur.amplitudeThreshold);
}

/* Shelf shape: 0 dB to 2.5 kHz, rising linearly to the full gain at 3 kHz, flat to 3.6 kHz. */
static void
test_high_band_shelf_shape(void) {
    mbe_parms plain, shelved;
    flat_model(&plain);
    flat_model(&shelved);
    (void)mbe_spectralAmpEnhanceWithRm0(&plain, 1.0f);
    (void)mbe_spectralAmpEnhanceWithRm0(&shelved, MBE_HIGH_BAND_GAIN_AMBE2400);
    for (int l = 1; l <= 36; ++l) {
        float hz = 100.0f * (float)l;
        float t = hz <= 2500.0f ? 0.0f : (hz >= 3000.0f ? 1.0f : (hz - 2500.0f) / 500.0f);
        float want = 1.0f + ((MBE_HIGH_BAND_GAIN_AMBE2400 - 1.0f) * t);
        assert(approx_equal(shelved.Ml[l] / plain.Ml[l], want, 1e-5f));
    }
}

/* The low-band roll-off of DVSI's decoders: a second-order high-pass at 100 Hz. */
static void
test_low_band_gain(void) {
    static const float hz[] = {50.0f, 62.5f, 100.0f, 200.0f, 400.0f, 1000.0f, 3300.0f};
    for (size_t i = 0; i < sizeof(hz) / sizeof(hz[0]); ++i) {
        float want = 1.0f / sqrtf(1.0f + powf(100.0f / hz[i], 4.0f));
        assert(approx_equal(mbe_low_band_gain(hz[i]), want, 1e-5f));
    }
}

/* The roll-off's phase: an analog second-order Butterworth high-pass at
 * 100 Hz, H(s) = s^2 / (s^2 + sqrt(2) s + 1) at s = j hz / 100, leads by
 * 180 degrees toward DC, 90 at the corner and nothing far above it. */
static void
test_low_band_phase(void) {
    static const float hz[] = {20.0f, 62.5f, 100.0f, 200.0f, 400.0f, 1000.0f, 3000.0f};
    for (size_t i = 0; i < sizeof(hz) / sizeof(hz[0]); ++i) {
        double x = hz[i] / 100.0;
        double want = M_PI - atan2(sqrt(2.0) * x, 1.0 - (x * x));
        assert(fabs((double)mbe_low_band_phase(hz[i]) - want) < 1e-5);
    }
    assert(fabsf(mbe_low_band_phase(100.0f) - (float)(M_PI / 2.0)) < 1e-6f);
    assert(mbe_low_band_phase(0.0f) == 0.0f && mbe_low_band_phase(-5.0f) == 0.0f);
}

/*
 * DVSI's fixed high-pass (mbe_low_band.h): a third-order Butterworth at 75 Hz,
 * H(s) = s^3 / ((s + 1)(s^2 + s + 1)) at s = j hz / 75, here from its three
 * factors in double (the library forms the closed form x^3 / sqrt(1 + x^6)
 * and the angle 3 pi / 2 - atan(x) - atan2(x, 1 - x^2)): gain and phase within
 * 2e-7 at every bin of the unvoiced transform (k 8000 / 256 Hz, k 0..128, 0 and
 * Nyquist among them) and on a sweep of harmonic frequencies, 1/sqrt(2) and
 * 3 pi / 4 at 75 Hz exactly; 0 for both at 0 and below, and at a subnormal
 * frequency a gain of 0 and no NaN. The second-order filter at 100 Hz, which
 * ProVoice and the public synthesizer keep, is the tests above's.
 */
static double
dvsi_band_gain(double hz) {
    const double x = hz / 75.0;
    return (x * x * x) / (sqrt(1.0 + (x * x)) * sqrt(((1.0 - (x * x)) * (1.0 - (x * x))) + (x * x)));
}

static double
dvsi_band_phase(double hz) {
    const double x = hz / 75.0;
    return (1.5 * M_PI) - atan2(x, 1.0) - atan2(x, 1.0 - (x * x));
}

/* A float's bit pattern, and a float of a bit pattern. */
static uint32_t
low_band_bits(float x) {
    uint32_t bits;
    memcpy(&bits, &x, sizeof(bits));
    return bits;
}

static float
low_band_float(uint32_t bits) {
    float x;
    memcpy(&x, &bits, sizeof(x));
    return x;
}

/* The phase far above the corner from its series in u = 75 / hz (not the
 * library's closed form): 2 u + u^3 / 3 + 2 u^5 / 5, whose next term lies
 * under 1e-12 of the sum for hz from 75 kHz up. */
static double
dvsi_band_phase_far(double hz) {
    const double u = 75.0 / hz;
    return (2.0 * u) + ((u * u * u) / 3.0) + ((2.0 * u * u * u * u * u) / 5.0);
}

/* Whether `got` is `want` within `relative` of it. */
static int
low_band_near(float got, double want, double relative) {
    return fabs((double)got - want) <= relative * fabs(want);
}

/*
 * DVSI's fixed high-pass, mbe_low_band_dvsi_gain() and mbe_low_band_dvsi_phase(),
 * over every class of float: against the factored form (dvsi_band_gain(),
 * dvsi_band_phase()) at the transform's bins and a sweep within 2e-7; at the
 * corner sqrt(1/2) and 3 pi / 4; by bit pattern 0 for both at +0, -0, every
 * subnormal tried, negative values, -infinity and NaNs of either sign; 1 and 0
 * at +infinity; at FLT_MIN, the smallest value that is a frequency, a gain of
 * 0 and the limit 3 pi / 2 (to 1e-6); far above the corner, where the phase
 * is about 2 / x, the series dvsi_band_phase_far() to 2e-7 of the value (1e30
 * Hz included, where the difference of 3 pi / 2 and two arctangents gives 0)
 * on both sides of the library's switch to the uncancelled form (x 1024,
 * 76.8 kHz), and the gain exactly 1 up to FLT_MAX.
 */
static void
test_low_band_dvsi(void) {
    for (int k = 1; k <= 128; ++k) {
        const float hz = (float)k * (8000.0f / 256.0f);
        assert(fabs((double)mbe_low_band_dvsi_gain(hz) - dvsi_band_gain((double)hz)) < 2e-7);
        assert(fabs((double)mbe_low_band_dvsi_phase(hz) - dvsi_band_phase((double)hz)) < 2e-7);
    }
    static const float sweep[] = {1.0f,   20.0f,  37.5f,  60.0f,  74.9f,   75.1f,   90.0f,   110.0f, 150.0f,
                                  199.9f, 200.0f, 333.3f, 500.0f, 1000.0f, 2222.0f, 3999.0f, 4000.0f};
    for (size_t i = 0; i < sizeof(sweep) / sizeof(sweep[0]); ++i) {
        assert(fabs((double)mbe_low_band_dvsi_gain(sweep[i]) - dvsi_band_gain((double)sweep[i])) < 2e-7);
        assert(fabs((double)mbe_low_band_dvsi_phase(sweep[i]) - dvsi_band_phase((double)sweep[i])) < 2e-7);
    }
    const float at_corner = mbe_low_band_dvsi_gain(75.0f), corner_phase = mbe_low_band_dvsi_phase(75.0f);
    assert(fabs((double)at_corner - sqrt(0.5)) < 1e-7);
    assert(fabs((double)corner_phase - (0.75 * M_PI)) < 1e-6);

    /* No frequency: 0 for both, by the bits of +0. */
    static const uint32_t none[] = {0x00000000u, 0x80000000u, 0x00000001u, 0x00400000u, 0x007FFFFFu, 0x80000001u,
                                    0x807FFFFFu, 0x80800000u, 0xC0A00000u, 0xFF7FFFFFu, 0xFF800000u, 0x7F800001u,
                                    0x7FC00000u, 0x7FFFFFFFu, 0xFFC00000u, 0xFFFFFFFFu};
    for (size_t i = 0; i < sizeof(none) / sizeof(none[0]); ++i) {
        const float hz = low_band_float(none[i]);
        assert(low_band_bits(mbe_low_band_dvsi_gain(hz)) == 0u);
        assert(low_band_bits(mbe_low_band_dvsi_phase(hz)) == 0u);
    }
    /* +infinity: the limits far above the corner. */
    const float infinite = low_band_float(0x7F800000u);
    assert(low_band_bits(mbe_low_band_dvsi_gain(infinite)) == low_band_bits(1.0f));
    assert(low_band_bits(mbe_low_band_dvsi_phase(infinite)) == 0u);
    /* FLT_MIN: no gain (x^3 underflows), the phase at its limit toward DC. */
    assert(low_band_bits(mbe_low_band_dvsi_gain(FLT_MIN)) == 0u);
    assert(fabs((double)mbe_low_band_dvsi_phase(FLT_MIN) - (1.5 * M_PI)) < 1e-6);
    /* Far above: the phase from its series, the gain 1. */
    static const float far[] = {7.5e4f, 76799.0f, 76800.0f, 76801.0f, 1.0e5f, 1.0e8f, 1.0e15f, 1.0e30f, FLT_MAX};
    for (size_t i = 0; i < sizeof(far) / sizeof(far[0]); ++i) {
        const float phase = mbe_low_band_dvsi_phase(far[i]);
        assert(phase > 0.0f && low_band_near(phase, dvsi_band_phase_far((double)far[i]), 2e-7));
        assert(low_band_bits(mbe_low_band_dvsi_gain(far[i])) == low_band_bits(1.0f));
    }
    /* Above the corner it passes, as the second-order filter does. */
    assert(fabs((double)mbe_low_band_dvsi_gain(1000.0f) - 1.0) < 1e-6);
}

/* Amplitude of the component at `hz` over a buffer of n samples. */
static double
component_amplitude(const float* x, int n, double hz) {
    double re = 0.0, im = 0.0;
    for (int i = 0; i < n; ++i) {
        re += x[i] * cos(2.0 * M_PI * hz * i / 8000.0);
        im += x[i] * sin(2.0 * M_PI * hz * i / 8000.0);
    }
    return 2.0 * sqrt(re * re + im * im) / n;
}

/* Synthesis renders the roll-off without touching the model: a flat, fully
 * voiced 62.5 Hz series comes out with harmonic 1 at the roll-off's gain
 * relative to harmonic 8 (500 Hz), and the stored amplitudes stay flat. */
static void
test_low_band_rendering(void) {
    mbe_parms cur, prev, enhanced;
    mbe_initMbeParms(&cur, &prev, &enhanced);
    cur.w0 = (float)(2.0 * M_PI * 62.5 / 8000.0);
    cur.L = 48;
    for (int l = 1; l <= cur.L; ++l) {
        cur.Vl[l] = 1;
        cur.Ml[l] = 1.0f;
    }
    static float out[8 * 160];
    for (int frame = 0; frame < 9; ++frame) {
        prev = cur;
        mbe_synthesizeSpeechf(frame ? out + (size_t)(frame - 1) * 160u : out, &cur, &prev);
    }
    for (int l = 1; l <= cur.L; ++l) {
        assert(cur.Ml[l] == 1.0f);
    }
    double ratio = component_amplitude(out, 8 * 160, 62.5) / component_amplitude(out, 8 * 160, 500.0);
    double want = (double)mbe_low_band_gain(62.5f) / (double)mbe_low_band_gain(500.0f);
    assert(fabs(20.0 * log10(ratio / want)) < 0.2);
}

/* Phase (cosine convention) of the component at `hz` over x[0..n), with the
 * time origin at sample `origin`. */
static double
component_phase(const float* x, int n, double hz, int origin) {
    double re = 0.0, im = 0.0;
    for (int i = 0; i < n; ++i) {
        double t = 2.0 * M_PI * hz * (i - origin) / 8000.0;
        re += x[i] * cos(t);
        im -= x[i] * sin(t);
    }
    return atan2(im, re);
}

static double
wrap_angle(double a) {
    return atan2(sin(a), cos(a));
}

/* Synthesis renders the roll-off's phase too, around the stored model: on a
 * steady, fully voiced 62.5 Hz series the output's harmonic phases at the
 * frame end lead the model's PHIl by the roll-off's phase (125 degrees at
 * 62.5 Hz, 4 at 2 kHz), and PHIl/PSIl stay what the model computed. */
static void
test_low_band_phase_rendering(void) {
    mbe_parms cur, prev, enhanced;
    mbe_initMbeParms(&cur, &prev, &enhanced);
    cur.w0 = (float)(2.0 * M_PI * 62.5 / 8000.0);
    cur.L = 48;
    for (int l = 1; l <= cur.L; ++l) {
        cur.Vl[l] = 1;
        cur.Ml[l] = 1.0f;
    }
    static float out[8 * 160];
    for (int frame = 0; frame < 9; ++frame) {
        prev = cur;
        const mbe_parms before = prev;
        mbe_synthesizeSpeechf(frame ? out + (size_t)(frame - 1) * 160u : out, &cur, &prev);
        /* The previous model is rendered with the roll-off too, and restored. */
        assert(float_array_equal_exact(prev.Ml, before.Ml, 57));
        assert(float_array_equal_exact(prev.PHIl, before.PHIl, 57));
    }
    /* Two 128-sample periods ending at the last frame's end. */
    const float* tail = out + ((size_t)8 * 160u) - 256u;
    static const int ls[] = {1, 2, 3, 32};
    for (size_t i = 0; i < sizeof(ls) / sizeof(ls[0]); ++i) {
        const double hz = 62.5 * ls[i];
        double measured = component_phase(tail, 256, hz, 256);
        double want = (double)cur.PHIl[ls[i]] + (double)mbe_low_band_phase((float)hz);
        assert(fabs(wrap_angle(measured - want)) < 0.02);
    }
}

/* A caller may pass one model as both frames: it is prepared for rendering
 * once and restored, so its stored amplitudes and phases end as those of a
 * model synthesized from a separate copy of itself. */
static void
test_render_aliased_model(void) {
    mbe_parms model, ignored, enhanced;
    mbe_initMbeParms(&model, &ignored, &enhanced);
    model.w0 = (float)(2.0 * M_PI * 62.5 / 8000.0);
    model.L = 48;
    for (int l = 1; l <= model.L; ++l) {
        model.Vl[l] = (l % 5) != 0; /* voiced, with some unvoiced bands */
        model.Ml[l] = 1.0f / (float)l;
        model.PSIl[l] = 0.1f * (float)l;
        model.PHIl[l] = 0.2f * (float)l;
    }
    mbe_parms aliased = model, cur = model, prev = model;
    float out[160];
    mbe_setThreadRngSeed(0xA11A5u);
    mbe_synthesizeSpeechf(out, &aliased, &aliased);
    mbe_setThreadRngSeed(0xA11A5u);
    mbe_synthesizeSpeechf(out, &cur, &prev);
    assert(float_array_equal_exact(aliased.Ml, cur.Ml, 57));
    assert(float_array_equal_exact(aliased.Ml, model.Ml, 57));
    assert(float_array_equal_exact(aliased.PHIl, cur.PHIl, 57));
    assert(float_array_equal_exact(aliased.PSIl, cur.PSIl, 57));
}

/* The public synthesis renders voiced harmonics 0.3 dB up and unvoiced ones
 * 0.4 dB down: DVSI's decoders play voiced frames 0.32-0.38 dB louder and
 * unvoiced frames 0.32-0.40 dB quieter than TIA-102.BABA's rendering does on
 * identical bits. A flat voiced harmonic renders at
 * 2 Ml |H| / 7 times the voiced gain; a flat unvoiced model's level, measured
 * before the gains (1.442691668 RMS for this model and seed), times the
 * unvoiced gain. */
static void
test_render_voicing_gains(void) {
    const double gv = pow(10.0, 0.3 / 20.0), gu = pow(10.0, -0.4 / 20.0);
    static float out[16 * 160];
    for (int voiced = 0; voiced < 2; ++voiced) {
        mbe_parms cur, prev, enhanced;
        mbe_initMbeParms(&cur, &prev, &enhanced);
        mbe_setThreadRngSeed(0x12345678u);
        cur.w0 = (float)(2.0 * M_PI * 62.5 / 8000.0);
        cur.L = 48;
        for (int l = 1; l <= cur.L; ++l) {
            cur.Vl[l] = voiced;
            cur.Ml[l] = 1.0f;
        }
        for (int frame = 0; frame < 17; ++frame) {
            prev = cur;
            mbe_synthesizeSpeechf(frame ? out + (size_t)(frame - 1) * 160u : out, &cur, &prev);
        }
        if (voiced) {
            double a = component_amplitude(out, 16 * 160, 500.0);
            assert(fabs(a / (2.0 * mbe_low_band_gain(500.0f) / 7.0) - gv) < 1e-4);
        } else {
            double e = 0.0;
            for (int n = 0; n < 16 * 160; ++n) {
                e += (double)out[n] * out[n];
            }
            assert(fabs(sqrt(e / (16 * 160)) / 1.442691668 - gu) < 1e-4);
        }
    }
}

typedef int (*process_fn)(float*, mbe_process_result*, const char*, mbe_parms*, mbe_parms*, mbe_parms*);

/* A codec's process path enhances with its own shelf: after one voice frame
 * from a fresh stream, the committed (unenhanced) model enhanced with `gain`
 * is the model that was synthesized. */
static void
expect_codec_shelf(process_fn process, const char* data, float gain) {
    mbe_parms cur, prev, enhanced;
    float out[160];
    mbe_initMbeParms(&cur, &prev, &enhanced);
    expect_ok(process(out, NULL, data, &cur, &prev, &enhanced));
    mbe_parms model = prev;
    (void)mbe_spectralAmpEnhanceWithRm0(&model, gain);
    assert(model.L == enhanced.L);
    for (int l = 1; l <= model.L; ++l) {
        assert(approx_equal(enhanced.Ml[l], model.Ml[l], 1e-4f * fmaxf(1.0f, fabsf(model.Ml[l]))));
    }
}

/* Each codec's high-band shelf height, matched to DVSI's decoders. */
static void
test_high_band_shelf_per_codec(void) {
    char imbe_d[88] = {0}, ambe_d[49] = {0};
    for (int i = 0; i < 88; ++i) {
        imbe_d[i] = (char)((i * 7 + 3) % 5 == 0);
    }
    for (int i = 0; i < 49; ++i) {
        ambe_d[i] = (char)((i * 5 + 1) % 3 == 0);
    }
    ambe_d[0] = 0; /* keep b0 a voice code */
    /* Heights in dB, each matched to DVSI's decoder for that mode (3-4 kHz
     * band within 0.2 dB on the development vectors). */
    assert(approx_equal(20.0f * log10f(MBE_HIGH_BAND_GAIN_IMBE), 2.0f, 1e-4f));
    assert(approx_equal(20.0f * log10f(MBE_HIGH_BAND_GAIN_AMBE2450), 2.5f, 1e-4f));
    assert(approx_equal(20.0f * log10f(MBE_HIGH_BAND_GAIN_AMBE2400), 2.5f, 1e-4f));
    expect_codec_shelf(mbe_processImbe4400Dataf, imbe_d, MBE_HIGH_BAND_GAIN_IMBE);
    expect_codec_shelf(mbe_processAmbe2450Dataf, ambe_d, MBE_HIGH_BAND_GAIN_AMBE2450);
    expect_codec_shelf(mbe_processAmbe2400Dataf, ambe_d, MBE_HIGH_BAND_GAIN_AMBE2400);
}

/* Direct callers may pass the same model as current and previous frame, and a
 * degenerate pitch: the roll-off must neither compound on the shared model nor
 * overflow (w0 of zero or near zero gives finite, quiet output). */
static void
test_low_band_edge_cases(void) {
    mbe_parms model, unused_prev, unused_enhanced;
    mbe_initMbeParms(&model, &unused_prev, &unused_enhanced);
    model.w0 = (float)(2.0 * M_PI * 62.5 / 8000.0);
    model.L = 48;
    for (int l = 1; l <= model.L; ++l) {
        model.Vl[l] = 1;
        model.Ml[l] = 1.0f;
    }
    float out[160];
    for (int call = 0; call < 3; ++call) {
        mbe_synthesizeSpeechf(out, &model, &model);
    }
    for (int l = 1; l <= model.L; ++l) {
        assert(model.Ml[l] == 1.0f);
    }

    static const float pitches[] = {0.0f, 1e-15f, 1e-6f};
    for (size_t i = 0; i < sizeof(pitches) / sizeof(pitches[0]); ++i) {
        mbe_parms cur, prev, enhanced;
        mbe_initMbeParms(&cur, &prev, &enhanced);
        cur.L = 20;
        for (int l = 1; l <= cur.L; ++l) {
            cur.Vl[l] = 1;
            cur.Ml[l] = 1.0f;
        }
        prev = cur;
        cur.w0 = prev.w0 = pitches[i];
        mbe_synthesizeSpeechf(out, &cur, &prev);
        for (int n = 0; n < 160; ++n) {
            uint32_t bits;
            memcpy(&bits, &out[n], sizeof(bits));
            assert((bits & UINT32_C(0x7f800000)) != UINT32_C(0x7f800000));
            assert(fabsf(out[n]) < 1.0f);
        }
    }
}

/* An independent sample of the mirrored/extrapolated log envelope. Keeping
 * this scalar checks vector lanes at both edges for every supported length. */
static float
phase_envelope(const mbe_parms* mp, int l) {
    if (l < 0) {
        l = -l;
    }
    if (l == 0) {
        return 0.0f;
    }
    if (l > mp->L) {
        return log2f(fmaxf(mp->Ml[mp->L], 1e-6f)) - 0.72f * (float)(l - mp->L);
    }
    return log2f(fmaxf(mp->Ml[l], 1e-6f));
}

static void
test_harmonic_phase_filter(void) {
    uint32_t rng = 0xb13209f7u;
    for (int L = 1; L <= 56; ++L) {
        mbe_parms cur, prev, enhanced;
        mbe_initMbeParms(&cur, &prev, &enhanced);
        cur.L = L;
        cur.w0 = 0.003f;
        for (int l = 1; l <= L; ++l) {
            rng = rng * 1664525u + 1013904223u;
            cur.Ml[l] = l % 7 == 0 ? 0.0f : (float)(rng >> 16) / 8192.0f;
            cur.Vl[l] = l % 2;
        }
        prev = cur;
        float want[57];
        for (int l = 1; l <= 56; ++l) {
            double sum = 0.0;
            for (int m = 1; m <= 19; m += 2) {
                sum += ((double)phase_envelope(&cur, l + m) - phase_envelope(&cur, l - m)) / m;
            }
            want[l] = (float)(0.44 * sum);
        }
        float out[160];
        /* A repeat skips adaptive smoothing, so the oracle sees precisely
         * the amplitudes used to regenerate the phases, including zeros. */
        mbe_synthesizeRepeatedSpeechf(out, &cur, &prev, MBE_VOICED_SYNTHESIS_SPEC);
        for (int l = 1; l <= 56; ++l) {
            assert(fabsf(cur.PHIl[l] - cur.PSIl[l] - want[l]) < 4e-6f * (1.0f + fabsf(want[l])));
        }
    }
}

/* Rate-33 bit layout of DVSI's AMBE-3000: each of the 49 parameter bits lands
 * in exactly one quantizer value at the listed bit. DVSI sends b4's three low
 * bits at 40-42 and b3's LSB at 43; TIA-102.BABA-1 v1.0.5 Table 8 prints b3(0)
 * first. DVSI's rate-34 frames carry the same 49-bit vector as ours, so only
 * this field assignment differs. */
static void
test_ambe2450_layout(void) {
    static const signed char want[9][10] = {
        {0, 1, 2, 3, 37, 38, 39, -1},
        {4, 5, 6, 7, 35, -1},
        {8, 9, 10, 11, 36, -1},
        {12, 13, 14, 15, 16, 17, 18, 19, 43, -1},
        {20, 21, 22, 23, 40, 41, 42, -1},
        {24, 25, 26, 27, 44, -1},
        {28, 29, 30, 45, -1},
        {31, 32, 33, 46, -1},
        {34, 47, 48, -1},
    };
    int covered = 0;
    for (int i = 0; i < 9; ++i) {
        int width = 0;
        while (want[i][width] >= 0) {
            width++;
        }
        for (int j = 0; j < width; ++j) {
            char ambe_d[49] = {0};
            int b[9];
            ambe_d[(int)want[i][j]] = 1;
            mbe_ambe2450_unpack(ambe_d, b);
            for (int k = 0; k < 9; ++k) {
                assert(b[k] == (k == i ? 1 << (width - 1 - j) : 0));
            }
            int packed_b[9] = {0};
            char packed[49];
            memset(packed, 0, sizeof(packed));
            packed_b[i] = 1 << (width - 1 - j);
            mbe_ambe2450_pack(packed_b, packed);
            assert(memcmp(packed, ambe_d, sizeof(packed)) == 0);
            covered++;
        }
    }
    assert(covered == 49);
}

/* Spectral shape (log2 amplitudes less their mean) of a rate-33 voice frame with
 * a flat prediction history, rebuilt independently from TIA-102.BABA-1 eqs
 * 27-36 and the per-block inverse DCTs: G from the PRBA24 row b3 and the
 * PRBA58 row b4, R by the 8-point inverse DCT, the first two coefficients of
 * each block from R, the rest from the HOC rows b5..b8. */
static void
ambe2450_reference_shape(const int b[9], int L, double shape[57]) {
    double G[9] = {0}, R[9], C[5][18] = {{0}}, T[57] = {0};
    const float (*hoc[4])[4] = {AmbeHOCb5, AmbeHOCb6, AmbeHOCb7, AmbeHOCb8};
    for (int m = 0; m < 3; ++m) {
        G[2 + m] = AmbePRBA24[b[3]][m];
    }
    for (int m = 0; m < 4; ++m) {
        G[5 + m] = AmbePRBA58[b[4]][m];
    }
    for (int i = 1; i <= 8; ++i) {
        R[i] = 0.0;
        for (int m = 1; m <= 8; ++m) {
            R[i] += (m == 1 ? 1.0 : 2.0) * G[m] * cos(M_PI * (m - 1) * (i - 0.5) / 8.0);
        }
    }
    int l = 1;
    for (int i = 1; i <= 4; ++i) {
        const int J = AmbeLmprbl[L][i - 1];
        const int odd = (2 * i) - 1;
        C[i][1] = 0.5 * (R[odd] + R[odd + 1]);
        C[i][2] = (R[odd] - R[odd + 1]) / (2.0 * sqrt(2.0));
        for (int k = 3; k <= J && k <= 6; ++k) {
            C[i][k] = hoc[i - 1][b[4 + i]][k - 3];
        }
        for (int j = 1; j <= J; ++j, ++l) {
            for (int k = 1; k <= J; ++k) {
                T[l] += (k == 1 ? 1.0 : 2.0) * C[i][k] * cos(M_PI * (k - 1) * (j - 0.5) / J);
            }
        }
    }
    double mean = 0.0;
    for (int k = 1; k <= L; ++k) {
        mean += T[k] / L;
    }
    for (int k = 1; k <= L; ++k) {
        shape[k] = T[k] - mean;
    }
}

/* The decoder reads b3 and b4 from DVSI's positions (b3's LSB at 43, b4's low
 * bits at 40-42): frames built from those literal positions, with b3 and b4
 * values whose low bits differ, decode to the shape their PRBA rows give. */
static void
test_ambe2450_prba_reconstruction(void) {
    static const int b3_pos[9] = {12, 13, 14, 15, 16, 17, 18, 19, 43};
    static const int b4_pos[7] = {20, 21, 22, 23, 40, 41, 42};
    static const int cases[][2] = {{301, 72}, {300, 79}, {1, 6}, {510, 1}};
    for (size_t c = 0; c < sizeof(cases) / sizeof(cases[0]); ++c) {
        int b[9] = {40, 0, 12, cases[c][0], cases[c][1], 3, 5, 9, 2};
        char ambe_d[49] = {0};
        set_ambe2450_b0(ambe_d, b[0]);
        for (int k = 0; k < 9; ++k) {
            ambe_d[b3_pos[k]] = (char)((b[3] >> (8 - k)) & 1);
        }
        for (int k = 0; k < 7; ++k) {
            ambe_d[b4_pos[k]] = (char)((b[4] >> (6 - k)) & 1);
        }
        static const int hoc_pos[4][5] = {
            {24, 25, 26, 27, 44}, {28, 29, 30, 45, -1}, {31, 32, 33, 46, -1}, {34, 47, 48, -1, -1}};
        static const int hoc_bits[4] = {5, 4, 4, 3};
        for (int i = 0; i < 4; ++i) {
            for (int k = 0; k < hoc_bits[i]; ++k) {
                ambe_d[hoc_pos[i][k]] = (char)((b[5 + i] >> (hoc_bits[i] - 1 - k)) & 1);
            }
        }
        mbe_parms cur, prev, dummy;
        mbe_initMbeParms(&cur, &prev, &dummy);
        expect_status(mbe_decodeAmbe2450Parms(ambe_d, &cur, &prev), 0);
        /* A second frame against the first's committed, flat-free history would
         * mix in prediction; decode once more from a flat history instead. */
        mbe_initMbeParms(&cur, &prev, &dummy);
        for (int l = 0; l <= 56; ++l) {
            prev.log2Ml[l] = 0.0f;
        }
        expect_status(mbe_decodeAmbe2450Parms(ambe_d, &cur, &prev), 0);
        double want[57], mean = 0.0;
        ambe2450_reference_shape(b, cur.L, want);
        for (int l = 1; l <= cur.L; ++l) {
            mean += cur.log2Ml[l] / cur.L;
        }
        for (int l = 1; l <= cur.L; ++l) {
            assert(fabs((cur.log2Ml[l] - mean) - want[l]) < 1e-4);
        }
    }
}

/* Rate-33 pitch law of DVSI's AMBE-3000 decoder and encoder: log2 f0 =
 * -4.322605 - 0.0220427 b0 and L = floor(0.9254 * 0.5 / f0). TIA-102.BABA-1
 * Annex A tabulates up to 0.2% higher f0 for some codes (b0 70-76); its L
 * column (below) follows the same floor rule from its own f0 and differs only
 * at b0 17, where DVSI renders a 12th harmonic. */
static void
test_ambe2450_pitch_law(void) {
    static const unsigned char annex_a_L[120] = {
        9,  9,  9,  9,  9,  9,  10, 10, 10, 10, 10, 10, 11, 11, 11, 11, 11, 11, 12, 12, 12, 12, 12, 13,
        13, 13, 13, 13, 14, 14, 14, 14, 15, 15, 15, 15, 16, 16, 16, 16, 17, 17, 17, 17, 18, 18, 18, 18,
        19, 19, 19, 20, 20, 20, 21, 21, 21, 22, 22, 22, 23, 23, 23, 24, 24, 24, 25, 25, 26, 26, 26, 27,
        27, 28, 28, 29, 29, 30, 30, 30, 31, 31, 32, 32, 33, 33, 34, 34, 35, 36, 36, 37, 37, 38, 38, 39,
        40, 40, 41, 42, 42, 43, 43, 44, 45, 46, 46, 47, 48, 48, 49, 50, 51, 52, 52, 53, 54, 55, 56, 56};
    for (int b0 = 0; b0 < 120; ++b0) {
        char ambe_d[49];
        mbe_parms cur, prev, dummy;
        mbe_initMbeParms(&cur, &prev, &dummy);
        set_bits_zero(ambe_d, 49);
        set_ambe2450_b0(ambe_d, b0);
        expect_status(mbe_decodeAmbe2450Parms(ambe_d, &cur, &prev), 0);
        assert(cur.L == (b0 == 17 ? 12 : annex_a_L[b0]));
    }
}

/* TIA-102.BABA eq 46's fundamental for P25 pitch code b0, as the decoder
 * computes it (in float), and the harmonic and band counts it gives (eqs 47-48). */
static float
imbe_nominal_w0(int b0) {
    /* Rounded to float, also under x87 excess precision. */
    return mbe_round_to_float((float)(4 * M_PI) / (float)((float)b0 + 39.5));
}

/* Whether a lies within `ulps` units in the last place of float of b, a and
 * b (as a float) both finite: an infinity or a NaN is within no ulps of
 * anything (by the bit patterns, which fast-math cannot fold away); at FLT_MAX
 * the ulp below it. */
static int
within_ulps(float a, double b, double ulps) {
    const float near = (float)b;
    uint32_t a_bits, b_bits;
    memcpy(&a_bits, &a, sizeof(a_bits));
    memcpy(&b_bits, &near, sizeof(b_bits));
    if ((a_bits & 0x7FFFFFFFu) >= 0x7F800000u || (b_bits & 0x7FFFFFFFu) >= 0x7F800000u) {
        return 0;
    }
    const float magnitude = fabsf(near);
    const double ulp = ((b_bits & 0x7FFFFFFFu) == 0x7F7FFFFFu)
                           ? (double)magnitude - (double)nextafterf(magnitude, 0.0f)
                           : (double)nextafterf(magnitude, INFINITY) - (double)magnitude;
    return fabs((double)a - b) <= ulps * ulp;
}

/* x rounded to double, also under x87 excess precision. */
static double
round_to_double(double x) {
    volatile double rounded = x;
    return rounded;
}

/* The pitch DVSI's P25 decoder plays for b0: eq 46's f0 = 4 / (2 b0 + 79)
 * cycles per sample floored to a grid of 2^-19 cycle, as w0, formed in double
 * from the integers and rounded to float once (as a double first, also under
 * x87 excess precision: over the 208 codes the value lies at least 4.9e-11 of
 * itself from a float's rounding edge, so the double's own rounding cannot
 * move it). */
static float
imbe_grid_w0(int b0) {
    const double steps = floor(2097152.0 / (double)((2 * b0) + 79));
    return mbe_round_to_float((float)round_to_double(2.0 * M_PI * steps / 524288.0));
}

/* The harmonic count eqs 46 and 47 give each P25 pitch code 0..207, from the
 * nominal pitch in float, as the decoder has always computed it: pinned here,
 * so that the pitch on the grid cannot move it (nor K, nor the bit layout). */
static const unsigned char k_imbe_L[208] = {
    9,  9,  9,  9,  10, 10, 10, 10, 11, 11, 11, 11, 12, 12, 12, 12, 12, 12, 12, 12, 13, 13, 13, 13, 14, 14,
    14, 14, 15, 15, 15, 15, 16, 16, 16, 16, 17, 17, 17, 17, 18, 18, 18, 18, 19, 19, 19, 19, 20, 20, 20, 20,
    21, 21, 21, 21, 22, 22, 22, 22, 23, 23, 23, 23, 24, 24, 24, 24, 24, 24, 24, 24, 25, 25, 25, 25, 26, 26,
    26, 26, 27, 27, 27, 27, 28, 28, 28, 28, 29, 29, 29, 29, 30, 30, 30, 30, 31, 31, 31, 31, 32, 32, 32, 32,
    33, 33, 33, 33, 34, 34, 34, 34, 35, 35, 35, 35, 36, 36, 36, 36, 37, 37, 37, 37, 37, 37, 37, 37, 38, 38,
    38, 38, 39, 39, 39, 39, 40, 40, 40, 40, 41, 41, 41, 41, 42, 42, 42, 42, 43, 43, 43, 43, 44, 44, 44, 44,
    45, 45, 45, 45, 46, 46, 46, 46, 47, 47, 47, 47, 48, 48, 48, 48, 49, 49, 49, 49, 49, 49, 49, 49, 50, 50,
    50, 50, 51, 51, 51, 51, 52, 52, 52, 52, 53, 53, 53, 53, 54, 54, 54, 54, 55, 55, 55, 55, 56, 56, 56, 56,
};

/* Whether two floats have the same bit pattern. */
static int
same_float_bits(float a, float b) {
    uint32_t x, y;
    memcpy(&x, &a, sizeof(x));
    memcpy(&y, &b, sizeof(y));
    return x == y;
}

/* Whether the library is built with fast-math (CMake defines
 * MBELIB_TEST_LIBRARY_FAST_MATH): it may then evaluate an expression otherwise
 * than this test does. */
#if defined(MBELIB_TEST_LIBRARY_FAST_MATH) || defined(__FAST_MATH__) || defined(_M_FP_FAST)
#define LIBRARY_FAST_MATH 1
#else
#define LIBRARY_FAST_MATH 0
#endif

/* Whether two floats are the same, by their bit patterns, both finite
 * (matching infinities or NaNs are no pitch). */
static int
pitch_matches(float stored, float want) {
    uint32_t a, b;
    memcpy(&a, &stored, sizeof(a));
    memcpy(&b, &want, sizeof(b));
    if ((a & 0x7FFFFFFFu) >= 0x7F800000u || (b & 0x7FFFFFFFu) >= 0x7F800000u) {
        return 0; /* matching infinities or NaNs are no pitch */
    }
    return a == b;
}

/* Whether the pitch law's float may be rounded otherwise in the library than
 * in this test (fast-math, x87 excess precision, or a natively tuned library
 * whose target fuses multiply-adds: it contracts the law's argument, which
 * this test, compiled for the default target, forms as written, and exp2f()
 * of the two arguments differs by 4 ulps at b0 10 and 3 at 121 and 122). */
#if LIBRARY_FAST_MATH || !defined(FLT_EVAL_METHOD) || (FLT_EVAL_METHOD != 0) || defined(MBELIB_TEST_LIBRARY_NATIVE_FMA)
#define LAW_INEXACT 1
#else
#define LAW_INEXACT 0
#endif

/* Whether the build evaluates float in x87's 80 bits (FLT_EVAL_METHOD 2, no
 * fused multiply-add): the library's pitch law (mbe_ambe2400_f0()) rounds its
 * exponent and its result to float, so its nominal f0 is, by bits, this
 * test's exp2f() of the exponent formed in the same 80 bits and rounded to a
 * float, with fast-math too, where GCC inlines exp2f() as x87 code (the
 * 32-bit Debug and Release builds and an x87 fast-math build, -m32
 * -mfpmath=387 with fast-math, agree on every code). */
#if defined(FLT_EVAL_METHOD) && (FLT_EVAL_METHOD == 2) && !defined(MBELIB_TEST_LIBRARY_NATIVE_FMA)
#define LAW_X87 1
#else
#define LAW_X87 0
#endif

/*
 * The fundamentals the rate-33 and D-STAR voice codes play (docs/dvsi-parity.md,
 * "Rate 33: pitch", "D-STAR pitch"): whole numbers N of 2^-19 cycle per sample,
 * this test's own copies of the two tables (D-STAR's 0 for a code with no
 * measurement, which plays the law's pitch). The decoder stores 2 pi N / 2^19,
 * formed in double and rounded to float once, compared by bit pattern.
 */
static const unsigned short k_r33_played[120] = {
    26199, 25803, 25413, 25029, 24647, 24274, 23907, 23542, 23186, 22836, 22491, 22147, 21812, 21483, 21154,
    20835, 20520, 20209, 19901, 19600, 19304, 19009, 18721, 18438, 18160, 17882, 17612, 17346, 17081, 16822,
    16568, 16316, 16067, 15824, 15585, 15347, 15115, 14887, 14662, 14438, 14220, 14005, 13791, 13583, 13377,
    13175, 12974, 12778, 12585, 12392, 12205, 12021, 11839, 11658, 11482, 11308, 11136, 10967, 10801, 10638,
    10476, 10317, 10161, 10008, 9855,  9706,  9559,  9413,  9271,  9131,  8993,  8855,  8721,  8590,  8458,
    8331,  8205,  8080,  7956,  7836,  7718,  7600,  7485,  7372,  7261,  7150,  7042,  6935,  6829,  6726,
    6625,  6524,  6425,  6328,  6232,  6137,  6044,  5953,  5863,  5773,  5686,  5600,  5514,  5431,  5349,
    5268,  5188,  5109,  5032,  4955,  4880,  4806,  4734,  4661,  4591,  4522,  4452,  4385,  4319,  4254};
static const unsigned short k_dstar_played[124] = {
    0,     0,     0,     0,     0,     0,     0,     0,     0,     0,     0,     0,     22856, 22519, 0,     0,
    0,     0,     0,     20566, 0,     0,     0,     19362, 0,     0,     18502, 18231, 17954, 17688, 17421, 17159,
    16902, 16648, 16404, 16155, 15910, 15675, 15437, 15210, 14979, 14758, 14535, 14315, 14104, 0,     13687, 13478,
    13280, 13079, 12880, 12690, 12499, 12313, 12128, 11949, 11769, 11590, 11418, 11246, 11079, 10912, 10747, 10588,
    10428, 10275, 10118, 9970,  9818,  9671,  9527,  9383,  9244,  9105,  8970,  8834,  8701,  8572,  8443,  8318,
    8193,  8071,  7949,  7829,  7713,  7597,  7484,  7371,  7262,  7152,  7044,  6940,  6835,  6734,  6632,  6532,
    6436,  6338,  6245,  6150,  6060,  5968,  5877,  5791,  5703,  5619,  5534,  5452,  5369,  5288,  5210,  5131,
    5056,  4979,  4905,  4831,  4758,  4688,  4617,  4549,  4480,  0,     0,     4281};
/* D-STAR's harmonic count of every voice code, as at the change's base (the
 * law's, unchanged). */
static const unsigned char k_dstar_L[124] = {
    9,  9,  9,  9,  9,  9,  9,  9,  9,  10, 10, 10, 10, 10, 10, 11, 11, 11, 11, 11, 11, 12, 12, 12, 12,
    12, 13, 13, 13, 13, 13, 14, 14, 14, 14, 15, 15, 15, 15, 15, 16, 16, 16, 16, 17, 17, 17, 17, 18, 18,
    18, 19, 19, 19, 20, 20, 20, 20, 21, 21, 21, 22, 22, 22, 23, 23, 23, 24, 24, 25, 25, 25, 26, 26, 27,
    27, 27, 28, 28, 29, 29, 30, 30, 30, 31, 31, 32, 32, 33, 33, 34, 34, 35, 36, 36, 37, 37, 38, 38, 39,
    40, 40, 41, 41, 42, 43, 43, 44, 45, 45, 46, 47, 47, 48, 49, 50, 50, 51, 52, 53, 54, 54, 55, 56};

/* 2 pi N / 2^19 in double, rounded to float once (volatile: also under x87). */
static float
played_w0(unsigned steps) {
    volatile float w0 = (float)((2.0 * M_PI * (double)steps) / 524288.0);
    return w0;
}

/* The series law that reproduces rate 33's table but at codes 78 and 116:
 * N = floor(2^19 2^-(I+1) T5(u ln 2) + 0.5 + 0.12), u = 1 - r / 4096, with
 * I 4096 + r = round(17705.62 + 90.2838 b0) and T5 the series of e^x cut after
 * x^5, in double. A description found by scanning, not DVSI's arithmetic. */
static int
r33_series_steps(int b0) {
    const double q = floor(17705.62 + (90.2838 * (double)b0) + 0.5);
    const double octave = floor(q / 4096.0);
    const double x = (1.0 - ((q - (4096.0 * octave)) / 4096.0)) * log(2.0);
    double sum = 1.0, term = 1.0;
    for (int k = 1; k <= 5; ++k) {
        term *= x / (double)k;
        sum += term;
    }
    return (int)floor((524288.0 * ldexp(sum, -(int)octave - 1)) + 0.5 + 0.12);
}

static uint64_t
voicing_hash(uint64_t h, const mbe_parms* mp) {
    for (int l = 0; l <= mp->L; ++l) {
        h = (h ^ (uint64_t)(unsigned)mp->Vl[l]) * 1099511628211ull;
    }
    return (h ^ (uint64_t)(unsigned)mp->L) * 1099511628211ull;
}

/* The band grid of rows 18-31: 56 bands, w0 2.81f / 56.0f, the binary32 bit
 * pattern 0x3D4D880B in every build (IEEE single-precision arithmetic's
 * quotient; x87's extended arithmetic would round it to 0x3D4D880C). */
#define R33_GRID_BANDS       56
#define R33_GRID_W0_BITS     UINT32_C(0x3D4D880B)
#define R33_GRID_W0_X87_BITS UINT32_C(0x3D4D880C)

static float
r33_w0_of_bits(uint32_t bits) {
    float w0;
    memcpy(&w0, &bits, sizeof(w0));
    return w0;
}

static float
r33_grid_w0(void) {
    return r33_w0_of_bits(R33_GRID_W0_BITS);
}

/*
 * Rate 33: every voice code at every V/UV row 0..17 stores its table pitch,
 * every code's harmonic count is Annex A's (test_ambe2450_pitch_law()), and
 * the decoded voicing of every harmonic of every code and row 0..17 is the one
 * the code's nominal pitch gives, pinned by a hash of all of them as at the
 * change's base (the hash of rows 0..17 alone, the same at 3976e58); rows
 * 18..31 decode on the band grid, 56 bands at w0 2.81f / 56.0f (0x3D4D880B),
 * every band unvoiced (test_ambe2450_grid_56_bands()). The series law gives
 * every table entry but 78 and 116.
 */
static void
test_ambe2450_played_pitches(void) {
    uint64_t h = 1469598103934665603ull;
    int agree = 0;
    for (int b0 = 0; b0 < 120; ++b0) {
        /* The nominal f0 the library's own code forms and hands the decoder
         * (mbe_ambe2450_code_pitch()), against the law formed here: by bits
         * where this test forms it as the library does (the 64-bit Debug
         * builds; the x87 builds, LAW_X87, from the exponent rounded to a
         * float), within 8 ulps elsewhere (LAW_INEXACT); and the played pitch
         * the table's. In an x87 fast-math build the law handed on unrounded
         * left 88 of the 120 codes' nominal f0 apart from the law's float. */
        float nominal, stored;
        mbe_ambe2450_code_pitch(b0, &nominal, &stored);
        volatile float r33_law = exp2f(-4.322605f - (0.0220427f * (float)b0));
        volatile float r33_exponent = -4.322605f - (0.0220427f * (float)b0);
        volatile float r33_law_x87 = exp2f(r33_exponent);
        assert(pitch_matches(stored, played_w0(k_r33_played[b0])));
        assert(!LAW_X87 || same_float_bits(nominal, r33_law_x87));
        assert(same_float_bits(nominal, r33_law) || (LAW_INEXACT && within_ulps(nominal, (double)r33_law, 8.0)));
        (void)r33_law_x87;
        const int law = r33_series_steps(b0);
        agree += law == (int)k_r33_played[b0];
        assert(law == (int)k_r33_played[b0] || (b0 == 78 && law == 7957) || (b0 == 116 && law == 4453));
        for (int row = 0; row < 32; ++row) {
            char ambe_d[49];
            mbe_parms cur, prev, dummy;
            mbe_initMbeParms(&cur, &prev, &dummy);
            set_bits_zero(ambe_d, 49);
            set_ambe2450_b0(ambe_d, b0);
            ambe_d[4] = (char)((row >> 4) & 1);
            ambe_d[5] = (char)((row >> 3) & 1);
            ambe_d[6] = (char)((row >> 2) & 1);
            ambe_d[7] = (char)((row >> 1) & 1);
            ambe_d[35] = (char)(row & 1);
            expect_status(mbe_decodeAmbe2450Parms(ambe_d, &cur, &prev), 0);
            if (row < 18) {
                assert(pitch_matches(cur.w0, played_w0(k_r33_played[b0])));
                h = voicing_hash(h, &cur);
            } else {
                /* The band grid of 56 bands, every band unvoiced. */
                assert(cur.L == 56 && pitch_matches(cur.w0, r33_grid_w0()));
                for (int l = 0; l <= cur.L; ++l) {
                    assert(cur.Vl[l] == 0);
                }
            }
        }
    }
    assert(agree == 118);
    (void)agree;
    assert(h == UINT64_C(0xE50151BAF16B59F7));
}

/*
 * D-STAR: every voice code stores its table pitch, or, for a code with no
 * entry, the law's f0 2 pi as before (by bit pattern against the law's float
 * formed here); every code's harmonic count is the base's; the decoded
 * voicing of every harmonic at every b1 is the nominal pitch's, pinned by a
 * hash as at the base; and the pulsed state's code lookup finds every reserved
 * code (b0 64..119) at its stored pitch and no code at any other code's pitch
 * or at either neighbouring float of a reserved one.
 */
static void
test_dstar_played_pitches(void) {
    uint64_t h = 1469598103934665603ull;
    for (int b0 = 0; b0 < 124; ++b0) {
        float pitch = 0.0f;
        for (int b1 = 0; b1 < 16; ++b1) {
            char ambe_d[49] = {0};
            mbe_parms cur, prev, dummy;
            mbe_initMbeParms(&cur, &prev, &dummy);
            for (int i = 0; i < 6; ++i) {
                ambe_d[i] = (char)((b0 >> (6 - i)) & 1);
            }
            ambe_d[48] = (char)(b0 & 1);
            ambe_d[38] = (char)((b1 >> 3) & 1);
            ambe_d[39] = (char)((b1 >> 2) & 1);
            ambe_d[40] = (char)((b1 >> 1) & 1);
            ambe_d[41] = (char)(b1 & 1);
            expect_status(mbe_decodeAmbe2400Parms(ambe_d, &cur, &prev), 0);
            assert(cur.L == k_dstar_L[b0]);
            pitch = cur.w0;
            h = voicing_hash(h, &cur);
        }
        volatile float law = exp2f(-4.24738f - (0.0217705f * ((float)b0 + 0.5f)));
        volatile float law_exponent = -4.24738f - (0.0217705f * ((float)b0 + 0.5f));
        volatile float law_x87 = exp2f(law_exponent);
        volatile float law_w0 = law * (float)2 * M_PI;
        /* A table pitch by bits in every build. A class D pitch (no table
         * entry) by bits, in every build, as the library's own nominal f0
         * (mbe_ambe2400_code_pitch()) times 2 pi, formed as the decoder forms
         * it; and that nominal f0 the law's by bits where this test can form
         * the law as the library does (the 64-bit Debug builds: dev-debug,
         * asan-ubsan-debug, notones-debug, simd-debug, v3-debug), within 8
         * ulps where it cannot (LAW_INEXACT: the fast-math builds evaluate
         * the law's exp2f otherwise, GCC's dev-release by 3 ulps at b0 10 and
         * 5 at b0 121 and 122; the 32-bit builds' excess precision; a natively
         * tuned Release library on a host that fuses multiply-adds, which
         * contracts the law's argument where this test does not, 4 ulps at b0
         * 10 and 3 at 121 and 122, with glibc and musl alike). What the
         * tolerance cannot catch there is a change of the law's own value by
         * under 8 ulps; a class D pitch that departs from the nominal f0 fails
         * in every build. In the x87 builds (LAW_X87) every code's nominal f0
         * is the law's by bits, formed from a float exponent, which an x87
         * fast-math library left unrounded at 87 codes before it rounded the
         * exponent; that build also formed the class D pitch from the law's
         * unrounded 80-bit result, 1 ulp off the stored f0's 2 pi at b0 6, 9,
         * 11, 16, 17, 21, 22, 25, 45, 121 and 122, which the exact comparison
         * below catches. */
        float nominal, stored;
        mbe_ambe2400_code_pitch(b0, &nominal, &stored);
        assert(same_float_bits(stored, pitch));
        assert(!LAW_X87 || same_float_bits(nominal, law_x87));
        if (k_dstar_played[b0] != 0) {
            assert(pitch_matches(pitch, played_w0(k_dstar_played[b0])));
        } else {
            volatile float from_nominal = (float)((double)(nominal * 2.0f) * M_PI);
            assert(same_float_bits(pitch, from_nominal));
            assert(same_float_bits(nominal, law) || (LAW_INEXACT && within_ulps(nominal, (double)law, 8.0)));
            (void)from_nominal;
        }
        (void)law_w0;
        (void)law_x87;
        const int reserved = (b0 >= 64 && b0 < 120) ? b0 - 64 : -1;
        const int code = mbe_ambe2400_pulsed_code(pitch);
        const int code_below = mbe_ambe2400_pulsed_code(nextafterf(pitch, 0.0f));
        const int code_above = mbe_ambe2400_pulsed_code(nextafterf(pitch, 1.0f));
        assert(code == reserved && code_below == -1 && code_above == -1);
        (void)code;
        (void)code_below;
        (void)code_above;
    }
    assert(h == UINT64_C(0xA8A85AC377D64763));
}

/* Whether this test can expect the encoders' bits as an x86-64 IEEE build
 * gives them: no fast-math, no excess precision, no fused multiply-adds an
 * optimizer may form (Debug builds compile with -ffp-contract=off), and a C
 * library whose math functions gave these bits: the input and the encoders
 * run through pow(), sin(), cos(), log2f() and exp2f(), and the hashes were
 * measured with glibc (2.39, 2.44) and musl (Alpine 3.24) on Linux; MSVC's and
 * Apple's libm were not. */
#if !LIBRARY_FAST_MATH && defined(FLT_EVAL_METHOD) && (FLT_EVAL_METHOD == 0)                                           \
    && (!defined(__FP_FAST_FMA) || !defined(__OPTIMIZE__)) && (defined(__x86_64__) || defined(_M_X64))                 \
    && defined(__linux__)
#define ENCODER_BITS_EXACT 1
#else
#define ENCODER_BITS_EXACT 0
#endif

/* One frame of the pinned encoder input. Frames 0..2999: a harmonic glide
 * (70 to 300 Hz and back, 8 to 24 harmonics falling 3 dB each) with noise,
 * every fourth group of 25 frames noise alone. Frames 3000..10999: mixed
 * frames, strong harmonics of a slow 90 to 250 Hz glide up to a cut that moves
 * between 600 and 3000 Hz, over a high-passed noise whose level and colour
 * change every frame, so that many bands lie unvoiced next to voiced ones
 * (rate 33's encoder with its unvoiced offset read 4e-5 above the nominal
 * pitch first changes its bits in these frames, between frame 9,000 and
 * 10,000). */
struct pinned_input {
    uint32_t seed;
    double phase, lp;
};

static void
pinned_frame(struct pinned_input* in, int f, float x[160]) {
    if (f < 3000) {
        const double hz = 70.0 + (230.0 * fabs((double)(f % 140) - 70.0) / 70.0);
        const int harmonics = 8 + (f % 17);
        for (int n = 0; n < 160; ++n) {
            in->phase += 2.0 * M_PI * hz / 8000.0;
            double v = 0.0;
            for (int k = 1; k <= harmonics && ((f / 25) % 4) != 3; ++k) {
                v += 2000.0 * pow(10.0, -0.15 * (double)(k - 1)) * cos((double)k * in->phase);
            }
            in->seed = (in->seed * 1103515245u) + 12345u;
            v += ((f % 7) == 3 ? 900.0 : 300.0) * ((double)((in->seed >> 16) & 0x7FFFu) / 16384.0 - 1.0);
            x[n] = (float)v;
        }
        return;
    }
    const int g = f - 3000;
    const double hz = 90.0 + 160.0 * (0.5 + 0.5 * sin(0.013 * g));
    in->seed = (in->seed * 1103515245u) + 12345u;
    const double level = 200.0 + 3000.0 * (double)((in->seed >> 16) & 0xFFu) / 255.0;
    const double tilt = 0.2 + 0.75 * (double)((in->seed >> 8) & 0xFFu) / 255.0;
    const double cut = 600.0 + 2400.0 * (0.5 + 0.5 * sin(0.0071 * g + 1.0));
    const int top = (int)(cut / hz);
    for (int n = 0; n < 160; ++n) {
        in->phase += 2.0 * M_PI * hz / 8000.0;
        double v = 0.0;
        for (int k = 1; k <= top; ++k) {
            v += 2500.0 * pow(10.0, -0.06 * (double)(k - 1)) * cos((double)k * in->phase);
        }
        in->seed = (in->seed * 1103515245u) + 12345u;
        const double w = ((double)((in->seed >> 16) & 0x7FFFu) / 16384.0 - 1.0);
        const double hp = w - in->lp;
        in->lp = tilt * in->lp + (1.0 - tilt) * w;
        x[n] = (float)(v + level * hp);
    }
}

/* The bits the encoder emits for the pinned input (pinned_frame(), 11,000
 * frames) from the encoder's reset state, FNV-1a over each frame's 49 bits and
 * status, each call asserted to succeed and to write 0s and 1s before its bits
 * are read. Pinned at the change set that tabulates the AMBE decoders' played
 * fundamentals, whose tables are the decoders' alone: the encoder's analysis,
 * pitch decision and bits read the code's nominal pitch (the law), so the hash
 * must not move: the branch below this change set (ea9cc05, with the AMBE
 * block lengths at 20 harmonics, which change the encoders' bits from
 * e345239's 0x47B8E63951440F30 and 0xD399149D6354E93B, and D-STAR's gain
 * levels at odd indices, which change D-STAR's from 7c6a506's
 * 0x5B8ACE73AFA58A9D) gives the same two hashes. The encoders' voicing over
 * noise (#277) decides differently in frames of this input and moves both,
 * from 0xC11CD1AF0DDCCD79 and 0xE49947694B92E9A0; the offset above still shows,
 * from frame 9,960 on. */
static uint64_t
pinned_bits_hash(int (*encode)(void*, const float*, char*, mbe_parms*, mbe_parms*), void* enc) {
    mbe_parms cur, prev, enhanced;
    mbe_initMbeParms(&cur, &prev, &enhanced);
    uint64_t h = 1469598103934665603ull;
    struct pinned_input in = {0x2468ACE1u, 0.0, 0.0};
    for (int f = 0; f < 11000; ++f) {
        float x[160];
        char bits[49];
        pinned_frame(&in, f, x);
        memset(bits, 0x5A, sizeof(bits));
        const int rc = encode(enc, x, bits, &cur, &prev);
        /* Every frame of the input is valid, so every call succeeds, in every
         * configuration (an error may leave the bits unwritten: they are read
         * only after the status says they were written), and each bit is 0 or 1. */
        assert(rc == 0);
        for (int i = 0; i < 49; ++i) {
            assert(bits[i] == 0 || bits[i] == 1);
            h = (h ^ (uint64_t)(unsigned char)bits[i]) * 1099511628211ull;
        }
        h = (h ^ (uint64_t)(unsigned)rc) * 1099511628211ull;
        prev = cur;
    }
    return h;
}

static int
encode_ambe2400(void* enc, const float* x, char* bits, mbe_parms* cur, mbe_parms* prev) {
    return mbe_encodeAmbe2400Parms((mbe_ambe2400_encoder*)enc, x, bits, cur, prev);
}

static int
encode_ambe2450(void* enc, const float* x, char* bits, mbe_parms* cur, mbe_parms* prev) {
    return mbe_encodeAmbe2450Parms((mbe_ambe2450_encoder*)enc, x, bits, cur, prev);
}

/* The D-STAR and rate-33 encoders' bits on the input above, pinned where the
 * build gives an x86-64 IEEE build's arithmetic (ENCODER_BITS_EXACT): the
 * played fundamentals' tables must not reach the encoders' bits. */
static void
test_encoder_bits_pinned(void) {
    mbe_ambe2400_encoder* dstar = mbe_ambe2400EncoderAlloc();
    mbe_ambe2450_encoder* r33 = mbe_ambe2450EncoderAlloc();
    assert(dstar != NULL && r33 != NULL);
    const uint64_t a = pinned_bits_hash(encode_ambe2400, dstar);
    const uint64_t b = pinned_bits_hash(encode_ambe2450, r33);
    assert(!ENCODER_BITS_EXACT || (a == UINT64_C(0x5E712D418F8DB3EE) && b == UINT64_C(0xA9845A6398EC784E)));
    (void)a;
    (void)b;
    mbe_ambe2400EncoderFree(dstar);
    mbe_ambe2450EncoderFree(r33);
}

/* P25 plays every pitch code at DVSI's pitch, eq 46 on the 2^-19 grid, while
 * L and K (and so the bit layout) stay the nominal pitch's; ProVoice, through
 * the same data path, keeps the nominal pitch. Bit for bit in every build: the
 * grid value lies far from a float's rounding edge (imbe_grid_w0()), and the
 * nominal pitch is the float quotient the decoder has always formed. The grid
 * of 2^-18 or 2^-20, rounding in place of the floor, or any factor on top of
 * the grid (the half-octave law it replaces moved the pitch by up to 7.06e-4)
 * changes the stored pitch at some code. */
static void
test_imbe_pitch_law(void) {
    double deficit = 0.0;
    for (int b0 = 0; b0 <= 207; ++b0) {
        char imbe_d[88];
        mbe_parms cur, prev, enh;
        mbe_initMbeParms(&cur, &prev, &enh);
        set_bits_zero(imbe_d, 88);
        set_imbe7200_b0(imbe_d, b0);
        const int rc = mbe_decodeImbe4400Parms(imbe_d, &cur, &prev);
        assert(rc == 0);
        (void)rc;
        const float nominal = imbe_nominal_w0(b0);
        const int L = (int)(0.9254 * (int)((M_PI / nominal) + 0.25));
        const int K = (L < 37) ? ((L + 2) / 3) : 12;
        const float want = imbe_grid_w0(b0);
        assert(pitch_matches(cur.w0, want));
        assert(L == (int)k_imbe_L[b0]);
        assert(cur.L == L && cur.K == K);
        /* On the grid at or below eq 46's, less than one step (2^-19 cycle) below it. */
        const double f0 = (double)cur.w0 / (2.0 * M_PI);
        const double nominal_f0 = 4.0 / (double)((2 * b0) + 79);
        assert(f0 <= nominal_f0 * (1.0 + 1.0e-7) && f0 > nominal_f0 - (1.0 / 524288.0));
        deficit = running_max(deficit, 1.0 - (f0 / nominal_f0));

        /* The data path: P25 stores the same pitch, ProVoice the nominal one. */
        for (int provoice = 0; provoice < 2; ++provoice) {
            float out[160];
            mbe_process_result result;
            mbe_parms pcur, pprev, penh;
            mbe_initMbeParms(&pcur, &pprev, &penh);
            mbe_initProcessResult(&result);
            result.flags = provoice ? MBE_PROCESS_FLAG_PROVOICE : 0u;
            const int processed = mbe_processImbe4400Dataf(out, &result, imbe_d, &pcur, &pprev, &penh);
            assert(processed >= 0 && (result.flags & MBE_PROCESS_FLAG_REPEAT) == 0u);
            (void)processed;
            assert(pitch_matches(pprev.w0, provoice ? nominal : want));
            assert(pprev.L == L && pprev.K == K);
        }
    }
    /* The grid's largest relative deficit over the codes: 2.26e-4 (b0 201). */
    assert(deficit > 2.2e-4 && deficit < 2.3e-4);
}

/* D-STAR's gain is absolute, as DVSI's AMBE-3000 decodes it: gamma =
 * 2 Dg[b2] - 0.09 whatever the previous frame's gamma (in DVSI's re-
 * quantizations of decoded D-STAR frames into rate 33 the implied gain sits a
 * median 0.037 log2 from this law, 0.35 from rate 33's 0.5 gamma(-1)
 * recursion). Every code, after histories from both ends of the gain range. */
static void
test_ambe2400_absolute_gain(void) {
    static const int b0_bits[7] = {0, 1, 2, 3, 4, 5, 48};
    static const int b2_bits[6] = {6, 7, 8, 9, 42, 43};
    for (int b2 = 0; b2 < 64; ++b2) {
        for (int history = 0; history < 2; ++history) {
            char ambe_d[49] = {0};
            for (int k = 0; k < 7; ++k) {
                ambe_d[b0_bits[k]] = (char)((30 >> (6 - k)) & 1); /* a voice pitch */
            }
            for (int k = 0; k < 6; ++k) {
                ambe_d[b2_bits[k]] = (char)((b2 >> (5 - k)) & 1);
            }
            mbe_parms cur, prev, dummy;
            mbe_initMbeParms(&cur, &prev, &dummy);
            prev.gamma = history ? 10.6f : -2.0f;
            expect_status(mbe_decodeAmbe2400Parms(ambe_d, &cur, &prev), 0);
            assert(approx_equal(cur.gamma, (2.0f * AmbePlusDg[b2]) - 0.09f, 1e-5f));
        }
    }
}

/* Rate 33's AMBE+2 gain stays differential (TIA-102.BABA-1 eq 26). */
static void
test_ambe2450_differential_gain(void) {
    static const float prior[2] = {-2.0f, 7.5f};
    for (int b2 = 0; b2 < 32; ++b2) {
        for (int h = 0; h < 2; ++h) {
            char ambe_d[49] = {0};
            int b[9] = {40, 0, b2, 0, 0, 0, 0, 0, 0};
            mbe_ambe2450_pack(b, ambe_d);
            mbe_parms cur, prev, dummy;
            mbe_initMbeParms(&cur, &prev, &dummy);
            prev.gamma = prior[h];
            expect_status(mbe_decodeAmbe2450Parms(ambe_d, &cur, &prev), 0);
            assert(approx_equal(cur.gamma, AmbeDg[b2] + (0.5f * prior[h]), 1e-5f));
        }
    }
}

/* One D-STAR frame through the staged Data API with a caller-supplied
 * error count (and soft flag); returns the result flags. */
static unsigned
dstar_frame_with_errors(const char ambe_d[49], int errors, int soft, mbe_parms* cur, mbe_parms* prev, mbe_parms* enh,
                        float out[160]) {
    mbe_process_result result;
    init_result_total(&result, errors);
    if (soft) {
        result.flags |= MBE_PROCESS_FLAG_SOFT_INPUT;
    }
    expect_ok(mbe_processAmbe2400Dataf(out, &result, ambe_d, cur, prev, enh));
    return result.flags;
}

/* D-STAR mutes hard-decision streams while their error level (0.99 of the
 * last level plus the frame's corrected bits) is above 510, a limit above
 * the 342 DVSI's AMBE-3000 mutes at (#155, #253). Six corrected bits a frame
 * cross it on the 189th frame, and clean frames bring it back. Soft
 * decisions never mute on the level. A muted frame is synthesized as usual and only
 * its output replaced, so the hard stream's state (model, phases, overlap
 * and noise) stays byte for byte the soft stream's, apart from the record
 * that the frame was muted. */
static void
test_ambe2400_error_rate_mute(void) {
    enum { FRAMES = 360, ERRORED = 300, ONSET = 188, MUTED_FRAMES = 123 };

    static mbe_parms hard_state[FRAMES][3];
    static float hard_out[FRAMES][160];
    char ambe_d[49] = {0};
    static const int b0_bits[7] = {0, 1, 2, 3, 4, 5, 48};
    for (int k = 0; k < 7; ++k) {
        ambe_d[b0_bits[k]] = (char)((30 >> (6 - k)) & 1);
    }
    ambe_d[6] = 1; /* a nonzero gain */
    const float comfort = (0.003f * 32767.0f) / 7.0f;
    int muted = 0;
    for (int soft = 0; soft < 2; ++soft) {
        mbe_parms state[3];
        float out[160];
        memset(state, 0, sizeof(state));
        mbe_initMbeParms(&state[0], &state[1], &state[2]);
        mbe_setThreadRngSeed(0x2400u);
        float level = 0.0f;
        for (int f = 0; f < FRAMES; ++f) {
            const int errors = (f < ERRORED) ? 6 : 0;
            level = reference_error_level(level, errors);
            unsigned flags = dstar_frame_with_errors(ambe_d, errors, soft, &state[0], &state[1], &state[2], out);
            assert((flags & MBE_PROCESS_FLAG_REPEAT) == 0u);
            assert(((flags & MBE_PROCESS_FLAG_MUTE) != 0u) == (!soft && level > 510.0f));
            assert(f >= ERRORED || ((f >= ONSET) == (level > 510.0f)));
            if (!soft) {
                memcpy(hard_state[f], state, sizeof(state));
                memcpy(hard_out[f], out, sizeof(out));
                continue;
            }
            for (int k = 0; k < 3; ++k) {
                /* Vl[0] (Vl is indexed from 1) records whether the frame was muted. */
                mbe_parms hard = hard_state[f][k];
                assert((hard.Vl[0] != 0) == (level > 510.0f) && state[k].Vl[0] == 0);
                hard.Vl[0] = 0;
                assert(parms_identical(&hard, &state[k]));
            }
            if (level > 510.0f) {
                /* Comfort noise where the soft stream plays the frame's speech. */
                float hard_peak = 0.0f, soft_peak = 0.0f;
                for (int n = 0; n < 160; ++n) {
                    hard_peak = running_maxf(hard_peak, fabsf(hard_out[f][n]));
                    soft_peak = running_maxf(soft_peak, fabsf(out[n]));
                }
                assert(hard_peak <= comfort && soft_peak > 10.0f * comfort);
                muted++;
            }
        }
        assert(level < 510.0f);
    }
    assert(muted == MUTED_FRAMES); /* frames 188-299, and the clean ones until 310 while the level decays */
}

/* Constant corrected-bit counts from the first frame, handed to the
 * parameter-bit function: 5 bits a frame never mute in 1,000 frames, 6 mute on
 * the 189th frame, 7 on the 130th and 8 on the 101st, the frames on which the
 * float recurrence first passes 510 (each case's margin over the limit is at
 * least 0.1). A hard frame decode reports at most 3 + 3 corrected bits for a
 * frame it plays, so 7 and 8 reach the decoder only as counts a caller passes. Each product and each sum
 * of the recurrence is rounded by itself, so every build stores the same
 * level, the reference's (error_state_reference.h). The DVstick 30 of #155
 * mutes 4, 5 and 6 bits a frame at frames 201, 122 and 91 of streams with
 * errors from frame 8: a limit of about 342. */
static void
test_ambe2400_error_rate_onsets(void) {
    static const int errors[4] = {5, 6, 7, 8};
    static const int onset[4] = {0, 189, 130, 101};
    char ambe_d[49] = {0};
    static const int b0_bits[7] = {0, 1, 2, 3, 4, 5, 48};
    for (int k = 0; k < 7; ++k) {
        ambe_d[b0_bits[k]] = (char)((30 >> (6 - k)) & 1);
    }
    ambe_d[6] = 1;
    for (int i = 0; i < 4; ++i) {
        mbe_parms cur, prev, enh;
        float out[160];
        mbe_initMbeParms(&cur, &prev, &enh);
        int first = 0;
        float level = 0.0f;
        for (int f = 1; f <= 1000; ++f) {
            level = reference_error_level(level, errors[i]);
            unsigned flags = dstar_frame_with_errors(ambe_d, errors[i], 0, &cur, &prev, &enh, out);
            assert(((flags & MBE_PROCESS_FLAG_MUTE) != 0u) == (level > 510.0f));
            if ((flags & MBE_PROCESS_FLAG_MUTE) != 0u && first == 0) {
                first = f;
            }
        }
        assert(first == onset[i]);
    }
}

/* A caller's state with no valid error level in PSIl[0] (NaN, infinity, a
 * negative or an impossibly large value) starts from 0: six corrected bits a
 * frame mute from the 189th frame on, and clean frames never mute. */
static void
test_ambe2400_error_level_from_bad_state(void) {
    static const uint32_t seeds[] = {0x7FC00000u, 0x7F800000u, 0xFF800000u, 0xBF800000u, 0x4E800000u, 0x80000000u};
    char ambe_d[49] = {0};
    static const int b0_bits[7] = {0, 1, 2, 3, 4, 5, 48};
    for (int k = 0; k < 7; ++k) {
        ambe_d[b0_bits[k]] = (char)((30 >> (6 - k)) & 1);
    }
    ambe_d[6] = 1;
    for (size_t i = 0; i < sizeof(seeds) / sizeof(seeds[0]); ++i) {
        for (int errors = 0; errors <= 6; errors += 6) {
            mbe_parms cur, prev, enh;
            float out[160];
            mbe_initMbeParms(&cur, &prev, &enh);
            (void)dstar_frame_with_errors(ambe_d, 0, 0, &cur, &prev, &enh, out);
            memcpy(&prev.PSIl[0], &seeds[i], sizeof(seeds[i]));
            int first = 0, muted = 0;
            for (int f = 1; f <= 300; ++f) {
                unsigned flags = dstar_frame_with_errors(ambe_d, errors, 0, &cur, &prev, &enh, out);
                if ((flags & MBE_PROCESS_FLAG_MUTE) != 0u) {
                    first = (first == 0) ? f : first;
                    ++muted;
                }
            }
            assert(first == (errors ? 189 : 0) && muted == (errors ? 112 : 0));
        }
    }
}

/* The limit itself, on the level the decoder stores: a hard-decision frame
 * mutes when its level is above 510.0f (bits 0x43FF0000) and not when it is
 * 510.0f or the float just under it. The seeds walk the floats around the
 * level that decays to 510 with the frame's count; they lie under 512, as 510
 * does, so one step of the seed moves the level by one float at most, and the
 * stored levels cover the float under 510, 510 itself and the float over it.
 * The decay and the sum are each rounded by themselves, so every build stores
 * the same level from a seed (test_error_state_at_the_limits()). Soft
 * decisions with the same seeds and counts never mute. */
static void
test_ambe2400_error_level_at_the_limit(void) {
    static const uint32_t limit = 0x43FF0000u; /* 510.0f */
    static const int counts[3] = {6, 7, 8};
    char ambe_d[49] = {0};
    static const int b0_bits[7] = {0, 1, 2, 3, 4, 5, 48};
    for (int k = 0; k < 7; ++k) {
        ambe_d[b0_bits[k]] = (char)((30 >> (6 - k)) & 1);
    }
    ambe_d[6] = 1;
    mbe_parms base[3];
    float out[160];
    mbe_initMbeParms(&base[0], &base[1], &base[2]);
    (void)dstar_frame_with_errors(ambe_d, 0, 0, &base[0], &base[1], &base[2], out);
    for (int i = 0; i < 3; ++i) {
        const float centre = (510.0f - (float)counts[i]) / 0.99f;
        uint32_t centre_bits;
        memcpy(&centre_bits, &centre, sizeof(centre_bits));
        int seen[3] = {0, 0, 0};
        for (uint32_t seed = centre_bits - 64u; seed <= centre_bits + 64u; ++seed) {
            for (int soft = 0; soft < 2; ++soft) {
                mbe_parms s[3];
                memcpy(s, base, sizeof(s));
                memcpy(&s[1].PSIl[0], &seed, sizeof(seed));
                const unsigned flags = dstar_frame_with_errors(ambe_d, counts[i], soft, &s[0], &s[1], &s[2], out);
                uint32_t level, committed;
                memcpy(&level, &s[0].PSIl[0], sizeof(level));
                memcpy(&committed, &s[1].PSIl[0], sizeof(committed));
                assert(committed == level && level > 0x43F00000u && level < 0x44000000u);
                assert((flags & MBE_PROCESS_FLAG_REPEAT) == 0u);
                assert(((flags & MBE_PROCESS_FLAG_MUTE) != 0u) == (!soft && level > limit));
                if (level + 1u >= limit && level <= limit + 1u) {
                    seen[level + 1u - limit] = 1;
                }
            }
        }
        assert(seen[0] && seen[1] && seen[2]);
    }
}

/* Lost frames reach the repeat limit and mute, while PSIl[0] and the
 * smoothing errorRate both continue their recurrences through model resets. */
static void
test_ambe2400_repeat_limit_keeps_error_rate(void) {
    char ambe_d[49] = {0};
    /* b0=125 is a lost frame, independently of the supplied error count. */
    static const int b0_bits[7] = {0, 1, 2, 3, 4, 5, 48};
    for (int k = 0; k < 7; ++k) {
        ambe_d[b0_bits[k]] = (char)((125 >> (6 - k)) & 1);
    }
    mbe_parms cur, prev, enh;
    float out[160];
    mbe_initMbeParms(&cur, &prev, &enh);
    double rate = 0.0;
    double level = 0.0;
    for (int f = 1; f <= 12; ++f) {
        unsigned flags = dstar_frame_with_errors(ambe_d, 5, 0, &cur, &prev, &enh, out);
        const int repeats = f < MBE_MAX_FRAME_REPEATS ? f : MBE_MAX_FRAME_REPEATS;
        assert((flags & MBE_PROCESS_FLAG_REPEAT) != 0u);
        assert(cur.repeatCount == repeats && prev.repeatCount == repeats);
        assert(((flags & MBE_PROCESS_FLAG_MUTE) != 0u) == (f >= MBE_MAX_FRAME_REPEATS));
        rate = (0.95 * rate) + (0.001064 * 5.0);
        level = (0.99 * level) + 5.0;
        assert(fabs((double)prev.errorRate - rate) < 1e-6);
        assert(fabs((double)prev.PSIl[0] - level) < 1e-3);
    }
}

/* The three parameter-bit paths, as the error-state tests drive them. */
enum error_state_codec { ERROR_STATE_DSTAR, ERROR_STATE_R33, ERROR_STATE_IMBE };

/* One frame with `errors` errors through a codec's parameter-bit path: D-STAR a
 * voice frame (b0 30, a nonzero gain) as hard decisions; rate 33 and IMBE the
 * all-zero frame with C0's count, `c0_errors`, marked valid (rate 33 then
 * repeats only on 4 errors in C0, IMBE on 2 or more at its repeat threshold).
 * Returns the result flags. */
static unsigned
error_state_frame(enum error_state_codec codec, int errors, int c0_errors, mbe_parms s[3]) {
    char ambe_d[49] = {0};
    char imbe_d[88] = {0};
    float out[160];
    mbe_process_result result;
    init_result_total(&result, errors);
    if (codec == ERROR_STATE_DSTAR) {
        static const int b0_bits[7] = {0, 1, 2, 3, 4, 5, 48};
        for (int k = 0; k < 7; ++k) {
            ambe_d[b0_bits[k]] = (char)((30 >> (6 - k)) & 1);
        }
        ambe_d[6] = 1;
        expect_ok(mbe_processAmbe2400Dataf(out, &result, ambe_d, &s[0], &s[1], &s[2]));
        return result.flags;
    }
    result.flags |= MBE_PROCESS_FLAG_C0_VALID;
    result.c0_errors = c0_errors;
    result.protected_errors = errors - c0_errors;
    if (codec == ERROR_STATE_R33) {
        expect_ok(mbe_processAmbe2450Dataf(out, &result, ambe_d, &s[0], &s[1], &s[2]));
    } else {
        expect_ok(mbe_processImbe4400Dataf(out, &result, imbe_d, &s[0], &s[1], &s[2]));
    }
    return result.flags;
}

/* Whether the frame's stored error rate (and D-STAR's error level) is the
 * reference's, by bits, in the frame and in the history. */
static int
error_state_stored(const mbe_parms s[3], float rate, float level, int dstar) {
    return float_bits_equal(s[0].errorRate, rate) && float_bits_equal(s[1].errorRate, rate)
           && (!dstar || (float_bits_equal(s[0].PSIl[0], level) && float_bits_equal(s[1].PSIl[0], level)));
}

/* The error state every decoder stores, and the decisions it takes on it, are
 * the same in every build: each product and each sum of the error rate, of
 * D-STAR's error level and of IMBE's repeat threshold is rounded to float by
 * itself (mbe_separate_product(), mbe_round_to_float()), so a build that
 * contracts a multiply-add (the release-like builds tuned for an FMA host,
 * AArch64) or keeps x87's wider product stores what the others do. A stream of
 * pseudo-random error counts, in blocks of 500 frames that alternate between
 * counts under and over each codec's mute limit, crosses the limit both ways;
 * after every frame the stored state equals, by bits, the reference recurrence
 * (error_state_reference.h), and the mutes (and IMBE's repeats) are the ones
 * the reference decides. */
static void
test_error_state_in_every_build(void) {
    enum { FRAMES = 12000, BLOCK = 500 };

    static const float weights[3] = {0.001064f, 0.001064f, 0.000365f};
    /* Error counts 0 .. span - 1, in the blocks under and over the limit. */
    static const unsigned spans[3][2] = {{8u, 14u}, {6u, 13u}, {19u, 31u}};
    for (int codec = 0; codec < 3; ++codec) {
        mbe_parms s[3];
        mbe_initMbeParms(&s[0], &s[1], &s[2]);
        uint32_t lcg = 0x2530u + (uint32_t)codec;
        float rate = 0.0f;
        float level = 0.0f;
        int repeats = 0;
        int muted = 0;
        int repeated = 0;
        for (int f = 0; f < FRAMES; ++f) {
            lcg = (lcg * 1664525u) + 1013904223u;
            const int errors = (int)((lcg >> 8) % spans[codec][(f / BLOCK) % 2]);
            const int c0_errors = (codec == ERROR_STATE_IMBE && errors >= 2 && ((lcg >> 4) & 1u) != 0u) ? 2 : 0;
            rate = reference_error_rate(rate, weights[codec], errors);
            level = reference_error_level(level, errors);
            const unsigned flags = error_state_frame((enum error_state_codec)codec, errors, c0_errors, s);
            assert(error_state_stored(s, rate, level, codec == ERROR_STATE_DSTAR));
            int repeat = 0;
            int mute = 0;
            if (codec == ERROR_STATE_DSTAR) {
                mute = level > MBE_AMBE2400_MUTE_LEVEL;
            } else if (codec == ERROR_STATE_R33) {
                mute = rate > MBE_MUTING_THRESHOLD_AMBE;
            } else {
                repeat = c0_errors >= 2 && (float)errors >= reference_repeat_threshold(rate);
                /* A 5th repeat in a row resets the model, and its count. */
                if (repeat && repeats < MBE_MAX_FRAME_REPEATS) {
                    repeats++;
                } else {
                    repeats = 0;
                }
                mute = rate > MBE_MUTING_THRESHOLD_IMBE || repeats >= MBE_MAX_FRAME_REPEATS;
            }
            assert(((flags & MBE_PROCESS_FLAG_REPEAT) != 0u) == (repeat != 0));
            assert(((flags & MBE_PROCESS_FLAG_MUTE) != 0u) == (mute != 0));
            muted += mute;
            repeated += repeat;
        }
        assert(muted > FRAMES / 10 && muted < FRAMES - (FRAMES / 10));
        assert(codec != ERROR_STATE_IMBE || repeated > 0);
        printf("error state, codec %d: %d frames, %d muted, %d repeated, by the reference in this build\n", codec,
               FRAMES, muted, repeated);
    }
}

/* One seeded frame: the stored error rate (or D-STAR's level) by its bits, and
 * whether the frame muted or repeated. */
struct error_state_case {
    enum error_state_codec codec;
    uint32_t prior;  /* prev.errorRate, or D-STAR's prev.PSIl[0] */
    int errors[2];   /* one frame, or two (the second -1 for one) */
    int c0_errors;   /* rate 33 and IMBE */
    uint32_t stored; /* after the last frame */
    unsigned flag;   /* MBE_PROCESS_FLAG_MUTE or _REPEAT, set or not as `set` says */
    int set;
};

/* Frames at the limits, where a build that fused the product into the sum, or
 * kept x87's wider product, stored another float and took the other decision.
 * The seeds were found by searches over float bit patterns that compare, per
 * decision, the separately rounded value (each product and sum stored through
 * a volatile float) with the fused one, built with -ffp-contract=off:
 *  - The rates: for each count n from 0 up, the 4,096 floats each way of the
 *    prior rate (limit - w n) / 0.95, stopping at the first n where that is
 *    negative (rate 33: n 0 to 90; IMBE: every n 0 to 184); the decision
 *    rate > limit, against fmaf() of either product into the sum (0.95 r
 *    fused, w n rounded, and the other way round). The sum of the exact
 *    products rounded once (x87-like) was printed beside, not counted. Rate
 *    33: 141 seeds where a fusion decides otherwise, 15 where both do; IMBE:
 *    102 and 28.
 *  - IMBE's repeat threshold: for each n from 11 to 184, the 4,096 floats each
 *    way of ((n - 10) / 40 - 0.000365 n) / 0.95; the decision n >= 10 + 40 r,
 *    the rate and then the threshold each formed separately, against the rate
 *    by either fmaf() and the threshold by fmaf(40, r, 10). 52 seeds, 12
 *    where both fusions decide otherwise.
 *  - D-STAR's level, one frame: for each n from 0 to 184 the 4,096 floats
 *    each way of (510 - n) / 0.99, and then every float in [256, 1024) at
 *    every n from 0 to 184, the decision level > 510 against
 *    fmaf(0.99, level, n): none (the product and the sum share a binade below
 *    512, where adding a whole count is exact).
 *  - D-STAR's level, two frames: every float in [256, 1024) as the seed,
 *    counts n1 and n2 from 0 to 30, the second frame's decision with both
 *    frames separate against both fused: 58 seeds; the two used here decide
 *    otherwise against the exact products rounded once as well.
 * The cases:
 *  - D-STAR's level: from 0x4400918a, 4 errors store 0x44004868 (fused
 *    0x44004867) and 2 more 0x43FF0001, muted (fused 0x43FEFFFF, played); from
 *    0x4400d189, 2 errors and then 3 store 510.0f itself, played (fused
 *    0x43FF0002, muted). The single frame from 0x44004868 with 2 errors is
 *    the last frame of the review's reproduction, stored alike in every
 *    build.
 *  - Rate 33: from 0x3db804a9 with 10 errors the rate is 0.096f itself, not
 *    over MBE_MUTING_THRESHOLD_AMBE (fused, either way, the float above).
 *  - IMBE: from 0x3d909137 with 56 errors the rate is the float above
 *    MBE_MUTING_THRESHOLD_IMBE, muted (fused, either way, 0.0875f itself).
 *  - IMBE's repeat threshold: from 0x3dcc901a with 14 errors (2 in C0) the
 *    rate is 0x3dcccccf and the threshold 14.0f, so the frame repeats (fused,
 *    either way, the threshold is the float above 14 and the frame plays; it
 *    mutes on the rate in every build). */
static void
test_error_state_at_the_limits(void) {
    static const struct error_state_case cases[] = {
        {ERROR_STATE_DSTAR, 0x44004868u, {2, -1}, 0, 0x43FF0001u, MBE_PROCESS_FLAG_MUTE, 1},
        {ERROR_STATE_DSTAR, 0x4400918au, {4, 2}, 0, 0x43FF0001u, MBE_PROCESS_FLAG_MUTE, 1},
        {ERROR_STATE_DSTAR, 0x4400d189u, {2, 3}, 0, 0x43FF0000u, MBE_PROCESS_FLAG_MUTE, 0},
        {ERROR_STATE_R33, 0x3db804a9u, {10, -1}, 0, 0x3dc49ba6u, MBE_PROCESS_FLAG_MUTE, 0},
        {ERROR_STATE_IMBE, 0x3d909137u, {56, -1}, 0, 0x3db33334u, MBE_PROCESS_FLAG_MUTE, 1},
        {ERROR_STATE_IMBE, 0x3dcc901au, {14, -1}, 2, 0x3dcccccfu, MBE_PROCESS_FLAG_REPEAT, 1},
    };
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i) {
        const struct error_state_case* c = &cases[i];
        const int dstar = c->codec == ERROR_STATE_DSTAR;
        mbe_parms s[3];
        mbe_initMbeParms(&s[0], &s[1], &s[2]);
        (void)error_state_frame(c->codec, 0, 0, s);
        memcpy(dstar ? &s[1].PSIl[0] : &s[1].errorRate, &c->prior, sizeof(c->prior));
        unsigned flags = 0u;
        for (int k = 0; k < 2 && c->errors[k] >= 0; ++k) {
            flags = error_state_frame(c->codec, c->errors[k], c->c0_errors, s);
        }
        uint32_t stored, committed;
        memcpy(&stored, dstar ? &s[0].PSIl[0] : &s[0].errorRate, sizeof(stored));
        memcpy(&committed, dstar ? &s[1].PSIl[0] : &s[1].errorRate, sizeof(committed));
        assert(stored == c->stored && committed == c->stored);
        assert(((flags & c->flag) != 0u) == (c->set != 0));
    }

    /* The review's reproduction: from reset, 207 frames with 6 errors and then
     * 1, 1, 6, 2, 4 and 2. Frame 212 stores 0x44004868 and frame 213
     * 0x43FF0001, just over 510, and mutes. */
    static const int tail[6] = {1, 1, 6, 2, 4, 2};
    mbe_parms s[3];
    mbe_initMbeParms(&s[0], &s[1], &s[2]);
    float level = 0.0f;
    unsigned flags = 0u;
    for (int f = 1; f <= 213; ++f) {
        const int errors = (f <= 207) ? 6 : tail[f - 208];
        level = reference_error_level(level, errors);
        flags = error_state_frame(ERROR_STATE_DSTAR, errors, 0, s);
        assert(float_bits_equal(s[0].PSIl[0], level) && float_bits_equal(s[1].PSIl[0], level));
        uint32_t bits;
        memcpy(&bits, &s[0].PSIl[0], sizeof(bits));
        assert(f != 212 || bits == 0x44004868u);
    }
    uint32_t bits;
    memcpy(&bits, &s[0].PSIl[0], sizeof(bits));
    assert(bits == 0x43FF0001u && (flags & MBE_PROCESS_FLAG_MUTE) != 0u);
}

/**
 * @brief Test entry: IMBE and AMBE parameter derivation spot checks.
 */
/* Whether two 160-sample frames hold the same float bit patterns. */
static int
same_frame_bits(const float a[160], const float b[160]) {
    for (int n = 0; n < 160; ++n) {
        uint32_t x, y;
        memcpy(&x, &a[n], sizeof(x));
        memcpy(&y, &b[n], sizeof(y));
        if (x != y) {
            return 0;
        }
    }
    return 1;
}

/* Rate-33 voicing as DVSI's decoders render it: each voiced 500 Hz column
 * reaches 250 Hz into an unvoiced column below it; row 17's own voicing is
 * Annex B's, all unvoiced; and rows 13, 15 and 17 carry the marks that give
 * their first half its voicing (columns 0-1, none, column 0). */
static void
test_ambe2450_vuv_rendering(void) {
    /* Row 7 leaves column 5 (2500-3000 Hz) unvoiced and voices column 6. */
    const float f0 = 101.0f / 8000.0f;
    assert(mbe_ambe2450_harmonic_voiced(AmbeVuv[7], 24, f0) == 1); /* 2424 Hz, column 4 */
    assert(mbe_ambe2450_harmonic_voiced(AmbeVuv[7], 25, f0) == 0); /* 2525 Hz */
    assert(mbe_ambe2450_harmonic_voiced(AmbeVuv[7], 27, f0) == 0); /* 2727 Hz */
    assert(mbe_ambe2450_harmonic_voiced(AmbeVuv[7], 28, f0) == 1); /* 2828 Hz: within 250 Hz of column 6 */
    assert(mbe_ambe2450_harmonic_voiced(AmbeVuv[16], 1, f0) == 0);
    for (int row = 17; row < 32; ++row) {
        for (int l = 1; l <= 56; ++l) {
            assert(mbe_ambe2450_harmonic_voiced(AmbeVuv[row], l, 0.012f) == 0);
        }
    }

    for (int b1 = 0; b1 < 32; ++b1) {
        int b[9] = {60, b1, 20, 100, 30, 10, 5, 5, 3};
        char ambe_d[49];
        mbe_parms cur, prev, enhanced;
        mbe_initMbeParms(&cur, &prev, &enhanced);
        mbe_ambe2450_pack(b, ambe_d);
        expect_status(mbe_decodeAmbe2450Parms(ambe_d, &cur, &prev), MBE_AMBE2450_FRAME_VOICE);
        assert(mbe_voicing_onset_delay(&cur) == ((b1 == MBE_AMBE2450_VUV_LATE_ONSET) ? MBE_VOICING_ONSET_LATE : 0));
        enum mbe_frame_mark mark = MBE_FRAME_MARK_NONE;
        if (b1 == 13) {
            mark = MBE_FRAME_MARK_MID_COLUMNS_0_1;
        } else if (b1 == 15) {
            mark = MBE_FRAME_MARK_LATE_ONSET;
        } else if (b1 == 17) {
            mark = MBE_FRAME_MARK_MID_COLUMN_0;
        }
        assert(mbe_frame_mark(&cur) == mark);
        int voiced = 0;
        for (int l = 1; l <= cur.L; ++l) {
            voiced += cur.Vl[l];
        }
        assert((voiced > 0) == (b1 <= 15));
        if (b1 == 17) {
            /* Every band unvoiced, its amplitude at the unvoiced scale. */
            const double unvoiced = 0.2046 / sqrt((double)cur.w0);
            for (int l = 1; l <= cur.L; ++l) {
                const double want = unvoiced * exp2((double)cur.log2Ml[l]);
                assert(fabs((double)cur.Ml[l] / want - 1.0) < 1e-5);
            }
        }
    }
}

/* Decode rate-33 quantizer values b0..b8 from a fresh state; returns the frame type. */
static int
ambe2450_decode_fresh(const int b[9], mbe_parms* cur, mbe_parms* prev) {
    char ambe_d[49];
    mbe_parms enhanced;
    mbe_initMbeParms(cur, prev, &enhanced);
    mbe_ambe2450_pack(b, ambe_d);
    return mbe_decodeAmbe2450Parms(ambe_d, cur, prev);
}

static int
relative_close(double a, double b, double tol) {
    return fabs(a - b) <= tol * fabs(b);
}

/* V/UV rows 18-31 play, as on DVSI's decoder, on a band grid of 56 bands
 * spanning 3.58 kHz, w0 2.81f / 56.0f (0x3D4D880B), whatever the pitch
 * code, every band unvoiced, the unvoiced factor 0.2046 / sqrt(w0) taken from
 * that w0. The pitch code does not enter their magnitudes: every row 18..31 at
 * every code listed decodes the same log2Ml and Ml, bit for bit, from a fresh
 * state (the decode at b0 0, row 18). Rows 0-17 keep the code's played pitch,
 * harmonic count and log2 magnitudes, as row 16 decodes them, band for band
 * (test_ambe2450_played_pitches()).
 * (Before the 56-band grid, rows 18-31 took the code's harmonic count and
 * decoded row 16's log2Ml.) */
static void
test_ambe2450_unvoiced_row_grid(void) {
    static const int b0s[] = {0, 17, 40, 60, 100, 119};
    mbe_parms grid_ref, grid_prev;
    {
        const int b[9] = {0, 18, 20, 100, 30, 10, 5, 5, 3};
        const int type = ambe2450_decode_fresh(b, &grid_ref, &grid_prev);
        assert(type == MBE_AMBE2450_FRAME_VOICE);
        (void)type;
    }
    assert(grid_ref.L == 56 && float_bits_equal(grid_ref.w0, r33_grid_w0()));
    for (size_t i = 0; i < sizeof(b0s) / sizeof(b0s[0]); ++i) {
        const int b0 = b0s[i];
        const double coded_w0 = 2.0 * M_PI * (double)k_r33_played[b0] / 524288.0;
        int b[9] = {b0, 16, 20, 100, 30, 10, 5, 5, 3};
        mbe_parms row16, prev16;
        const int row16_type = ambe2450_decode_fresh(b, &row16, &prev16);
        assert(row16_type == MBE_AMBE2450_FRAME_VOICE);
        (void)row16_type;
        assert(row16.L == mbe_ambe2450_harmonic_count(b0));
        for (int b1 = 0; b1 < 32; ++b1) {
            mbe_parms cur, prev;
            b[1] = b1;
            const int type = ambe2450_decode_fresh(b, &cur, &prev);
            assert(type == MBE_AMBE2450_FRAME_VOICE);
            (void)type;
            if (b1 < 18) {
                /* The played pitch, bit for bit as row 16 decodes it, and row
                 * 16's log2 magnitudes band for band. */
                assert(cur.L == row16.L);
                assert(float_bits_equal(cur.w0, row16.w0));
                assert(relative_close((double)cur.w0, coded_w0, 2e-6));
                for (int l = 1; l <= cur.L; ++l) {
                    assert(float_bits_equal(cur.log2Ml[l], row16.log2Ml[l]));
                }
                continue;
            }
            assert(cur.L == 56 && float_bits_equal(cur.w0, grid_ref.w0));
            for (int l = 1; l <= cur.L; ++l) {
                assert(cur.Vl[l] == 0);
                assert(float_bits_equal(cur.log2Ml[l], grid_ref.log2Ml[l]));
                assert(float_bits_equal(cur.Ml[l], grid_ref.Ml[l]));
                const double want = (0.2046 / sqrt((double)cur.w0)) * exp2((double)cur.log2Ml[l]);
                assert(relative_close((double)cur.Ml[l], want, 1e-5));
            }
        }
    }
}

/* The frame after a row-18-31 frame predicts from the 56-band history the
 * grid frame left, whatever its row and pitch code: after rows 18 to 31 at
 * b0 40 and at b0 100 (the same other bits) the next frame decodes the same
 * model, bit for bit, and after the same bits at row 16 (a history of the
 * code's own 22 or 45 bands) another one. The prediction itself is checked
 * against the test's own in test_ambe2450_grid_56_bands(). (Before the 56-band
 * grid the frame after decoded as after row 16.) */
static void
test_ambe2450_grid_prediction(void) {
    static const int next[9] = {60, 3, 18, 200, 90, 17, 11, 3, 6};
    mbe_parms reference;
    int have_reference = 0;
    /* Set before the first grid frame fills it, so that no compiler sees a
     * read of an unset model (GCC 9's -Wmaybe-uninitialized, MSVC's C4701). */
    memset(&reference, 0, sizeof(reference));
    for (int b0 = 40; b0 <= 100; b0 += 60) {
        for (int k = 18; k <= 32; ++k) {
            const int b1 = (k == 32) ? 16 : k; /* row 16 last */
            const int first[9] = {b0, b1, 25, 150, 70, 12, 9, 4, 1};
            mbe_parms after, prev;
            char ambe_d[49];
            const int first_type = ambe2450_decode_fresh(first, &after, &prev);
            assert(first_type == MBE_AMBE2450_FRAME_VOICE);
            (void)first_type;
            mbe_moveMbeParms(&after, &prev);
            mbe_ambe2450_pack(next, ambe_d);
            const int next_type = mbe_decodeAmbe2450Parms(ambe_d, &after, &prev);
            assert(next_type == MBE_AMBE2450_FRAME_VOICE);
            (void)next_type;
            if (b1 == 16) {
                assert(have_reference);
                int same = 1;
                for (int l = 1; l <= after.L; ++l) {
                    same &= float_bits_equal(after.log2Ml[l], reference.log2Ml[l]);
                }
                assert(after.L == reference.L && !same);
                continue;
            }
            if (!have_reference) {
                reference = after;
                have_reference = 1;
                continue;
            }
            assert(after.L == reference.L);
            assert(float_bits_equal(after.w0, reference.w0));
            assert(float_bits_equal(after.gamma, reference.gamma));
            for (int l = 1; l <= after.L; ++l) {
                assert(float_bits_equal(after.log2Ml[l], reference.log2Ml[l]));
                assert(float_bits_equal(after.Ml[l], reference.Ml[l]));
                assert(after.Vl[l] == reference.Vl[l]);
            }
        }
    }
}

/* The prediction the next frame takes from a history of 56 bands (eq 43-45
 * of TIA-102.BABA-1 4.4: the history read at l 56 / L, linear between its two
 * neighbours, element 0 taken as element 1 and the top tap held at 56, less
 * the mean over the L positions), times 0.65, in double. */
static void
r33_grid_prediction(const float history[57], int L, double out[57]) {
    double sum = 0.0;
    for (int l = 1; l <= L; ++l) {
        const double k = (double)l * (double)R33_GRID_BANDS / (double)L;
        int lo = (int)floor(k);
        const double t = k - (double)lo;
        const int hi = (lo + 1 > R33_GRID_BANDS) ? R33_GRID_BANDS : lo + 1;
        const double a = (double)history[(lo < 1) ? 1 : lo];
        const double b = (double)history[hi];
        out[l] = ((1.0 - t) * a) + (t * b);
        sum += out[l];
    }
    for (int l = 1; l <= L; ++l) {
        out[l] = 0.65 * (out[l] - (sum / (double)L));
    }
}

/*
 * Rows 18-31 decode their magnitudes on 56 bands whatever the pitch code
 * (docs/dvsi-parity.md, "Rate 33: V/UV vectors"): at b0 0, 20, 60 and 119 and
 * every row 18..31, L is 56 and w0 2.81f / 56.0f, 0x3D4D880B by bits in every
 * build (and the IEEE quotient where float arithmetic is binary32), every
 * band unvoiced at that w0's unvoiced factor; the model is the grid model
 * mbe_ambe2450_pulsed_row_model() accepts for every pitch code 0..119 (and for
 * none outside, -1 and 120), which refuses 55 bands at the same pitch and a
 * grid model an earlier release saved with the code's own harmonic count (at
 * b0 119, whose own count is 56, accepted with the pitch IEEE builds stored,
 * 0x3D4D880B, and refused with the one x87 builds stored, 0x3D4D880C). The next frame (a voice frame of row 3 at b0 60, or a
 * grid frame) reads the 56-band history: its log2 magnitudes, decoded once on
 * that history and once on the same history with every log2 magnitude 0,
 * differ by the prediction the test computes from the 56 decoded bands.
 */
static void
test_ambe2450_grid_56_bands(void) {
    static const int b0s[] = {0, 20, 60, 119};
    const float grid_w0 = r33_grid_w0();
#if FLT_EVAL_METHOD == 0
    {
        const volatile float span = 2.81f, bands = 56.0f;
        const float quotient = span / bands;
        assert(float_bits_equal(quotient, grid_w0));
    }
#endif
    for (size_t i = 0; i < sizeof(b0s) / sizeof(b0s[0]); ++i) {
        for (int row = 18; row < 32; ++row) {
            const int b[9] = {b0s[i], row, 20, 100, 30, 10, 5, 5, 3};
            mbe_parms cur, prev;
            const int type = ambe2450_decode_fresh(b, &cur, &prev);
            assert(type == MBE_AMBE2450_FRAME_VOICE);
            (void)type;
            assert(cur.L == R33_GRID_BANDS && float_bits_equal(cur.w0, grid_w0));
            for (int l = 1; l <= cur.L; ++l) {
                assert(cur.Vl[l] == 0);
                const double want = (0.2046 / sqrt((double)grid_w0)) * exp2((double)cur.log2Ml[l]);
                assert(relative_close((double)cur.Ml[l], want, 1e-5));
            }
            assert(mbe_ambe2450_pulsed_row_model(cur.w0, cur.L, b0s[i]));
            for (int other = 0; other < 120; ++other) {
                assert(mbe_ambe2450_pulsed_row_model(cur.w0, cur.L, other));
            }
            /* No code outside 0..119 has a grid model. */
            assert(!mbe_ambe2450_pulsed_row_model(cur.w0, cur.L, -1));
            assert(!mbe_ambe2450_pulsed_row_model(cur.w0, cur.L, 120));
            assert(!mbe_ambe2450_pulsed_row_model(cur.w0, R33_GRID_BANDS - 1, b0s[i]));
            /* A grid model an earlier release saved: the code's own count and
             * that grid's pitch, 2.81 / L. Under 56 bands it is no grid
             * model; at 56 (codes 118 and 119) the pitch IEEE builds stored,
             * 0x3D4D880B, is and the one x87 builds with standard excess
             * precision stored, 0x3D4D880C, is not. */
            const int own_L = mbe_ambe2450_harmonic_count(b0s[i]);
            if (own_L == 56) {
                assert(mbe_ambe2450_pulsed_row_model(r33_w0_of_bits(R33_GRID_W0_BITS), own_L, b0s[i]));
                assert(!mbe_ambe2450_pulsed_row_model(r33_w0_of_bits(R33_GRID_W0_X87_BITS), own_L, b0s[i]));
            } else {
                const volatile double old_span = 2.81;
                const float old_w0 = (float)(old_span / (double)own_L);
                assert(!mbe_ambe2450_pulsed_row_model(old_w0, own_L, b0s[i]));
            }
            if (row != 18 && row != 24) {
                continue;
            }
            for (int next_kind = 0; next_kind < 2; ++next_kind) {
                const int next[9] = {60, next_kind ? 27 : 3, 18, 200, 90, 17, 11, 3, 6};
                char ambe_d[49];
                mbe_parms history = cur, zero = cur, a, c, pa, pc;
                mbe_initMbeParms(&a, &pa, &c);
                c = a;
                pa = history;
                for (int l = 0; l <= 56; ++l) {
                    zero.log2Ml[l] = 0.0f;
                }
                pc = zero;
                mbe_ambe2450_pack(next, ambe_d);
                const int a_type = mbe_decodeAmbe2450Parms(ambe_d, &a, &pa);
                const int c_type = mbe_decodeAmbe2450Parms(ambe_d, &c, &pc);
                assert(a_type == MBE_AMBE2450_FRAME_VOICE && c_type == MBE_AMBE2450_FRAME_VOICE);
                (void)a_type;
                (void)c_type;
                assert(a.L == c.L && a.L == (next_kind ? R33_GRID_BANDS : mbe_ambe2450_harmonic_count(60)));
                double want[57];
                r33_grid_prediction(history.log2Ml, a.L, want);
                for (int l = 1; l <= a.L; ++l) {
                    const double got = (double)a.log2Ml[l] - (double)c.log2Ml[l];
                    assert(fabs(got - want[l]) < 1e-4);
                }
            }
        }
    }
}

/* Two decoded models alike where the parameter decoder writes the model:
 * L, w0, gamma, the mark or word in PHIl[0], and Vl, log2Ml and Ml over
 * 1..L, floats by bits. */
static int
decoded_alike(const mbe_parms* a, const mbe_parms* b) {
    if (a->L != b->L || !float_bits_equal(a->w0, b->w0) || !float_bits_equal(a->gamma, b->gamma)
        || !float_bits_equal(a->PHIl[0], b->PHIl[0])) {
        return 0;
    }
    for (int l = 1; l <= a->L && l <= 56; ++l) {
        if (a->Vl[l] != b->Vl[l] || !float_bits_equal(a->log2Ml[l], b->log2Ml[l])
            || !float_bits_equal(a->Ml[l], b->Ml[l])) {
            return 0;
        }
    }
    return 1;
}

/*
 * mbe_decodeAmbe2450Parms() with one state object as both models (cur_mp ==
 * prev_mp) decodes as with two: the prediction reads the history as it came
 * in, its harmonic count and log2 magnitudes, not the frame being written over
 * it. From a history decoded from a first frame, a second frame decoded in
 * place and decoded into a separate copy (both starting from that history)
 * give the same model by bits (and element 0 of log2Ml and Ml the edge value
 * the separate history holds), for transitions into the band grid (row 16 to
 * row 18 at b0 40: 17 bands to 56), out of it (row 18 to row 16), from grid
 * to grid, between ordinary rows of different harmonic counts (row 3 at b0 40
 * to row 3 at b0 60 and back) and at one count (b0 119, 56 bands, to row 18).
 */
static void
test_ambe2450_in_place_decode(void) {
    static const int pairs[][2][2] = {
        {{40, 16}, {40, 18}}, {{40, 18}, {40, 16}},   {{40, 18}, {100, 24}}, {{40, 3}, {60, 3}},
        {{60, 3}, {40, 3}},   {{119, 16}, {119, 18}}, {{20, 0}, {90, 27}},   {{90, 27}, {20, 0}},
    };
    for (size_t i = 0; i < sizeof(pairs) / sizeof(pairs[0]); ++i) {
        const int first[9] = {pairs[i][0][0], pairs[i][0][1], 25, 150, 70, 12, 9, 4, 1};
        const int second[9] = {pairs[i][1][0], pairs[i][1][1], 18, 200, 90, 17, 11, 3, 6};
        mbe_parms history, prev;
        const int first_type = ambe2450_decode_fresh(first, &history, &prev);
        assert(first_type == MBE_AMBE2450_FRAME_VOICE);
        (void)first_type;
        char ambe_d[49];
        mbe_ambe2450_pack(second, ambe_d);
        mbe_parms separate_cur = history, separate_prev = history, in_place = history;
        const int separate_type = mbe_decodeAmbe2450Parms(ambe_d, &separate_cur, &separate_prev);
        const int in_place_type = mbe_decodeAmbe2450Parms(ambe_d, &in_place, &in_place);
        assert(separate_type == MBE_AMBE2450_FRAME_VOICE && in_place_type == separate_type);
        (void)separate_type;
        (void)in_place_type;
        assert(decoded_alike(&in_place, &separate_cur));
        /* Element 0 of each array holds the eq 44-45 edge value, as the
         * separate history does. */
        assert(float_bits_equal(in_place.log2Ml[0], separate_prev.log2Ml[0])
               && float_bits_equal(in_place.Ml[0], separate_prev.Ml[0]));
    }
}

/* Eq 116 scales an error-free frame whose amplitudes sum past 20480 down to
 * it; the IMBE and rate-33 paths, as DVSI's decoders, leave it unscaled. */
static void
test_amplitude_limit(void) {
    for (int loud = 0; loud <= 1; ++loud) {
        mbe_parms spec, none, prev, enhanced;
        mbe_initMbeParms(&spec, &prev, &enhanced);
        spec.w0 = (float)(2.0 * M_PI * 150.0 / 8000.0);
        spec.L = 24;
        for (int l = 1; l <= spec.L; ++l) {
            spec.Vl[l] = 1;
            spec.Ml[l] = loud ? 1500.0f : 100.0f; /* sums 36000 or 2400 */
        }
        prev = spec;
        none = spec;
        mbe_applyAdaptiveSmoothingWithRm0Limit(&spec, &prev, 1.0e6f, MBE_AMPLITUDE_LIMIT_SPEC);
        mbe_applyAdaptiveSmoothingWithRm0Limit(&none, &prev, 1.0e6f, MBE_AMPLITUDE_LIMIT_NONE);
        double spec_sum = 0.0, none_sum = 0.0;
        for (int l = 1; l <= spec.L; ++l) {
            spec_sum += spec.Ml[l];
            none_sum += none.Ml[l];
        }
        if (loud) {
            assert(fabs(spec_sum - (double)MBE_DEFAULT_AMPLITUDE_THRESHOLD) < 1.0);
            assert(fabs(none_sum - 36000.0) < 1.0);
        } else {
            assert(fabs(spec_sum - 2400.0) < 1e-3 && fabs(none_sum - 2400.0) < 1e-3);
        }
        assert(spec.amplitudeThreshold == none.amplitudeThreshold);
        uint32_t spec_energy, none_energy;
        memcpy(&spec_energy, &spec.localEnergy, sizeof(spec_energy));
        memcpy(&none_energy, &none.localEnergy, sizeof(none_energy));
        assert(spec_energy == none_energy);
    }
}

/* Two frames through the IMBE path's synthesis: a voiced onset muted by the
 * error rate, then the same model audible. `history` sets the phases and pitch
 * before the unvoiced gap; the audible frame must not depend on it. */
static void
muted_onset_then_voice(float out[160], float history) {
    mbe_parms cur, prev, enh;
    float muted[160];
    mbe_initMbeParms(&cur, &prev, &enh);
    enh.w0 = (float)(2.0 * M_PI * (150.0 + 100.0 * history) / 8000.0);
    enh.L = 20;
    for (int l = 1; l <= 56; ++l) {
        enh.Vl[l] = 0;
        enh.Ml[l] = 4.0f;
        enh.PSIl[l] = history * (float)l;
        enh.PHIl[l] = 2.0f * history * (float)l;
    }
    cur = enh;
    cur.w0 = (float)(2.0 * M_PI * 230.0 / 8000.0);
    cur.L = 15;
    for (int l = 1; l <= cur.L; ++l) {
        cur.Vl[l] = 1;
        cur.Ml[l] = 16.0f;
    }
    cur.errorRate = 1.0f; /* past any muting threshold */
    mbe_parms voiced = cur;
    mbe_synthesizeSpeechWithPreEnhRm0f(muted, &cur, &enh, 0.0f, MBE_MUTE_NOISE_SPEC, MBE_VOICED_SYNTHESIS_DVSI_IMBE,
                                       MBE_AMPLITUDE_LIMIT_NONE);
    enh = cur;
    voiced.errorRate = 0.0f;
    voiced.noiseSeed = cur.noiseSeed;
    memcpy(voiced.noiseOverlap, cur.noiseOverlap, sizeof(voiced.noiseOverlap));
    mbe_synthesizeSpeechWithPreEnhRm0f(out, &voiced, &enh, 0.0f, MBE_MUTE_NOISE_SPEC, MBE_VOICED_SYNTHESIS_DVSI_IMBE,
                                       MBE_AMPLITUDE_LIMIT_NONE);
}

/* A muted voiced onset still starts the pulse train (the muted frame advances
 * it), so the first audible frame plays the same whatever came before the gap. */
static void
test_dvsi_muted_onset(void) {
    float a[160], b[160];
    muted_onset_then_voice(a, 0.3f);
    muted_onset_then_voice(b, 1.7f);
    assert(same_frame_bits(a, b));
}

/* Without eq 116's scaling, an extreme but finite prediction history still
 * synthesizes finite PCM (MBE_AMPLITUDE_SAFETY_LIMIT), here and after it. */
static void
test_amplitude_safety_limit(void) {
    mbe_parms cur, prev, enh;
    mbe_initMbeParms(&cur, &prev, &enh);
    prev.gamma = 240.0f;
    for (int l = 0; l <= 56; ++l) {
        prev.log2Ml[l] = 0.0f;
    }
    int b[9] = {60, 16, 20, 100, 30, 10, 5, 5, 3};
    char ambe_d[49];
    mbe_ambe2450_pack(b, ambe_d);
    for (int frame = 0; frame < 3; ++frame) {
        float pcm[160];
        mbe_process_result result;
        memset(&result, 0, sizeof(result));
        expect_ok(mbe_processAmbe2450Dataf(pcm, &result, ambe_d, &cur, &prev, &enh));
        for (int n = 0; n < 160; ++n) {
            uint32_t bits;
            memcpy(&bits, &pcm[n], sizeof(bits));
            assert((bits & 0x7F800000u) != 0x7F800000u);
        }
    }
}

/* Only rate 33 marks late onsets: D-STAR and IMBE decoding clear a mark left in
 * a caller's state, so it cannot move their phase. */
static void
test_onset_mark_cleared(void) {
    mbe_parms cur, prev, enh;
    char ambe_d[49] = {0};
    mbe_initMbeParms(&cur, &prev, &enh);
    mbe_set_voicing_onset_delay(&cur, 1);
    expect_status(mbe_decodeAmbe2400Parms(ambe_d, &cur, &prev), 0);
    assert(mbe_voicing_onset_delay(&cur) == 0);
    char imbe_d[88] = {0};
    mbe_initMbeParms(&cur, &prev, &enh);
    mbe_set_voicing_onset_delay(&cur, 1);
    expect_status(mbe_decodeImbe4400Parms(imbe_d, &cur, &prev), 0);
    assert(mbe_voicing_onset_delay(&cur) == 0);
}

/* Rate 33 through its public data path: after a voiced onset (b1 15) muted by
 * the error rate, the first audible voiced frame starts from silence, so its
 * pulse train starts at its own start, from that frame alone, whatever the
 * voiced history before the unvoiced gap. */
static void
test_ambe2450_muted_onset(void) {
    for (int history = 0; history < 2; ++history) {
        mbe_parms cur, prev, enh;
        mbe_initMbeParms(&cur, &prev, &enh);
        char ambe_d[49];
        float pcm[160];
        mbe_process_result result;
        for (int f = 0; f < 12; ++f) {
            int b[9] = {history ? 70 : 40, (f < 8) ? 0 : 16, 20, 100, 30, 10, 5, 5, 3};
            mbe_ambe2450_pack(b, ambe_d);
            memset(&result, 0, sizeof(result));
            expect_ok(mbe_processAmbe2450Dataf(pcm, &result, ambe_d, &cur, &prev, &enh));
        }
        prev.errorRate = 0.102f; /* this frame's rate 0.0969 mutes; the next, 0.0921, does not */
        int onset[9] = {60, 15, 20, 100, 30, 10, 5, 5, 3};
        mbe_ambe2450_pack(onset, ambe_d);
        memset(&result, 0, sizeof(result));
        expect_ok(mbe_processAmbe2450Dataf(pcm, &result, ambe_d, &cur, &prev, &enh));
        assert((result.flags & MBE_PROCESS_FLAG_MUTE) != 0u);
        int voiced[9] = {60, 0, 20, 100, 30, 10, 5, 5, 3};
        mbe_ambe2450_pack(voiced, ambe_d);
        memset(&result, 0, sizeof(result));
        expect_ok(mbe_processAmbe2450Dataf(pcm, &result, ambe_d, &cur, &prev, &enh));
        assert((result.flags & MBE_PROCESS_FLAG_MUTE) == 0u);
        /* The pulse train started with this frame: harmonic l's phase at its
         * end is l w0 (160 - MBE_PULSE_PEAK), to whole turns. */
        for (int l = 1; l <= 3; ++l) {
            const double expect = (double)enh.w0 * (double)(l * (160 - MBE_PULSE_PEAK));
            assert(fabs(wrap_angle((double)enh.PSIl[l] - expect)) < 1e-3);
        }
    }
}

/*
 * The silence pitch is stored by its binary32 bits (MBE_AMBE_SILENCE_W0_BITS,
 * 2 pi / 32 rounded to nearest) whatever the rounding mode, as every reader
 * compares it (mbe_ambe_is_silence_w0()): a build with -frounding-math would
 * convert a double constant in the mode of the moment, so a model written in
 * one mode would not be recognised in another. The AMBE default model (the
 * D-STAR decoder's reset), a D-STAR b0 124 frame and a rate-33 silence frame
 * (b0 124, b1 16), each written under FE_DOWNWARD and under FE_UPWARD where the C
 * library defines them and fesetround() sets them, and under the mode the
 * test starts in.
 */
static void
test_silence_pitch_in_any_rounding(void) {
    int modes[3] = {fegetround(), -1, -1};
#ifdef FE_DOWNWARD
    modes[1] = FE_DOWNWARD;
#endif
#ifdef FE_UPWARD
    modes[2] = FE_UPWARD;
#endif
    const int saved = modes[0];
    int ran = 0;
    for (int m = 0; m < 3; ++m) {
        if (modes[m] < 0 || fesetround(modes[m]) != 0) {
            continue;
        }
        mbe_parms reset, cur, prev, dummy;
        char ambe_d[49];
        mbe_setAmbeDefaultModel_common(&reset);
        mbe_initMbeParms(&cur, &prev, &dummy);
        set_bits_zero(ambe_d, 49);
        for (int i = 0; i < 6; ++i) {
            ambe_d[i] = (char)((124 >> (6 - i)) & 1);
        }
        ambe_d[48] = (char)(124 & 1);
        const int dstar_rc = mbe_decodeAmbe2400Parms(ambe_d, &cur, &prev);
        uint32_t reset_bits, dstar_bits, r33_bits;
        memcpy(&reset_bits, &reset.w0, sizeof(reset_bits));
        memcpy(&dstar_bits, &cur.w0, sizeof(dstar_bits));
        const int dstar_L = cur.L;
        mbe_initMbeParms(&cur, &prev, &dummy);
        const int r33_b[9] = {124, 16, 0, 0, 0, 0, 0, 0, 0}; /* b1 16: a silence row */
        mbe_ambe2450_pack(r33_b, ambe_d);
        const int r33_rc = mbe_decodeAmbe2450Parms(ambe_d, &cur, &prev);
        memcpy(&r33_bits, &cur.w0, sizeof(r33_bits));
        const int restored = fesetround(saved);
        assert(restored == 0);
        (void)restored;
        if (reset_bits != MBE_AMBE_SILENCE_W0_BITS || dstar_rc != 0 || dstar_L != MBE_AMBE_SILENCE_L
            || dstar_bits != MBE_AMBE_SILENCE_W0_BITS || r33_rc != 0 || cur.L != MBE_AMBE2450_SILENCE_L
            || r33_bits != MBE_AMBE_SILENCE_W0_BITS) {
            printf("silence pitch, mode %d: reset %08x, D-STAR b0 124 %08x (rc %d, L %d), rate 33 %08x (rc %d, L %d)\n",
                   m, (unsigned)reset_bits, (unsigned)dstar_bits, dstar_rc, dstar_L, (unsigned)r33_bits, r33_rc, cur.L);
            assert(0);
        }
        ++ran;
    }
    assert(ran >= 1);
    printf("silence pitch stored by its bits in %d rounding modes\n", ran);
}

int
main(void) {
    test_silence_pitch_in_any_rounding();
    test_ambe2450_layout();
    test_ambe2450_prba_reconstruction();
    test_ambe2450_pitch_law();
    test_ambe2450_played_pitches();
    test_dstar_played_pitches();
    test_encoder_bits_pinned();
    test_imbe_pitch_law();
    test_ambe2400_absolute_gain();
    test_ambe2450_differential_gain();
    test_ambe2400_error_rate_mute();
    test_ambe2400_error_rate_onsets();
    test_ambe2400_error_level_from_bad_state();
    test_ambe2400_error_level_at_the_limit();
    test_ambe2400_repeat_limit_keeps_error_rate();
    test_error_state_in_every_build();
    test_error_state_at_the_limits();
    test_low_band_gain();
    test_low_band_phase();
    test_low_band_dvsi();
    test_low_band_rendering();
    test_low_band_phase_rendering();
    test_render_voicing_gains();
    test_ambe2450_vuv_rendering();
    test_ambe2450_unvoiced_row_grid();
    test_ambe2450_grid_prediction();
    test_ambe2450_grid_56_bands();
    test_ambe2450_in_place_decode();
    test_amplitude_limit();
    test_dvsi_muted_onset();
    test_ambe2450_muted_onset();
    test_amplitude_safety_limit();
    test_onset_mark_cleared();
    test_render_aliased_model();
    test_low_band_edge_cases();
    test_harmonic_phase_filter();
    test_spectral_enhancement_any_level();
    test_spectral_enhancement_singular();
    test_spectral_enhancement_extremes();
    test_spectral_enhancement_near_singular();
    test_spectral_enhancement_small_numerator();
    test_adaptive_smoothing_loud_model();
    test_high_band_shelf_shape();
    test_high_band_shelf_per_codec();

    // IMBE 7200x4400: w0/L/K from b0 (every code: test_imbe_pitch_law()).

    // Phase arrays initialize to zero
    {
        mbe_parms cur = {0}, prev = {0}, prev_enh = {0};
        mbe_initMbeParms(&cur, &prev, &prev_enh);
        for (int l = 0; l <= 56; ++l) {
            assert(approx_equal(prev.PSIl[l], 0.0f, 1e-7f));
            assert(approx_equal(cur.PSIl[l], 0.0f, 1e-7f));
            assert(approx_equal(prev_enh.PSIl[l], 0.0f, 1e-7f));
        }
    }

    // AMBE tone lookup: shared table/formula behavior for synthesis and tone validation
    {
        struct {
            int id;
            int valid;
            float freq1;
            float freq2;
        } cases[] = {
            {4, 0, 0.0f, 0.0f},         {5, 1, 156.25f, 156.25f}, {6, 1, 187.5f, 187.5f},    {7, 1, 218.75f, 218.75f},
            {122, 1, 3812.5f, 3812.5f}, {123, 0, 0.0f, 0.0f},     {128, 1, 1336.0f, 941.0f}, {141, 1, 1633.0f, 941.0f},
            {163, 1, 490.0f, 350.0f},   {255, 0, 0.0f, 0.0f},
        };

        for (unsigned i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i) {
            float freq1 = -1.0f;
            float freq2 = -1.0f;
            int valid = mbe_tone_lookup_freqs(cases[i].id, &freq1, &freq2);
            assert(valid == cases[i].valid);
            assert(mbe_tone_id_is_valid(cases[i].id) == cases[i].valid);
            assert(approx_equal(freq1, cases[i].freq1, 1e-6f));
            assert(approx_equal(freq2, cases[i].freq2, 1e-6f));
        }
    }

    // AMBE 2450 silence frames: both b0 124 and 125 use w0 = 2*pi/32 and all
    // bands unvoiced (TIA-102.BABA-1 4.1 eqs 1-3) on 15 bands, as DVSI's
    // decoder plays them (4.1 eq 2 gives 14). With V/UV row 16, as DVSI's
    // encoder sends them: under row 16 (4.2's b1 = 0 included) the two codes
    // are erasures, as DVSI's decoder plays them.
    {
        char ambe_d[49];
        mbe_parms cur = {0}, prev = {0};
        mbe_parms dummy;
        const float w0_silence = (float)(2.0 * M_PI / 32.0);

        for (int b0 = 124; b0 <= 125; ++b0) {
            mbe_initMbeParms(&cur, &prev, &dummy);
            set_bits_zero(ambe_d, 49);
            set_ambe2450_b0(ambe_d, b0);
            assert(mbe_classifyAmbe2450Frame(ambe_d) == MBE_AMBE2450_FRAME_ERASURE);
            set_ambe2450_b1(ambe_d, 16);
            assert(mbe_classifyAmbe2450Frame(ambe_d) == MBE_AMBE2450_FRAME_SILENCE);
            expect_status(mbe_decodeAmbe2450Parms(ambe_d, &cur, &prev), MBE_AMBE2450_FRAME_VOICE);
            assert(cur.L == 15);
            assert(approx_equal(cur.w0, w0_silence, 1e-6f));
            assert((float)cur.L * cur.w0 < (float)M_PI);
            for (int l = 1; l <= cur.L; ++l) {
                assert(cur.Vl[l] == 0);
            }
        }
        (void)w0_silence;
    }

    // Nyquist: every model the decoders can emit keeps all L harmonics below
    // pi, including AMBE silence and initialization.
    {
        char ambe_d[49];
        char imbe_d[88];
        float out[160];
        mbe_parms cur, prev, enh;

        for (int b0 = 0; b0 < 128; ++b0) {
            mbe_initMbeParms(&cur, &prev, &enh);
            set_bits_zero(ambe_d, 49);
            set_ambe2450_b0(ambe_d, b0);
            if (b0 == 124 || b0 == 125) {
                set_ambe2450_b1(ambe_d, 16); /* the silence frames */
            }
            int rc = mbe_decodeAmbe2450Parms(ambe_d, &cur, &prev);
            if (rc == MBE_AMBE2450_FRAME_VOICE || rc == MBE_AMBE2450_FRAME_SILENCE) {
                assert(harmonics_below_nyquist(&cur));
            }
        }
        /* Initial AMBE model, reached as the repeat model of an erasure at stream start. */
        mbe_initMbeParms(&cur, &prev, &enh);
        set_bits_zero(ambe_d, 49);
        set_ambe2450_b0(ambe_d, 120);
        expect_ok(mbe_processAmbe2450Dataf(out, NULL, ambe_d, &cur, &prev, &enh));
        assert(harmonics_below_nyquist(&cur));
        assert(harmonics_below_nyquist(&prev));

        /* D-STAR: every b0 bit pattern (bits 0..5 and 48) that decodes as voice. */
        for (int pattern = 0; pattern < 128; ++pattern) {
            mbe_initMbeParms(&cur, &prev, &enh);
            set_bits_zero(ambe_d, 49);
            for (int i = 0; i < 6; ++i) {
                ambe_d[i] = (char)((pattern >> (6 - i)) & 1);
            }
            ambe_d[48] = (char)(pattern & 1);
            if (mbe_decodeAmbe2400Parms(ambe_d, &cur, &prev) == 0) {
                assert(harmonics_below_nyquist(&cur));
            }
        }
        /* D-STAR state after a b0 127 frame (tone index 128), a lost frame. */
        mbe_initMbeParms(&cur, &prev, &enh);
        set_bits_zero(ambe_d, 49);
        for (int i = 0; i < 6; ++i) {
            ambe_d[i] = 1;
        }
        ambe_d[48] = 1;
        expect_ok(mbe_processAmbe2400Dataf(out, NULL, ambe_d, &cur, &prev, &enh));
        assert(harmonics_below_nyquist(&prev));
        assert(harmonics_below_nyquist(&enh));

        /* IMBE: every voice b0 and the generic initial state. */
        for (int b0 = 0; b0 <= 207; ++b0) {
            mbe_initMbeParms(&cur, &prev, &enh);
            set_bits_zero(imbe_d, 88);
            set_imbe7200_b0(imbe_d, b0);
            if (mbe_decodeImbe4400Parms(imbe_d, &cur, &prev) == 0) {
                assert(harmonics_below_nyquist(&cur));
            }
        }
        mbe_initMbeParms(&cur, &prev, &enh);
        assert(harmonics_below_nyquist(&prev));
    }

    // Shared synthesizer Nyquist guard: voiced harmonics at or above pi cannot
    // be represented at 8 kHz and are skipped instead of aliasing. Only the
    // above-Nyquist harmonics carry amplitude here, so the output is silent.
    {
        float out[160];
        mbe_parms cur, prev;
        seed_speech_params(&cur, &prev);
        cur.w0 = 0.105f;
        cur.L = 36;
        for (int l = 1; l <= 56; ++l) {
            cur.Vl[l] = 1;
            cur.Ml[l] = ((float)l * cur.w0 >= (float)M_PI) ? 1.0f : 0.0f;
        }
        prev = cur;
        mbe_synthesizeSpeechf(out, &cur, &prev);
        for (int i = 0; i < 160; ++i) {
            assert(fabsf(out[i]) < 1e-6f);
        }
    }

    // AMBE 2450 Dataf: absent C0-valid context, repeat decision must depend only on total errors
    {
        char ambe_d[49];
        float out[160];
        mbe_process_result result_a;
        mbe_process_result result_b;
        mbe_parms cur_a = {0}, prev_a = {0}, prev_enh_a = {0};
        mbe_parms cur_b = {0}, prev_b = {0}, prev_enh_b = {0};

        set_bits_zero(ambe_d, 49);
        set_ambe2450_b0(ambe_d, 0);

        mbe_initMbeParms(&cur_a, &prev_a, &prev_enh_a);
        init_result_total(&result_a, 5);
        result_a.c0_errors = 0;
        expect_ok(mbe_processAmbe2450Dataf(out, &result_a, ambe_d, &cur_a, &prev_a, &prev_enh_a));

        mbe_initMbeParms(&cur_b, &prev_b, &prev_enh_b);
        init_result_total(&result_b, 5);
        result_b.c0_errors = 4;
        result_b.protected_errors = 1;
        expect_ok(mbe_processAmbe2450Dataf(out, &result_b, ambe_d, &cur_b, &prev_b, &prev_enh_b));

        assert(cur_a.repeatCount == cur_b.repeatCount);
        assert(result_has_marker(&result_a, 'R') == result_has_marker(&result_b, 'R'));
    }

    // IMBE 4400 Dataf: absent C0-valid context, repeat decision must depend only on total errors
    {
        char imbe_d[88];
        float out[160];
        mbe_process_result result_a;
        mbe_process_result result_b;
        mbe_parms cur_a = {0}, prev_a = {0}, prev_enh_a = {0};
        mbe_parms cur_b = {0}, prev_b = {0}, prev_enh_b = {0};

        set_bits_zero(imbe_d, 88);
        set_imbe7200_b0(imbe_d, 0);

        mbe_initMbeParms(&cur_a, &prev_a, &prev_enh_a);
        init_result_total(&result_a, 11);
        result_a.c0_errors = 0;
        expect_ok(mbe_processImbe4400Dataf(out, &result_a, imbe_d, &cur_a, &prev_a, &prev_enh_a));

        mbe_initMbeParms(&cur_b, &prev_b, &prev_enh_b);
        init_result_total(&result_b, 11);
        result_b.c0_errors = 2;
        result_b.protected_errors = 9;
        expect_ok(mbe_processImbe4400Dataf(out, &result_b, imbe_d, &cur_b, &prev_b, &prev_enh_b));

        assert(cur_a.repeatCount == cur_b.repeatCount);
        assert(result_has_marker(&result_a, 'R') == result_has_marker(&result_b, 'R'));
    }

    // Frame repeats keep this frame's error accounting and continue the noise
    // sequence (IMBE and D-STAR). Copying the stale previous parameter set
    // froze the error-rate recursion and replayed the previous frame's noise.
    {
        char imbe_d[88];
        char ambe_d[49];
        float out[160];
        mbe_process_result result;
        mbe_parms cur, prev, enh;

        set_bits_zero(imbe_d, 88);
        mbe_initMbeParms(&cur, &prev, &enh);
        for (int n = 0; n < 2; ++n) {
            init_result_total(&result, 1);
            expect_ok(mbe_processImbe4400Dataf(out, &result, imbe_d, &cur, &prev, &enh));
        }
        float er_before = prev.errorRate;
        float seed_before = enh.noiseSeed;
        init_result_total(&result, 7); /* Dataf fallback: total > 5 repeats */
        expect_ok(mbe_processImbe4400Dataf(out, &result, imbe_d, &cur, &prev, &enh));
        assert(result_has_marker(&result, 'R'));
        assert(fabsf(prev.errorRate - ((0.95f * er_before) + (0.000365f * 7.0f))) < 1e-7f);
        assert(cur.errorCountTotal == 7);
        assert(float_bits_differ(enh.noiseSeed, seed_before));

        set_bits_zero(ambe_d, 49);
        mbe_initMbeParms(&cur, &prev, &enh);
        for (int n = 0; n < 2; ++n) {
            init_result_total(&result, 1);
            expect_ok(mbe_processAmbe2400Dataf(out, &result, ambe_d, &cur, &prev, &enh));
        }
        er_before = prev.errorRate;
        seed_before = enh.noiseSeed;
        init_result_total(&result, 4); /* D-STAR repeats no frame for its corrections */
        expect_ok(mbe_processAmbe2400Dataf(out, &result, ambe_d, &cur, &prev, &enh));
        assert(!result_has_marker(&result, 'R'));
        assert(fabsf(prev.errorRate - ((0.95f * er_before) + (0.001064f * 4.0f))) < 1e-7f);
        assert(cur.errorCountTotal == 4);
        assert(float_bits_differ(enh.noiseSeed, seed_before));
        (void)er_before;
    }

    // AMBE C0 Golay24 parity behavior: isolated parity-bit error is corrected
    {
        char ambe_fr[4][24] = {{0}};
        int errs = mbe_eccAmbe3600x2450C0(ambe_fr);
        assert(errs == 0);

        ambe_fr[0][0] = 1; /* parity bit only */
        errs = mbe_eccAmbe3600x2450C0(ambe_fr);
        assert(errs == 1);
        assert(ambe_fr[0][0] == 0);
    }

    // Soft AMBE C0 must preserve Golay parity-bit errors for hard-equivalent inputs
    {
        char ambe_fr[4][24] = {{0}};
        char hard_d[49];
        char soft_d[49];
        mbe_soft_bit soft_fr[4][24];
        mbe_process_result hard_result;
        mbe_process_result soft_result;

        ambe_fr[0][1] = 1; /* protected Golay parity bit */
        typedef const char hard_ambe_frame[24];
        hard_ambe_frame* hard_fr = (hard_ambe_frame*)ambe_fr;
        int hard_ret = mbe_decodeAmbe3600x2450Frame(hard_fr, hard_d, &hard_result);
        expect_status(
            mbe_softBitsFromHard(&ambe_fr[0][0], &soft_fr[0][0], sizeof(soft_fr) / sizeof(soft_fr[0][0]), 255u), 0);
        typedef const mbe_soft_bit soft_ambe_frame[24];
        soft_ambe_frame* soft_fr_const = (soft_ambe_frame*)soft_fr;
        int soft_ret = mbe_decodeAmbe3600x2450SoftFrame(soft_fr_const, soft_d, &soft_result);

        assert(hard_ret == soft_ret);
        assert(hard_result.c0_errors == 1);
        assert(soft_result.c0_errors == hard_result.c0_errors);
        assert(soft_result.total_errors == hard_result.total_errors);
        assert(memcmp(hard_d, soft_d, sizeof(hard_d)) == 0);
    }

    // AMBE 2450 tone and erasure frames (TIA-102.BABA-1 5.6, 7.3): the repeat
    // criteria apply before tone classification, and an erasure is a frame
    // repeat of the last synthesized frame (without resetting to an erasure model).
    {
        char ambe_d[49];
        float out[160];
        mbe_process_result result;
        mbe_parms cur = {0}, prev = {0}, prev_enh = {0};

        set_bits_zero(ambe_d, 49);
        set_ambe2450_tone_signature(ambe_d);
        set_ambe2450_tone_id1_and_u1_low_nibble(ambe_d, 7, 0x0);

        mbe_initMbeParms(&cur, &prev, &prev_enh);
        init_result_total(&result, 3);
        expect_ok(mbe_processAmbe2450Dataf(out, &result, ambe_d, &cur, &prev, &prev_enh));
        assert(result_has_marker(&result, 'T'));
        assert(!result_has_marker(&result, 'R'));

        /* Without C0 context the Dataf fallback keeps 2.1's rules: a verified
         * tone with fewer than 6 errors is output, other frames repeat above 3. */
        for (int total = 4; total <= 6; ++total) {
            mbe_initMbeParms(&cur, &prev, &prev_enh);
            init_result_total(&result, total);
            expect_ok(mbe_processAmbe2450Dataf(out, &result, ambe_d, &cur, &prev, &prev_enh));
            assert(result_has_marker(&result, 'T') == (total < 6));
            assert(result_has_marker(&result, 'R') == (total >= 6));
        }
        set_bits_zero(ambe_d, 49);
        set_ambe2450_b0(ambe_d, 10);
        mbe_initMbeParms(&cur, &prev, &prev_enh);
        init_result_total(&result, 4);
        expect_ok(mbe_processAmbe2450Dataf(out, &result, ambe_d, &cur, &prev, &prev_enh));
        assert(result_has_marker(&result, 'R'));

        set_bits_zero(ambe_d, 49);
        set_ambe2450_b0(ambe_d, 120);
        mbe_initMbeParms(&cur, &prev, &prev_enh);
        init_result_total(&result, 0);
        expect_ok(mbe_processAmbe2450Dataf(out, &result, ambe_d, &cur, &prev, &prev_enh));
        assert(result_has_marker(&result, 'E'));
        assert(result_has_marker(&result, 'R'));
        assert(!result_has_marker(&result, 'M'));
        assert(cur.repeatCount == 1);
        assert(prev.repeatCount == 1);
        /* History stays at the spec initial state (L = 15, gamma = 0). */
        assert(prev.L == 15);
        assert(float_bits_equal(prev.gamma, 0.0f));
        assert(cur.L == 15);
    }

    // AMBE tone ID validity must depend on ID1 only, not U1 low nibble bits
    {
        char ambe_d_a[49];
        char ambe_d_b[49];
        float out[160];
        mbe_process_result result;
        const float custom_w0 = 0.20f;
        const int custom_L = 22;

        set_bits_zero(ambe_d_a, 49);
        set_ambe2450_tone_signature(ambe_d_a);
        set_ambe2450_tone_id1_and_u1_low_nibble(ambe_d_a, 7, 0x0);

        set_bits_zero(ambe_d_b, 49);
        set_ambe2450_tone_signature(ambe_d_b);
        set_ambe2450_tone_id1_and_u1_low_nibble(ambe_d_b, 7, 0xF);

        mbe_parms cur_a = {0}, prev_a = {0}, prev_enh_a = {0};
        mbe_initMbeParms(&cur_a, &prev_a, &prev_enh_a);
        cur_a.w0 = custom_w0;
        cur_a.L = custom_L;
        prev_a = cur_a;
        prev_enh_a = cur_a;
        cur_a.mutingThreshold = MBE_MUTING_THRESHOLD_AMBE;
        prev_a.mutingThreshold = MBE_MUTING_THRESHOLD_AMBE;
        prev_enh_a.mutingThreshold = MBE_MUTING_THRESHOLD_AMBE;
        prev_a.repeatCount = MBE_MAX_FRAME_REPEATS;

        init_result_total(&result, 0);
        expect_ok(mbe_processAmbe2450Dataf(out, &result, ambe_d_a, &cur_a, &prev_a, &prev_enh_a));
        assert(result_has_marker(&result, 'T'));
        assert(approx_equal(cur_a.w0, custom_w0, 1e-6f));
        assert(cur_a.L == custom_L);

        mbe_parms cur_b = {0}, prev_b = {0}, prev_enh_b = {0};
        mbe_initMbeParms(&cur_b, &prev_b, &prev_enh_b);
        cur_b.w0 = custom_w0;
        cur_b.L = custom_L;
        prev_b = cur_b;
        prev_enh_b = cur_b;
        cur_b.mutingThreshold = MBE_MUTING_THRESHOLD_AMBE;
        prev_b.mutingThreshold = MBE_MUTING_THRESHOLD_AMBE;
        prev_enh_b.mutingThreshold = MBE_MUTING_THRESHOLD_AMBE;
        prev_b.repeatCount = MBE_MAX_FRAME_REPEATS;

        init_result_total(&result, 0);
        expect_ok(mbe_processAmbe2450Dataf(out, &result, ambe_d_b, &cur_b, &prev_b, &prev_enh_b));
        assert(result_has_marker(&result, 'T'));
        assert(approx_equal(cur_b.w0, custom_w0, 1e-6f));
        assert(cur_b.L == custom_L);
    }

    // Shared synthesizer: the AMBE threshold does not error-rate mute (D-STAR
    // relies on this; the AMBE 2450 process path mutes before synthesis per
    // TIA-102.BABA-1 5.7), while the IMBE threshold does.
    {
        float out[160];
        mbe_parms cur = {0}, prev = {0};

        seed_speech_params(&cur, &prev);
        cur.mutingThreshold = MBE_MUTING_THRESHOLD_AMBE;
        cur.errorRate = 1.0f;
        cur.repeatCount = 0;
        float ambe_seed_before = cur.noiseSeed;
        mbe_synthesizeSpeechf(out, &cur, &prev);
        assert(float_bits_differ(cur.noiseSeed, ambe_seed_before));

        seed_speech_params(&cur, &prev);
        cur.mutingThreshold = MBE_MUTING_THRESHOLD_IMBE;
        cur.errorRate = 1.0f;
        cur.repeatCount = 0;
        float imbe_seed_before = cur.noiseSeed;
        float comfort_noise[160];
        mbe_setThreadRngSeed(0x1234u);
        mbe_synthesizeSpeechf(out, &cur, &prev);
        assert(float_bits_equal(cur.noiseSeed, imbe_seed_before));

        /* The public synthesizer cannot tell the codec, so it uses library
         * comfort noise at either threshold (D-STAR: a max-repeat mute). */
        mbe_setThreadRngSeed(0x1234u);
        mbe_synthesizeComfortNoisef(comfort_noise);
        for (int i = 0; i < 160; ++i) {
            assert(float_bits_equal(out[i], comfort_noise[i]));
        }
        seed_speech_params(&cur, &prev);
        cur.mutingThreshold = MBE_MUTING_THRESHOLD_AMBE;
        cur.repeatCount = MBE_MAX_FRAME_REPEATS;
        mbe_setThreadRngSeed(0x1234u);
        mbe_synthesizeSpeechf(out, &cur, &prev);
        for (int i = 0; i < 160; ++i) {
            assert(float_bits_equal(out[i], comfort_noise[i]));
        }
    }

    // Error-rate mutes on the IMBE process paths: P25 (7200x4400 data path)
    // uses the TIA-102.BABA 7.8 noise, uniform in [-5, 5] on s(n); ProVoice
    // (7100x4400, not a TIA-102 codec) uses library comfort noise.
    {
        float out[160];
        char imbe_d[88];
        static const char provoice_fr[7][24] = {{0}};
        mbe_parms cur, prev, enh;
        mbe_process_result result;

        set_bits_zero(imbe_d, 88);
        mbe_initMbeParms(&cur, &prev, &enh);
        prev.errorRate = 1.0f;
        mbe_initProcessResult(&result);
        expect_ok(mbe_processImbe4400Dataf(out, &result, imbe_d, &cur, &prev, &enh));
        assert((result.flags & MBE_PROCESS_FLAG_MUTE) != 0u);
        /* TIA-102.BABA 7.8: [-5, 5] on the 16-bit output scale (float x 7). */
        double sumsq = 0.0;
        for (int i = 0; i < 160; ++i) {
            assert(fabsf(out[i]) * 7.0f <= 5.0f + 1e-4f);
            sumsq += (double)out[i] * (double)out[i] * 49.0;
        }
        double rms = sqrt(sumsq / 160.0);
        assert(rms > 1.5 && rms < 4.0);
        (void)rms;

        mbe_initMbeParms(&cur, &prev, &enh);
        prev.errorRate = 1.0f;
        mbe_initProcessResult(&result);
        expect_ok(mbe_processImbe7100x4400Framef(out, &result, provoice_fr, imbe_d, &cur, &prev, &enh));
        assert((result.flags & MBE_PROCESS_FLAG_MUTE) != 0u);
        float peak = 0.0f;
        for (int i = 0; i < 160; ++i) {
            peak = running_maxf(peak, fabsf(out[i]));
        }
        /* Comfort noise is uniform in about [-14, 14]. */
        assert(peak > 5.0f && peak < 15.0f);
        (void)peak;

        /* Staged ProVoice decoding (hard and soft) carries the ProVoice
         * context into the IMBE 4400 data API and mutes bit-identically. */
        mbe_soft_bit provoice_soft[7][24];
        expect_status(mbe_softBitsFromHard(&provoice_fr[0][0], &provoice_soft[0][0], sizeof(provoice_fr), 255u), 0);
        for (int soft = 0; soft < 2; ++soft) {
            float direct[160];
            mbe_process_result direct_result;
            mbe_initMbeParms(&cur, &prev, &enh);
            prev.errorRate = 1.0f;
            mbe_setThreadRngSeed(0x1234u);
            expect_ok((
                soft ? mbe_processImbe7100x4400SoftFramef(
                           direct, &direct_result, (const mbe_soft_bit(*)[24])provoice_soft, imbe_d, &cur, &prev, &enh)
                     : mbe_processImbe7100x4400Framef(direct, &direct_result, provoice_fr, imbe_d, &cur, &prev, &enh)));

            mbe_initMbeParms(&cur, &prev, &enh);
            prev.errorRate = 1.0f;
            mbe_setThreadRngSeed(0x1234u);
            expect_ok((soft
                           ? mbe_decodeImbe7100x4400SoftFrame((const mbe_soft_bit(*)[24])provoice_soft, imbe_d, &result)
                           : mbe_decodeImbe7100x4400Frame(provoice_fr, imbe_d, &result)));
            assert((result.flags & MBE_PROCESS_FLAG_PROVOICE) != 0u);
            expect_ok(mbe_processImbe4400Dataf(out, &result, imbe_d, &cur, &prev, &enh));
            assert(result.flags == direct_result.flags);
            assert((result.flags & MBE_PROCESS_FLAG_MUTE) != 0u);
            for (int i = 0; i < 160; ++i) {
                assert(float_bits_equal(out[i], direct[i]));
            }
        }
    }

    // Muted IMBE frames should still advance adaptive smoothing state
    {
        float out[160];
        mbe_parms cur = {0}, prev = {0};

        seed_speech_params(&cur, &prev);
        cur.mutingThreshold = MBE_MUTING_THRESHOLD_IMBE;
        cur.errorRate = 1.0f;
        cur.repeatCount = 0;

        float local_before = cur.localEnergy;
        mbe_synthesizeSpeechf(out, &cur, &prev);
        assert(float_bits_differ(cur.localEnergy, local_before));
    }

    // Previous voiced phase is wrapped to [0, 2PI) before advancement
    {
        float out[160];
        mbe_parms cur = {0}, prev = {0};
        seed_speech_params(&cur, &prev);

        const int l_test = 5;
        const float raw_prev_phase = (20.0f * (float)M_PI) + 0.321f;
        prev.PSIl[l_test] = raw_prev_phase;

        mbe_synthesizeSpeechf(out, &cur, &prev);

        float wrapped_prev = fmodf(raw_prev_phase, (float)(2.0 * M_PI));
        if (wrapped_prev < 0.0f) {
            wrapped_prev += (float)(2.0 * M_PI);
        }
        float expected_psil = wrapped_prev + ((prev.w0 + cur.w0) * ((float)(l_test * 160) / 2.0f));

        assert(approx_equal(prev.PSIl[l_test], wrapped_prev, 1e-5f));
        assert(approx_equal(cur.PSIl[l_test], expected_psil, 1e-3f));
    }

    // A negative adaptive threshold attenuates a positive spectrum without inversion.
    {
        mbe_parms cur, prev;
        seed_speech_params(&cur, &prev);
        cur.L = 4;
        cur.mutingThreshold = MBE_MUTING_THRESHOLD_AMBE;
        for (int l = 1; l <= cur.L; ++l) {
            cur.Ml[l] = 10.0f;
            cur.Vl[l] = 1;
        }
        prev = cur;
        cur.errorRate = 0.5f;
        cur.errorCountTotal = 30;
        cur.errorCount4 = 2;
        prev.amplitudeThreshold = 1;

        mbe_parms smoothed = cur;
        mbe_applyAdaptiveSmoothing(&smoothed, &prev);
        float magnitude_sum = 0.0f;
        for (int l = 1; l <= smoothed.L; ++l) {
            assert(smoothed.Ml[l] >= 0.0f);
            magnitude_sum += smoothed.Ml[l];
        }
        assert(magnitude_sum <= 40.0f);
        assert(smoothed.amplitudeThreshold == -2999);

        // The shared synthesizer does not error-rate mute at the AMBE
        // threshold: the previous voiced frame must fade
        // toward zero, bounded by its linearly decreasing amplitude envelope.
        float out[160];
        mbe_synthesizeSpeechf(out, &cur, &prev);
        /* 2 * 10 per harmonic on s(n), rendered with the low-band roll-off's
         * magnitude and phase and the voiced gain (the model's phases are 0). */
        float rendered = 0.0f, first = 0.0f;
        for (int l = 1; l <= 4; ++l) {
            const float hz = prev.w0 * (8000.0f / (2.0f * (float)M_PI)) * (float)l;
            const float amplitude = 20.0f * mbe_low_band_gain(hz) * MBE_RENDER_VOICED_GAIN;
            rendered += amplitude;
            first += amplitude * cosf(mbe_low_band_phase(hz));
        }
        const float peak = rendered * MBE_SPEECH_OUTPUT_GAIN;
        assert(approx_equal(out[0], first * MBE_SPEECH_OUTPUT_GAIN, 1e-4f));
        for (int n = 0; n < 160; ++n) {
            float envelope = peak * (1.0f - (float)n / 160.0f);
            assert(fabsf(out[n]) <= envelope + 1e-4f);
        }
        for (int l = 1; l <= cur.L; ++l) {
            assert(cur.Ml[l] == 0.0f);
        }

        // Carry the signed threshold forward, then supply a clean positive
        // frame. The existing threshold reset must let speech fade back in.
        mbe_moveMbeParms(&cur, &prev);
        cur.errorRate = 0.0f;
        cur.errorCountTotal = 0;
        cur.errorCount4 = 0;
        for (int l = 1; l <= cur.L; ++l) {
            cur.Ml[l] = 10.0f;
        }
        mbe_synthesizeSpeechf(out, &cur, &prev);
        float recovery_energy = 0.0f;
        for (int n = 0; n < 160; ++n) {
            recovery_energy += out[n] * out[n];
        }
        assert(recovery_energy / 160.0f > 1.0f);
        for (int l = 1; l <= cur.L; ++l) {
            assert(cur.Ml[l] == 10.0f);
        }

        // At the adjacent positive threshold, degraded speech is attenuated,
        // not indiscriminately silenced (Tm = 6000 - 300 * 20 + 1 = 1).
        cur.errorRate = 0.5f;
        cur.errorCountTotal = 20;
        cur.errorCount4 = 2;
        prev.amplitudeThreshold = 1;
        mbe_applyAdaptiveSmoothing(&cur, &prev);
        magnitude_sum = 0.0f;
        for (int l = 1; l <= cur.L; ++l) {
            assert(cur.Ml[l] > 0.0f);
            assert(cur.Ml[l] < 10.0f);
            magnitude_sum += cur.Ml[l];
        }
        assert(approx_equal(magnitude_sum, 1.0f, 1e-6f));
    }

    // Analysis-windowed copies reconstruct every sample across the WOLA join.
    {
        float prev_uw[MBE_FFT_SIZE] = {0};
        float curr_uw[MBE_FFT_SIZE] = {0};
        float out[160] = {0};
        float expected[160];
        for (int n = 0; n < 160; ++n) {
            expected[n] = 0.1f + 0.001f * (float)n + 0.2f * sinf(0.13f * (float)n);
            if (n + 128 < MBE_FFT_SIZE) {
                prev_uw[n + 128] = mbe_synthesisWindow(n) * expected[n];
            }
            if (n >= 32) {
                curr_uw[n - 32] = mbe_synthesisWindow(n - 160) * expected[n];
            }
        }
        mbe_wola_combine(out, prev_uw, curr_uw, 160);
        for (int n = 0; n < 160; ++n) {
            assert(approx_equal(out[n], expected[n], 2e-6f * (1.0f + fabsf(expected[n]))));
        }
    }

    // Thread RNG seeding must drive comfort-noise and unvoiced-noise generators
    {
        float noise_a[160], noise_b[160], noise_c[160];
        float out[160];
        mbe_parms cur = {0}, prev = {0};

        mbe_setThreadRngSeed(0x12345678u);
        mbe_synthesizeComfortNoisef(noise_a);
        mbe_setThreadRngSeed(0x12345678u);
        mbe_synthesizeComfortNoisef(noise_b);
        assert(float_array_equal_exact(noise_a, noise_b, sizeof(noise_a) / sizeof(noise_a[0])) == 1);

        mbe_setThreadRngSeed(0x12340000u);
        mbe_synthesizeComfortNoisef(noise_c);
        assert(float_array_differs(noise_a, noise_c, sizeof(noise_a) / sizeof(noise_a[0])) == 1);

        seed_speech_params(&cur, &prev);
        cur.noiseSeed = -1.0f;
        memset(cur.noiseOverlap, 0, sizeof(cur.noiseOverlap));
        mbe_setThreadRngSeed(0x1234u);
        mbe_synthesizeSpeechf(out, &cur, &prev);
        assert(approx_equal(cur.noiseSeed, (float)(0x1234u % 53125u), 1e-6f));
    }

    // Fully voiced synthesis must not depend on the unvoiced-noise RNG seed.
    {
        float out[2][160];
        mbe_parms cur[2], prev[2], prev_enh;
        for (int i = 0; i < 2; ++i) {
            mbe_initMbeParms(&cur[i], &prev[i], &prev_enh);
            cur[i].w0 = 0.10f;
            cur[i].L = 12;
            for (int l = 1; l <= cur[i].L; ++l) {
                cur[i].Vl[l] = 1;
                cur[i].Ml[l] = 0.05f;
                cur[i].PHIl[l] = cur[i].PSIl[l] = 0.0f;
            }
            prev[i] = cur[i];
            mbe_setThreadRngSeed(i == 0 ? 0x1111u : 0x2222u);
            // Cold-start and second-frame noise heads are zero. The third
            // frame exercises seed-dependent noise at every harmonic index.
            for (int frame = 0; frame < 3; ++frame) {
                mbe_synthesizeSpeechf(out[i], &cur[i], &prev[i]);
                mbe_moveMbeParms(&cur[i], &prev[i]);
            }
        }
        assert(float_array_equal_exact(out[0], out[1], 160));
        assert(float_array_equal_exact(cur[0].PHIl, cur[1].PHIl, 57));
    }

    // Unit flat magnitudes have zero local phase; rising/falling edges lead/lag.
    {
        for (int edge = 0; edge < 3; ++edge) {
            float out[160];
            mbe_parms cur, prev, prev_enh;
            mbe_initMbeParms(&cur, &prev, &prev_enh);
            cur.w0 = 0.10f;
            cur.L = 56;
            for (int l = 1; l <= cur.L; ++l) {
                cur.Vl[l] = 1;
                cur.Ml[l] = ((edge == 1 && l > 28) || (edge == 2 && l <= 28)) ? 16.0f : 1.0f;
                cur.PHIl[l] = cur.PSIl[l] = 0.0f;
            }
            prev = cur;
            mbe_synthesizeSpeechf(out, &cur, &prev);
            if (edge == 0) {
                // Above harmonic 37 the kernel reaches the extrapolated tail.
                for (int l = 1; l <= 37; ++l) {
                    assert(float_bits_equal(cur.PHIl[l], cur.PSIl[l]));
                }
            } else if (edge == 1) {
                assert(cur.PHIl[28] > cur.PSIl[28]);
                assert(cur.PHIl[29] > cur.PSIl[29]);
            } else {
                assert(cur.PHIl[28] < cur.PSIl[28]);
                assert(cur.PHIl[29] < cur.PSIl[29]);
            }
        }
    }

    // AMBE prediction at the maximum previous harmonic must not read past it.
    {
        for (int mode = 0; mode < 2; ++mode) {
            char data[49] = {0};
            if (mode == 0) {
                // b0 = 36: sixteen harmonics, so 56 / L = 3.5 is exact.
                data[1] = data[4] = 1;
            } else {
                set_ambe2450_b0(data, 36);
            }
            float out[160];
            mbe_parms cur, prev, prev_enh;
            mbe_process_result result;
            mbe_initMbeParms(&cur, &prev, &prev_enh);
            int (*process)(float*, mbe_process_result*, const char*, mbe_parms*, mbe_parms*, mbe_parms*) =
                mode == 0 ? mbe_processAmbe2400Dataf : mbe_processAmbe2450Dataf;
            // Establish AMBE defaults before constructing the previous frame.
            mbe_initProcessResult(&result);
            expect_ok(process(out, &result, data, &cur, &prev, &prev_enh));
            prev.L = prev_enh.L = 56;
            prev.w0 = prev_enh.w0 = 0.05f;
            mbe_initProcessResult(&result);
            int status = process(out, &result, data, &cur, &prev, &prev_enh);
            assert(status >= 0);
            assert(cur.L < 56);
            for (int l = 1; l <= cur.L; ++l) {
                assert(isfinite(cur.log2Ml[l]));
            }
            for (int i = 0; i < 160; ++i) {
                assert(isfinite(out[i]));
            }
        }
    }

    // IMBE Dataf path must clear stale C4 error state when no C4 context is provided
    {
        char imbe_d[88];
        float out[160];
        mbe_process_result result;
        mbe_parms cur = {0}, prev = {0}, prev_enh = {0};

        mbe_initMbeParms(&cur, &prev, &prev_enh);
        set_bits_zero(imbe_d, 88);
        set_imbe7200_b0(imbe_d, 0);
        init_result_total(&result, 0);

        cur.errorCount4 = 7;
        prev.errorCount4 = 3;

        expect_ok(mbe_processImbe4400Dataf(out, &result, imbe_d, &cur, &prev, &prev_enh));
        assert(cur.errorCount4 == 0);
    }

    // IMBE parameter synthesis must handle partial C0/C4 result metadata independently
    {
        char imbe_d[88];
        float out[160];
        mbe_process_result result;
        mbe_parms cur = {0}, prev = {0}, prev_enh = {0};

        mbe_initMbeParms(&cur, &prev, &prev_enh);
        set_bits_zero(imbe_d, 88);
        set_imbe7200_b0(imbe_d, 0);
        mbe_initProcessResult(&result);

        cur.errorCount4 = 7;
        result.flags = MBE_PROCESS_FLAG_C4_VALID;
        result.c4_errors = 3;
        result.protected_errors = 3;
        result.total_errors = 3;

        expect_ok(mbe_processImbe4400Dataf(out, &result, imbe_d, &cur, &prev, &prev_enh));
        assert(cur.errorCount4 == 3);
    }

    {
        char imbe_d[88];
        float out[160];
        mbe_process_result result;
        mbe_parms cur = {0}, prev = {0}, prev_enh = {0};

        mbe_initMbeParms(&cur, &prev, &prev_enh);
        set_bits_zero(imbe_d, 88);
        set_imbe7200_b0(imbe_d, 0);
        mbe_initProcessResult(&result);

        cur.errorCount4 = 7;
        result.flags = MBE_PROCESS_FLAG_C0_VALID;
        result.c0_errors = 1;
        result.total_errors = 1;

        expect_ok(mbe_processImbe4400Dataf(out, &result, imbe_d, &cur, &prev, &prev_enh));
        assert(cur.errorCount4 == 0);
    }

    // Result formatting must truncate large error counts to the caller-provided buffer
    {
        mbe_process_result result;
        char status[8];
        mbe_initProcessResult(&result);
        result.total_errors = 1000;
        result.flags = MBE_PROCESS_FLAG_REPEAT;
        mbe_formatProcessResult(status, sizeof(status), &result);
        assert(strlen(status) == sizeof(status) - 1u);
        assert(status[sizeof(status) - 1u] == '\0');
    }

    // IMBE repeat headroom parity: prolonged repeats reset to defaults rather than muting indefinitely
    {
        char imbe_d[88];
        float out[160];
        mbe_process_result result;
        mbe_parms cur = {0}, prev = {0}, prev_enh = {0};

        mbe_initMbeParms(&cur, &prev, &prev_enh);
        set_bits_zero(imbe_d, 88);
        set_imbe7200_b0(imbe_d, 0);
        init_result_total(&result, 6);

        prev.repeatCount = 4;
        cur = prev;

        expect_ok(mbe_processImbe4400Dataf(out, &result, imbe_d, &cur, &prev, &prev_enh));

        assert(cur.repeatCount == 0);
        assert(cur.L == 39);
        float w0_default = (float)((4.0 * M_PI) / (134.0 + 39.5));
        assert(approx_equal(cur.w0, w0_default, 1e-5f));
        assert(cur.Vl[1] == 0);
        assert(cur.Ml[1] > 0.0f);
    }

    // IMBE processing must restore IMBE muting semantics after AMBE-style threshold contamination
    {
        char imbe_d[88];
        float out[160];
        mbe_process_result result;
        mbe_parms cur = {0}, prev = {0}, prev_enh = {0};

        mbe_initMbeParms(&cur, &prev, &prev_enh);
        set_bits_zero(imbe_d, 88);
        set_imbe7200_b0(imbe_d, 0);
        init_result_total(&result, 0);

        /* Simulate AMBE state reuse without reinit. */
        cur.mutingThreshold = MBE_MUTING_THRESHOLD_AMBE;
        prev.mutingThreshold = MBE_MUTING_THRESHOLD_AMBE;
        prev_enh.mutingThreshold = MBE_MUTING_THRESHOLD_AMBE;
        prev.errorRate = 1.0f;
        cur.repeatCount = 0;

        assert(prev_enh.noiseSeed < 0.0f);
        expect_ok(mbe_processImbe4400Dataf(out, &result, imbe_d, &cur, &prev, &prev_enh));
        /* Muted: no unvoiced noise is drawn, and the generator moves one
         * frame on from a fresh stream's start, as DVSI's does through a mute. */
        assert((result.flags & MBE_PROCESS_FLAG_MUTE) != 0u);
        assert(float_bits_equal(prev_enh.noiseSeed, (float)mbe_dvsi_noise_skip(0u, 160)));
        for (int n = 0; n < 256; ++n) {
            assert(prev_enh.previousUw[n] == 0.0f);
        }
    }

    return 0;
}
