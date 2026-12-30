// SPDX-License-Identifier: GPL-2.0-or-later AND ISC
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 *
 * D-STAR parameter bit positions from mbelib (https://github.com/szechyjs/mbelib), ISC license:
 * Copyright (C) 2010 mbelib Author
 * GPG Key ID: 0xEA5EFE2C (9E7A 5527 9CDC EBF7 BF1B  D772 4F98 E863 EA5E FE2C)
 * Permission notice and disclaimer: docs/upstream-mbelib-attribution.md
 */

/**
 * @file
 * @brief Rate 33's high-pass over time (docs/dvsi-parity.md, "Rate 33: the
 *        high-pass over time").
 *
 * The rate-33 processor runs DVSI's fixed high-pass (a third-order
 * Butterworth at 75 Hz) over each frame's output as a filter over time, its
 * three delays carried from frame to frame in the caller's prev_mp_enhanced
 * (MBE_HIGHPASS_SLOT, each delay as a float pair), and renders each harmonic
 * and unvoiced bin with the analog filter's ratio to that filter
 * (mbe_low_band_dvsi_ratio()); tones are added after the filter, and the sum
 * is limited once. The tests here check:
 *  - the ratio against the analog filter and the bilinear one, each from its
 *    own form (not the library's closed form);
 *  - the filter across a frame boundary against an oracle of its own: the
 *    analog polynomial through the bilinear transform, run uninterrupted in
 *    direct form I in double (T1);
 *  - the stored delays: two streams that differ in them alone differ by the
 *    oracle's response to the difference (T2);
 *  - the state as the caller's: streams interleaved in one thread, and a
 *    stream split across a copy of its state, play as each alone (T3);
 *  - the reader: each stored float normalized on its own, a tuple a writer
 *    cannot leave read as zero delays as a whole (T4);
 *  - one limiter after the filter, through the float and the 16-bit entry
 *    points; a continuing tone at full scale; a rejected call leaves nothing
 *    behind (T5).
 * Every frame is constructed here from quantizer values of the test's own.
 */

#include <assert.h>
#include <fenv.h>
#include <float.h>
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "ambe3600x2400_internal.h"
#include "ambe3600x2450_internal.h"
#include "imbe4400_internal.h"
#include "mbe_adaptive.h"
#include "mbe_low_band.h"
#include "mbe_pcm_convert.h"
#include "mbe_subframe.h"
#include "mbe_tone.h"
#include "mbe_unvoiced_fft.h"
#include "mbelib-neo/mbelib.h"
#include "running_extrema.h"

/* The input bound, 2^100 (MBE_HIGHPASS_INPUT_BOUND_BITS). */
#define X_BOUND 1267650600228229401496703205376.0

/* ---- frames of the test's own ---- */

/* Bit positions of b0..b8 in the 49 parameter bits, most significant first
 * (TIA-102.BABA-1 5.1, as the library reads them). */
static const int k_b0[] = {0, 1, 2, 3, 37, 38, 39};
static const int k_b1[] = {4, 5, 6, 7, 35};
static const int k_b2[] = {8, 9, 10, 11, 36};
static const int k_b3[] = {12, 13, 14, 15, 16, 17, 18, 19, 40};
static const int k_b4[] = {20, 21, 22, 23, 41, 42, 43};
static const int k_b5[] = {24, 25, 26, 27, 44};
static const int k_b6[] = {28, 29, 30, 45};
static const int k_b7[] = {31, 32, 33, 46};
static const int k_b8[] = {34, 47, 48};
static const int* const k_fields[9] = {k_b0, k_b1, k_b2, k_b3, k_b4, k_b5, k_b6, k_b7, k_b8};
static const int k_widths[9] = {7, 5, 5, 9, 7, 5, 4, 4, 3};

static void
pack(char d[49], const int b[9]) {
    memset(d, 0, 49);
    for (int q = 0; q < 9; ++q) {
        for (int i = 0; i < k_widths[q]; ++i) {
            d[k_fields[q][i]] = (char)((b[q] >> (k_widths[q] - 1 - i)) & 1);
        }
    }
}

static void
put_bits(char d[49], int pos, int value, int n) {
    for (int i = 0; i < n; ++i) {
        d[pos + i] = (char)((value >> (n - 1 - i)) & 1);
    }
}

/* A tone frame (TIA-102.BABA-1 7.2 Table 10) of ID `id` at amplitude field `ad`. */
static void
pack_tone(char d[49], int id, int ad) {
    memset(d, 0, 49);
    put_bits(d, 0, 63, 6);
    put_bits(d, 6, ad >> 1, 6);
    put_bits(d, 12, id, 8);
    put_bits(d, 20, id >> 4, 4);
    put_bits(d, 24, id, 4);
    put_bits(d, 28, id >> 1, 7);
    put_bits(d, 35, id, 1);
    put_bits(d, 36, id, 8);
    put_bits(d, 44, ad, 1);
}

/* Voice frames (voiced in every column, then mixed), a loud one, a silence
 * frame (b0 124, b1 16) and an erasure (b0 121). */
static const int k_voice_a[9] = {50, 0, 18, 120, 60, 10, 6, 4, 3};
static const int k_voice_b[9] = {70, 3, 20, 200, 90, 17, 11, 3, 6};
static const int k_voice_loud[9] = {40, 3, 31, 100, 40, 9, 5, 7, 2};
static const int k_silence[9] = {124, 16, 2, 10, 20, 3, 4, 5, 1};
static const int k_erasure[9] = {121, 0, 0, 0, 0, 0, 0, 0, 0};

struct stream {
    mbe_parms s[3];
};

#define K_SEED 0x7E57u

static void
stream_init(struct stream* st) {
    mbe_initMbeParms(&st->s[0], &st->s[1], &st->s[2]);
}

/* One frame through the float entry point, the thread's generator seeded
 * first (a muted frame's noise is the thread's). Returns the flags. */
static unsigned
frame(struct stream* st, const char d[49], float out[160]) {
    mbe_process_result result;
    mbe_initProcessResult(&result);
    mbe_setThreadRngSeed(K_SEED);
    const int rc = mbe_processAmbe2450Dataf(out, &result, d, &st->s[0], &st->s[1], &st->s[2]);
    assert(rc >= 0);
    (void)rc;
    return result.flags;
}

static unsigned
frame_b(struct stream* st, const int b[9], float out[160]) {
    char d[49];
    pack(d, b);
    return frame(st, d, out);
}

/* Two parameter sets bit for bit, word by word (mbe_parms holds 32-bit
 * fields only). */
static int
same_parms(const mbe_parms* a, const mbe_parms* b) {
    uint32_t wa[sizeof(mbe_parms) / 4], wb[sizeof(mbe_parms) / 4];
    memcpy(wa, a, sizeof(wa));
    memcpy(wb, b, sizeof(wb));
    for (size_t i = 0; i < sizeof(wa) / sizeof(wa[0]); ++i) {
        if (wa[i] != wb[i]) {
            return 0;
        }
    }
    return 1;
}

static int
same_samples(const float* a, const float* b, int n) {
    for (int i = 0; i < n; ++i) {
        uint32_t x, y;
        memcpy(&x, &a[i], sizeof(x));
        memcpy(&y, &b[i], sizeof(y));
        if (x != y) {
            return 0;
        }
    }
    return 1;
}

static double
peak(const float* x, int n) {
    double m = 0.0;
    for (int i = 0; i < n; ++i) {
        m = running_max(m, fabs((double)x[i]));
    }
    return m;
}

static float
float_of_bits(uint32_t bits) {
    float f;
    memcpy(&f, &bits, sizeof(f));
    return f;
}

static uint32_t
bits_of(float f) {
    uint32_t bits;
    memcpy(&bits, &f, sizeof(bits));
    return bits;
}

/* Two doubles bit for bit. */
static int
same_double(double a, double b) {
    uint64_t x, y;
    memcpy(&x, &a, sizeof(x));
    memcpy(&y, &b, sizeof(y));
    return x == y;
}

/* ---- the oracle ---- */

/* The bilinear transform of H(s) = s^3 / (s^3 + 2 s^2 + 2 s + 1) at s =
 * c (1 - z^-1) / (1 + z^-1), c = 1 / tan(pi 75 / 8000) (prewarped at 75 Hz),
 * multiplied out here from the analog polynomial: B(z) = c^3 (1 - z^-1)^3,
 * A(z) = c^3 (1 - z^-1)^3 + 2 c^2 (1 - z^-1)^2 (1 + z^-1) + 2 c (1 - z^-1)
 * (1 + z^-1)^2 + (1 + z^-1)^3, normalized by A's first coefficient. */
struct oracle {
    double b[4], a[4];
    double x[3], y[3]; /* the last three inputs and outputs, direct form I */
};

static void
poly_mul(const double* p, int np, const double* q, int nq, double* out) {
    for (int i = 0; i < np + nq - 1; ++i) {
        out[i] = 0.0;
    }
    for (int i = 0; i < np; ++i) {
        for (int j = 0; j < nq; ++j) {
            out[i + j] += p[i] * q[j];
        }
    }
}

static void
oracle_init(struct oracle* o) {
    const double c = 1.0 / tan(M_PI * 75.0 / 8000.0);
    const double minus[2] = {1.0, -1.0}, plus[2] = {1.0, 1.0};
    double m2[3], m3[4], p2[3], p3[4], m2p[4], mp2[4];
    poly_mul(minus, 2, minus, 2, m2);
    poly_mul(m2, 3, minus, 2, m3);
    poly_mul(plus, 2, plus, 2, p2);
    poly_mul(p2, 3, plus, 2, p3);
    poly_mul(m2, 3, plus, 2, m2p);
    poly_mul(minus, 2, p2, 3, mp2);
    double a[4];
    for (int k = 0; k < 4; ++k) {
        a[k] = (c * c * c * m3[k]) + (2.0 * c * c * m2p[k]) + (2.0 * c * mp2[k]) + p3[k];
    }
    for (int k = 0; k < 4; ++k) {
        o->b[k] = c * c * c * m3[k] / a[0];
        o->a[k] = a[k] / a[0];
    }
    memset(o->x, 0, sizeof(o->x));
    memset(o->y, 0, sizeof(o->y));
}

static double
oracle_step(struct oracle* o, double x) {
    double y = o->b[0] * x;
    for (int k = 1; k < 4; ++k) {
        y += (o->b[k] * o->x[k - 1]) - (o->a[k] * o->y[k - 1]);
    }
    o->x[2] = o->x[1];
    o->x[1] = o->x[0];
    o->x[0] = x;
    o->y[2] = o->y[1];
    o->y[1] = o->y[0];
    o->y[0] = y;
    return y;
}

/* The response with no input to delays (s1, z1, z2) as the library's two
 * sections in transposed direct form II hold them (mbe_low_band.h's
 * statement), coefficients from the same analog sections through the same
 * transform, derived here. */
static void
free_response(double s1, double z1, double z2, double* out, int n) {
    const double c = 1.0 / tan(M_PI * 75.0 / 8000.0);
    const double a11 = (1.0 - c) / (c + 1.0);
    const double a0 = (c * c) + c + 1.0;
    const double b20 = (c * c) / a0, a21 = (2.0 - (2.0 * c * c)) / a0, a22 = ((c * c) - c + 1.0) / a0;
    for (int i = 0; i < n; ++i) {
        const double y1 = s1;
        s1 = -a11 * y1;
        const double y2 = (b20 * y1) + z1;
        z1 = (-2.0 * b20 * y1) - (a21 * y2) + z2;
        z2 = (b20 * y1) - (a22 * y2);
        out[i] = y2;
    }
}

/* ---- the ratio ---- */

/* The analog filter at f Hz from its three factors, s^3 / ((s + 1)(s^2 + s +
 * 1)) at s = j f / 75, as a complex number. */
static void
analog(double f, double* re, double* im) {
    const double x = f / 75.0;
    /* (jx)^3 = -j x^3; (1 + jx)(1 - x^2 + jx) */
    const double dr = (1.0 - (x * x)) - (x * x), di = x + (x * (1.0 - (x * x)));
    const double nr = 0.0, ni = -(x * x * x);
    const double d2 = (dr * dr) + (di * di);
    *re = ((nr * dr) + (ni * di)) / d2;
    *im = ((ni * dr) - (nr * di)) / d2;
}

/* The bilinear filter at f Hz: the analog one at 75 tan(pi f / 8000) /
 * tan(pi 75 / 8000). */
static void
bilinear(double f, double* re, double* im) {
    analog(75.0 * tan(M_PI * f / 8000.0) / tan(M_PI * 75.0 / 8000.0), re, im);
}

/*
 * The ratio the rate-33 rendering gives a band: the analog response over the
 * bilinear one, as the quotient of the two complex responses here, at
 * frequencies from 1 Hz to just under Nyquist and at 75 Hz, to 1e-6 in gain
 * and 1e-6 rad in phase; toward zero (a millihertz, 1e-20 Hz and FLT_MIN Hz)
 * the low-frequency limit, (tan(theta) / theta)^3 and 0, where both responses
 * round to 0 in float; zero, a subnormal, a negative frequency and NaN give 0
 * and 0; at and above 4000 Hz the analog response itself. And the product of
 * the ratio and the bilinear response is the analog response: in steady state
 * the cascade the rate-33 path renders is the filter D-STAR's and P25's render.
 */
static void
test_ratio(void) {
    static const double freqs[] = {1.0,   10.0,  31.25,  50.0,   75.0,   100.0,  150.0,
                                   233.3, 500.0, 1000.0, 2000.0, 3000.0, 3900.0, 3999.0};
    for (size_t i = 0; i < sizeof(freqs) / sizeof(freqs[0]); ++i) {
        const float hz = (float)freqs[i];
        float gain, phase;
        mbe_low_band_dvsi_ratio(hz, &gain, &phase);
        double ar, ai, br, bi;
        analog((double)hz, &ar, &ai);
        bilinear((double)hz, &br, &bi);
        const double d2 = (br * br) + (bi * bi);
        const double rr = ((ar * br) + (ai * bi)) / d2, ri = ((ai * br) - (ar * bi)) / d2;
        assert(fabs((double)gain - hypot(rr, ri)) <= 1e-6);
        assert(fabs(remainder((double)phase - atan2(ri, rr), 2.0 * M_PI)) <= 1e-6);
        /* The cascade: ratio times the bilinear response is the analog one. */
        const double cr = (double)gain * cos((double)phase), ci = (double)gain * sin((double)phase);
        assert(fabs(((cr * br) - (ci * bi)) - ar) <= 2e-6 && fabs(((cr * bi) + (ci * br)) - ai) <= 2e-6);
    }
    const double theta = M_PI * 75.0 / 8000.0;
    const double limit = pow(tan(theta) / theta, 3.0);
    const float tiny[3] = {1e-3f, 1e-20f, FLT_MIN};
    for (int i = 0; i < 3; ++i) {
        float gain, phase;
        mbe_low_band_dvsi_ratio(tiny[i], &gain, &phase);
        assert(fabs((double)gain - limit) <= 1e-6 && fabs((double)phase) <= 1e-6);
        assert(bits_of(mbe_low_band_dvsi_gain(tiny[i])) == 0u || i == 0);
    }
    const float none[4] = {0.0f, float_of_bits(0x00000001u), -100.0f, float_of_bits(0x7FC00000u)};
    for (int i = 0; i < 4; ++i) {
        float gain = 1.0f, phase = 1.0f;
        mbe_low_band_dvsi_ratio(none[i], &gain, &phase);
        assert(bits_of(gain) == 0u && bits_of(phase) == 0u);
    }
    /* The inverse of the filter over time (each unvoiced bin's second factor):
     * times the bilinear response it is 1, from 1 Hz to just under Nyquist; 1
     * and 0 where it is not a positive normal frequency under 4000 Hz. */
    for (size_t i = 0; i < sizeof(freqs) / sizeof(freqs[0]); ++i) {
        float inverse_real, inverse_imag;
        double br, bi;
        mbe_highpass_inverse((float)freqs[i], &inverse_real, &inverse_imag);
        bilinear((double)(float)freqs[i], &br, &bi);
        const double pr = ((double)inverse_real * br) - ((double)inverse_imag * bi);
        const double pi = ((double)inverse_real * bi) + ((double)inverse_imag * br);
        assert(fabs(pr - 1.0) <= 1e-6 && fabs(pi) <= 1e-6);
    }
    const float no_inverse[5] = {0.0f, float_of_bits(0x00000001u), -100.0f, 4000.0f, float_of_bits(0x7FC00000u)};
    for (int i = 0; i < 5; ++i) {
        float inverse_real = 0.0f, inverse_imag = 1.0f;
        mbe_highpass_inverse(no_inverse[i], &inverse_real, &inverse_imag);
        assert(bits_of(inverse_real) == bits_of(1.0f) && bits_of(inverse_imag) == 0u);
    }
    const float high[3] = {4000.0f, 5000.0f, float_of_bits(0x7F800000u)};
    for (int i = 0; i < 3; ++i) {
        float gain, phase;
        mbe_low_band_dvsi_ratio(high[i], &gain, &phase);
        assert(bits_of(gain) == bits_of(mbe_low_band_dvsi_gain(high[i])));
        assert(bits_of(phase) == bits_of(mbe_low_band_dvsi_phase(high[i])));
    }
}

/* ---- T1: the filter across a frame boundary ---- */

/*
 * A signed input over two frames (a step, an impulse, a decaying chirp, a
 * full-scale square run and a sine at 40 Hz that crosses the boundary), the
 * library's filter run over the first frame from rest, its state stored in
 * a parameter set (mbe_ambe2450_highpass_write()) and read back
 * (mbe_ambe2450_highpass_read()) as the processor carries it, then over the
 * second; the oracle runs the 320 samples uninterrupted, in direct form I.
 * Each output sample is the oracle's within two units in the last place of
 * the oracle's sample rounded to float (the spacing above it) plus 1e-9 of the
 * input's peak (the float pair keeps each
 * delay to about 48 bits; the oracle's direct form rounds otherwise in
 * double). The stored hi of each delay is the delay rounded to float.
 */
static void
test_filter_across_frames(void) {
    float x[320], y[320];
    double want[320];
    for (int n = 0; n < 320; ++n) {
        const double t = (double)n;
        double v = (n >= 20) ? 900.0 : 0.0;
        v += (n == 60) ? -4000.0 : 0.0;
        v += 2500.0 * exp(-t / 90.0) * sin(2.0 * M_PI * (20.0 + (2.0 * t)) * t / 8000.0);
        v += (n >= 140 && n < 200) ? (((n / 7) & 1) ? 4600.0 : -4600.0) : 0.0;
        v += 3000.0 * sin(2.0 * M_PI * 40.0 * t / 8000.0);
        x[n] = (float)v;
    }
    struct oracle o;
    oracle_init(&o);
    double in_peak = 0.0;
    for (int n = 0; n < 320; ++n) {
        want[n] = oracle_step(&o, (double)x[n]);
        in_peak = running_max(in_peak, fabs((double)x[n]));
    }
    memcpy(y, x, sizeof(y));
    mbe_parms cur, prev, enh;
    mbe_initMbeParms(&cur, &prev, &enh);
    struct mbe_ambe2450_highpass state = {0.0, 0.0, 0.0};
    mbe_ambe2450_highpass_run(y, 160, &state);
    const struct mbe_ambe2450_highpass at_boundary = state;
    mbe_ambe2450_highpass_write(&enh, &state);
    assert(mbe_subframe_state_is_marked(&enh));
    assert(bits_of(enh.noiseOverlap[MBE_HIGHPASS_SLOT]) == bits_of((float)at_boundary.s1));
    assert(bits_of(enh.noiseOverlap[MBE_HIGHPASS_SLOT + 2]) == bits_of((float)at_boundary.z1));
    assert(bits_of(enh.noiseOverlap[MBE_HIGHPASS_SLOT + 4]) == bits_of((float)at_boundary.z2));
    struct mbe_ambe2450_highpass reread;
    mbe_ambe2450_highpass_read(&enh, &reread);
    assert(fabs(reread.s1 - at_boundary.s1) <= 1e-12 * (1.0 + fabs(at_boundary.s1)));
    assert(fabs(reread.z1 - at_boundary.z1) <= 1e-12 * (1.0 + fabs(at_boundary.z1)));
    assert(fabs(reread.z2 - at_boundary.z2) <= 1e-12 * (1.0 + fabs(at_boundary.z2)));
    mbe_ambe2450_highpass_run(y + 160, 160, &reread);
    double worst = 0.0;
    for (int n = 0; n < 320; ++n) {
        const float rounded = fabsf((float)want[n]);
        const double ulp = (double)nextafterf(rounded, INFINITY) - (double)rounded;
        const double bound = (2.0 * ulp) + (1e-9 * in_peak);
        assert(fabs((double)y[n] - want[n]) <= bound);
        worst = running_max(worst, fabs((double)y[n] - want[n]));
    }
    /* The second frame started from rest instead would not be the oracle's. */
    float fresh[160];
    memcpy(fresh, x + 160, sizeof(fresh));
    struct mbe_ambe2450_highpass rest = {0.0, 0.0, 0.0};
    mbe_ambe2450_highpass_run(fresh, 160, &rest);
    assert(fabs((double)fresh[0] - want[160]) > 100.0);
    printf("T1: the filter across a frame boundary within %.3g of the oracle (input peak %.0f)\n", worst, in_peak);
}

/* ---- T2: the stored delays ---- */

/* A stream into a tail: settled voice, then a silence frame (`lost` 0) or
 * four erasures (`lost` 1, the 4th muted, fading the last frame out). */
static void
stream_to_tail(struct stream* st, int lost) {
    float out[160];
    stream_init(st);
    for (int i = 0; i < 6; ++i) {
        (void)frame_b(st, (i & 1) ? k_voice_b : k_voice_a, out);
    }
    for (int i = 0; i < (lost ? 3 : 0); ++i) {
        (void)frame_b(st, k_erasure, out);
    }
}

/*
 * From one state two streams that differ only in the delays their last
 * synthesized frame stored (the second's moved by a difference written as
 * exact float pairs), into the tail after a silence frame and into the tail of
 * the repeat limit's mute (fade under the mute noise): neither frame
 * overloads, and the second's output less the first's is the oracle's response
 * with no input to the difference (free_response()), within 1e-5 of the
 * difference's peak response plus two units in the last place of the frames'
 * peak. The frame after (silence, mute) differs by the response's next 160
 * samples alike.
 */
static void
test_stored_delays(void) {
    static const double delta[3] = {300.0, -750.0, 520.0};
    for (int lost = 0; lost < 2; ++lost) {
        struct stream a, b;
        stream_to_tail(&a, lost);
        b = a;
        /* b's delays: a's (zero-extended as stored) plus the difference, as
         * exact float pairs written to the slots. */
        for (int i = 0; i < 3; ++i) {
            float* pair = &b.s[2].noiseOverlap[MBE_HIGHPASS_SLOT + (2 * i)];
            const double value = (double)pair[0] + (double)pair[1] + delta[i];
            pair[0] = (float)value;
            pair[1] = (float)(value - (double)pair[0]);
        }
        double response[320];
        free_response(delta[0], delta[1], delta[2], response, 320);
        double response_peak = 0.0;
        for (int n = 0; n < 320; ++n) {
            response_peak = running_max(response_peak, fabs(response[n]));
        }
        for (int f = 0; f < 2; ++f) {
            float out_a[160], out_b[160];
            const int* next = lost ? k_erasure : k_silence;
            const unsigned flags_a = frame_b(&a, next, out_a);
            const unsigned flags_b = frame_b(&b, next, out_b);
            assert(flags_a == flags_b);
            assert(((flags_a & MBE_PROCESS_FLAG_MUTE) != 0u) == (lost != 0));
            assert(((flags_a & MBE_PROCESS_FLAG_SILENCE) != 0u) == (lost == 0));
            const double frame_peak = fmax(peak(out_a, 160), peak(out_b, 160));
            assert(frame_peak < 4000.0);
            for (int n = 0; n < 160; ++n) {
                const double got = (double)out_b[n] - (double)out_a[n];
                const double bound = (1e-5 * response_peak) + (4.0 * (double)FLT_EPSILON * frame_peak);
                assert(fabs(got - response[(160 * f) + n]) <= bound);
            }
        }
        assert(response_peak > 100.0);
    }
}

/* ---- T3: the state is the caller's ---- */

/* Frames of two streams: speech, a tone over speech, a held tone, lost frames
 * under it, the tone's tail into speech, a mute and its release. */
static void
stream_frames(int which, int i, char d[49]) {
    static const int* const voice[2][2] = {{k_voice_a, k_voice_b}, {k_voice_loud, k_voice_a}};
    if (i == 5 || i == 6) {
        pack_tone(d, which ? 129 : 7, 110);
    } else if (i == 7 || (i >= 11 && i <= 14)) {
        pack(d, k_erasure);
    } else {
        pack(d, voice[which][i & 1]);
    }
}

#define T3_FRAMES 18

/*
 * Two streams interleaved frame by frame in one thread, the comfort-noise
 * generator seeded before each frame (as frame() does), play each frame as the
 * stream decoded alone does, bit for bit; and a stream whose triplet is copied
 * to other storage after any frame and continued from the copy plays as the
 * stream continued in place. Through the 16-bit entry point too.
 */
static void
test_streams_are_independent(void) {
    float alone[2][T3_FRAMES][160], mixed[2][T3_FRAMES][160];
    char d[49];
    for (int w = 0; w < 2; ++w) {
        struct stream st;
        stream_init(&st);
        for (int i = 0; i < T3_FRAMES; ++i) {
            stream_frames(w, i, d);
            (void)frame(&st, d, alone[w][i]);
        }
    }
    struct stream both[2];
    stream_init(&both[0]);
    stream_init(&both[1]);
    for (int i = 0; i < T3_FRAMES; ++i) {
        for (int w = 0; w < 2; ++w) {
            stream_frames(w, i, d);
            (void)frame(&both[w], d, mixed[w][i]);
        }
    }
    for (int w = 0; w < 2; ++w) {
        for (int i = 0; i < T3_FRAMES; ++i) {
            assert(same_samples(alone[w][i], mixed[w][i], 160));
        }
    }
    for (int split = 1; split < T3_FRAMES; ++split) {
        struct stream st, copy;
        float out[160];
        stream_init(&st);
        for (int i = 0; i < T3_FRAMES; ++i) {
            if (i == split) {
                memcpy(&copy, &st, sizeof(copy));
                memset(&st, 0xA5, sizeof(st));
            }
            stream_frames(0, i, d);
            (void)frame((i >= split) ? &copy : &st, d, out);
            assert(same_samples(out, alone[0][i], 160));
        }
    }
    /* The 16-bit entry point: each frame the rounding of the float one's. */
    struct stream st;
    stream_init(&st);
    for (int i = 0; i < T3_FRAMES; ++i) {
        short pcm[160], want[160];
        stream_frames(1, i, d);
        mbe_setThreadRngSeed(K_SEED);
        const int rc = mbe_processAmbe2450Data(pcm, NULL, d, &st.s[0], &st.s[1], &st.s[2]);
        assert(rc >= 0);
        (void)rc;
        mbe_floattoshort_nearest(alone[1][i], want);
        assert(memcmp(pcm, want, sizeof(pcm)) == 0);
    }
}

/* ---- T4: the reader ---- */

/* A marked state holding the six floats given. */
static void
forged(mbe_parms* mp, const uint32_t words[6]) {
    mbe_parms prev, cur;
    mbe_initMbeParms(&cur, &prev, mp);
    mbe_subframe_state_mark(mp);
    for (int i = 0; i < 6; ++i) {
        mp->noiseOverlap[MBE_HIGHPASS_SLOT + i] = float_of_bits(words[i]);
    }
}

/* All three delays +0, by their bits. */
static int
reads_zero(const struct mbe_ambe2450_highpass* st) {
    return same_double(st->s1, 0.0) && same_double(st->z1, 0.0) && same_double(st->z2, 0.0);
}

/*
 * The reader, on forged states: a NaN, an infinity or a hi past its bound in
 * any of the six floats, a lo larger than a unit in the last place of its hi
 * (what the writer leaves in any rounding mode), or a lo beside a hi of 0, and
 * every delay reads as zero (the filter restarts); -0 and a subnormal read as
 * +0 on their own, the others kept; the bounds themselves (each hi at its
 * MBE_HIGHPASS_*_BOUND_BITS, from the input bound; a lo of exactly a unit in
 * the last place of its hi) are read as stored, one ulp past each not, nor
 * FLT_MAX; and a state without the
 * subframe mark reads as zero whatever it holds. Through the processor, a
 * forged tuple plays as zero delays: the same output as a stream whose slots
 * hold zeros.
 */
static void
test_reader(void) {
    mbe_parms mp;
    struct mbe_ambe2450_highpass st;
    /* hi 1.0 (0x3F800000) takes a lo of at most 2^-24 (0x33800000). */
    const uint32_t good[6] = {0x3F800000u, 0x33800000u, 0xC2C80000u, 0x00000000u, 0x447A0000u, 0xB0000000u};
    forged(&mp, good);
    mbe_ambe2450_highpass_read(&mp, &st);
    assert(same_double(st.s1, 1.0 + (double)float_of_bits(0x33800000u)));
    assert(same_double(st.z1, -100.0));
    assert(same_double(st.z2, 1000.0 + (double)float_of_bits(0xB0000000u)));
    static const uint32_t bad[] = {0x7FC00000u, 0xFFC00000u, 0x7F800000u, 0xFF800000u, 0x7FA00000u};
    for (size_t k = 0; k < sizeof(bad) / sizeof(bad[0]); ++k) {
        for (int i = 0; i < 6; ++i) {
            uint32_t words[6];
            memcpy(words, good, sizeof(words));
            words[i] = bad[k];
            forged(&mp, words);
            mbe_ambe2450_highpass_read(&mp, &st);
            assert(reads_zero(&st));
        }
    }
    /* The bounds, derived again: each delay's sum of magnitudes of its
     * response to a unit input (200,000 samples, in double), times the input
     * bound 2^100 and 1 + 2^-20, rounded up to float. */
    {
        double sums[3] = {0.0, 0.0, 0.0}, s1 = 0.0, z1 = 0.0, z2 = 0.0;
        for (int n = 0; n < 200000; ++n) {
            const double x = (n == 0) ? 1.0 : 0.0;
            const double y1 = (MBE_HIGHPASS_B10 * x) + s1;
            s1 = (-MBE_HIGHPASS_B10 * x) - (MBE_HIGHPASS_A11 * y1);
            const double y2 = (MBE_HIGHPASS_B20 * y1) + z1;
            z1 = (-2.0 * MBE_HIGHPASS_B20 * y1) - (MBE_HIGHPASS_A21 * y2) + z2;
            z2 = (MBE_HIGHPASS_B20 * y1) - (MBE_HIGHPASS_A22 * y2);
            sums[0] += fabs(s1);
            sums[1] += fabs(z1);
            sums[2] += fabs(z2);
        }
        static const uint32_t macros[3] = {MBE_HIGHPASS_S1_BOUND_BITS, MBE_HIGHPASS_Z1_BOUND_BITS,
                                           MBE_HIGHPASS_Z2_BOUND_BITS};
        for (int i = 0; i < 3; ++i) {
            const double v = sums[i] * X_BOUND * (1.0 + 0x1p-20);
            float f = (float)v;
            if ((double)f < v) {
                f = nextafterf(f, INFINITY);
            }
            assert(bits_of(f) == macros[i]);
        }
        assert(bits_of((float)X_BOUND) == MBE_HIGHPASS_INPUT_BOUND_BITS);
    }
    /* Bounds: s1's hi, z1's and z2's. */
    static const uint32_t bound[3] = {MBE_HIGHPASS_S1_BOUND_BITS, MBE_HIGHPASS_Z1_BOUND_BITS,
                                      MBE_HIGHPASS_Z2_BOUND_BITS};
    for (int sign = 0; sign < 2; ++sign) {
        const uint32_t s = sign ? 0x80000000u : 0u;
        uint32_t words[6] = {bound[0] | s, 0u, bound[1] | s, 0u, bound[2] | s, 0u};
        forged(&mp, words);
        mbe_ambe2450_highpass_read(&mp, &st);
        assert(same_double(st.s1, (double)float_of_bits(bound[0] | s))
               && same_double(st.z1, (double)float_of_bits(bound[1] | s))
               && same_double(st.z2, (double)float_of_bits(bound[2] | s)));
        for (int i = 0; i < 3; ++i) {
            const size_t hi_at = 2u * (size_t)i;
            const uint32_t kept = words[hi_at];
            words[hi_at] = (bound[i] + 1u) | s;
            forged(&mp, words);
            mbe_ambe2450_highpass_read(&mp, &st);
            assert(reads_zero(&st));
            words[hi_at] = 0x7F7FFFFFu | s; /* FLT_MAX */
            forged(&mp, words);
            mbe_ambe2450_highpass_read(&mp, &st);
            assert(reads_zero(&st));
            words[hi_at] = kept;
        }
    }
    /* A lo of a unit in the last place of its hi (2^-23 beside 1.0) is taken,
     * one past it is not; a lo beside a 0 hi is not. */
    for (int i = 0; i < 3; ++i) {
        uint32_t words[6];
        memcpy(words, good, sizeof(words));
        const size_t hi_at = 2u * (size_t)i;
        words[hi_at] = 0x3F800000u;
        words[hi_at + 1u] = 0xB4000000u;
        forged(&mp, words);
        mbe_ambe2450_highpass_read(&mp, &st);
        assert(!reads_zero(&st));
        words[hi_at + 1u] = 0x34000001u;
        forged(&mp, words);
        mbe_ambe2450_highpass_read(&mp, &st);
        assert(reads_zero(&st));
        words[hi_at] = 0u;
        words[hi_at + 1u] = 0x3F800000u;
        forged(&mp, words);
        mbe_ambe2450_highpass_read(&mp, &st);
        assert(reads_zero(&st));
    }
    /* -0 and a subnormal, each alone: +0 there, the others kept. */
    static const uint32_t zeroish[3] = {0x80000000u, 0x00000001u, 0x807FFFFFu};
    for (int k = 0; k < 3; ++k) {
        for (int i = 0; i < 6; ++i) {
            uint32_t words[6];
            memcpy(words, good, sizeof(words));
            if ((i & 1) == 0) {
                words[i + 1] = 0u; /* a hi of 0 takes no lo */
            }
            words[i] = zeroish[k];
            forged(&mp, words);
            mbe_ambe2450_highpass_read(&mp, &st);
            double want[3];
            for (int j = 0; j < 3; ++j) {
                const size_t hi_at = 2u * (size_t)j;
                const uint32_t hi = (2 * j == i) ? 0u : words[hi_at];
                const uint32_t lo = (2 * j + 1 == i) ? 0u : words[hi_at + 1u];
                want[j] = (double)float_of_bits(hi) + (double)float_of_bits(lo);
            }
            assert(same_double(st.s1, want[0]) && same_double(st.z1, want[1]) && same_double(st.z2, want[2]));
        }
    }
    /* No mark: zero, whatever the slots hold. */
    forged(&mp, good);
    mp.noiseOverlap[MBE_SUBFRAME_STATE_SLOT] = 0.0f;
    mbe_ambe2450_highpass_read(&mp, &st);
    assert(reads_zero(&st));

    /* Through the processor: a forged tuple plays as zero delays. */
    struct stream clean, forged_stream;
    float out_clean[160], out_forged[160];
    stream_to_tail(&clean, 0);
    for (int i = 0; i < 6; ++i) {
        clean.s[2].noiseOverlap[MBE_HIGHPASS_SLOT + i] = 0.0f;
    }
    forged_stream = clean;
    forged_stream.s[2].noiseOverlap[MBE_HIGHPASS_SLOT + 3] = float_of_bits(0x7FC00000u);
    forged_stream.s[2].noiseOverlap[MBE_HIGHPASS_SLOT] = 1.0e30f;
    (void)frame_b(&clean, k_voice_b, out_clean);
    (void)frame_b(&forged_stream, k_voice_b, out_forged);
    assert(same_samples(out_clean, out_forged, 160));
    assert(same_parms(&clean.s[2], &forged_stream.s[2]));
}

/* ---- T5: one limiter, after the filter ---- */

/* The frame `d` as the processor renders it from `before` before the filter
 * and the limit: decoded against the history, enhanced, smoothed with the
 * frame's error accounting, rendered unlimited (the library's synthesis, as
 * the processor calls it for a heard voice frame after a heard one). */
static void
voice_rendering(float out[160], const struct stream* before, const char d[49]) {
    mbe_parms cur = before->s[0], prev = before->s[1], enh = before->s[2];
    cur.mutingThreshold = MBE_MUTING_THRESHOLD_AMBE;
    cur.errorCountTotal = 0;
    cur.errorCount4 = 0;
    cur.errorRate = 0.95f * prev.errorRate;
    cur.repeatCount = 0;
    cur.Vl[0] = 0;
    const int kind = mbe_decodeAmbe2450Parms(d, &cur, &prev);
    assert(kind == MBE_AMBE2450_FRAME_VOICE);
    (void)kind;
    const float rm0 = mbe_spectralAmpEnhanceWithRm0(&cur, MBE_HIGH_BAND_GAIN_AMBE2450);
    enh.Vl[0] = 0;
    mbe_synthesizeSpeechWithPreEnhRm0Startf(out, &cur, &enh, rm0, MBE_MUTE_NOISE_SPEC,
                                            MBE_VOICED_SYNTHESIS_DVSI_AMBE2450, MBE_AMPLITUDE_LIMIT_NONE,
                                            MBE_SYNTHESIS_CONTINUES, MBE_OUTPUT_UNLIMITED);
}

/* Whether a float lies past int16 full scale on the float scale. */
static int
past_full_scale(float x) {
    return x > 4681.0f || x < -4681.14306640625f;
}

/* int16 full scale on the float scale, as the rate-33 path limits. */
static float
full_scale(float x) {
    const float upper = 4681.0f, lower = -4681.14306640625f;
    return (x > upper) ? upper : ((x < lower) ? lower : x);
}

/*
 * An overloading voice frame (loud frames running past full scale): its
 * float output is its unlimited rendering through the filter from the
 * stream's state, then limited (the library's filter, whose own tests are
 * above, and the test's limit), within 1e-5 of the frame's peak; somewhere
 * it differs by more than 100 from the rendering limited first and filtered
 * after, and at least one sample sits exactly at full scale. The 16-bit entry
 * point on a twin stream gives the rounding of the float output. A tone that
 * goes on at AD 127, past full scale: the tone unlimited added after the
 * filter's ringing, limited, so that its peaks sit at full scale exactly.
 */
static void
test_one_limiter(void) {
    char loud[49], tone[49];
    pack(loud, k_voice_loud);
    struct stream st;
    float out[160];
    stream_init(&st);
    for (int i = 0; i < 12; ++i) {
        (void)frame(&st, loud, out);
    }
    const struct stream before = st;
    float x[160], want[160], other[160];
    voice_rendering(x, &before, loud);
    assert(peak(x, 160) > 1.1 * 4681.0);
    struct mbe_ambe2450_highpass state;
    mbe_ambe2450_highpass_read(&before.s[2], &state);
    struct mbe_ambe2450_highpass other_state = state;
    memcpy(want, x, sizeof(want));
    mbe_ambe2450_highpass_run(want, 160, &state);
    for (int n = 0; n < 160; ++n) {
        other[n] = full_scale(x[n]);
    }
    mbe_ambe2450_highpass_run(other, 160, &other_state);
    int apart = 0, at_limit = 0;
    for (int n = 0; n < 160; ++n) {
        apart |= fabsf(full_scale(want[n]) - full_scale(other[n])) > 100.0f;
        want[n] = full_scale(want[n]);
    }
    struct stream twin = st;
    (void)frame(&st, loud, out);
    for (int n = 0; n < 160; ++n) {
        assert(fabs((double)out[n] - (double)want[n]) <= 1e-5 * 4681.0);
        at_limit += bits_of(out[n]) == bits_of(4681.0f) || bits_of(out[n]) == bits_of(-4681.14306640625f);
    }
    assert(apart && at_limit > 0);
    short pcm[160], rounded[160];
    mbe_setThreadRngSeed(K_SEED);
    const int rc = mbe_processAmbe2450Data(pcm, NULL, loud, &twin.s[0], &twin.s[1], &twin.s[2]);
    assert(rc >= 0);
    (void)rc;
    mbe_floattoshort_nearest(out, rounded);
    assert(memcmp(pcm, rounded, sizeof(pcm)) == 0);

    /* A continuing tone at full scale. */
    pack_tone(tone, 129, 127);
    (void)frame(&st, tone, out);
    for (int f = 0; f < 2; ++f) {
        const struct stream at = st;
        mbe_parms phases = at.s[0];
        float tone_out[160], ring[160] = {0.0f};
        mbe_renderToneAmbe2450f(tone_out, &phases, 129, 127, MBE_OUTPUT_UNLIMITED);
        mbe_ambe2450_highpass_read(&at.s[2], &state);
        mbe_ambe2450_highpass_run(ring, 160, &state);
        (void)frame(&st, tone, out);
        int overrange = 0, at_rail = 0;
        for (int n = 0; n < 160; ++n) {
            const float sum = ring[n] + tone_out[n];
            assert(fabs((double)out[n] - (double)full_scale(sum)) <= 1e-5 * 4681.0);
            overrange += past_full_scale(tone_out[n]);
            at_rail += bits_of(out[n]) == bits_of(4681.0f) || bits_of(out[n]) == bits_of(-4681.14306640625f);
        }
#ifdef MBELIB_TEST_NOTONES
        /* Without tones the frame is the filter's ringing alone, far under full scale. */
        assert(overrange == 0 && at_rail == 0 && peak(tone_out, 160) == 0.0);
#else
        /* AD 127 runs past full scale: the frame's samples there are the rail itself. */
        assert(overrange > 0 && at_rail > 0);
#endif
        (void)overrange;
        (void)at_rail;
    }
}

/*
 * A rate-33 call the library rejects (a bit that is not 0 or 1, a NULL
 * state) leaves the triplet as it was, bit for bit, and a D-STAR call after it
 * plays as that call in a stream that never made it: a loud D-STAR tone, past
 * full scale, limited by its path. Nothing of the rejected call reaches the
 * next call of any codec.
 */
static void
test_rejected_call(void) {
    struct stream st;
    float out[160];
    stream_to_tail(&st, 0);
    char bad[49];
    pack(bad, k_voice_a);
    bad[10] = 2;
    const struct stream kept = st;
    mbe_process_result result;
    mbe_initProcessResult(&result);
    const int rc_bits = mbe_processAmbe2450Dataf(out, &result, bad, &st.s[0], &st.s[1], &st.s[2]);
    const int rc_args = mbe_processAmbe2450Dataf(out, NULL, bad, &st.s[0], NULL, &st.s[2]);
    assert(rc_bits == MBE_STATUS_INVALID_BITS && rc_args == MBE_STATUS_INVALID_ARGUMENT);
    (void)rc_bits;
    (void)rc_args;
    for (int i = 0; i < 3; ++i) {
        assert(same_parms(&st.s[i], &kept.s[i]));
    }
    char dstar[49];
    memset(dstar, 0, sizeof(dstar));
    for (int i = 0; i < 6; ++i) {
        dstar[i] = (char)((126 >> (6 - i)) & 1);
    }
    dstar[48] = 0;
    mbe_ambe2400_set_tone_index(dstar, 129);
    mbe_tone_dstar_set_volume(dstar, 255);
    float with[160], without[160];
    struct stream d1, d2;
    stream_init(&d1);
    stream_init(&d2);
    mbe_process_result r1, r2;
    mbe_initProcessResult(&r1);
    mbe_initProcessResult(&r2);
    /* The D-STAR call after a rate-33 call that succeeded, then after one
     * rejected. */
    st = kept;
    (void)frame_b(&st, k_voice_a, out);
    const int rc_without = mbe_processAmbe2400Dataf(without, &r2, dstar, &d2.s[0], &d2.s[1], &d2.s[2]);
    const int rc_rejected = mbe_processAmbe2450Dataf(out, NULL, bad, &st.s[0], &st.s[1], &st.s[2]);
    const int rc_with = mbe_processAmbe2400Dataf(with, &r1, dstar, &d1.s[0], &d1.s[1], &d1.s[2]);
    assert(rc_without >= 0 && rc_rejected == MBE_STATUS_INVALID_BITS && rc_with >= 0);
    (void)rc_without;
    (void)rc_rejected;
    (void)rc_with;
    assert((r1.flags & MBE_PROCESS_FLAG_TONE) != 0u);
    assert(same_samples(with, without, 160));
    assert(peak(with, 160) <= 4681.15);
}

/* ---- the state from a fresh stream through tones ---- */

/*
 * reset -> tone -> tone: a stream's first frame a tone leaves the filter's
 * delays in a state that had no subframe mark (the writer marks it, its
 * overlap buffers cleared), and the second tone frame reads them: its output
 * is the tone over the ringing of what the first frame played, as a stream
 * whose delays are those the first frame left plays it.
 */
static void
test_tones_from_reset(void) {
    char tone[49];
    pack_tone(tone, 46, 100);
    struct stream st;
    float first[160], second[160];
    stream_init(&st);
    assert(!mbe_subframe_state_is_marked(&st.s[2]));
    (void)frame(&st, tone, first);
    assert(mbe_subframe_state_is_marked(&st.s[2]));
    struct mbe_ambe2450_highpass left;
    mbe_ambe2450_highpass_read(&st.s[2], &left);
    assert(!reads_zero(&left));
    const struct stream at = st;
    (void)frame(&st, tone, second);
    mbe_parms phases = at.s[0];
    float want[160], ring[160] = {0.0f};
    mbe_renderToneAmbe2450f(want, &phases, 46, 100, MBE_OUTPUT_UNLIMITED);
    mbe_ambe2450_highpass_run(ring, 160, &left);
    double ring_peak = 0.0;
    for (int n = 0; n < 160; ++n) {
        assert(fabs((double)second[n] - (double)full_scale(want[n] + ring[n])) <= 1e-5 * 4681.0);
        ring_peak = running_max(ring_peak, fabs((double)ring[n]));
    }
    /* A twin whose delays were lost (zeroed) plays the second frame otherwise. */
    struct stream lost = at;
    float lost_out[160];
    for (int i = 0; i < MBE_HIGHPASS_SLOTS; ++i) {
        lost.s[2].noiseOverlap[MBE_HIGHPASS_SLOT + i] = 0.0f;
    }
    (void)frame(&lost, tone, lost_out);
    assert(!same_samples(second, lost_out, 160));
    printf("reset, tone, tone: the second tone frame over a ringing of %.3g kept from the first\n", ring_peak);
}

/*
 * A state the writer marks has its overlap cleared first: a caller's
 * previousUw in a state with no subframe mark is no subframe's tail, and must
 * not play once the mark makes it readable. A last frame whose harmonic count
 * the synthesis does not take (0) leaves the frame unrendered, and the stream's
 * last synthesized frame becomes the frame's model with the caller's overlap,
 * unmarked; the writer marks it, its previousUw and noiseOverlap cleared but
 * for the mark and the delays (a caller's pulse count, phase and tracker in
 * noiseOverlap included). The frame after it plays as the same stream whose
 * overlap held zeros, bit for bit.
 */
static void
test_adoption_clears_the_overlap(void) {
    char voice[49];
    pack(voice, k_voice_a);
    float out[2][2][160];
    for (int junk = 0; junk < 2; ++junk) {
        struct stream st;
        stream_init(&st);
        st.s[1].mutingThreshold = MBE_MUTING_THRESHOLD_AMBE;
        st.s[2].mutingThreshold = MBE_MUTING_THRESHOLD_AMBE;
        st.s[2].L = 0;
        for (int n = 0; n < 256; ++n) {
            st.s[0].previousUw[n] = junk ? 3000.0f : 0.0f;
        }
        /* A caller's values in the rest of the array, which the mark would
         * make readable as a pulse count, a phase, the pulsed state and the
         * low cut's tracker: 3 pulses, phase 0.5, a tracker of 150 Hz. */
        for (int k = 0; k < 95; ++k) {
            st.s[0].noiseOverlap[k] = junk ? ((k == 0) ? 3.0f : ((k == MBE_PULSE_PHASE_SLOT) ? 0.5f : 150.0f)) : 0.0f;
        }
        assert(!mbe_subframe_state_is_marked(&st.s[0]) && !mbe_subframe_state_is_marked(&st.s[2]));
        (void)frame(&st, voice, out[junk][0]);
        assert(mbe_subframe_state_is_marked(&st.s[2]));
        for (int n = 0; n < 256; ++n) {
            assert(bits_of(st.s[2].previousUw[n]) == 0u);
        }
        for (int k = 0; k < 95; ++k) {
            assert(bits_of(st.s[2].noiseOverlap[k]) == 0u || (k >= MBE_HIGHPASS_SLOT && k < MBE_HIGHPASS_SLOT + 6));
        }
        (void)frame(&st, voice, out[junk][1]);
    }
    assert(same_samples(out[0][0], out[1][0], 160));
    assert(same_samples(out[0][1], out[1][1], 160));
    assert(peak(out[0][1], 160) > 1.0);
}

/* The rounding modes this configuration defines (FE_TONEAREST always; the
 * three directed ones where <fenv.h> has them). */
static const int k_modes[] = {
    FE_TONEAREST,
#ifdef FE_UPWARD
    FE_UPWARD,
#endif
#ifdef FE_DOWNWARD
    FE_DOWNWARD,
#endif
#ifdef FE_TOWARDZERO
    FE_TOWARDZERO,
#endif
};
#define K_MODES ((int)(sizeof(k_modes) / sizeof(k_modes[0])))

/* Whether all four modes are defined: then each must be one that can be set. */
#if defined(FE_UPWARD) && defined(FE_DOWNWARD) && defined(FE_TOWARDZERO)
#define ALL_FOUR_MODES 1
#else
#define ALL_FOUR_MODES 0
#endif

/* Run `x` (count samples, as floats) from `from`, write the state to a fresh
 * parameter set and read it back: whether the read gives hi + lo within 2^-45
 * of each delay (not the reader's reset). */
static int
round_trip(const float* x, int count, struct mbe_ambe2450_highpass* state) {
    float y[160];
    memcpy(y, x, (size_t)count * sizeof(float));
    mbe_ambe2450_highpass_run(y, count, state);
    mbe_parms cur, prev, enh;
    mbe_initMbeParms(&cur, &prev, &enh);
    mbe_ambe2450_highpass_write(&enh, state);
    struct mbe_ambe2450_highpass reread;
    mbe_ambe2450_highpass_read(&enh, &reread);
    const int finite = fabs(state->s1) <= DBL_MAX && fabs(state->z1) <= DBL_MAX && fabs(state->z2) <= DBL_MAX;
    return finite && !reads_zero(&reread) && fabs(reread.s1 - state->s1) <= 0x1p-45 * fabs(state->s1)
           && fabs(reread.z1 - state->z1) <= 0x1p-45 * fabs(state->z1)
           && fabs(reread.z2 - state->z2) <= 0x1p-45 * fabs(state->z2);
}

/*
 * The delays round-trip through a parameter set in every rounding mode that
 * can be set (all four where <fenv.h> defines them all, each then required to
 * be settable): hi rounded up, down or toward zero leaves a lo of up to a
 * whole unit in the last place of hi, which the reader takes, and the
 * reader's bounds lie outward of every delay a bounded input can leave.
 * Directly: a frame of signed speech-like input from rest; two blocks of 160
 * samples at -FLT_MAX and two at +FLT_MAX (each the input bound), written and
 * read back after each; and the input that maximizes z1 at the frame's end
 * (the input bound signed as z1's impulse response, reversed), written and
 * read back. Through the processor: eight voice frames under the mode, each
 * leaving delays the reader takes, not zero.
 */
static void
test_rounding_modes(void) {
    /* z1's response to a unit input, for the maximizing input. */
    double gz1[160];
    {
        double s1 = 0.0, z1 = 0.0, z2 = 0.0;
        for (int n = 0; n < 160; ++n) {
            const double x = (n == 0) ? 1.0 : 0.0;
            const double y1 = (MBE_HIGHPASS_B10 * x) + s1;
            s1 = (-MBE_HIGHPASS_B10 * x) - (MBE_HIGHPASS_A11 * y1);
            const double y2 = (MBE_HIGHPASS_B20 * y1) + z1;
            z1 = (-2.0 * MBE_HIGHPASS_B20 * y1) - (MBE_HIGHPASS_A21 * y2) + z2;
            z2 = (MBE_HIGHPASS_B20 * y1) - (MBE_HIGHPASS_A22 * y2);
            gz1[n] = z1;
        }
    }
    float speech[160], low[160], high[160], zmax[160];
    double gain = 0.0;
    for (int n = 0; n < 160; ++n) {
        speech[n] = (float)(1500.0 * sin(0.37 * n) + 900.0 * sin(0.011 * n * n) - 300.0);
        low[n] = -FLT_MAX;
        high[n] = FLT_MAX;
        zmax[n] = (gz1[159 - n] < 0.0) ? -FLT_MAX : FLT_MAX;
        gain += fabs(gz1[n]);
    }
    int set_count = 0;
    for (int m = 0; m < K_MODES; ++m) {
        const int saved = fegetround();
        if (fesetround(k_modes[m]) != 0) {
            continue;
        }
        ++set_count;
        int ok = 1;
        struct mbe_ambe2450_highpass state = {0.0, 0.0, 0.0};
        ok &= round_trip(speech, 160, &state);
        struct mbe_ambe2450_highpass down = {0.0, 0.0, 0.0}, up = {0.0, 0.0, 0.0}, zs = {0.0, 0.0, 0.0};
        ok &= round_trip(low, 160, &down);
        ok &= round_trip(low, 160, &down);
        ok &= round_trip(high, 160, &up);
        ok &= round_trip(high, 160, &up);
        ok &= round_trip(zmax, 160, &zs);
        /* The maximizing input takes z1 to its 160-sample sum times the bound. */
        ok &= fabs(zs.z1 / (gain * X_BOUND) - 1.0) < 1e-9;
        struct stream st;
        stream_init(&st);
        int kept = 0;
        for (int f = 0; f < 8; ++f) {
            float out[160];
            struct mbe_ambe2450_highpass left;
            (void)frame_b(&st, (f & 1) ? k_voice_b : k_voice_a, out);
            mbe_ambe2450_highpass_read(&st.s[2], &left);
            kept += !reads_zero(&left);
        }
        const int restored = fesetround(saved);
        assert(restored == 0);
        (void)restored;
        assert(ok && kept == 8);
        (void)ok;
        (void)kept;
    }
    assert(set_count == K_MODES || !ALL_FOUR_MODES);
    assert(set_count >= 1);
    (void)set_count;
}

/* Whether all 160 samples are finite and within full scale. */
static int
finite_and_limited(const float* out) {
    for (int n = 0; n < 160; ++n) {
        if ((bits_of(out[n]) & 0x7FFFFFFFu) >= 0x7F800000u || past_full_scale(out[n])) {
            return 0;
        }
    }
    return 1;
}

/*
 * The one input bound. Directly: a sample that is a NaN plays as 0, one past
 * the bound (FLT_MAX, an infinity, the bound's next float) as the bound of its
 * sign, the bound itself as it is: outputs and delays bit for bit those of the
 * input so taken. The largest state the reader accepts (s1 0, z1 and z2 at
 * their bounds) rings with no input within the oracle's free response
 * (finite, its peak 19.10 times the common bound at sample 20). Through the
 * public float entry point, under rounding upward where it can be set: a
 * caller's overlap of FLT_MAX (previousUw 128..207 after five all-zero
 * frames, which the synthesis's sum takes to infinity) gives a finite, limited
 * frame and finite delays the reader takes; the largest accepted tuple under
 * a continuing ID-129 tone at full level gives a finite, limited frame, and
 * raises no overflow where the build keeps the flags.
 */
static void
test_input_bound(void) {
    static const struct {
        uint32_t in, as;
    } cases[] = {
        {0x7FC00000u, 0x00000000u}, {0xFFC00000u, 0x00000000u}, {0x7F800001u, 0x00000000u}, {0x7F7FFFFFu, 0x71800000u},
        {0xFF7FFFFFu, 0xF1800000u}, {0x7F800000u, 0x71800000u}, {0xFF800000u, 0xF1800000u}, {0x71800001u, 0x71800000u},
        {0x71800000u, 0x71800000u}, {0xF1800000u, 0xF1800000u}, {0x447A0000u, 0x447A0000u},
    };

    for (size_t k = 0; k < sizeof(cases) / sizeof(cases[0]); ++k) {
        float a[160] = {0.0f}, b[160] = {0.0f};
        a[3] = float_of_bits(cases[k].in);
        b[3] = float_of_bits(cases[k].as);
        struct mbe_ambe2450_highpass sa = {0.0, 0.0, 0.0}, sb = {0.0, 0.0, 0.0};
        mbe_ambe2450_highpass_run(a, 160, &sa);
        mbe_ambe2450_highpass_run(b, 160, &sb);
        assert(same_samples(a, b, 160) && same_double(sa.s1, sb.s1) && same_double(sa.z1, sb.z1)
               && same_double(sa.z2, sb.z2));
    }
    /* The largest accepted state, no input, against the oracle. */
    const double zb1 = (double)float_of_bits(MBE_HIGHPASS_Z1_BOUND_BITS);
    const double zb2 = (double)float_of_bits(MBE_HIGHPASS_Z2_BOUND_BITS);
    struct mbe_ambe2450_highpass edge = {0.0, zb1, zb2};
    float y[160] = {0.0f};
    mbe_ambe2450_highpass_run(y, 160, &edge);
    double want[160];
    free_response(0.0, zb1, zb2, want, 160);
    int at = 0;
    for (int n = 0; n < 160; ++n) {
        assert(fabs((double)y[n] - want[n]) <= 1e-6 * fabs(want[n]) + 1e-6 * zb1);
        at = (fabs(want[n]) > fabs(want[at])) ? n : at;
    }
    assert(at == 20 && fabs(want[at] / (0.5 * (zb1 + zb2)) - 19.10) < 0.02);
    (void)at;

#ifdef FE_UPWARD
    const int saved = fegetround();
    if (fesetround(FE_UPWARD) == 0) {
        float out[160];
        char zeros[49] = {0};
        struct stream st;
        stream_init(&st);
        for (int f = 0; f < 5; ++f) {
            (void)frame(&st, zeros, out);
        }
        for (int n = 128; n < 208; ++n) {
            st.s[2].previousUw[n] = FLT_MAX;
        }
        (void)frame(&st, zeros, out);
        struct mbe_ambe2450_highpass left;
        mbe_ambe2450_highpass_read(&st.s[2], &left);
        const int overlap_ok = finite_and_limited(out) && !reads_zero(&left);

        char tone[49];
        pack_tone(tone, 129, 127);
        stream_init(&st);
        (void)frame(&st, tone, out);
        const uint32_t words[6] = {0u, 0u, MBE_HIGHPASS_Z1_BOUND_BITS, 0u, MBE_HIGHPASS_Z2_BOUND_BITS, 0u};
        for (int i = 0; i < 6; ++i) {
            st.s[2].noiseOverlap[MBE_HIGHPASS_SLOT + i] = float_of_bits(words[i]);
        }
#ifdef MBELIB_TEST_FENV_FLAGS
        (void)feclearexcept(FE_ALL_EXCEPT);
#endif
        (void)frame(&st, tone, out);
#ifdef MBELIB_TEST_FENV_FLAGS
        const int overflowed = fetestexcept(FE_OVERFLOW) != 0;
#else
        const int overflowed = 0;
#endif
        const int tone_ok = finite_and_limited(out);
        const int restored = fesetround(saved);
        assert(restored == 0 && overlap_ok && tone_ok && !overflowed);
        (void)restored;
        (void)overlap_ok;
        (void)tone_ok;
        (void)overflowed;
    }
#endif
}

/*
 * A stream that changes codec between rate-33 frames: twelve loud rate-33
 * voice frames, four erasures (three repeats and the repeat limit's mute), a
 * D-STAR tone frame on the same triplet (which, after the repeat limit, plays
 * the tone over no speech and stores no frame), then rate-33 voice again. The
 * rate-33 frame plays as the same stream whose delays were cleared before it:
 * the filter does not ring out what came before the D-STAR frame. The same
 * D-STAR frame on a state with no mark (as the TIA-102.BABA rendering leaves
 * one) leaves its overlap as it was: those slots are no filter's. (P25 and
 * ProVoice: test_imbe_replaces_the_delays().)
 */
static void
test_codec_switch_forgets_the_delays(void) {
    struct stream st;
    float out[160];
    char loud[49], dstar[49];
    pack(loud, k_voice_loud);
    stream_init(&st);
    for (int i = 0; i < 12; ++i) {
        (void)frame(&st, loud, out);
    }
    for (int i = 0; i < 4; ++i) {
        (void)frame_b(&st, k_erasure, out);
    }
    memset(dstar, 0, sizeof(dstar));
    for (int i = 0; i < 6; ++i) {
        dstar[i] = (char)((126 >> (6 - i)) & 1);
    }
    mbe_ambe2400_set_tone_index(dstar, 129);
    mbe_tone_dstar_set_volume(dstar, 200);
    mbe_process_result r;
    mbe_initProcessResult(&r);
    const int rc = mbe_processAmbe2400Dataf(out, &r, dstar, &st.s[0], &st.s[1], &st.s[2]);
    assert(rc >= 0 && (r.flags & MBE_PROCESS_FLAG_TONE) != 0u);
    (void)rc;
    struct stream twin = st;
    for (int i = 0; i < MBE_HIGHPASS_SLOTS; ++i) {
        twin.s[2].noiseOverlap[MBE_HIGHPASS_SLOT + i] = 0.0f;
    }
    {
        struct stream unmarked;
        stream_init(&unmarked);
        for (int i = 0; i < 12; ++i) {
            (void)frame(&unmarked, loud, out);
        }
        for (int i = 0; i < 4; ++i) {
            (void)frame_b(&unmarked, k_erasure, out);
        }
        for (int k = 0; k < 96; ++k) {
            unmarked.s[2].noiseOverlap[k] = 1000.0f + (float)k;
        }
        mbe_initProcessResult(&r);
        const int rc_unmarked =
            mbe_processAmbe2400Dataf(out, &r, dstar, &unmarked.s[0], &unmarked.s[1], &unmarked.s[2]);
        assert(rc_unmarked >= 0 && (r.flags & MBE_PROCESS_FLAG_TONE) != 0u);
        (void)rc_unmarked;
        for (int k = 0; k < 96; ++k) {
            assert(bits_of(unmarked.s[2].noiseOverlap[k]) == bits_of(1000.0f + (float)k));
        }
    }
    float a[160], b[160];
    (void)frame_b(&st, k_voice_a, a);
    (void)frame_b(&twin, k_voice_a, b);
    assert(same_samples(a, b, 160));

    /* A marked tuple the reader rejects (a zero hi beside a normal lo) is no
     * delays: the D-STAR tone leaves it as it was. */
    {
        struct stream marked;
        stream_init(&marked);
        for (int i = 0; i < 12; ++i) {
            (void)frame(&marked, loud, out);
        }
        for (int i = 0; i < 4; ++i) {
            (void)frame_b(&marked, k_erasure, out);
        }
        static const uint32_t invalid[6] = {0u, 0x3F800000u, 0x3F800000u, 0u, 0u, 0u};
        for (int i = 0; i < 6; ++i) {
            marked.s[2].noiseOverlap[MBE_HIGHPASS_SLOT + i] = float_of_bits(invalid[i]);
        }
        assert(mbe_subframe_state_is_marked(&marked.s[2]));
        mbe_initProcessResult(&r);
        const int rc_marked = mbe_processAmbe2400Dataf(out, &r, dstar, &marked.s[0], &marked.s[1], &marked.s[2]);
        assert(rc_marked >= 0 && (r.flags & MBE_PROCESS_FLAG_TONE) != 0u);
        (void)rc_marked;
        for (int i = 0; i < 6; ++i) {
            assert(bits_of(marked.s[2].noiseOverlap[MBE_HIGHPASS_SLOT + i]) == invalid[i]);
        }
    }
}

/*
 * The copy paths: a rate-33 state whose last synthesized frame is copied into
 * a distinct cur_mp, that frame's L then set to 0, and an all-zero frame of
 * D-STAR, P25 or ProVoice parameter bits: the synthesis core renders nothing
 * and the call copies cur_mp, delays and all, into the last synthesized
 * frame; the call still leaves no delays the reader takes, and the next
 * rate-33 frame plays as its twin whose slots were cleared. A rejected call
 * (a bit of 2) leaves all three states as they were, the delays included.
 */
static void
test_copy_paths_forget_the_delays(void) {
    for (int codec = 0; codec < 3; ++codec) {
        for (int reject = 0; reject < 2; ++reject) {
            struct stream st;
            stream_to_tail(&st, 0);
            st.s[0] = st.s[2];
            st.s[2].L = 0;
            struct mbe_ambe2450_highpass left;
            mbe_ambe2450_highpass_read(&st.s[2], &left);
            assert(!reads_zero(&left));
            const struct stream before = st;
            char d49[49] = {0};
            char d88[88] = {0};
            if (reject) {
                d49[5] = 2;
                d88[5] = 2;
            }
            float out[160];
            mbe_process_result r;
            mbe_initProcessResult(&r);
            if (codec == 2) {
                r.flags |= MBE_PROCESS_FLAG_PROVOICE;
            }
            const int rc = (codec == 0) ? mbe_processAmbe2400Dataf(out, &r, d49, &st.s[0], &st.s[1], &st.s[2])
                                        : mbe_processImbe4400Dataf(out, &r, d88, &st.s[0], &st.s[1], &st.s[2]);
            if (reject) {
                assert(rc < 0);
                assert(same_parms(&before.s[0], &st.s[0]) && same_parms(&before.s[1], &st.s[1])
                       && same_parms(&before.s[2], &st.s[2]));
                continue;
            }
            assert(rc >= 0);
            mbe_ambe2450_highpass_read(&st.s[2], &left);
            assert(reads_zero(&left));
            struct stream twin = st;
            for (int i = 0; i < MBE_HIGHPASS_SLOTS; ++i) {
                twin.s[2].noiseOverlap[MBE_HIGHPASS_SLOT + i] = 0.0f;
            }
            float a[160], b[160];
            (void)frame_b(&st, k_voice_a, a);
            (void)frame_b(&twin, k_voice_a, b);
            assert(same_samples(a, b, 160));
        }
    }
}

/* The P25 and ProVoice entry points, by number: the IMBE 4400 data path
 * (float, short) as P25 and as ProVoice, the 7200x4400 frame paths (hard and
 * soft, float and short) and the 7100x4400 frame paths (likewise). */
enum {
    IMBE_DATAF,
    IMBE_DATA,
    PV_DATAF,
    PV_DATA,
    P25_FRAMEF,
    P25_FRAME,
    P25_SOFTF,
    P25_SOFT,
    PV_FRAMEF,
    PV_FRAME,
    PV_SOFTF,
    PV_SOFT,
    IMBE_ENTRIES
};

/* One call through entry point `entry`: the data paths take `data` (and
 * `total_errors` as the caller's count), the 7200x4400 frame paths `data`
 * encoded as a frame (`flip` of its bits inverted first, by position), the
 * 7100x4400 frame paths `fr71`; the soft paths each bit at full reliability.
 * With `reject`, one bit of the input (data, frame or soft) is 2. Returns the
 * call's status; the result's flags in *flags. */
static int
imbe_call(int entry, const char data[88], int total_errors, int flip, int reject, const char fr71[7][24],
          struct stream* st, unsigned* flags) {
    float outf[160];
    short outs[160];
    char d[88];
    char fr72[8][23], f71[7][24];
    mbe_soft_bit soft72[8][23], soft71[7][24];
    mbe_process_result r;
    mbe_initProcessResult(&r);
    int rc = 0;
    memcpy(d, data, sizeof(d));
    if (mbe_encodeImbe7200x4400Frame(data, fr72) < 0) {
        return -1000;
    }
    for (int k = 0; k < flip; ++k) {
        const int at = (k * 37) % 184;
        fr72[at / 23][at % 23] = (char)(fr72[at / 23][at % 23] ^ 1);
    }
    memcpy(f71, fr71, sizeof(f71));
    (void)mbe_softBitsFromHard(&fr72[0][0], &soft72[0][0], 184, 255);
    (void)mbe_softBitsFromHard(&f71[0][0], &soft71[0][0], 168, 255);
    if (reject) {
        d[3] = 2;
        fr72[0][3] = 2;
        f71[0][3] = 2;
        soft72[0][3].bit = 2;
        soft71[0][3].bit = 2;
    }
    if (entry <= PV_DATA) {
        r.total_errors = total_errors;
        if (entry >= PV_DATAF) {
            r.flags |= MBE_PROCESS_FLAG_PROVOICE;
        }
    }
    mbe_parms* const s0 = &st->s[0];
    mbe_parms* const s1 = &st->s[1];
    mbe_parms* const s2 = &st->s[2];
    switch (entry) {
        case IMBE_DATAF:
        case PV_DATAF: rc = mbe_processImbe4400Dataf(outf, &r, d, s0, s1, s2); break;
        case IMBE_DATA:
        case PV_DATA: rc = mbe_processImbe4400Data(outs, &r, d, s0, s1, s2); break;
        case P25_FRAMEF: rc = mbe_processImbe7200x4400Framef(outf, &r, (const char (*)[23])fr72, d, s0, s1, s2); break;
        case P25_FRAME: rc = mbe_processImbe7200x4400Frame(outs, &r, (const char (*)[23])fr72, d, s0, s1, s2); break;
        case P25_SOFTF:
            rc = mbe_processImbe7200x4400SoftFramef(outf, &r, (const mbe_soft_bit(*)[23])soft72, d, s0, s1, s2);
            break;
        case P25_SOFT:
            rc = mbe_processImbe7200x4400SoftFrame(outs, &r, (const mbe_soft_bit(*)[23])soft72, d, s0, s1, s2);
            break;
        case PV_FRAMEF: rc = mbe_processImbe7100x4400Framef(outf, &r, (const char (*)[24])f71, d, s0, s1, s2); break;
        case PV_FRAME: rc = mbe_processImbe7100x4400Frame(outs, &r, (const char (*)[24])f71, d, s0, s1, s2); break;
        case PV_SOFTF:
            rc = mbe_processImbe7100x4400SoftFramef(outf, &r, (const mbe_soft_bit(*)[24])soft71, d, s0, s1, s2);
            break;
        default:
            rc = mbe_processImbe7100x4400SoftFrame(outs, &r, (const mbe_soft_bit(*)[24])soft71, d, s0, s1, s2);
            break;
    }
    *flags = r.flags;
    return rc;
}

/* A P25 tone frame (two harmonics of pitch code 53 at one level, the rest far
 * under them; test_p25_tones.c), quantized against the stream's history. */
static void
p25_tone_bits(char d[88], const mbe_parms* prev) {
    const float w0 = (float)(4 * M_PI) / (float)(53.0 + 39.5);
    const int L = (int)(0.9254 * (int)((M_PI / w0) + 0.25));
    const int K = (L < 37) ? (L + 2) / 3 : 12;
    unsigned char bands[12] = {0};
    float logm[57];
    for (int band = 1; band <= K; ++band) {
        bands[band - 1] = (unsigned char)((0x70u >> (K - band)) & 1u);
    }
    for (int l = 0; l < 57; ++l) {
        logm[l] = (l == 4 || l == 7) ? 11.0f : 2.0f;
    }
    mbe_imbe4400_quantize_amplitudes(53, bands, logm, prev, 0, d);
}

/*
 * The P25 and ProVoice processors' guarantee: after every call of theirs
 * that succeeds, the last synthesized frame holds no delays the reader takes
 * (their rendering stores a new array, store_pulse_train() clearing the whole
 * of it, and the processor clears a valid tuple left after its last copy), so
 * a later rate-33 call starts from rest; a rejected call writes nothing, the
 * state staying as it was. For every entry point (data, 7200x4400 and
 * 7100x4400 frames; hard and soft; float and short; P25 and ProVoice), from a
 * marked state with nonzero delays left by loud rate-33 voice (and from one
 * after rate 33's repeat limit), through sequences of voice (zero and
 * alternating bits), tones, erasures (b0 past the table) up to and past the
 * repeat limit, the error level's mute (a caller's count of 100, or frames
 * with errors), and a call with a bit of 2, a sentinel tuple the reader takes
 * is placed before each call: after each successful call the reader takes
 * zero delays, after the rejected one the states are as they were. Each entry
 * point is seen to repeat and to mute, and each P25 one to play a tone.
 */
static void
test_imbe_replaces_the_delays(void) {
    char loud[49];
    pack(loud, k_voice_loud);
    char zeros[88], alt[88], ones[88];
    char z71[7][24], a71[7][24], o71[7][24];
    for (int i = 0; i < 88; ++i) {
        zeros[i] = 0;
        alt[i] = (char)(i & 1);
        ones[i] = 1;
    }
    for (int i = 0; i < 168; ++i) {
        z71[i / 24][i % 24] = 0;
        a71[i / 24][i % 24] = (char)(i & 1);
        o71[i / 24][i % 24] = 1;
    }
    /* Sequences: 0 voice (zeros, alternating), 1 tones, 2 erasures, 3 errors, 4 a rejected call. */
    for (int entry = 0; entry < IMBE_ENTRIES; ++entry) {
        unsigned seen = 0u;
        int toned = 0, sentinels = 0;
        for (int after_limit = 0; after_limit < 2; ++after_limit) {
            for (int seq = 0; seq < 5; ++seq) {
                struct stream st;
                float out[160];
                stream_init(&st);
                for (int i = 0; i < 12; ++i) {
                    (void)frame(&st, loud, out);
                }
                for (int i = 0; i < (after_limit ? 4 : 0); ++i) {
                    (void)frame_b(&st, k_erasure, out);
                }
                struct mbe_ambe2450_highpass left;
                mbe_ambe2450_highpass_read(&st.s[2], &left);
                assert(!reads_zero(&left));
                for (int call = 0; call < 6; ++call) {
                    char d[88];
                    int total_errors = 0, flip = 0;
                    const char (*fr71)[24] = (const char (*)[24])z71;
                    switch (seq) {
                        case 0:
                            memcpy(d, (call & 1) ? alt : zeros, sizeof(d));
                            fr71 = (call & 1) ? (const char (*)[24])a71 : (const char (*)[24])z71;
                            break;
                        case 1: p25_tone_bits(d, &st.s[1]); break;
                        case 2:
                            memcpy(d, ones, sizeof(d));
                            fr71 = (const char (*)[24])o71;
                            break;
                        case 3:
                            memcpy(d, zeros, sizeof(d));
                            total_errors = 100;
                            flip = 40;
                            fr71 = (const char (*)[24])a71;
                            break;
                        default: memcpy(d, zeros, sizeof(d)); break;
                    }
                    /* A sentinel tuple the reader takes, before each call. */
                    if (mbe_subframe_state_is_marked(&st.s[2])) {
                        static const uint32_t sentinel[6] = {0x3F800000u, 0u, 0xC2C80000u, 0u, 0x447A0000u, 0u};
                        for (int i = 0; i < 6; ++i) {
                            st.s[2].noiseOverlap[MBE_HIGHPASS_SLOT + i] = float_of_bits(sentinel[i]);
                        }
                        mbe_ambe2450_highpass_read(&st.s[2], &left);
                        assert(!reads_zero(&left));
                        ++sentinels;
                    }
                    struct stream before = st;
                    unsigned flags = 0u;
                    if (seq == 4 && call == 5) {
                        /* A rejected call: one input bit of 2. */
                        const int rc = imbe_call(entry, d, 0, 0, 1, fr71, &st, &flags);
                        assert(rc < 0);
                        (void)rc;
                        assert(same_parms(&before.s[0], &st.s[0]) && same_parms(&before.s[1], &st.s[1])
                               && same_parms(&before.s[2], &st.s[2]));
                        continue;
                    }
                    const int rc = imbe_call(entry, d, total_errors, flip, 0, fr71, &st, &flags);
                    assert(rc >= 0);
                    (void)rc;
                    seen |= flags;
                    toned |= mbe_frame_mark(&st.s[2]) == MBE_FRAME_MARK_TONE;
                    mbe_ambe2450_highpass_read(&st.s[2], &left);
                    assert(reads_zero(&left));
                    for (int i = 0; i < MBE_HIGHPASS_SLOTS; ++i) {
                        assert(bits_of(st.s[2].noiseOverlap[MBE_HIGHPASS_SLOT + i]) == 0u);
                    }
                }
            }
        }
        assert((seen & MBE_PROCESS_FLAG_REPEAT) != 0u && (seen & MBE_PROCESS_FLAG_MUTE) != 0u);
        assert(sentinels == 60);
        (void)sentinels;
        const int p25 = entry == IMBE_DATAF || entry == IMBE_DATA || (entry >= P25_FRAMEF && entry <= P25_SOFT);
        assert(toned || !p25);
        (void)p25;
        (void)toned;
    }
}

int
main(void) {
    test_ratio();
    test_filter_across_frames();
    test_stored_delays();
    test_streams_are_independent();
    test_reader();
    test_one_limiter();
    test_rejected_call();
    test_tones_from_reset();
    test_adoption_clears_the_overlap();
    test_rounding_modes();
    test_input_bound();
    test_codec_switch_forgets_the_delays();
    test_copy_paths_forget_the_delays();
    test_imbe_replaces_the_delays();
    printf("rate 33 high-pass over time: ratio, filter across frames, stored delays, streams, reader, one limiter, "
           "rejected calls, tones from reset, adoption, rounding modes, the largest state, codec changes\n");
    return 0;
}
