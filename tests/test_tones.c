// SPDX-License-Identifier: GPL-2.0-or-later AND ISC
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 *
 * D-STAR tone index table from mbelib (https://github.com/szechyjs/mbelib), ISC license:
 * Copyright (C) 2010 mbelib Author
 * GPG Key ID: 0xEA5EFE2C (9E7A 5527 9CDC EBF7 BF1B  D772 4F98 E863 EA5E FE2C)
 * Permission notice and disclaimer: docs/upstream-mbelib-attribution.md
 */

/**
 * @file
 * @brief Tone frames against levels and frequencies measured on DVSI's decoders.
 *
 * Each tone component's RMS level, in dB relative to an RMS of 32768, follows
 * the law fitted to DVSI's AMBE-3000 decoded tone vectors:
 *  - AMBE+2: TIA-102.BABA-1 7.2, 0.711 dB per AD step from +3.17 dBm0 at AD 127,
 *    where +3.17 dBm0 decodes at -2.52 dB per component;
 *  - D-STAR: 3.54 + 0.355 (volume - 255) dB from the 8-bit tone volume.
 * Dual tones carry both components at that level. The frequencies are the
 * ones DVSI's decoders play: harmonics l1 and l2 of a fundamental on a grid of
 * 2^-19 cycle per sample, TIA-102.BABA-1 Annex J's for the dual tones except
 * IDs 145 and 147, whose fundamentals are DVSI's own (single tones: harmonic
 * ID / 16 + 1 of a fundamental under 500 Hz, their own rule, not Annex J's
 * harmonic numbers), not Table 9's nominal pair.
 * NOTONES builds output silence.
 */
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

#include "mbelib-neo/mbelib.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define FRAMES 12

/* A call's status, at least 0: the call is made by the caller, outside assert(). */
static void
assert_status_ok(int got) {
    assert(got >= 0);
}

static void
put_bits(char* d, int start, int value, int count) {
    for (int i = 0; i < count; ++i) {
        d[start + i] = (char)((value >> (count - 1 - i)) & 1);
    }
}

/* TIA-102.BABA-1 Table 10 tone frame with redundant ID copies and amplitude AD. */
static void
pack_ambe2450_tone(char d[49], int tone_id, int ad) {
    memset(d, 0, 49);
    put_bits(d, 0, 63, 6);
    put_bits(d, 6, ad >> 1, 6);
    put_bits(d, 12, tone_id, 8);
    put_bits(d, 20, tone_id >> 4, 4);
    put_bits(d, 24, tone_id, 4);
    put_bits(d, 28, tone_id >> 1, 7);
    put_bits(d, 35, tone_id, 1);
    put_bits(d, 36, tone_id, 8);
    put_bits(d, 44, ad, 1);
}

/* D-STAR tone frame: b0 126, tone index in bits 6..11, 42, 43 (bits 6..8 carry
 * the index's top three bits through a permutation) and the 8-bit volume in
 * bits 12..16, 44, 45, 17. */
static void
pack_dstar_tone(char d[49], int tone_id, int volume) {
    static const int selector[8] = {1, 2, 3, 4, 0, 7, 6, 5}; /* index bits 7..5 -> bits 6..8 */
    memset(d, 0, 49);
    put_bits(d, 0, 63, 6);
    put_bits(d, 6, selector[tone_id >> 5], 3);
    d[9] = (char)((tone_id >> 4) & 1);
    d[42] = (char)((tone_id >> 3) & 1);
    d[43] = (char)((tone_id >> 2) & 1);
    d[10] = (char)((tone_id >> 1) & 1);
    d[11] = (char)(tone_id & 1);
    put_bits(d, 12, volume >> 3, 5);
    d[44] = (char)((volume >> 2) & 1);
    d[45] = (char)((volume >> 1) & 1);
    d[17] = (char)(volume & 1);
}

#ifndef MBELIB_TEST_NOTONES
/* Energy left after removing the sinusoids at f1 and f2 (if nonzero), relative to the
 * total energy, in dB. Each component is fitted by projection over the window,
 * which spans many periods, so the fits barely interact. */
static double
residual_db(const float* pcm, int n, double f1, double f2) {
    static double residual[(FRAMES - 1) * 160];
    double total = 0.0, left = 0.0;
    for (int i = 0; i < n; ++i) {
        residual[i] = (double)pcm[i];
        total += residual[i] * residual[i];
    }
    const double freqs[2] = {f1, f2};
    for (int k = 0; k < 2; ++k) {
        if (freqs[k] <= 0.0) {
            continue;
        }
        double c = 0.0, s = 0.0;
        for (int i = 0; i < n; ++i) {
            c += residual[i] * cos(2.0 * M_PI * freqs[k] * i / 8000.0);
            s += residual[i] * sin(2.0 * M_PI * freqs[k] * i / 8000.0);
        }
        for (int i = 0; i < n; ++i) {
            residual[i] -=
                (2.0 / n)
                * ((c * cos(2.0 * M_PI * freqs[k] * i / 8000.0)) + (s * sin(2.0 * M_PI * freqs[k] * i / 8000.0)));
        }
    }
    for (int i = 0; i < n; ++i) {
        left += residual[i] * residual[i];
    }
    return 10.0 * log10(left / total + 1e-30);
}

/* Amplitude of the component at `hz`, in dB re an RMS of 32768 on the int16 scale. */
static double
component_db(const float* pcm, int n, double hz) {
    double re = 0.0, im = 0.0;
    for (int i = 0; i < n; ++i) {
        double x = 7.0 * (double)pcm[i]; /* float output is int16 / 7 */
        re += x * cos(2.0 * M_PI * hz * i / 8000.0);
        im += x * sin(2.0 * M_PI * hz * i / 8000.0);
    }
    double amplitude = 2.0 * sqrt(re * re + im * im) / n;
    return 20.0 * log10(amplitude / sqrt(2.0) / 32768.0 + 1e-30);
}
#endif

#ifdef MBELIB_TEST_NOTONES
static double
energy(const float* pcm, int n) {
    double sum = 0.0;
    for (int i = 0; i < n; ++i) {
        sum += (double)pcm[i] * pcm[i];
    }
    return sum;
}
#endif

typedef int (*process_fn)(float*, mbe_process_result*, const char[49], mbe_parms*, mbe_parms*, mbe_parms*);

/* Play the same frame FRAMES times from a fresh stream; skip the first frame's onset. */
static void
play(process_fn process, const char d[49], float* out, unsigned* flags) {
    mbe_parms cur, prev, enhanced;
    mbe_initMbeParms(&cur, &prev, &enhanced);
    float frame[160];
    *flags = 0;
    for (int f = 0; f < FRAMES; ++f) {
        mbe_process_result result;
        mbe_initProcessResult(&result);
        assert_status_ok(process(frame, &result, d, &cur, &prev, &enhanced));
        *flags |= result.flags;
        if (f > 0) {
            memcpy(out + ((size_t)(f - 1) * 160u), frame, sizeof(frame));
        }
    }
}

static void
expect_tone(const char* name, process_fn process, const char d[49], double f1, double f2, double level_db) {
    float pcm[(FRAMES - 1) * 160];
    unsigned flags;
    const int n = (FRAMES - 1) * 160;
    play(process, d, pcm, &flags);
    assert(flags & MBE_PROCESS_FLAG_TONE);
#ifdef MBELIB_TEST_NOTONES
    (void)f1;
    (void)f2;
    (void)level_db;
    if (process == mbe_processAmbe2450Dataf) {
        /* Rate 33 runs its output through DVSI's fixed high-pass over time,
         * which rings out what the first frame played under the tone's
         * fade-in (the initial model, about 0.75 at its peak): silent to the
         * 16-bit output, every sample from the second frame on under a
         * hundredth of its step (1 / 7 on the float scale; 5.8e-4 at most
         * here). */
        for (int i = 0; i < n; ++i) {
            assert(fabsf(pcm[i]) < 1.0e-2f / 7.0f);
        }
    } else {
        assert(energy(pcm, n) == 0.0);
    }
    printf("%s: silent (NOTONES)\n", name);
#else
    double a = component_db(pcm, n, f1);
    double b = f2 > 0.0 ? component_db(pcm, n, f2) : level_db;
    printf("%s: %.1f Hz %.2f dB, %.1f Hz %.2f dB (want %.2f)\n", name, f1, a, f2, b, level_db);
    assert(fabs(a - level_db) < 0.1);
    assert(fabs(b - level_db) < 0.1);
    /* Everything else is at least 40 dB down: the components are the whole signal. */
    const double residual = residual_db(pcm, n, f1, f2);
    assert(residual < -40.0);
#endif
}

/* A component of `steps` 2^-19 cycle per sample, in Hz: the tone's played
 * fundamental on that grid (Annex J's, but for dual tones 145 and 147 and the
 * single tones' own rule, mbe_tone.h) times its harmonic number. */
static double
played_hz(int fundamental, int harmonic) {
    return (double)fundamental * (double)harmonic * 8000.0 / 524288.0;
}

static double
ambe2450_level(int ad) {
    return -2.523 + (90.30 / 127.0) * (ad - 127);
}

static double
dstar_level(int volume) {
    return 3.540 + 0.35495 * (volume - 255);
}

static void
test_ambe2450_tones(void) {
    char d[49];
    pack_ambe2450_tone(d, 30, 111); /* 937.5 Hz: harmonic 2 of 30720 steps */
    expect_tone("AMBE+2 single AD 111", mbe_processAmbe2450Dataf, d, played_hz(30720, 2), 0.0, ambe2450_level(111));
    pack_ambe2450_tone(d, 46, 111); /* 1437.47 Hz: harmonic 3 of 31402 steps, not 1437.5 */
    expect_tone("AMBE+2 single 46 AD 111", mbe_processAmbe2450Dataf, d, played_hz(31402, 3), 0.0, ambe2450_level(111));
    pack_ambe2450_tone(d, 129, 99); /* DTMF 1, nominally 697 + 1209 Hz: 693.909 + 1214.340 */
    expect_tone("AMBE+2 DTMF 1 AD 99", mbe_processAmbe2450Dataf, d, played_hz(11369, 4), played_hz(11369, 7),
                ambe2450_level(99));
    pack_ambe2450_tone(d, 162, 105); /* busy, nominally 480 + 620 Hz: 487.976 + 609.970 */
    expect_tone("AMBE+2 busy AD 105", mbe_processAmbe2450Dataf, d, played_hz(7995, 4), played_hz(7995, 5),
                ambe2450_level(105));
}

static void
test_dstar_tones(void) {
    char d[49];
    pack_dstar_tone(d, 30, 204);
    expect_tone("D-STAR single vol 204", mbe_processAmbe2400Dataf, d, played_hz(30720, 2), 0.0, dstar_level(204));
    /* DTMF: index 128 + 4 * column + row over 697/770/852/941 by 1209/1336/1477/1633 Hz
     * nominally, played as the AMBE+2 tone of the same pair (DTMF 1: AMBE+2 129). */
    pack_dstar_tone(d, 128, 206);
    expect_tone("D-STAR DTMF 1 vol 206", mbe_processAmbe2400Dataf, d, played_hz(11369, 4), played_hz(11369, 7),
                dstar_level(206));
    /* Volume 0 is a tone too, as on DVSI's decoder, not a reset or a repeat. */
    pack_dstar_tone(d, 128, 0);
    expect_tone("D-STAR DTMF 1 vol 0", mbe_processAmbe2400Dataf, d, played_hz(11369, 4), played_hz(11369, 7),
                dstar_level(0));
    pack_dstar_tone(d, 128 + 4 * 2 + 3, 181); /* 941 + 1477 Hz nominally: AMBE+2 143 */
    expect_tone("D-STAR DTMF # vol 181", mbe_processAmbe2400Dataf, d, played_hz(8805, 7), played_hz(8805, 11),
                dstar_level(181));
    /* Call progress: 144..147 as AMBE+2's 160..163. */
    pack_dstar_tone(d, 146, 203);
    expect_tone("D-STAR busy vol 203", mbe_processAmbe2400Dataf, d, played_hz(7995, 4), played_hz(7995, 5),
                dstar_level(203));
    pack_dstar_tone(d, 147, 203);
    expect_tone("D-STAR 350+490 vol 203", mbe_processAmbe2400Dataf, d, played_hz(4588, 5), played_hz(4588, 7),
                dstar_level(203));
}

int
main(void) {
    test_ambe2450_tones();
    test_dstar_tones();
    puts("tones: ok");
    return 0;
}
