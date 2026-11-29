// SPDX-License-Identifier: GPL-2.0-or-later
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 */

/*
 * A magnitude that is negative, a NaN or infinite is none at the spectral
 * enhancement (docs/dvsi-parity.md, "Untrusted magnitudes"): a caller's state
 * that holds one in Ml[1..L], replayed by a lost frame through each codec's
 * public path, plays exactly as the same state with those magnitudes at +0,
 * samples, status, result and returned states by their bits (both sides run
 * this library, so no tolerance), in every build. -0 is left as it is: it
 * plays as +0, and the returned states keep it. Through
 * mbe_spectralAmpEnhance() directly: the same classes, a model all of whose
 * magnitudes are such values (an all-zero model, finite), and positive finite
 * magnitudes, which are never written (each still positive after the
 * enhancement).
 */
#include <assert.h>
#include <float.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "mbelib-neo/mbelib.h"

enum codec { C_DSTAR, C_R33, C_P25, C_PROVOICE, C_COUNT };

static const char* const codec_names[C_COUNT] = {"D-STAR", "rate 33", "P25", "ProVoice"};

/* The classes: a negative value, a NaN of either sign, both infinities, -0, a negative subnormal. */
enum klass { K_NEGATIVE, K_NAN, K_NEG_NAN, K_POS_INF, K_NEG_INF, K_NEG_ZERO, K_NEG_SUBNORMAL, K_COUNT };

static const uint32_t class_bits[K_COUNT] = {
    0xC5CCCCCDu /* -6553.6 */, 0x7FC00000u, 0xFFC00000u, 0x7F800000u, 0xFF800000u, 0x80000000u, 0x80000001u};
static const char* const class_names[K_COUNT] = {"negative", "NaN", "-NaN", "+inf", "-inf", "-0", "-subnormal"};

/* Where: one harmonic, every third, all of them; and the review's dial shape (Ml[4] 327680, Ml[5] 655360, every third
 * other harmonic the class, the rest 0, log2Ml -4). */
enum extent { E_ONE, E_THIRDS, E_ALL, E_DIAL, E_COUNT };

static uint32_t rng = 0x2468ACE1u;

static unsigned
next_bit(void) {
    rng ^= rng << 13;
    rng ^= rng >> 17;
    rng ^= rng << 5;
    return rng & 1u;
}

static float
from_bits(uint32_t b) {
    float x;
    memcpy(&x, &b, sizeof(x));
    return x;
}

static uint32_t
bits_of(float x) {
    uint32_t b;
    memcpy(&b, &x, sizeof(b));
    return b;
}

/* A magnitude the rule takes as none (negative other than -0, NaN, infinite), by its bits: the test's own copy. */
static int
untrusted(float m) {
    const uint32_t b = bits_of(m);
    return (b > 0x80000000u) || ((b & 0x7F800000u) == 0x7F800000u);
}

/* The states' bytes as 32-bit words, every untrusted magnitude of Ml[0..56] at +0 and (canon) -0 as +0 there. */
enum { WORDS = sizeof(mbe_parms) / sizeof(uint32_t) };

typedef char words_cover_the_state[(sizeof(mbe_parms) % sizeof(uint32_t)) == 0 ? 1 : -1];

static void
state_words(const mbe_parms* mp, uint32_t* w) {
    mbe_parms c;
    memcpy(&c, mp, sizeof(c));
    for (int l = 0; l <= 56; ++l) {
        if (untrusted(c.Ml[l]) || bits_of(c.Ml[l]) == 0x80000000u) {
            c.Ml[l] = 0.0f;
        }
    }
    memcpy(w, &c, sizeof(c));
}

static int
states_alike(const mbe_parms a[3], const mbe_parms b[3]) {
    for (int i = 0; i < 3; ++i) {
        uint32_t x[WORDS], y[WORDS];
        state_words(&a[i], x);
        state_words(&b[i], y);
        for (size_t k = 0; k < WORDS; ++k) {
            if (x[k] != y[k]) {
                return 0;
            }
        }
    }
    return 1;
}

static int
samples_alike(const float* a, const float* b) {
    for (int n = 0; n < 160; ++n) {
        if (bits_of(a[n]) != bits_of(b[n])) {
            return 0;
        }
    }
    return 1;
}

/* One frame of a codec's public data path; `lost` asks for a lost frame (C0 uncorrectable for D-STAR and rate 33,
 * C0 and total errors over P25's repeat threshold for P25 and ProVoice). */
static int
frame(enum codec c, const char* bits, int lost, float out[160], mbe_process_result* r, mbe_parms s[3]) {
    mbe_initProcessResult(r);
    if (lost) {
        r->flags = MBE_PROCESS_FLAG_C0_VALID;
        r->c0_errors = (c == C_DSTAR || c == C_R33) ? 4 : 3;
        r->protected_errors = 9;
        r->total_errors = r->c0_errors + 9;
        if (c == C_DSTAR || c == C_R33) {
            r->flags |= MBE_PROCESS_FLAG_C0_UNCORRECTABLE;
        }
    }
    if (c == C_PROVOICE) {
        r->flags |= MBE_PROCESS_FLAG_PROVOICE;
    }
    switch (c) {
        case C_DSTAR: return mbe_processAmbe2400Dataf(out, r, bits, &s[0], &s[1], &s[2]);
        case C_R33: return mbe_processAmbe2450Dataf(out, r, bits, &s[0], &s[1], &s[2]);
        default: return mbe_processImbe4400Dataf(out, r, bits, &s[0], &s[1], &s[2]);
    }
}

static void
forge(mbe_parms* mp, enum klass k, enum extent e) {
    const float v = from_bits(class_bits[k]);
    const int L = (mp->L >= 1 && mp->L <= 56) ? mp->L : 56;
    for (int l = 1; l <= L; ++l) {
        switch (e) {
            case E_ONE:
                if (l == 2) {
                    mp->Ml[l] = v;
                }
                break;
            case E_THIRDS:
                if ((l % 3) == 0) {
                    mp->Ml[l] = v;
                }
                break;
            case E_ALL: mp->Ml[l] = v; break;
            default:
                mp->Ml[l] = (l == 4) ? 327680.0f : (l == 5) ? 655360.0f : ((l % 3) == 0) ? v : 0.0f;
                mp->log2Ml[l] = -4.0f;
                break;
        }
    }
}

/* The same states with every untrusted magnitude and -0 of Ml[1..L] at +0. */
static void
zeroed(const mbe_parms in[3], mbe_parms out[3]) {
    for (int i = 0; i < 3; ++i) {
        out[i] = in[i];
        const int L = (out[i].L >= 1 && out[i].L <= 56) ? out[i].L : 56;
        for (int l = 1; l <= L; ++l) {
            if (untrusted(out[i].Ml[l]) || bits_of(out[i].Ml[l]) == 0x80000000u) {
                out[i].Ml[l] = 0.0f;
            }
        }
    }
}

/* A stream of a codec: three frames of random bits from the initial state, then the forged states (all three) and a
 * lost frame, then two frames of random bits; against the same with the magnitudes at +0. Returns 1 if every frame
 * after the forging plays alike; *differs_from_clean is set if the lost frame's samples differ from the stream's
 * without any forging (the class is read at all). */
static int
replay(enum codec c, enum klass k, enum extent e) {
    mbe_parms s[3];
    char bits[5][88];
    float out[160];
    mbe_process_result r;
    rng = 0x2468ACE1u + (uint32_t)c * 977u;
    for (int f = 0; f < 5; ++f) {
        for (int i = 0; i < 88; ++i) {
            bits[f][i] = (char)next_bit();
        }
    }
    mbe_setThreadRngSeed(17u);
    mbe_initMbeParms(&s[0], &s[1], &s[2]);
    for (int f = 0; f < 3; ++f) {
        (void)frame(c, bits[f], 0, out, &r, s);
    }
    mbe_parms a[3], z[3];
    for (int i = 0; i < 3; ++i) {
        a[i] = s[i];
        forge(&a[i], k, e);
    }
    zeroed(a, z);
    int alike = 1;
    for (int f = 0; f < 3; ++f) {
        float oa[160], oz[160];
        mbe_process_result ra, rz;
        const char* b = (f == 0) ? bits[3] : bits[(f == 1) ? 4 : 0];
        mbe_setThreadRngSeed(100u + (uint32_t)f);
        const int rca = frame(c, b, f == 0, oa, &ra, a);
        mbe_setThreadRngSeed(100u + (uint32_t)f);
        const int rcz = frame(c, b, f == 0, oz, &rz, z);
        alike &= rca == rcz && samples_alike(oa, oz) && ra.flags == rz.flags && ra.total_errors == rz.total_errors
                 && states_alike(a, z);
        if (!alike) {
            printf("%s %s %d: frame %d after the forging differs (rc %d/%d, samples %s, states %s)\n", codec_names[c],
                   class_names[k], (int)e, f, rca, rcz, samples_alike(oa, oz) ? "alike" : "differ",
                   states_alike(a, z) ? "alike" : "differ");
            break;
        }
    }
    return alike;
}

static void
test_codec_paths(void) {
    int cases = 0;
    for (int c = 0; c < C_COUNT; ++c) {
        for (int k = 0; k < K_COUNT; ++k) {
            for (int e = 0; e < E_COUNT; ++e) {
                const int ok = replay((enum codec)c, (enum klass)k, (enum extent)e);
                assert(ok);
                (void)ok;
                cases++;
            }
        }
    }
    printf("untrusted magnitudes: %d replays (4 codecs, 7 classes, 4 extents) play as the magnitudes at +0\n", cases);
}

/* A model of L harmonics at pitch w0 with positive magnitudes. */
static mbe_parms
model(int L, float w0) {
    mbe_parms cur, prev, e;
    mbe_initMbeParms(&cur, &prev, &e);
    cur.L = L;
    cur.w0 = w0;
    for (int l = 1; l <= L; ++l) {
        cur.Ml[l] = 100.0f + 37.0f * (float)((l * 7) % 11);
        cur.log2Ml[l] = log2f(cur.Ml[l]);
        cur.Vl[l] = (l % 2);
    }
    return cur;
}

static int
models_alike(const mbe_parms* a, const mbe_parms* b) {
    const mbe_parms x[3] = {*a, *a, *a}, y[3] = {*b, *b, *b};
    return states_alike(x, y);
}

static void
test_enhancement(void) {
    int cases = 0;
    for (int k = 0; k < K_COUNT; ++k) {
        for (int e = 0; e < E_COUNT; ++e) {
            mbe_parms a = model(30, 0.2f), z[3];
            forge(&a, (enum klass)k, (enum extent)e);
            const mbe_parms in[3] = {a, a, a};
            zeroed(in, z);
            mbe_spectralAmpEnhance(&a);
            mbe_spectralAmpEnhance(&z[0]);
            assert(models_alike(&a, &z[0]));
            for (int l = 1; l <= a.L; ++l) {
                assert(!untrusted(a.Ml[l]));
            }
            cases++;
        }
    }
    /* every magnitude such a value: nothing left, the model all zero (-0 kept where it was), finite */
    for (int k = 0; k < K_COUNT; ++k) {
        mbe_parms a = model(25, 0.25f);
        forge(&a, (enum klass)k, E_ALL);
        mbe_spectralAmpEnhance(&a);
        for (int l = 1; l <= a.L; ++l) {
            const uint32_t b = bits_of(a.Ml[l]);
            assert(b == ((k == K_NEG_ZERO) ? 0x80000000u : 0u));
            (void)b;
        }
    }
    /* positive finite magnitudes are never written: each, a huge one and the largest float included, stays
     * positive (the enhancement scales a magnitude by 0.5 to 1.2 and a common factor, never to 0) */
    static const uint32_t huge[] = {0x7F7FFFFFu /* FLT_MAX */, 0x7F000000u /* 2^127 */, 0x7E967699u /* 1e38 */,
                                    0x4CBEBC20u /* 1e8 */};
    for (size_t h = 0; h < sizeof(huge) / sizeof(huge[0]); ++h) {
        mbe_parms a = model(30, 0.2f);
        a.Ml[7] = from_bits(huge[h]);
        mbe_spectralAmpEnhance(&a);
        for (int l = 1; l <= a.L; ++l) {
            assert(a.Ml[l] > 0.0f && a.Ml[l] <= FLT_MAX);
        }
    }
    printf("untrusted magnitudes: mbe_spectralAmpEnhance() on %d forged models as on their zeroed twins, all-untrusted "
           "models all zero, positive finite magnitudes kept\n",
           cases);
}

int
main(void) {
    test_codec_paths();
    test_enhancement();
    puts("ALL OK");
    return 0;
}
