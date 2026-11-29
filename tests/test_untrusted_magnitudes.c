// SPDX-License-Identifier: GPL-2.0-or-later
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 */

/*
 * A magnitude that is negative (other than -0), a NaN or infinite is none
 * (docs/dvsi-parity.md, "Untrusted magnitudes"): no arithmetic of the library
 * reads one. The library rewrites the stored value only in a model it
 * already rewrites (the model the spectral enhancement is given, the two
 * models of mbe_synthesizeSpeechf() and the model of
 * mbe_applyAdaptiveSmoothing()); elsewhere the caller's value stays where the
 * caller put it.
 *
 * Through each codec's public data path a caller's state holding such values
 * in Ml[1..L] of all three states, replayed by a lost frame and two frames
 * after it, plays exactly as the same states with those magnitudes at +0:
 * status, result, samples by their bits, and the returned states by their
 * bits but for slots of Ml that hold exactly the caller's value where the
 * twin holds +0 (the caller's value left where no model is rewritten), in the
 * states each codec path leaves it in; the forgery changes the samples of the
 * stream it is put into (the fixture reaches the reader). -0 plays as +0 and
 * is kept. A decode that writes such a value (an infinite magnitude from a log
 * magnitude of 65536 in the history) plays finite samples, its frame's
 * magnitude cleared in the model enhanced. Through mbe_spectralAmpEnhance()
 * and mbe_spectralAmpEnhanceWithRm0(): every class, a model of nothing but
 * such values (all zero, -0 kept), sentinels of every class above L left as
 * the caller wrote them, and a clean model enhanced bit for bit as the
 * enhancement proper (mbe_spectral_enhance()) enhances it. Through
 * mbe_synthesizeSpeechf() and mbe_synthesizeSpeech(), which do not enhance:
 * every class in the current model, the previous one, both and one model
 * passed as both, finite samples equal by their bits to the zeroed twin's.
 * Both sides of every comparison run this library: no tolerance.
 */
#include <assert.h>
#include <float.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "mbe_adaptive.h"
#include "mbelib-neo/mbelib.h"

enum codec { C_DSTAR, C_R33, C_P25, C_PROVOICE, C_COUNT };

static const char* const codec_names[C_COUNT] = {"D-STAR", "rate 33", "P25", "ProVoice"};

/* The classes: a negative value, a quiet and a signalling NaN of either sign, both infinities, -0, a negative
 * subnormal. */
enum klass {
    K_NEGATIVE,
    K_NAN,
    K_NEG_NAN,
    K_SNAN,
    K_NEG_SNAN,
    K_POS_INF,
    K_NEG_INF,
    K_NEG_ZERO,
    K_NEG_SUBNORMAL,
    K_COUNT
};

static const uint32_t class_bits[K_COUNT] = {0xC5CCCCCDu /* -6553.6 */,
                                             0x7FC00000u,
                                             0xFFC00000u,
                                             0x7F800057u,
                                             0xFF800057u,
                                             0x7F800000u,
                                             0xFF800000u,
                                             0x80000000u,
                                             0x80000001u};
static const char* const class_names[K_COUNT] = {"negative", "NaN",  "-NaN", "sNaN",      "-sNaN",
                                                 "+inf",     "-inf", "-0",   "-subnormal"};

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

enum { WORDS = sizeof(mbe_parms) / sizeof(uint32_t), ML_FIRST = offsetof(mbe_parms, Ml) / sizeof(uint32_t) };

typedef char words_cover_the_state[(sizeof(mbe_parms) % sizeof(uint32_t)) == 0 ? 1 : -1];

static int
samples_alike(const float* a, const float* b) {
    for (int n = 0; n < 160; ++n) {
        if (bits_of(a[n]) != bits_of(b[n])) {
            return 0;
        }
    }
    return 1;
}

static int
samples_finite(const float* a) {
    for (int n = 0; n < 160; ++n) {
        if ((bits_of(a[n]) & 0x7F800000u) == 0x7F800000u) {
            return 0;
        }
    }
    return 1;
}

/*
 * Two returned states by their bits: alike but for slots of Ml[0..56] where `a` holds exactly `value` and `b` +0
 * (the caller's value left in a model the library does not rewrite, the twin's +0 there). Returns -1 if any other
 * word differs, else a mask of the states that hold such slots (1 cur, 2 prev, 4 enhanced).
 */
static int
states_alike_but_value(const mbe_parms a[3], const mbe_parms b[3], uint32_t value) {
    int mask = 0;
    for (int i = 0; i < 3; ++i) {
        uint32_t x[WORDS], y[WORDS];
        memcpy(x, &a[i], sizeof(x));
        memcpy(y, &b[i], sizeof(y));
        for (size_t k = 0; k < WORDS; ++k) {
            if (x[k] == y[k]) {
                continue;
            }
            const int in_ml = k >= ML_FIRST && k <= ML_FIRST + 56;
            if (!in_ml || x[k] != value || y[k] != 0u) {
                return -1;
            }
            mask |= 1 << i;
        }
    }
    return mask;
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

/* Ml[1..L] (L clamped to 1..56) set as the extent says, to the class's value. */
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

/* The states holding the caller's value after each of the three frames (the lost frame and the two after it), by
 * the mask of states_alike_but_value(): [codec][-0 or another class][extent][frame], observed and pinned. The value
 * stays in a state the path does not rewrite (P25's and ProVoice's repeat copies the raw model into prev_mp, D-STAR's
 * keeps prev_mp as its history, rate 33's replays the enhanced history without the enhancement and copies it back)
 * and in slots of Ml above a later frame's L, which no decode rewrites in every state; -0 is kept in the enhanced
 * model too. */
static const int expected_masks[C_COUNT][2][E_COUNT][3] = {
    {{{2, 0, 0}, {7, 0, 0}, {7, 7, 7}, {7, 0, 0}}, {{7, 0, 0}, {7, 0, 0}, {7, 7, 7}, {7, 0, 0}}}, /* D-STAR */
    {{{7, 0, 0}, {7, 7, 0}, {7, 7, 0}, {7, 7, 0}}, {{7, 0, 0}, {7, 7, 0}, {7, 7, 0}, {7, 7, 0}}}, /* rate 33 */
    {{{2, 0, 0}, {2, 0, 0}, {7, 7, 7}, {2, 0, 0}}, {{7, 0, 0}, {7, 7, 7}, {7, 7, 7}, {7, 7, 7}}}, /* P25 */
    {{{2, 0, 0}, {2, 0, 0}, {7, 7, 7}, {2, 0, 0}}, {{7, 0, 0}, {7, 7, 7}, {7, 7, 7}, {7, 7, 7}}}, /* ProVoice */
};

/*
 * A stream of a codec: three frames of random bits from the initial state, then the forged states (all three) and a
 * lost frame, then two frames of random bits, against the same with the magnitudes at +0 and against the stream with
 * no forgery (the lost frame's samples must differ from that one's: the forgery reaches the reader).
 */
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
    mbe_parms a[3], z[3], u[3] = {s[0], s[1], s[2]};
    for (int i = 0; i < 3; ++i) {
        a[i] = s[i];
        forge(&a[i], k, e);
    }
    zeroed(a, z);
    int alike = 1, reaches = 1;
    for (int f = 0; f < 3; ++f) {
        float oa[160], oz[160], ou[160];
        mbe_process_result ra, rz, ru;
        const char* b = (f == 0) ? bits[3] : bits[(f == 1) ? 4 : 0];
        mbe_setThreadRngSeed(100u + (uint32_t)f);
        const int rca = frame(c, b, f == 0, oa, &ra, a);
        mbe_setThreadRngSeed(100u + (uint32_t)f);
        const int rcz = frame(c, b, f == 0, oz, &rz, z);
        mbe_setThreadRngSeed(100u + (uint32_t)f);
        (void)frame(c, b, f == 0, ou, &ru, u);
        if (f == 0) {
            reaches = !samples_alike(oa, ou);
        }
        const int mask = states_alike_but_value(a, z, class_bits[k]);
        const int pinned = expected_masks[c][k == K_NEG_ZERO][e][f];
        alike &= rca == rcz && samples_alike(oa, oz) && ra.flags == rz.flags && ra.total_errors == rz.total_errors
                 && mask == pinned;
        if (!alike) {
            printf("%s %s %d: frame %d after the forging differs (rc %d/%d, samples %s, states mask %d, pinned %d)\n",
                   codec_names[c], class_names[k], (int)e, f, rca, rcz, samples_alike(oa, oz) ? "alike" : "differ",
                   mask, pinned);
            break;
        }
    }
    if (!reaches) {
        printf("%s %s %d: the forgery does not change the stream's samples\n", codec_names[c], class_names[k], (int)e);
    }
    return alike && reaches;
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
    printf("untrusted magnitudes: %d replays (4 codecs, 9 classes, 4 extents) play as the magnitudes at +0\n", cases);
}

/* The decode itself writes one: from the initial state with log2Ml[4] of the history at 65536, an all-zero P25
 * frame decodes to an infinite magnitude at harmonic 1; through the data path the frame plays finite samples, the
 * history keeps the value as decoded and the model played has +0 there. */
static void
test_decoded_infinity(void) {
    mbe_parms cur, prev, enh;
    char d[88] = {0};
    mbe_initMbeParms(&cur, &prev, &enh);
    prev.log2Ml[4] = 65536.0f;
    const int rc = mbe_decodeImbe4400Parms(d, &cur, &prev);
    assert(rc == 0 && bits_of(cur.Ml[1]) == 0x7F800000u);
    (void)rc;
    mbe_parms a = cur, z = cur;
    z.Ml[1] = 0.0f;
    mbe_spectralAmpEnhance(&a);
    mbe_spectralAmpEnhance(&z);
    for (int l = 0; l <= 56; ++l) {
        assert(bits_of(a.Ml[l]) == bits_of(z.Ml[l]));
    }
    float out[160];
    mbe_process_result r;
    mbe_initMbeParms(&cur, &prev, &enh);
    prev.log2Ml[4] = 65536.0f;
    mbe_initProcessResult(&r);
    (void)mbe_processImbe4400Dataf(out, &r, d, &cur, &prev, &enh);
    assert(samples_finite(out));
    assert(bits_of(prev.Ml[1]) == 0x7F800000u && bits_of(enh.Ml[1]) == 0u);
    puts("untrusted magnitudes: a decoded infinity plays finite samples, the history keeping it, the model played +0");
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

/* Two models by their bits, -0 counted as +0 in Ml (the forged model keeps -0 where the twin has +0). */
static int
models_alike(const mbe_parms* a, const mbe_parms* b) {
    mbe_parms x = *a, y = *b;
    for (int l = 0; l <= 56; ++l) {
        if (bits_of(x.Ml[l]) == 0x80000000u) {
            x.Ml[l] = 0.0f;
        }
        if (bits_of(y.Ml[l]) == 0x80000000u) {
            y.Ml[l] = 0.0f;
        }
    }
    uint32_t p[WORDS], q[WORDS];
    memcpy(p, &x, sizeof(p));
    memcpy(q, &y, sizeof(q));
    for (size_t k = 0; k < WORDS; ++k) {
        if (p[k] != q[k]) {
            return 0;
        }
    }
    return 1;
}

static void
test_enhancement(void) {
    int cases = 0;
    for (int k = 0; k < K_COUNT; ++k) {
        for (int e = 0; e < E_COUNT; ++e) {
            mbe_parms a = model(30, 0.2f), z[3];
            forge(&a, (enum klass)k, (enum extent)e);
            /* sentinels of the class above L: no slot above L is read or written */
            for (int l = 31; l <= 56; ++l) {
                a.Ml[l] = from_bits(class_bits[k]);
            }
            const mbe_parms in[3] = {a, a, a};
            zeroed(in, z);
            mbe_spectralAmpEnhance(&a);
            mbe_spectralAmpEnhance(&z[0]);
            assert(models_alike(&a, &z[0]));
            for (int l = 1; l <= a.L; ++l) {
                assert(!untrusted(a.Ml[l]));
            }
            for (int l = 31; l <= 56; ++l) {
                assert(bits_of(a.Ml[l]) == class_bits[k]);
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
    /* A clean model through the wrapper enhances bit for bit as through the enhancement proper: the pass writes no
     * positive finite magnitude (FLT_MAX and other huge ones, a subnormal among them), returning the same energy. */
    static const uint32_t positive[] = {0x7F7FFFFFu /* FLT_MAX */,
                                        0x7F000000u /* 2^127 */,
                                        0x7E967699u /* 1e38 */,
                                        0x4CBEBC20u /* 1e8 */,
                                        0x00000001u /* the least subnormal */,
                                        0x42C80000u /* 100 */};
    static const float gains[] = {1.0f, 1.25f};
    for (size_t h = 0; h < sizeof(positive) / sizeof(positive[0]); ++h) {
        for (size_t g = 0; g < sizeof(gains) / sizeof(gains[0]); ++g) {
            mbe_parms a = model(30, 0.2f);
            a.Ml[7] = from_bits(positive[h]);
            mbe_parms b = a;
            const float ra = mbe_spectralAmpEnhanceWithRm0(&a, gains[g]);
            const float rb = mbe_spectral_enhance(&b, gains[g]);
            assert(bits_of(ra) == bits_of(rb) && models_alike(&a, &b));
            (void)ra;
            (void)rb;
        }
    }
    printf("untrusted magnitudes: mbe_spectralAmpEnhance() on %d forged models as on their zeroed twins, slots above "
           "L kept, all-untrusted models all zero, clean models as through the enhancement proper\n",
           cases);
}

/* The public synthesizer (no enhancement): one class forged into the current model, the previous one or both, or
 * into one model passed as both; float and 16-bit samples, finite and equal by their bits to the zeroed twin's. */
static void
synth_case(enum klass k, int where, int sixteen) {
    mbe_parms m[2] = {model(28, 0.21f), model(24, 0.24f)}, z[2];
    m[1].Vl[3] = 0;
    if ((where & 1) || where == 4) {
        forge(&m[0], k, E_THIRDS);
    }
    if (where & 2) {
        forge(&m[1], k, E_ONE);
    }
    for (int i = 0; i < 2; ++i) {
        const mbe_parms in[3] = {m[i], m[i], m[i]};
        mbe_parms out3[3];
        zeroed(in, out3);
        z[i] = out3[0];
    }
    const int alias = where == 4;
    float fa[160], fz[160];
    short sa[160], sz[160];
    mbe_setThreadRngSeed(5u);
    if (sixteen) {
        mbe_synthesizeSpeech(sa, &m[0], alias ? &m[0] : &m[1]);
    } else {
        mbe_synthesizeSpeechf(fa, &m[0], alias ? &m[0] : &m[1]);
    }
    mbe_setThreadRngSeed(5u);
    if (sixteen) {
        mbe_synthesizeSpeech(sz, &z[0], alias ? &z[0] : &z[1]);
        for (int n = 0; n < 160; ++n) {
            assert(sa[n] == sz[n]);
        }
    } else {
        mbe_synthesizeSpeechf(fz, &z[0], alias ? &z[0] : &z[1]);
        assert(samples_finite(fa) && samples_alike(fa, fz));
    }
}

static void
test_public_synthesizer(void) {
    int cases = 0;
    for (int k = 0; k < K_COUNT; ++k) {
        /* forged before the call: the current model (1), the previous (2), both (3), one model as both (4) */
        for (int where = 1; where <= 4; ++where) {
            synth_case((enum klass)k, where, 0);
            synth_case((enum klass)k, where, 1);
            cases += 2;
        }
    }
    printf("untrusted magnitudes: mbe_synthesizeSpeechf()/mbe_synthesizeSpeech() on %d forged pairs as on their "
           "zeroed twins\n",
           cases);
}

int
main(void) {
    test_codec_paths();
    test_decoded_infinity();
    test_enhancement();
    test_public_synthesizer();
    puts("ALL OK");
    return 0;
}
