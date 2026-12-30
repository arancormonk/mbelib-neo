// SPDX-License-Identifier: GPL-2.0-or-later AND ISC
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 *
 * D-STAR parameter bit positions from mbelib (https://github.com/szechyjs/mbelib), ISC license:
 * Copyright (C) 2010 mbelib Author
 * GPG Key ID: 0xEA5EFE2C (9E7A 5527 9CDC EBF7 BF1B  D772 4F98 E863 EA5E FE2C)
 * Permission notice and disclaimer: docs/upstream-mbelib-attribution.md
 */

/*
 * The upper edge of the spectral amplitude prediction. A frame of L harmonics
 * is predicted from the previous frame's log2 amplitudes at the positions
 * (L(-1) / L) l, each between two of them, and above the previous frame's
 * harmonic count the previous top amplitude stands (TIA-102.BABA eqs 57 and
 * 79; TIA-102.BABA-1 eqs 15 and 45). So whatever a model holds above its own
 * count (an older frame's amplitudes, the initial values, anything a caller's
 * state carries there) reaches no decode and no encoding predicted from it.
 *
 * For every pair of a previous count and a frame's count from 9 to 56, with a
 * shaped previous model, the result from a model that holds the top amplitude
 * in every slot above its count (the equations' extension written out) is
 * compared, by bit pattern, with the result from the same model holding other
 * values there: large finite ones of either sign, and a NaN.
 *
 * - The three parameter decoders (P25's, which ProVoice shares, D-STAR's and
 *   rate 33's), through the public decoders, on a voice frame of each count
 *   the codec's pitch codes reach: the frame's log2 amplitudes and amplitudes.
 * - The IMBE encoder's quantization (mbe_imbe4400_quantize_amplitudes()): the
 *   88 bits, with the finite values (a NaN there is no input an encoder takes).
 * - The AMBE encoders' prediction step (ambe_enc_prediction()) with D-STAR's
 *   and rate 33's tables: the interpolated history and the residual.
 *
 * Where the count rises the decoders write the extension into the previous
 * model themselves, so those pairs passed before the edge was fixed; where it
 * does not rise, the top harmonic's upper tap read the slot above the count:
 * with a weight of 0 where the position is exact (a NaN there still made the
 * frame a NaN) and of up to 3.8e-6 where it rounds up.
 *
 * That comparison runs the library's prediction on both sides: it shows that
 * nothing above the count is read, not which value is read in its place. So
 * each path is also held to a value this test forms from the equations, on
 * every pair of counts, in every build but those with fast-math
 * (POSITIONS_AS_WRITTEN below):
 *
 * - The AMBE encoders' prediction: the interpolated history of a shaped
 *   previous model against this test's own interpolation of the model as the
 *   equations extend it (its first amplitude below it, its top amplitude
 *   above), every harmonic, by bit pattern where the build evaluates float
 *   arithmetic as written and within 4 float steps elsewhere.
 * - The decoders: a previous model that is zero but for its top amplitude,
 *   2^17, with large values above it, against a previous model of zeros. The
 *   frame after zeros is the frame's own residual, so the other must be that
 *   plus rho (w - mean w) 2^17, w the weight of the previous top amplitude in
 *   each harmonic's interpolation, the slots above the count counted with it
 *   (rho: eq 55 for P25, 0.65 for rate 33, and D-STAR's 0.8, which no public
 *   text gives). The mark is large so that the float steps of the decoder's
 *   sum are what limits the comparison: the bound is three float steps of
 *   rho 2^17 (0.012 or 0.023), where an upper tap that took zero would be
 *   off by rho 2^17 times its weight, less the share 1 / L the mean takes:
 *   3.2 to 3.9 times the bound at the one pair of the smallest weight,
 *   2^-20 (13 harmonics after 14), and 5.3 to 17 times at the other 43.
 * - The IMBE encoder's residuals (mbe_imbe4400_prediction_residual(), its
 *   prediction before any quantizer) against the same two models: after
 *   zeros a residual is the frame's log2 amplitude itself, and after the
 *   marked model that less rho (w - mean w) 2^17, within the same bound.
 */
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "ambe3600x2450_internal.h"
#include "ambe_encoder.h"
#include "imbe4400_internal.h"
#include "mbe_math.h"
#include "mbelib-neo/mbelib.h"
#include "running_extrema.h"

/* 1 where the test and the library both evaluate float arithmetic as written
 * (no fast-math in the library, no excess precision, no contraction: the
 * Debug builds on targets without x87 arithmetic), so that a value formed
 * here by the same operations equals the library's bit for bit. */
#if FLT_EVAL_METHOD == 0 && !defined(MBELIB_TEST_LIBRARY_FAST_MATH) && defined(MBELIB_TEST_FP_CONTRACT_OFF)
#define EXACT_ARITHMETIC 1
#else
#define EXACT_ARITHMETIC 0
#endif

/* 1 where the library forms the positions (L(-1) / L) l as this file does:
 * not where the library, or this file, is built with fast-math. There the
 * compiler may form a position another way (a reciprocal, another order) and
 * land a float step of the position away, which is as much as the edge the
 * comparisons with the equations read: they are left out in such a build,
 * and the comparison of each path with itself above stands alone. */
#if defined(MBELIB_TEST_LIBRARY_FAST_MATH) || defined(__FAST_MATH__) || defined(_M_FP_FAST)
#define POSITIONS_AS_WRITTEN 0
#else
#define POSITIONS_AS_WRITTEN 1
#endif

#define FIRST_COUNT 9
#define LAST_COUNT  56

/* What the slots above the model's count hold. */
enum above {
    ABOVE_TOP,      /* the top amplitude: the equations' extension */
    ABOVE_POSITIVE, /* large positive values, different in every slot */
    ABOVE_NEGATIVE, /* large negative values */
    ABOVE_NAN,
    ABOVE_KINDS
};

static const char* const above_names[ABOVE_KINDS] = {"the top amplitude", "large positive values",
                                                     "large negative values", "a NaN"};

static int failures;

static uint32_t
float_bits(float x) {
    uint32_t u;
    memcpy(&u, &x, sizeof(u));
    return u;
}

static float
float_of_bits(uint32_t u) {
    float x;
    memcpy(&x, &u, sizeof(x));
    return x;
}

/* A previous model of P harmonics with a shape (so that the interpolation
 * weighs) and `kind` above its count. Slot 0 takes the same kind: the
 * prediction reads the first amplitude there, whatever the model holds. */
static void
previous_model(mbe_parms* prev, int P, enum above kind) {
    mbe_parms cur, enh;
    mbe_initMbeParms(&cur, prev, &enh);
    prev->L = P;
    for (int l = 1; l <= P; l++) {
        /* Between 1.5 and 4.5, no two neighbours alike. */
        prev->log2Ml[l] = 3.0f + (1.5f * (float)(((l * 7) % 11) - 5) / 5.0f);
        prev->Ml[l] = exp2f(prev->log2Ml[l]);
    }
    for (int l = 0; l <= 56; l++) {
        if (l >= 1 && l <= P) {
            continue;
        }
        float value = prev->log2Ml[P];
        if (kind == ABOVE_POSITIVE) {
            value = 1.0e6f + (float)l;
        } else if (kind == ABOVE_NEGATIVE) {
            value = -1.0e6f - (float)l;
        } else if (kind == ABOVE_NAN) {
            value = float_of_bits(0x7FC00000u);
        }
        prev->log2Ml[l] = value;
        prev->Ml[l] = (kind == ABOVE_TOP) ? prev->Ml[P] : value;
    }
}

/* ---- the decoders ---- */

typedef int (*decode_fn)(const char* bits, mbe_parms* cur, mbe_parms* prev);
typedef void (*frame_fn)(int code, char bits[88]);

struct codec {
    const char* name;
    decode_fn decode;
    frame_fn frame;
    int codes; /* pitch codes tried: 0..codes-1 */
};

/* A P25 voice frame of pitch code b0: b0 in bits 0..5, 85 and 86, a fixed
 * pattern in the amplitude bits. */
static void
imbe_frame(int code, char bits[88]) {
    static const int b0_bits[8] = {0, 1, 2, 3, 4, 5, 85, 86};
    uint32_t state = 0x2593u;
    for (int i = 0; i < 88; i++) {
        state = (state * 1103515245u) + 12345u;
        bits[i] = (char)((state >> 16) & 1u);
    }
    for (int i = 0; i < 8; i++) {
        bits[b0_bits[i]] = (char)((code >> (7 - i)) & 1);
    }
    bits[87] = 0;
}

/* D-STAR's 49 parameter bits from b0..b8, at the positions its decoder reads
 * them (b8 a three-bit field). */
static void
dstar_frame(int code, char bits[88]) {
    static const int positions[9][9] = {
        {0, 1, 2, 3, 4, 5, 48, -1, -1},       {38, 39, 40, 41, -1, -1, -1, -1, -1},
        {6, 7, 8, 9, 42, 43, -1, -1, -1},     {10, 11, 12, 13, 14, 15, 16, 44, 45},
        {17, 18, 19, 20, 21, 46, 47, -1, -1}, {22, 23, 25, 26, -1, -1, -1, -1, -1},
        {27, 28, 29, 30, -1, -1, -1, -1, -1}, {31, 32, 33, 34, -1, -1, -1, -1, -1},
        {35, 36, 37, -1, -1, -1, -1, -1, -1},
    };
    static const int width[9] = {7, 4, 6, 9, 7, 4, 4, 4, 3};
    const int b[9] = {code, 15, 40, 301, 72, 3, 11, 9, 3};
    memset(bits, 0, 88);
    for (int f = 0; f < 9; f++) {
        for (int k = 0; k < width[f]; k++) {
            bits[positions[f][k]] = (char)((b[f] >> (width[f] - 1 - k)) & 1);
        }
    }
}

/* A rate-33 voice frame of pitch code b0, V/UV row 0, through the library's
 * own packer. */
static void
r33_frame(int code, char bits[88]) {
    const int b[9] = {code, 0, 20, 301, 72, 19, 11, 9, 5};
    memset(bits, 0, 88);
    mbe_ambe2450_pack(b, bits);
}

static const struct codec codecs[3] = {
    {"P25", mbe_decodeImbe4400Parms, imbe_frame, 208},
    {"D-STAR", mbe_decodeAmbe2400Parms, dstar_frame, 124},
    {"rate 33", mbe_decodeAmbe2450Parms, r33_frame, 120},
};

/* One pitch code per harmonic count the codec's voice codes reach, found by
 * decoding every code after the initial model; -1 where none does. */
static void
codes_by_count(const struct codec* c, int code_of[57]) {
    for (int L = 0; L <= 56; L++) {
        code_of[L] = -1;
    }
    for (int code = 0; code < c->codes; code++) {
        char bits[88];
        mbe_parms cur, prev, enh;
        mbe_initMbeParms(&cur, &prev, &enh);
        c->frame(code, bits);
        const int rc = c->decode(bits, &cur, &prev);
        if (rc == 0 && cur.L >= FIRST_COUNT && cur.L <= LAST_COUNT && code_of[cur.L] < 0) {
            code_of[cur.L] = code;
        }
    }
}

struct decoded {
    int rc;
    int L;
    float log2Ml[57];
    float Ml[57];
};

static void
decode_after(const struct codec* c, int code, int P, enum above kind, struct decoded* out) {
    char bits[88];
    mbe_parms cur, prev, enh;
    mbe_initMbeParms(&cur, &prev, &enh);
    previous_model(&prev, P, kind);
    c->frame(code, bits);
    memset(out, 0, sizeof(*out));
    out->rc = c->decode(bits, &cur, &prev);
    out->L = cur.L;
    memcpy(out->log2Ml, cur.log2Ml, sizeof(out->log2Ml));
    memcpy(out->Ml, cur.Ml, sizeof(out->Ml));
}

/* 1 if the two decodes are the same frame: status, count, and every active
 * log2 amplitude and amplitude by bit pattern. */
static int
same_decode(const struct decoded* a, const struct decoded* b) {
    if (a->rc != b->rc || a->L != b->L || a->L < 1 || a->L > 56) {
        return 0;
    }
    for (int l = 1; l <= a->L; l++) {
        if (float_bits(a->log2Ml[l]) != float_bits(b->log2Ml[l]) || float_bits(a->Ml[l]) != float_bits(b->Ml[l])) {
            return 0;
        }
    }
    return 1;
}

static void
test_decoder(const struct codec* c) {
    int code_of[57];
    int counts = 0, pairs = 0, differing = 0, shown = 0;
    codes_by_count(c, code_of);
    for (int L = FIRST_COUNT; L <= LAST_COUNT; L++) {
        if (code_of[L] < 0) {
            continue;
        }
        counts++;
        for (int P = FIRST_COUNT; P <= LAST_COUNT; P++) {
            struct decoded reference, other;
            int pair_differs = 0;
            decode_after(c, code_of[L], P, ABOVE_TOP, &reference);
            if (reference.rc != 0 || reference.L != L) {
                printf("FAIL %s: pitch code %d after %d harmonics: status %d, %d harmonics, wanted a voice frame of "
                       "%d\n",
                       c->name, code_of[L], P, reference.rc, reference.L, L);
                failures++;
                continue;
            }
            for (int kind = ABOVE_POSITIVE; kind < ABOVE_KINDS; kind++) {
                decode_after(c, code_of[L], P, (enum above)kind, &other);
                if (!same_decode(&reference, &other)) {
                    pair_differs = 1;
                    if (shown < 6) {
                        printf("FAIL %s decoder: %d harmonics after %d: the decode differs with %s above the previous "
                               "count (top log2 amplitude %.9g, with the top amplitude there %.9g)\n",
                               c->name, L, P, above_names[kind], (double)other.log2Ml[L], (double)reference.log2Ml[L]);
                        shown++;
                    }
                }
            }
            pairs++;
            differing += pair_differs;
        }
    }
    printf("%s decoder: %d harmonic counts reached, %d pairs of counts, %d of them reading above the previous count\n",
           c->name, counts, pairs, differing);
    if (counts != (LAST_COUNT - FIRST_COUNT) + 1) {
        printf("FAIL %s: only %d of the 48 harmonic counts reached\n", c->name, counts);
        failures++;
    }
    failures += differing;
}

/* ---- the IMBE encoder's quantization ---- */

/* eqs 46 and 47 in whole numbers of quarter samples: the harmonic count of
 * pitch code b0 is floor(0.9254 floor((b0 + 40.5) / 4)). */
static int
imbe_count(int b0) {
    const int quarter_periods = ((2 * b0) + 81) / 8;
    return (int)((9254L * (long)quarter_periods) / 10000L);
}

static void
imbe_encode_after(int b0, int L, int P, enum above kind, char bits[88]) {
    mbe_parms prev;
    unsigned char bands[12];
    float logm[57] = {0.0f};
    memset(bands, 1, sizeof(bands));
    previous_model(&prev, P, kind);
    for (int l = 1; l <= L; l++) {
        logm[l] = 2.5f + (1.25f * (float)(((l * 5) % 7) - 3) / 3.0f);
    }
    memset(bits, 0, 88);
    mbe_imbe4400_quantize_amplitudes(b0, bands, logm, &prev, 0, bits);
}

static void
test_imbe_encoder(void) {
    int pairs = 0, differing = 0, shown = 0, counts = 0;
    int code_of[57];
    for (int L = 0; L <= 56; L++) {
        code_of[L] = -1;
    }
    for (int b0 = 0; b0 < 208; b0++) {
        const int L = imbe_count(b0);
        if (L >= FIRST_COUNT && L <= LAST_COUNT && code_of[L] < 0) {
            code_of[L] = b0;
        }
    }
    for (int L = FIRST_COUNT; L <= LAST_COUNT; L++) {
        if (code_of[L] < 0) {
            continue;
        }
        counts++;
        for (int P = FIRST_COUNT; P <= LAST_COUNT; P++) {
            char reference[88], other[88];
            int pair_differs = 0;
            imbe_encode_after(code_of[L], L, P, ABOVE_TOP, reference);
            for (int kind = ABOVE_POSITIVE; kind <= ABOVE_NEGATIVE; kind++) {
                imbe_encode_after(code_of[L], L, P, (enum above)kind, other);
                if (memcmp(reference, other, sizeof(reference)) != 0) {
                    pair_differs = 1;
                    if (shown < 6) {
                        printf("FAIL IMBE encoder: %d harmonics after %d: the bits differ with %s above the previous "
                               "count\n",
                               L, P, above_names[kind]);
                        shown++;
                    }
                }
            }
            pairs++;
            differing += pair_differs;
        }
    }
    printf("IMBE encoder: %d harmonic counts, %d pairs of counts, %d of them reading above the previous count\n",
           counts, pairs, differing);
    if (counts != (LAST_COUNT - FIRST_COUNT) + 1) {
        printf("FAIL IMBE encoder: only %d of the 48 harmonic counts have a pitch code here\n", counts);
        failures++;
    }
    failures += differing;
}

/* ---- the AMBE encoders' prediction step ---- */

static void
ambe_predict_after(const struct ambe_enc_tables* tables, int L, int P, enum above kind, struct ambe_enc_frame* q) {
    mbe_parms prev;
    previous_model(&prev, P, kind);
    memset(q, 0, sizeof(*q));
    q->L = L;
    for (int l = 1; l <= L; l++) {
        q->a[l] = 2.5f + (1.25f * (float)(((l * 5) % 7) - 3) / 3.0f);
    }
    ambe_enc_mean_amplitude(q);
    ambe_enc_prediction(q, tables, &prev);
}

static void
test_ambe_encoder(const char* name, const struct ambe_enc_tables* tables) {
    int pairs = 0, differing = 0, shown = 0;
    for (int L = FIRST_COUNT; L <= LAST_COUNT; L++) {
        for (int P = FIRST_COUNT; P <= LAST_COUNT; P++) {
            struct ambe_enc_frame reference, other;
            int pair_differs = 0;
            ambe_predict_after(tables, L, P, ABOVE_TOP, &reference);
            for (int kind = ABOVE_POSITIVE; kind < ABOVE_KINDS; kind++) {
                int same = 1;
                ambe_predict_after(tables, L, P, (enum above)kind, &other);
                for (int l = 1; l <= L; l++) {
                    if (float_bits(reference.p[l]) != float_bits(other.p[l])
                        || float_bits(reference.Tl[l]) != float_bits(other.Tl[l])) {
                        same = 0;
                    }
                }
                if (!same) {
                    pair_differs = 1;
                    if (shown < 6) {
                        printf("FAIL %s encoder: %d harmonics after %d: the prediction differs with %s above the "
                               "previous count (top residual %.9g, with the top amplitude there %.9g)\n",
                               name, L, P, above_names[kind], (double)other.Tl[L], (double)reference.Tl[L]);
                        shown++;
                    }
                }
            }
            pairs++;
            differing += pair_differs;
        }
    }
    printf("%s encoder's prediction: %d pairs of counts, %d of them reading above the previous count\n", name, pairs,
           differing);
    failures += differing;
}

/* ---- against the equations ---- */

#if POSITIONS_AS_WRITTEN

/* How many floats apart two finite floats of one sign are, by their bit
 * patterns: 0 for the same value, 1 for neighbours. A value that is not
 * finite, or of the other sign, is as far as can be. */
static double
float_steps_apart(float a, float b) {
    const uint32_t x = float_bits(a), y = float_bits(b);
    if ((x & 0x7F800000u) == 0x7F800000u || (y & 0x7F800000u) == 0x7F800000u || ((x ^ y) & 0x80000000u) != 0u) {
        return 4294967296.0;
    }
    return (double)((x > y) ? (x - y) : (y - x));
}

/* The spacing of the floats at a positive, normal x, from its exponent (no
 * float subtraction, which x87 arithmetic would carry out wider). */
static double
float_step_at(float x) {
    int exponent = 0;
    (void)frexp((double)mbe_round_to_float(x), &exponent);
    return ldexp(1.0, exponent - 24);
}

/* A previous model as the equations read it: its own log2 amplitudes up to
 * its count, its top amplitude in every slot above (TIA-102.BABA eqs 57 and
 * 79, TIA-102.BABA-1 eqs 15 and 45) and its first amplitude below (eqs 14
 * and 44; in P25 as DVSI's decoder and this library read it). */
static void
extended_history(const mbe_parms* prev, float extended[58]) {
    const int P = prev->L;
    for (int j = 1; j <= 57; j++) {
        extended[j] = prev->log2Ml[(j <= P) ? j : P];
    }
    extended[0] = extended[1];
}

/* Harmonic l of L in the extended history of P harmonics: the two neighbours
 * of the position (P / L) l by its fraction (eqs 75 to 77's bracket). */
static float
interpolated(const float extended[58], int P, int L, int l) {
    const float position = mbe_prediction_position(P, L, l);
    const int k = (int)position;
    const float delta = position - (float)k;
    return (((float)1 - delta) * extended[k]) + (delta * extended[k + 1]);
}

static void
test_ambe_prediction_values(const char* name, const struct ambe_enc_tables* tables) {
    int pairs = 0, wrong = 0, shown = 0;
    double worst = 0.0;
    for (int L = FIRST_COUNT; L <= LAST_COUNT; L++) {
        for (int P = FIRST_COUNT; P <= LAST_COUNT; P++) {
            struct ambe_enc_frame q;
            mbe_parms prev;
            float extended[58];
            int pair_wrong = 0;
            previous_model(&prev, P, ABOVE_NEGATIVE);
            extended_history(&prev, extended);
            ambe_predict_after(tables, L, P, ABOVE_NEGATIVE, &q);
            for (int l = 1; l <= L; l++) {
                const float want = interpolated(extended, P, L, l);
                const double steps = float_steps_apart(q.p[l], want);
                worst = running_max(worst, steps);
                const int same = EXACT_ARITHMETIC ? (float_bits(q.p[l]) == float_bits(want)) : (steps <= 4.0);
                if (!same) {
                    pair_wrong = 1;
                    if (shown < 6) {
                        printf("FAIL %s encoder: %d harmonics after %d: harmonic %d is predicted from %.9g, the "
                               "equations give %.9g\n",
                               name, L, P, l, (double)q.p[l], (double)want);
                        shown++;
                    }
                }
            }
            pairs++;
            wrong += pair_wrong;
        }
    }
    printf("%s encoder's prediction against the equations (%s): %d pairs of counts, %d off, the largest difference "
           "%.3g float steps\n",
           name, EXACT_ARITHMETIC ? "by bit pattern" : "within 4 float steps", pairs, wrong, worst);
    failures += wrong;
}

/* What the decoders' check puts in the previous top amplitude, and the bound
 * on a harmonic's difference from the equations' value, in float steps of
 * rho times that amplitude (the largest term of the decoder's sum). */
#define TOP_MARK      131072.0f
#define DECODER_STEPS 3.0

/* A previous model of P harmonics, zero but for its top amplitude; large
 * negative values above its count where `marked` (zeros throughout
 * otherwise). */
static void
marked_model(mbe_parms* prev, int P, int marked) {
    mbe_parms cur, enh;
    mbe_initMbeParms(&cur, prev, &enh);
    prev->L = P;
    for (int l = 0; l <= 56; l++) {
        prev->log2Ml[l] = 0.0f;
        prev->Ml[l] = 1.0f;
        if (marked && l == P) {
            prev->log2Ml[l] = TOP_MARK;
        } else if (marked && l > P) {
            prev->log2Ml[l] = -1.0e6f - (float)l;
        }
    }
}

static void
decode_marked(const struct codec* c, int code, int P, int marked, struct decoded* out) {
    char bits[88];
    mbe_parms cur, prev, enh;
    mbe_initMbeParms(&cur, &prev, &enh);
    marked_model(&prev, P, marked);
    c->frame(code, bits);
    memset(out, 0, sizeof(*out));
    out->rc = c->decode(bits, &cur, &prev);
    out->L = cur.L;
    memcpy(out->log2Ml, cur.log2Ml, sizeof(out->log2Ml));
}

/* eq 55. */
static double
imbe_rho(int L) {
    if (L <= 15) {
        return (double)0.4f;
    }
    if (L <= 24) {
        return (double)((0.03f * (float)L) - 0.05f);
    }
    return (double)0.7f;
}

static void
test_decoder_values(const struct codec* c, int which) {
    int code_of[57];
    int pairs = 0, wrong = 0, shown = 0;
    double worst = 0.0;
    codes_by_count(c, code_of);
    for (int L = FIRST_COUNT; L <= LAST_COUNT; L++) {
        if (code_of[L] < 0) {
            continue;
        }
        const double rho = (which == 0) ? imbe_rho(L) : ((which == 1) ? (double)0.8f : (double)0.65f);
        const double step = float_step_at((float)(rho * (double)TOP_MARK));
        for (int P = FIRST_COUNT; P <= LAST_COUNT; P++) {
            struct decoded zeros, marked;
            double weight[57] = {0.0};
            double mean = 0.0;
            int pair_wrong = 0;
            decode_marked(c, code_of[L], P, 0, &zeros);
            decode_marked(c, code_of[L], P, 1, &marked);
            pairs++;
            if (zeros.rc != 0 || marked.rc != 0 || zeros.L != L || marked.L != L) {
                printf("FAIL %s: pitch code %d after %d harmonics: status %d and %d, %d and %d harmonics\n", c->name,
                       code_of[L], P, zeros.rc, marked.rc, zeros.L, marked.L);
                wrong++;
                continue;
            }
            for (int l = 1; l <= L; l++) {
                const float position = mbe_prediction_position(P, L, l);
                const int k = (int)position;
                const double delta = (double)(position - (float)k);
                weight[l] = ((k >= P) ? (1.0 - delta) : 0.0) + ((k + 1 >= P) ? delta : 0.0);
                mean += weight[l];
            }
            mean /= (double)L;
            for (int l = 1; l <= L; l++) {
                const double want = (double)zeros.log2Ml[l] + (rho * (double)TOP_MARK * (weight[l] - mean));
                const double off = fabs((double)marked.log2Ml[l] - want) / step;
                worst = running_max(worst, off);
                if (!(off <= DECODER_STEPS)) {
                    pair_wrong = 1;
                    if (shown < 6) {
                        printf("FAIL %s decoder: %d harmonics after %d: harmonic %d decodes to %.9g after the marked "
                               "model, the equations give %.9g\n",
                               c->name, L, P, l, (double)marked.log2Ml[l], want);
                        shown++;
                    }
                }
            }
            wrong += pair_wrong;
        }
    }
    printf("%s decoder against the equations: %d pairs of counts, %d off, the largest difference %.3g float steps "
           "(bound %.3g)\n",
           c->name, pairs, wrong, worst, DECODER_STEPS);
    failures += wrong;
}

/* The IMBE encoder's residuals against the same marked model: after zeros a
 * residual is the frame's own log2 amplitude, so after the marked model it is
 * that less rho (w - mean w) 2^17. */
static void
test_imbe_encoder_values(void) {
    int pairs = 0, wrong = 0, shown = 0;
    double worst = 0.0;
    for (int b0 = 0, L = FIRST_COUNT; L <= LAST_COUNT; L++) {
        while (b0 < 208 && imbe_count(b0) != L) {
            b0++;
        }
        if (b0 == 208) {
            printf("FAIL IMBE encoder: no pitch code of %d harmonics\n", L);
            failures++;
            break;
        }
        const double rho = imbe_rho(L);
        const double step = float_step_at((float)(rho * (double)TOP_MARK));
        float logm[57] = {0.0f};
        for (int l = 1; l <= L; l++) {
            logm[l] = 2.5f + (1.25f * (float)(((l * 5) % 7) - 3) / 3.0f);
        }
        for (int P = FIRST_COUNT; P <= LAST_COUNT; P++) {
            mbe_parms prev;
            float zeros[57] = {0.0f}, marked[57] = {0.0f};
            double weight[57] = {0.0};
            double mean = 0.0;
            int pair_wrong = 0;
            marked_model(&prev, P, 0);
            mbe_imbe4400_prediction_residual(b0, logm, &prev, zeros);
            marked_model(&prev, P, 1);
            mbe_imbe4400_prediction_residual(b0, logm, &prev, marked);
            for (int l = 1; l <= L; l++) {
                const float position = mbe_prediction_position(P, L, l);
                const int k = (int)position;
                const double delta = (double)(position - (float)k);
                weight[l] = ((k >= P) ? (1.0 - delta) : 0.0) + ((k + 1 >= P) ? delta : 0.0);
                mean += weight[l];
            }
            mean /= (double)L;
            for (int l = 1; l <= L; l++) {
                const double want = (double)zeros[l] - (rho * (double)TOP_MARK * (weight[l] - mean));
                const double off = fabs((double)marked[l] - want) / step;
                worst = running_max(worst, off);
                if (float_bits(zeros[l]) != float_bits(logm[l]) || !(off <= DECODER_STEPS)) {
                    pair_wrong = 1;
                    if (shown < 6) {
                        printf("FAIL IMBE encoder: %d harmonics after %d: harmonic %d has the residual %.9g after the "
                               "marked model (%.9g after zeros, its log2 amplitude %.9g), the equations give %.9g\n",
                               L, P, l, (double)marked[l], (double)zeros[l], (double)logm[l], want);
                        shown++;
                    }
                }
            }
            pairs++;
            wrong += pair_wrong;
        }
    }
    printf("IMBE encoder against the equations: %d pairs of counts, %d off, the largest difference %.3g float steps "
           "(bound %.3g)\n",
           pairs, wrong, worst, DECODER_STEPS);
    failures += wrong;
}

static void
test_against_equations(void) {
    for (int c = 0; c < 3; c++) {
        test_decoder_values(&codecs[c], c);
    }
    test_imbe_encoder_values();
    test_ambe_prediction_values("D-STAR", mbe_ambe2400_enc_tables());
    test_ambe_prediction_values("rate-33", mbe_ambe2450_enc_tables());
}

#else

static void
test_against_equations(void) {
    puts("against the equations: not compared in this build (the library or this test is built with fast-math, "
         "which does not fix the last place of a position)");
}

#endif

int
main(void) {
    for (int c = 0; c < 3; c++) {
        test_decoder(&codecs[c]);
    }
    test_imbe_encoder();
    test_ambe_encoder("D-STAR", mbe_ambe2400_enc_tables());
    test_ambe_encoder("rate-33", mbe_ambe2450_enc_tables());
    test_against_equations();
    if (failures != 0) {
        printf("%d failure(s)\n", failures);
        return 1;
    }
    puts("ALL OK");
    return 0;
}
