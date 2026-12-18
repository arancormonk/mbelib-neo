// SPDX-License-Identifier: GPL-2.0-or-later
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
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
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "ambe3600x2450_internal.h"
#include "ambe_encoder.h"
#include "imbe4400_internal.h"
#include "mbelib-neo/mbelib.h"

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

int
main(void) {
    for (int c = 0; c < 3; c++) {
        test_decoder(&codecs[c]);
    }
    test_imbe_encoder();
    test_ambe_encoder("D-STAR", mbe_ambe2400_enc_tables());
    test_ambe_encoder("rate-33", mbe_ambe2450_enc_tables());
    if (failures != 0) {
        printf("%d failure(s)\n", failures);
        return 1;
    }
    puts("ALL OK");
    return 0;
}
