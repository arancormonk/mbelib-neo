// SPDX-License-Identifier: GPL-2.0-or-later AND ISC
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 *
 * Tone index tables from mbelib (https://github.com/szechyjs/mbelib), ISC license:
 * Copyright (C) 2010 mbelib Author
 * GPG Key ID: 0xEA5EFE2C (9E7A 5527 9CDC EBF7 BF1B  D772 4F98 E863 EA5E FE2C)
 * Permission notice and disclaimer: docs/upstream-mbelib-attribution.md
 */

/* AMBE 3600x2400 encoder tests: frame FEC, DV byte packing, Golay,
 * encoder->decoder parameter-state parity, and tone frames. */
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include <stdio.h>
#include "mbelib-neo/mbelib.h"

#ifdef MBE_ENCODER_TEST_OOM
#include <string.h>

/* GNU link wrapping covers nine allocation points. Seven last as long as the
 * encoder, and it cannot do without them: the context, both plans, one
 * workspace per plan, and each PFFFT setup's twiddle allocation. The fork's
 * separate allocator translation unit makes both twiddles visible. The other
 * two are tables that PFFFT frees before pffft_new_setup() returns, one per
 * setup: they save time only, so without one the encoder is made all the same
 * and sends the same bits. Setup struct malloc failures are tested by the fork
 * itself. */
#define ENCODER_LASTING_ALLOCATIONS 7
#define ENCODER_ALLOCATIONS         (ENCODER_LASTING_ALLOCATIONS + 2)
#define ENCODER_LIVE_CALLOCS        4 /* the context, both plans and one table */
#define OOM_FRAMES                  12
void* encoder_real_alloc(size_t size) __asm__("__real_pffft_aligned_malloc");
void encoder_real_free(void* ptr) __asm__("__real_pffft_aligned_free");
void* encoder_real_calloc(size_t count, size_t size) __asm__("__real_calloc");
void* encoder_real_malloc(size_t size) __asm__("__real_malloc");
void encoder_real_heap_free(void* ptr) __asm__("__real_free");
extern void* encoder_fault_alloc(size_t size) __asm__("__wrap_pffft_aligned_malloc");
extern void encoder_track_free(void* ptr) __asm__("__wrap_pffft_aligned_free");
extern void* encoder_fault_calloc(size_t count, size_t size) __asm__("__wrap_calloc");
extern void* encoder_track_malloc(size_t size) __asm__("__wrap_malloc");
extern void encoder_track_heap_free(void* ptr) __asm__("__wrap_free");
static int allocation_count;
static int fail_at;
static int live_allocations;
static int heap_allocation_count;
static void* live_callocs[ENCODER_LIVE_CALLOCS];
static int live_calloc_numbers[ENCODER_LIVE_CALLOCS];
static int calloc_released[ENCODER_ALLOCATIONS + 1]; /* by the number of the allocation, from 1 */

extern void*
encoder_track_malloc(size_t size) {
    heap_allocation_count++;
    return encoder_real_malloc(size);
}

extern void*
encoder_fault_calloc(size_t count, size_t size) {
    allocation_count++;
    if (allocation_count == fail_at) {
        return NULL;
    }
    void* ptr = encoder_real_calloc(count, size);
    for (size_t i = 0; ptr != NULL && i < sizeof(live_callocs) / sizeof(live_callocs[0]); i++) {
        if (live_callocs[i] == NULL) {
            live_callocs[i] = ptr;
            live_calloc_numbers[i] = allocation_count;
            break;
        }
    }
    return ptr;
}

static int
live_calloc_count(void) {
    int count = 0;
    for (size_t i = 0; i < sizeof(live_callocs) / sizeof(live_callocs[0]); i++) {
        count += live_callocs[i] != NULL;
    }
    return count;
}

extern void
encoder_track_heap_free(void* ptr) {
    for (size_t i = 0; ptr != NULL && i < sizeof(live_callocs) / sizeof(live_callocs[0]); i++) {
        if (live_callocs[i] == ptr) {
            live_callocs[i] = NULL;
            if (live_calloc_numbers[i] <= ENCODER_ALLOCATIONS) {
                calloc_released[live_calloc_numbers[i]] = 1;
            }
        }
    }
    encoder_real_heap_free(ptr);
}

extern void*
encoder_fault_alloc(size_t size) {
    allocation_count++;
    if (allocation_count == fail_at) {
        return NULL;
    }
    void* ptr = encoder_real_alloc(size);
    if (ptr != NULL) {
        live_allocations++;
    }
    return ptr;
}

extern void
encoder_track_free(void* ptr) {
    if (ptr != NULL) {
        live_allocations--;
    }
    encoder_real_free(ptr);
}

/* The three encoders share the analysis front end and its allocations. */
struct oom_codec {
    const char* name;
    void* (*alloc)(void);
    void (*reset)(void* enc);
    void (*release)(void* enc);
    int (*encode)(void* enc, const float* pcm, char* bits, mbe_parms* cur, const mbe_parms* prev);
    int (*encode_short)(void* enc, const short* pcm, char* bits, mbe_parms* cur, const mbe_parms* prev);
};

static void*
dstar_alloc(void) {
    return mbe_ambe2400EncoderAlloc();
}

static void
dstar_reset(void* enc) {
    mbe_ambe2400EncoderReset(enc);
}

static void
dstar_release(void* enc) {
    mbe_ambe2400EncoderFree(enc);
}

static int
dstar_encode(void* enc, const float* pcm, char* bits, mbe_parms* cur, const mbe_parms* prev) {
    return mbe_encodeAmbe2400Parms(enc, pcm, bits, cur, prev);
}

static int
dstar_encode_short(void* enc, const short* pcm, char* bits, mbe_parms* cur, const mbe_parms* prev) {
    return mbe_encodeAmbe2400ParmsShort(enc, pcm, bits, cur, prev);
}

static void*
ambe2450_alloc(void) {
    return mbe_ambe2450EncoderAlloc();
}

static void
ambe2450_reset(void* enc) {
    mbe_ambe2450EncoderReset(enc);
}

static void
ambe2450_release(void* enc) {
    mbe_ambe2450EncoderFree(enc);
}

static int
ambe2450_encode(void* enc, const float* pcm, char* bits, mbe_parms* cur, const mbe_parms* prev) {
    return mbe_encodeAmbe2450Parms(enc, pcm, bits, cur, prev);
}

static int
ambe2450_encode_short(void* enc, const short* pcm, char* bits, mbe_parms* cur, const mbe_parms* prev) {
    return mbe_encodeAmbe2450ParmsShort(enc, pcm, bits, cur, prev);
}

static void*
imbe_alloc(void) {
    return mbe_imbe4400EncoderAlloc();
}

static void
imbe_reset(void* enc) {
    mbe_imbe4400EncoderReset(enc);
}

static void
imbe_release(void* enc) {
    mbe_imbe4400EncoderFree(enc);
}

static int
imbe_encode(void* enc, const float* pcm, char* bits, mbe_parms* cur, const mbe_parms* prev) {
    return mbe_encodeImbe4400Parms(enc, pcm, bits, cur, prev);
}

static int
imbe_encode_short(void* enc, const short* pcm, char* bits, mbe_parms* cur, const mbe_parms* prev) {
    return mbe_encodeImbe4400ParmsShort(enc, pcm, bits, cur, prev);
}

static const struct oom_codec oom_codecs[] = {
    {"ambe2400", dstar_alloc, dstar_reset, dstar_release, dstar_encode, dstar_encode_short},
    {"ambe2450", ambe2450_alloc, ambe2450_reset, ambe2450_release, ambe2450_encode, ambe2450_encode_short},
    {"imbe4400", imbe_alloc, imbe_reset, imbe_release, imbe_encode, imbe_encode_short},
};

static int
check_no_encode_allocations(const struct oom_codec* codec, void* enc, char sent[OOM_FRAMES][88]) {
    mbe_parms cur, prev, enhanced;
    float pcm[160];
    char bits[88];
    memset(sent, 0, sizeof(char[OOM_FRAMES][88]));
    mbe_initMbeParms(&cur, &prev, &enhanced);
    int before = allocation_count;
    int heap_before = heap_allocation_count;
    fail_at = before + 1;
    for (int frame = 0; frame < OOM_FRAMES; frame++) {
        for (int i = 0; i < 160; i++) {
            pcm[i] = frame < 6 ? 0.01f * sinf(0.1f * (float)i) : 0.0f;
            pcm[i] += (frame >= 8 && frame < 10) ? 0.1f * sinf(0.55f * (float)i) : 0.0f; /* a tone frame */
        }
        if (codec->encode(enc, pcm, sent[frame], &cur, &prev) < 0 || allocation_count != before
            || heap_allocation_count != heap_before) {
            return 1;
        }
        mbe_moveMbeParms(&cur, &prev);
    }
    codec->reset(enc);
    short shorts[160] = {0};
    return codec->encode_short(enc, shorts, bits, &cur, &prev) < 0 || allocation_count != before
           || heap_allocation_count != heap_before;
}

/* An encoder made with no failing allocation: its allocation count, the frames
 * it sends, and no allocation while it encodes. */
static int
check_whole_encoder(const struct oom_codec* codec, char sent[OOM_FRAMES][88], int* table_fails) {
    int target = fail_at;
    fail_at = 0;
    allocation_count = 0;
    memset(calloc_released, 0, sizeof(calloc_released));
    void* enc = codec->alloc();
    int lasting = live_allocations + live_calloc_count();
    if (enc == NULL || allocation_count != ENCODER_ALLOCATIONS || lasting != ENCODER_LASTING_ALLOCATIONS) {
        (void)fprintf(stderr, "%s: encoder allocation points: %d, want %d; lasting: %d, want %d\n", codec->name,
                      allocation_count, ENCODER_ALLOCATIONS, lasting, ENCODER_LASTING_ALLOCATIONS);
        codec->release(enc);
        return 1;
    }
    *table_fails = calloc_released[target];
    int failed = check_no_encode_allocations(codec, enc, sent);
    codec->release(enc);
    fail_at = target;
    return failed || live_allocations != 0 || live_calloc_count() != 0;
}

/* The encoder made while allocation fail_at fails: none where that one lasts,
 * and one that sends the same frames where it is a table. The count shows that
 * the table was not asked for again. */
static int
check_failed_allocation(const struct oom_codec* codec, char want[OOM_FRAMES][88], int table_fails) {
    char sent[OOM_FRAMES][88];
    int target = fail_at;
    allocation_count = 0;
    void* enc = codec->alloc();
    int made = enc != NULL;
    int failed = made != table_fails || allocation_count < target || (made && allocation_count != ENCODER_ALLOCATIONS);
    if (made && !failed) {
        failed = check_no_encode_allocations(codec, enc, sent) || memcmp(sent, want, sizeof(sent)) != 0;
    }
    codec->release(enc);
    if (failed || live_allocations != 0 || live_calloc_count() != 0) {
        (void)fprintf(stderr, "%s: failed allocation %d (table: %d): encoder=%d calls=%d live=%d callocs=%d\n",
                      codec->name, target, table_fails, made, allocation_count, live_allocations, live_calloc_count());
        return 1;
    }
    return 0;
}

/* Usage: test_ambe2400_encoder_oom ALLOCATION [ambe2400|ambe2450|imbe4400] */
int
main(int argc, char** argv) {
    const struct oom_codec* codec = &oom_codecs[0];
    char sent[OOM_FRAMES][88];
    char retried[OOM_FRAMES][88];
    int table_fails = 0;
    fail_at = 0;
    for (const char* p = argc >= 2 ? argv[1] : ""; *p != '\0' && fail_at <= ENCODER_ALLOCATIONS; p++) {
        fail_at = *p >= '0' && *p <= '9' ? (fail_at * 10) + (*p - '0') : ENCODER_ALLOCATIONS + 1;
    }
    for (size_t i = 0; argc == 3 && i < sizeof(oom_codecs) / sizeof(oom_codecs[0]); i++) {
        codec = strcmp(argv[2], oom_codecs[i].name) == 0 ? &oom_codecs[i] : codec;
    }
    if (fail_at < 1 || fail_at > ENCODER_ALLOCATIONS || argc > 3 || (argc == 3 && strcmp(argv[2], codec->name) != 0)) {
        return 1;
    }
    int target = fail_at;
    if (check_whole_encoder(codec, sent, &table_fails) || check_failed_allocation(codec, sent, table_fails)) {
        return 1;
    }
    fail_at = target;
    if (check_whole_encoder(codec, retried, &table_fails) || memcmp(sent, retried, sizeof(sent)) != 0) {
        return 1;
    }
    (void)printf("%s allocation failure: %s, no leaks; retry, reset and encoding: no allocations\n", codec->name,
                 table_fails ? "same frames without the table" : "NULL");
    return 0;
}
#else

#ifdef MBELIB_TEST_FENV_OVERFLOW
#include <fenv.h>
#endif
#include <float.h>
#include <stdint.h>
#include <string.h>

#include "ambe3600x2400_const.h"
#include "ambe3600x2400_internal.h"
#include "ambe_encoder.h"
#include "encoder_test_support.h"
#include "mbe_adaptive.h"
#include "mbe_ecc.h"
#include "mbe_encoder.h"
#include "mbe_tone.h"
#include "mbe_tone_detect.h"
#include "running_extrema.h"

static int
float_bits_equal(float a, float b) {
    uint32_t a_bits, b_bits;
    memcpy(&a_bits, &a, sizeof(a_bits));
    memcpy(&b_bits, &b, sizeof(b_bits));
    return a_bits == b_bits;
}

/* Bitwise identity of two parameter sets, compared as bytes. */
static int
parms_identical(const mbe_parms* a, const mbe_parms* b) {
    unsigned char x[sizeof(mbe_parms)];
    unsigned char y[sizeof(mbe_parms)];
    memcpy(x, a, sizeof(x));
    memcpy(y, b, sizeof(y));
    return memcmp(x, y, sizeof(x)) == 0;
}

/* At most 2^127 in magnitude: a range test on the bit pattern read from
 * memory, which unlike an exponent-mask test or a by-value float survives
 * fast-math. */
static int
float_finite(const float* x) {
    uint32_t bits;
    memcpy(&bits, x, sizeof(bits));
    return (bits & 0x7FFFFFFFu) <= 0x7F000000u;
}

/* w0, gamma, and log2Ml and Ml over the model's harmonics are finite. */
static int
model_finite(const mbe_parms* mp) {
    int ok = float_finite(&mp->w0) && float_finite(&mp->gamma) && mp->L >= 1 && mp->L <= 56;
    for (int l = 1; ok && l <= mp->L; l++) {
        ok = float_finite(&mp->log2Ml[l]) && float_finite(&mp->Ml[l]);
    }
    return ok;
}

/* b0 as the decoder reads it: bits 0..5, then bit 48. */
static int
b0_of(const char d[49]) {
    int b0 = (unsigned char)d[48];
    for (int i = 0; i < 6; i++) {
        b0 |= (int)d[i] << (6 - i);
    }
    return b0;
}

/* The voicing row, a bit for each kilohertz from the lowest (8) to the highest (1). */
static int
b1_of(const char d[49]) {
    return (d[38] << 3) | (d[39] << 2) | (d[40] << 1) | d[41];
}

static uint32_t rng = 0xC0FFEE;

static uint32_t
rnd(void) {
    rng = rng * 1664525u + 1013904223u;
    return rng >> 8;
}

static int
test_frame_roundtrip(void) {
    int fails = 0;
    for (int it = 0; it < 4096; it++) {
        char d[49], fr[4][24], out[49];
        mbe_process_result res;
        for (int i = 0; i < 49; i++) {
            d[i] = (char)(rnd() & 1);
        }
        if (mbe_encodeAmbe3600x2400Frame(d, fr) != 0) {
            fails++;
            continue;
        }
        int errs = mbe_decodeAmbe3600x2400Frame((const char (*)[24])fr, out, &res);
        int mism = 0;
        for (int i = 0; i < 49; i++) {
            if (i != 24 && d[i] != out[i]) {
                mism++;
            }
        }
        if (errs != 0 || mism) {
            fails++;
            if (fails < 5) {
                printf("  frame rt: errs=%d mism=%d\n", errs, mism);
            }
        }
    }
    printf("frame FEC roundtrip: %s (%d fails / 4096)\n", fails ? "FAIL" : "ok", fails);
    return fails;
}

static int
test_frame_single_bit_errors(void) {
    for (int it = 0; it < 128; it++) {
        char d[49], fr[4][24], damaged[4][24], out[49];
        for (int i = 0; i < 49; i++) {
            d[i] = (char)(rnd() & 1);
        }
        if (mbe_encodeAmbe3600x2400Frame(d, fr) != 0) {
            return 1;
        }
        for (int plane = 0; plane < 2; plane++) {
            for (int bit = 0; bit < 12; bit++) {
                memcpy(damaged, fr, sizeof(fr));
                damaged[plane][12 - plane + bit] ^= 1;
                if (mbe_decodeAmbe3600x2400Frame((const char (*)[24])damaged, out, NULL) != 1) {
                    return 1;
                }
                for (int i = 0; i < 49; i++) {
                    if (i != 24 && d[i] != out[i]) {
                        return 1;
                    }
                }
            }
        }
    }
    puts("single-bit data error correction: ok (all C0/C1 data positions)");
    return 0;
}

static int
test_dv_bytes(void) {
    int fails = 0;
    for (int it = 0; it < 4096; it++) {
        char fr[4][24], back[4][24];
        unsigned char b[9], b2[9];
        for (int p = 0; p < 4; p++) {
            for (int i = 0; i < 24; i++) {
                fr[p][i] = (char)(rnd() & 1);
            }
        }
        mbe_encodeDStarDVData((const char (*)[24])fr, b);
        mbe_decodeDStarDVData(b, back);
        mbe_encodeDStarDVData((const char (*)[24])back, b2);
        if (memcmp(b, b2, 9) != 0) {
            fails++;
        }
        const int carried[4] = {24, 23, 11, 14};
        for (int p = 0; p < 4; p++) {
            for (int i = 0; i < carried[p]; i++) {
                if (fr[p][i] != back[p][i]) {
                    fails++;
                }
            }
        }
    }
    /* permutation sanity: every (plane,idx) hit exactly once */
    {
        char fr[4][24];
        unsigned char b[9];
        int hits = 0;
        int used_ok = 1;
        for (int p = 0; p < 4; p++) {
            for (int i = 0; i < 24; i++) {
                memset(fr, 0, sizeof fr);
                fr[p][i] = 1;
                mbe_encodeDStarDVData((const char (*)[24])fr, b);
                int ones = 0;
                for (int k = 0; k < 9; k++) {
                    for (int q = 0; q < 8; q++) {
                        ones += (b[k] >> q) & 1;
                    }
                }
                if (ones == 1) {
                    hits++;
                }
                int expect = (p == 0) || (p == 1 && i <= 22) || (p == 2 && i <= 10) || (p == 3 && i <= 13);
                if (ones != expect) {
                    used_ok = 0;
                    printf("  dv: plane %d idx %d reaches air %d times (expected %d)\n", p, i, ones, expect);
                }
            }
        }
        printf("  dv: %d of 96 plane slots carried (72 expected), used-set matches decoder layout: %s\n", hits,
               used_ok ? "yes" : "NO");
        if (hits != 72 || !used_ok) {
            fails++;
        }
    }
    printf("DV byte pack/unpack inverse: %s (%d fails)\n", fails ? "FAIL" : "ok", fails);
    return fails;
}

static int
test_golay(void) {
    int fails = 0;
    for (int it = 0; it < 4096; it++) {
        char in[12], cw[23], out[23];
        for (int i = 0; i < 12; i++) {
            in[i] = (char)((it >> (11 - i)) & 1);
        }
        mbe_golay2312_encode(in, cw);
        int errs = mbe_golay2312(cw, out);
        int mism = 0;
        for (int i = 0; i < 12; i++) {
            if (out[22 - i] != in[i]) {
                mism++;
            }
        }
        if (errs != 0 || mism || memcmp(cw, out, 23) != 0) {
            fails++;
        }
    }
    printf("golay encode->decode: %s (%d fails / 4096)\n", fails ? "FAIL" : "ok", fails);
    return fails;
}

/* Synthetic speech-like test signal: harmonic tone with pitch glide, bursts
 * of noise, and silences. */
static void
gen_signal(short* pcm, int n) {
    double ph = 0;
    for (int i = 0; i < n; i++) {
        int seg = (i / 1600) % 6; /* 200 ms segments */
        double t = (double)i / 8000.0;
        double v = 0;
        if (seg == 0 || seg == 1 || seg == 3) {
            double f0 = 120.0 + 60.0 * sin(2 * M_PI * 0.7 * t);
            ph += 2 * M_PI * f0 / 8000.0;
            for (int h = 1; h <= 20; h++) {
                v += sin(h * ph) / (h * 0.8 + 0.5);
            }
            v *= 0.25 * (0.6 + 0.4 * sin(2 * M_PI * 3.0 * t));
        } else if (seg == 2) {
            v = 0.05 * (((double)(rnd() & 0xffff) / 32768.0) - 1.0);
        } else if (seg == 4) {
            v = 0.0; /* silence */
        } else {
            double f0 = 200.0;
            ph += 2 * M_PI * f0 / 8000.0;
            for (int h = 1; h <= 10; h++) {
                v += sin(h * ph) / h;
            }
            v *= 0.15;
        }
        if (v > 0.99) {
            v = 0.99;
        }
        if (v < -0.99) {
            v = -0.99;
        }
        pcm[i] = (short)(v * 32767.0);
    }
}

static int
test_state_parity(mbe_ambe2400_encoder* enc) {
    mbe_ambe2400EncoderReset(enc);

    enum { FRAMES = 600 };

    static short pcm[FRAMES * 160];
    gen_signal(pcm, FRAMES * 160);

    mbe_parms e_cur, e_prev, e_enh; /* encoder chain */
    mbe_parms d_cur, d_prev, d_enh; /* independent decoder chain */
    mbe_initMbeParms(&e_cur, &e_prev, &e_enh);
    mbe_initMbeParms(&d_cur, &d_prev, &d_enh);

    int bad_frames = 0, voice = 0, first_bad = -1;
    float worst = 0;
    int worst_frame = -1, worst_l = -1;
    int L_mism = 0, Vl_mism = 0, gamma_mism = 0, w0_mism = 0, log2_mism = 0, Ml_mism = 0, mark_mism = 0;
    int unvoiced = 0, marked = 0;
    for (int f = 0; f < FRAMES; f++) {
        char d[49];
        unsigned char saved_prev[sizeof(e_prev)];
        memcpy(saved_prev, &e_prev, sizeof(e_prev));
        int r = mbe_encodeAmbe2400ParmsShort(enc, pcm + (size_t)f * 160, d, &e_cur, &e_prev);
        unsigned char after_prev[sizeof(e_prev)];
        memcpy(after_prev, &e_prev, sizeof(e_prev));
        if (memcmp(saved_prev, after_prev, sizeof(e_prev)) != 0) {
            return 1;
        }
        if (r != 0) {
            printf("  encode returned %d at frame %d\n", r, f);
            return 1;
        }
        int dr = mbe_decodeAmbe2400Parms(d, &d_cur, &d_prev);
        voice++;
        if (dr != 0) {
            printf("  frame %d: decoder returned %d for a voice frame\n", f, dr);
            bad_frames++;
        }
        int frame_bad = 0;
        unsigned char decoder_w0[sizeof(d_cur.w0)], encoder_w0[sizeof(e_cur.w0)];
        memcpy(decoder_w0, &d_cur.w0, sizeof(decoder_w0));
        memcpy(encoder_w0, &e_cur.w0, sizeof(encoder_w0));
        if (memcmp(decoder_w0, encoder_w0, sizeof(decoder_w0)) != 0) {
            w0_mism++;
            frame_bad = 1;
        }
        if (d_cur.L != e_cur.L) {
            L_mism++;
            frame_bad = 1;
        }
        if (!float_bits_equal(d_cur.gamma, e_cur.gamma)) {
            gamma_mism++;
            frame_bad = 1;
        }
        for (int l = 1; l <= d_cur.L && l <= 56; l++) {
            if (d_cur.Vl[l] != e_cur.Vl[l]) {
                Vl_mism++;
                frame_bad = 1;
            }
            float dl = fabsf(d_cur.log2Ml[l] - e_cur.log2Ml[l]);
            if (dl > worst) {
                worst = dl;
                worst_frame = f;
                worst_l = l;
            }
            if (!float_bits_equal(d_cur.log2Ml[l], e_cur.log2Ml[l])) {
                log2_mism++;
                frame_bad = 1;
            }
            if (!float_bits_equal(d_cur.Ml[l], e_cur.Ml[l])) {
                Ml_mism++;
                frame_bad = 1;
            }
        }
        /* The frame mark (PHIl[0]), by bit pattern: b0 123, the fixed code of
         * a frame with no voiced band, is marked MBE_FRAME_MARK_PITCH_ABSENT. */
        if (!float_bits_equal(d_cur.PHIl[0], e_cur.PHIl[0])) {
            mark_mism++;
            frame_bad = 1;
        }
        unvoiced += enc_no_voiced_band(&d_cur);
        marked += mbe_frame_mark(&d_cur) != MBE_FRAME_MARK_NONE;
        if (frame_bad) {
            bad_frames++;
            if (first_bad < 0) {
                first_bad = f;
            }
        }
        mbe_moveMbeParms(&d_cur, &d_prev);
        mbe_moveMbeParms(&e_cur, &e_prev);
    }
    printf("encoder/decoder state parity over %d frames (%d voice):\n", FRAMES, voice);
    printf("  frames with any mismatch: %d (first at %d)\n", bad_frames, first_bad);
    printf("  L mismatches: %d, gamma mismatches: %d, Vl mismatches: %d\n", L_mism, gamma_mism, Vl_mism);
    printf("  bitwise w0 mismatches: %d\n", w0_mism);
    printf("  bitwise log2Ml mismatches: %d, bitwise Ml mismatches: %d\n", log2_mism, Ml_mism);
    printf("  worst |log2Ml| diff: %g (frame %d, l=%d)\n", worst, worst_frame, worst_l);
    printf("  frame mark mismatches: %d; frames with no voiced band: %d, marked frames: %d\n", mark_mism, unvoiced,
           marked);
    return (bad_frames || unvoiced == 0) ? 1 : 0;
}

static int
test_c1_parity(void) {
    for (unsigned word = 0; word < 4096; word++) {
        char d[49] = {0}, fr[4][24], cw[23];
        for (int i = 0; i < 12; i++) {
            d[i] = (char)((word >> (11 - i)) & 1u);
        }
        for (int i = 12; i < 49; i++) {
            d[i] = (char)(rnd() & 1u);
        }
        if (mbe_encodeAmbe3600x2400Frame(d, fr) != 0) {
            printf("C1 parity: frame encode failed for seed %u\n", word);
            return 1;
        }
        mbe_golay2312_encode(d + 12, cw);
        unsigned parity = 0;
        for (int i = 0; i < 23; i++) {
            parity ^= (unsigned)cw[i];
        }
        uint32_t pr = word * 16u;
        for (int i = 1; i <= 24; i++) {
            pr = (173u * pr + 13849u) & 65535u;
        }
        if (fr[2][10] != (char)(parity ^ (pr >> 15))) {
            printf("C1 parity: scrambled parity mismatch for seed %u\n", word);
            return 1;
        }
    }
    puts("C1 scrambled even parity: ok (4096 seeds)");
    return 0;
}

static int
test_invalid_arguments(mbe_ambe2400_encoder* enc) {
    mbe_ambe2400EncoderReset(enc);
    float pcm[160] = {0};
    short shorts[160] = {0};
    char d[49] = {0}, fr[4][24] = {{0}};
    unsigned char bytes[9] = {0};
    mbe_parms c, p, h;
    mbe_initMbeParms(&c, &p, &h);
    const int invalid = MBE_STATUS_INVALID_ARGUMENT;

    const struct {
        const char* name;
        int status;
    } cases[] = {
        {"float PCM: null context", mbe_encodeAmbe2400Parms(NULL, pcm, d, &c, &p)},
        {"short PCM: null context", mbe_encodeAmbe2400ParmsShort(NULL, shorts, d, &c, &p)},
        {"float PCM: null samples", mbe_encodeAmbe2400Parms(enc, NULL, d, &c, &p)},
        {"float PCM: null bits", mbe_encodeAmbe2400Parms(enc, pcm, NULL, &c, &p)},
        {"float PCM: null current parameters", mbe_encodeAmbe2400Parms(enc, pcm, d, NULL, &p)},
        {"float PCM: null previous parameters", mbe_encodeAmbe2400Parms(enc, pcm, d, &c, NULL)},
        {"short PCM: null samples", mbe_encodeAmbe2400ParmsShort(enc, NULL, d, &c, &p)},
        {"short PCM: null bits", mbe_encodeAmbe2400ParmsShort(enc, shorts, NULL, &c, &p)},
        {"short PCM: null current parameters", mbe_encodeAmbe2400ParmsShort(enc, shorts, d, NULL, &p)},
        {"short PCM: null previous parameters", mbe_encodeAmbe2400ParmsShort(enc, shorts, d, &c, NULL)},
        {"frame encode: null bits", mbe_encodeAmbe3600x2400Frame(NULL, fr)},
        {"frame encode: null frame", mbe_encodeAmbe3600x2400Frame(d, NULL)},
        {"DV encode: null frame", mbe_encodeDStarDVData(NULL, bytes)},
        {"DV encode: null bytes", mbe_encodeDStarDVData((const char (*)[24])fr, NULL)},
        {"DV decode: null bytes", mbe_decodeDStarDVData(NULL, fr)},
        {"DV decode: null frame", mbe_decodeDStarDVData(bytes, NULL)},
    };

    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
        if (cases[i].status != invalid) {
            printf("invalid arguments: %s returned %d (expected %d)\n", cases[i].name, cases[i].status, invalid);
            return 1;
        }
    }
    for (int i = 0; i < 49; i++) {
        d[i] = 2;
        if (mbe_encodeAmbe3600x2400Frame(d, fr) != MBE_STATUS_INVALID_BITS) {
            printf("invalid arguments: frame encode accepted invalid bit at index %d\n", i);
            return 1;
        }
        d[i] = 0;
    }
    /* A frame cell that is not 0 or 1 (2 would pack as 0, 3 as 1) is refused
     * before anything is written: the bytes keep what they held. */
    static const char bad_cells[] = {2, 3, (char)0x7f};
    for (int cell = 0; cell < 96; cell++) {
        for (size_t v = 0; v < sizeof(bad_cells); v++) {
            char frame[4][24] = {{0}};
            unsigned char packed[9];
            unsigned char before[9];
            for (int k = 0; k < 9; k++) {
                packed[k] = (unsigned char)(0xA5u ^ (unsigned)(k * 17));
            }
            memcpy(before, packed, sizeof(before));
            frame[cell / 24][cell % 24] = bad_cells[v];
            if (mbe_encodeDStarDVData((const char (*)[24])frame, packed) != MBE_STATUS_INVALID_BITS
                || memcmp(packed, before, sizeof(before)) != 0) {
                printf("invalid arguments: DV encode accepted %d in cell %d or wrote its bytes\n", bad_cells[v], cell);
                return 1;
            }
        }
    }
    return 0;
}

/* A rejected frame (non-finite or absurdly large samples) leaves the stream
 * exactly as if the frame had never been offered. */
static int
test_invalid_samples(mbe_ambe2400_encoder* enc) {
    const float bad_values[] = {NAN, INFINITY, -INFINITY, 3.40282347e38f /* FLT_MAX */, 2097152.0f};
    for (size_t b = 0; b < sizeof(bad_values) / sizeof(bad_values[0]); b++) {
        char reference[30][49] = {{0}};
        char observed[30][49] = {{0}};
        for (int pass = 0; pass < 2; pass++) {
            mbe_parms cur, prev, enhanced;
            mbe_ambe2400EncoderReset(enc);
            mbe_initMbeParms(&cur, &prev, &enhanced);
            for (int f = 0; f < 30; f++) {
                float pcm[160];
                for (int i = 0; i < 160; i++) {
                    pcm[i] = 0.2f * sinf((float)(2.0 * M_PI * 200.0 * (f * 160 + i) / 8000.0));
                }
                if (pass == 1 && f == 10) {
                    float bad[160];
                    memcpy(bad, pcm, sizeof(bad));
                    bad[37] = bad_values[b];
                    char unused[49];
                    mbe_parms before = cur;
                    if (mbe_encodeAmbe2400Parms(enc, bad, unused, &cur, &prev) != MBE_STATUS_INVALID_ARGUMENT
                        || !parms_identical(&before, &cur)) {
                        printf("invalid samples: value %zu was not rejected cleanly\n", b);
                        return 1;
                    }
                }
                char* bits = (pass == 0) ? reference[f] : observed[f];
                if (mbe_encodeAmbe2400Parms(enc, pcm, bits, &cur, &prev) < 0) {
                    return 1;
                }
                mbe_moveMbeParms(&cur, &prev);
            }
        }
        if (memcmp(reference, observed, sizeof(reference)) != 0) {
            printf("invalid samples: value %zu changed the stream\n", b);
            return 1;
        }
    }
    puts("non-finite and out-of-range samples are rejected without touching state");
    return 0;
}

/* A prediction history with a non-finite or out-of-range log2Ml or gamma, or
 * one from which the model would overflow, is rejected with cur_mp untouched.
 * D-STAR's gain is absolute, so a large but finite gamma(-1) is no hazard: it
 * encodes, and the model is the decoder's own for the emitted bits. */
static int
test_bad_history(mbe_ambe2400_encoder* enc) {
    float pcm[160] = {0};
    char d[49];
    for (int k = 0; k < 4; k++) {
        mbe_parms cur, prev, enhanced;
        mbe_ambe2400EncoderReset(enc);
        mbe_initMbeParms(&cur, &prev, &enhanced);
        const mbe_parms before = cur;
        if (k == 0) {
            prev.log2Ml[3] = NAN;
        } else if (k == 1) {
            prev.log2Ml[0] = INFINITY;
        } else if (k == 2) {
            prev.gamma = -3e9f;
        } else if (k == 3) {
            /* Finite, but the prediction overflows: log2 +1000 over the lower
             * half of the harmonics and -1000 over the rest. */
            for (int l = 0; l <= 56; l++) {
                prev.log2Ml[l] = (2 * l <= prev.L) ? 1000.0f : -1000.0f;
            }
        }
        if (mbe_encodeAmbe2400Parms(enc, pcm, d, &cur, &prev) != MBE_STATUS_INVALID_ARGUMENT) {
            printf("bad history case %d was not rejected\n", k);
            return 1;
        }
        if (!parms_identical(&cur, &before)) {
            printf("bad history case %d changed cur_mp\n", k);
            return 1;
        }
    }
    {
        mbe_parms cur, prev, enhanced, decoded, history;
        mbe_ambe2400EncoderReset(enc);
        mbe_initMbeParms(&cur, &prev, &enhanced);
        prev.gamma = 1000.0f;
        history = prev;
        if (mbe_encodeAmbe2400Parms(enc, pcm, d, &cur, &prev) != 0
            || mbe_decodeAmbe2400Parms(d, &decoded, &history) != 0 || !model_finite(&cur)
            || !float_bits_equal(cur.gamma, decoded.gamma)) {
            puts("a history with gamma 1000 did not encode as the decoder decodes it");
            return 1;
        }
    }
    puts("malformed and overflowing prediction histories are rejected");
    return 0;
}

/* The floor fit's envelope energy, in double precision, where none overflows. */
static double
ref_envelope_energy(const float* a, int L, double mean_a, double mean, double s) {
    double energy = 0.0;
    for (int l = 1; l <= L; l++) {
        energy += exp2(2.0 * (mean + (s * ((double)a[l] - mean_a))));
    }
    return energy;
}

/* mbe_encoder_fit_floor()'s flattening factor, found in double precision. */
static double
ref_fit_floor_factor(const float* a, int L, double mean_a, double floor_mean) {
    const double target = ref_envelope_energy(a, L, mean_a, mean_a, 1.0);
    double lo = 0.0;
    double hi = (ref_envelope_energy(a, L, mean_a, floor_mean, 0.0) >= target) ? 0.0 : 1.0;
    for (int i = 0; i < 30 && hi > 0.0; i++) {
        double mid = 0.5 * (lo + hi);
        if (ref_envelope_energy(a, L, mean_a, floor_mean, mid) > target) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    return hi;
}

/* The floor fit compares envelope energies. A floor far above speech (a
 * prediction history with gamma 150 puts it 73 log2 steps up) or one harmonic
 * 90 steps above the rest (an input near the +-2^20 limit) must not overflow
 * them, which fast-math code may not do, and the fit must still agree with a
 * double-precision one. The overflow flag is checked only where CMake says it
 * means something (MBELIB_TEST_FENV_OVERFLOW: an unoptimized IEEE build). */
static int
test_fit_floor_range(void) {
    static const struct {
        int L;
        float top, rest, floor_mean;
    } cases[] = {{14, 5.0f, 1.0f, 73.0f}, {20, 45.0f, -45.0f, 0.0f}, {20, 2.0f, -6.0f, -1.0f}};

    for (size_t k = 0; k < sizeof(cases) / sizeof(cases[0]); k++) {
        float a[57] = {0};
        float in[57] = {0};
        float mean_a = 0.0f;
        for (int l = 1; l <= cases[k].L; l++) {
            in[l] = (l == 1) ? cases[k].top : cases[k].rest + (0.25f * (float)(l % 3));
            a[l] = in[l];
            mean_a += in[l];
        }
        mean_a /= (float)cases[k].L;
        int overflowed = 0;
#ifdef MBELIB_TEST_FENV_OVERFLOW
        feclearexcept(FE_OVERFLOW);
#endif
        float mean = mbe_encoder_fit_floor(a, cases[k].L, mean_a, cases[k].floor_mean);
#ifdef MBELIB_TEST_FENV_OVERFLOW
        overflowed = fetestexcept(FE_OVERFLOW) != 0;
#endif
        double factor = ref_fit_floor_factor(in, cases[k].L, mean_a, cases[k].floor_mean);
        int bad = overflowed || !float_finite(&mean);
        for (int l = 1; l <= cases[k].L; l++) {
            double want = (double)cases[k].floor_mean + (factor * ((double)in[l] - (double)mean_a));
            bad |= !float_finite(&a[l]) || fabs((double)a[l] - want) > 1e-3 * (1.0 + fabs((double)in[l] - mean_a));
        }
        if (bad) {
            printf("floor fit case %zu: overflow %d, factor %.6f\n", k, overflowed, factor);
            return 1;
        }
    }
    puts("floor fit: no overflow far beyond speech, agrees with a double-precision fit");
    return 0;
}

/* The frame's gain on a gently sloped envelope: gamma_raw = mean + 0.5 log2 L. */
static void
gain_frame(struct ambe_enc_frame* q, float gamma_raw) {
    memset(q, 0, sizeof(*q));
    q->L = 20;
    const float mean = gamma_raw - (0.5f * log2f(20.0f));
    for (int l = 1; l <= q->L; l++) {
        q->a[l] = mean + (0.05f * ((float)l - 10.5f));
    }
    ambe_enc_mean_amplitude(q);
}

/* D-STAR's gain quantizer picks the absolute level 2 Dg[k] - 0.09 nearest the
 * frame's gain whatever gamma(-1) is: each level maps to itself, the decision
 * between neighbours is their midpoint, the ends clamp, and a frame below the
 * lowest level has its envelope fitted to the level that one plays. */
static int
test_gain_quantizer(void) {
    const struct ambe_enc_tables* t = mbe_ambe2400_enc_tables();
    static const float priors[3] = {-5.0f, 0.0f, 9.0f};
    struct ambe_enc_frame q;
    mbe_parms prev, cur, enh;
    mbe_initMbeParms(&cur, &prev, &enh);
    for (int h = 0; h < 3; h++) {
        prev.gamma = priors[h];
        for (int k = 0; k < 64; k++) {
            const float level = (2.0f * AmbePlusDg[k]) - 0.09f;
            gain_frame(&q, level);
            ambe_enc_quantize_gain(&q, t, &prev);
            /* Every level is distinct (entry 63 lies above 62), so each maps to itself. */
            if (q.b[2] != k || fabsf(q.gamma_q - level) > 1e-5f) {
                printf("gain quantizer: level %d (gamma(-1) %.1f) gave %d\n", k, (double)priors[h], q.b[2]);
                return 1;
            }
            if (k < 63) {
                const float next = (2.0f * AmbePlusDg[k + 1]) - 0.09f;
                const float mid = 0.5f * (level + next);
                gain_frame(&q, mid - 1e-3f);
                ambe_enc_quantize_gain(&q, t, &prev);
                int below = q.b[2];
                gain_frame(&q, mid + 1e-3f);
                ambe_enc_quantize_gain(&q, t, &prev);
                if (below != k || q.b[2] != k + 1) {
                    printf("gain quantizer: decision between %d and %d misplaced\n", k, k + 1);
                    return 1;
                }
            }
        }
        gain_frame(&q, 40.0f);
        ambe_enc_quantize_gain(&q, t, &prev);
        if (q.b[2] != 63) {
            puts("gain quantizer: a gain above the top level did not clamp");
            return 1;
        }
        gain_frame(&q, -6.0f);
        ambe_enc_quantize_gain(&q, t, &prev);
        if (q.b[2] != 0 || fabsf(q.gamma_q + 0.09f) > 1e-6f
            || fabsf(q.mean_a - (-0.09f - (0.5f * log2f(20.0f)))) > 1e-5f) {
            puts("gain quantizer: a frame below the lowest level was not fitted to it");
            return 1;
        }
    }
    puts("D-STAR gain quantizer: absolute levels, midpoints, ends and floor fit");
    return 0;
}

/* The decoder's own highest states encode. The frame b0..b8 = {118, 0, 63, 511,
 * 123, 13, 0, 0, 0} takes log2Ml[1] past 48 by its 70th repeat, where it stays
 * at 48.5; a bound on the history any tighter than the overflow itself would
 * refuse it. */
static int
test_reachable_history(mbe_ambe2400_encoder* enc) {
    static const char frame[] = "1110111111111111111110110010000000000000001111110";
    const int repeats[] = {70, 200};
    for (size_t r = 0; r < sizeof(repeats) / sizeof(repeats[0]); r++) {
        mbe_parms cur, prev, enhanced;
        char d[49];
        for (int i = 0; i < 49; i++) {
            d[i] = (char)(frame[i] - '0');
        }
        mbe_initMbeParms(&cur, &prev, &enhanced);
        for (int f = 0; f < repeats[r]; f++) {
            if (mbe_decodeAmbe2400Parms(d, &cur, &prev) != 0) {
                return 1;
            }
            mbe_moveMbeParms(&cur, &prev);
        }
        if (prev.log2Ml[1] <= 48.0f) {
            printf("reachable history: log2Ml[1] %.4f after %d repeats\n", (double)prev.log2Ml[1], repeats[r]);
            return 1;
        }
        float pcm[160];
        for (int i = 0; i < 160; i++) {
            pcm[i] = 0.9f * sinf((float)(2.0 * M_PI * 150.0 * i / 8000.0));
        }
        mbe_ambe2400EncoderReset(enc);
        if (mbe_encodeAmbe2400Parms(enc, pcm, d, &cur, &prev) != 0 || !model_finite(&cur)) {
            printf("reachable history after %d repeats was rejected\n", repeats[r]);
            return 1;
        }
        if (b0_of(d) >= 126) {
            printf("reachable history: b0 %d is not a voice frame\n", b0_of(d));
            return 1;
        }
    }
    puts("the decoder's highest states (log2Ml past 48) encode");
    return 0;
}

static int
test_prediction_boundaries(mbe_ambe2400_encoder* enc) {
    mbe_ambe2400EncoderReset(enc);
    const int counts[] = {-7, 1, 10, 56, 99};
    for (size_t test = 0; test < sizeof(counts) / sizeof(counts[0]); test++) {
        mbe_parms cur, prev, enhanced, decoded, decode_prev;
        char bits[49];
        short pcm[160];
        mbe_initMbeParms(&cur, &prev, &enhanced);
        prev.L = counts[test];
        for (int l = 0; l <= 56; l++) {
            prev.log2Ml[l] = (float)l * 0.125f;
            prev.Ml[l] = exp2f(prev.log2Ml[l]);
        }
        /* Deliberately poison the zero tap; the decoder replaces it with [1]. */
        prev.log2Ml[0] = -12.0f;
        decode_prev = prev;
        decoded = cur;
        for (int i = 0; i < 160; i++) {
            pcm[i] = (short)(3000.0f * sinf(0.08f * (float)i));
        }
        if (mbe_encodeAmbe2400ParmsShort(enc, pcm, bits, &cur, &prev) != 0
            || mbe_decodeAmbe2400Parms(bits, &decoded, &decode_prev) != 0) {
            return 1;
        }
        if (cur.L != decoded.L || !float_bits_equal(cur.gamma, decoded.gamma)) {
            return 1;
        }
        for (int l = 1; l <= cur.L; l++) {
            if (!float_bits_equal(cur.log2Ml[l], decoded.log2Ml[l])) {
                return 1;
            }
        }
        if (prev.L != counts[test] || prev.log2Ml[0] != -12.0f) {
            return 1;
        }
    }
    puts("prediction boundary taps and harmonic-count clamps: ok");
    return 0;
}

/* D-STAR pitch law calibrated on DVSI's AMBE-3000 vectors (cycles per sample). */
static double
dstar_f0(int b0) {
    return exp2(-4.24738 - 0.0217705 * (b0 + 0.5));
}

/* A check of the D-STAR DECODER that this encoder test keeps beside its own
 * (the encoder's stored model is compared with the decoder's by bit pattern in
 * test_state_parity()): the decoder sizes L from b0 with the calibrated law
 * (the code's nominal pitch) across the voice range, like the AMBE+2 table:
 * every harmonic at or below 0.9254 x 4 kHz, the top harmonic DVSI's D-STAR
 * decoder synthesizes; it stores the fundamental the table gives the code, a
 * whole number N of 2^-19 cycle per sample (here b0 13, 40, 76, 100 and 123),
 * and the law's where the table has no entry (b0 0): test_params.c checks
 * every code. b0 124, the silence frame, decodes as voice with the AMBE+2
 * silence model instead. */
static int
test_pitch_law(void) {
    for (int code = 0; code <= 123; code++) {
        mbe_parms cur, prev, enhanced;
        char d[49] = {0};
        mbe_initMbeParms(&cur, &prev, &enhanced);
        for (int bit = 0; bit < 6; bit++) {
            d[bit] = (char)((code >> (6 - bit)) & 1);
        }
        d[48] = (char)(code & 1);
        if (mbe_decodeAmbe2400Parms(d, &cur, &prev) != 0) {
            continue;
        }
        int want = (int)(0.9254 * 0.5 / dstar_f0(code));
        want = want < 9 ? 9 : (want > 56 ? 56 : want);
        if (cur.L != want) {
            printf("pitch law: b0 %d gives L %d, want %d\n", code, cur.L, want);
            return 1;
        }
    }
    static const int codes[] = {0, 13, 40, 76, 100, 123};
    static const int steps[] = {0, 22519, 14979, 8701, 6060, 4281};
    for (size_t i = 0; i < sizeof(codes) / sizeof(codes[0]); i++) {
        mbe_parms cur, prev, enhanced;
        char d[49] = {0};
        mbe_initMbeParms(&cur, &prev, &enhanced);
        for (int bit = 0; bit < 6; bit++) {
            d[bit] = (char)((codes[i] >> (6 - bit)) & 1);
        }
        d[48] = (char)(codes[i] & 1);
        if (mbe_decodeAmbe2400Parms(d, &cur, &prev) != 0) {
            printf("pitch law: b0 %d did not decode as voice\n", codes[i]);
            return 1;
        }
        double want = (steps[i] != 0) ? 2.0 * M_PI * (double)steps[i] / 524288.0 : 2.0 * M_PI * dstar_f0(codes[i]);
        if (!(fabs((double)cur.w0 / want - 1.0) <= ((steps[i] != 0) ? 1e-7 : 1e-5))) { /* a NaN fails */
            printf("pitch law: b0 %d gives w0 %.7f, want %.7f\n", codes[i], (double)cur.w0, want);
            return 1;
        }
    }
    {
        mbe_parms cur, prev, enhanced;
        char d[49] = {0};
        mbe_initMbeParms(&cur, &prev, &enhanced);
        for (int bit = 0; bit < 6; bit++) {
            d[bit] = (char)((124 >> (6 - bit)) & 1);
        }
        d[48] = 0;
        if (mbe_decodeAmbe2400Parms(d, &cur, &prev) != 0 || cur.L != 14
            || fabs((double)cur.w0 / (2.0 * M_PI / 32.0) - 1.0) > 1e-6) {
            printf("pitch law: b0 124 gives L %d, w0 %.7f, want the silence model\n", cur.L, (double)cur.w0);
            return 1;
        }
    }
    puts("pitch law: b0 0..123 follow the calibrated D-STAR law and harmonic count, b0 124 the silence model");
    return 0;
}

static int
test_pitch_endpoint(mbe_ambe2400_encoder* enc, int period, int expected_b0) {
    mbe_ambe2400EncoderReset(enc);
    mbe_parms c, p, h;
    char d[49];
    float pcm[160];
    mbe_initMbeParms(&c, &p, &h);
    /* A long steady run, so period 20 exposes the old interior-minimum fallback.
     * The second harmonic keeps a 400 Hz fundamental from being a single tone. */
    for (int frame = 0; frame < 200; frame++) {
        for (int i = 0; i < 160; i++) {
            int phase = (frame * 160 + i) % period;
            double x = 2.0 * M_PI * phase / period;
            pcm[i] = (float)(0.1 * (sin(x) + (0.5 * sin(2.0 * x))));
        }
        if (mbe_encodeAmbe2400Parms(enc, pcm, d, &c, &p) != 0) {
            return 1;
        }
        mbe_moveMbeParms(&c, &p);
    }
    int b0 = b0_of(d);
    printf("pitch period %d: b0=%d (expected %d)\n", period, b0, expected_b0);
    return b0 != expected_b0;
}

static int
test_dc_noise(mbe_ambe2400_encoder* enc) {
    mbe_ambe2400EncoderReset(enc);
    mbe_parms c, p, h;
    char d[49];
    float pcm[160];
    int voiced = 0, total = 0;
    mbe_initMbeParms(&c, &p, &h);
    for (int frame = 0; frame < 40; frame++) {
        for (int i = 0; i < 160; i++) {
            pcm[i] = 0.1f + 0.01f * ((float)(rnd() & 65535u) / 32768.0f - 1.0f);
        }
        if (mbe_encodeAmbe2400Parms(enc, pcm, d, &c, &p) != 0) {
            return 1;
        }
        if (frame >= 10) {
            total += c.L;
            for (int l = 1; l <= c.L; l++) {
                voiced += c.Vl[l];
            }
        }
        mbe_moveMbeParms(&c, &p);
    }
    printf("DC-offset noise: %d/%d voiced harmonics\n", voiced, total);
    return voiced * 20 > total; /* at most 5% */
}

static double
gauss_noise(void) {
    double sum = 0.0;
    for (int i = 0; i < 12; i++) {
        sum += (double)(rnd() & 0xffffu) / 65536.0;
    }
    return sum - 6.0;
}

/* Formant-like envelope: -6 dB/oct tilt with peaks near 500, 1500, 2500 Hz. */
static double
vowel_envelope(double hz) {
    double peaks = 1.0 + (2.0 * exp(-pow((hz - 500.0) / 150.0, 2))) + (1.5 * exp(-pow((hz - 1500.0) / 200.0, 2)))
                   + exp(-pow((hz - 2500.0) / 250.0, 2));
    return peaks / (1.0 + (hz / 300.0));
}

enum fixture_kind {
    FIX_NOISE,
    FIX_COLORED_NOISE,
    FIX_VOWEL,
    FIX_MIXED,
    FIX_MISSING_F0,
    FIX_STRONG_H2,
    FIX_GLIDE,
    FIX_ONSET
};

struct fixture {
    enum fixture_kind kind;
    double f0;    /* Hz; the glide starts here and doubles over the run */
    double level; /* noise RMS or harmonic scale, full scale = 1 */
    double phase[64];
    double lowpass;
};

static double
fixture_f0(const struct fixture* fx, int frame) {
    return (fx->kind == FIX_GLIDE) ? fx->f0 * pow(2.0, (double)frame / 150.0) : fx->f0;
}

static double
fixture_harmonics(struct fixture* fx, double f0) {
    double v = 0.0;
    for (int h = 1; h < 64 && h * f0 < 3800.0; h++) {
        double hz = h * f0;
        double a = vowel_envelope(hz);
        if ((fx->kind == FIX_MIXED && hz >= 2000.0) || (fx->kind == FIX_MISSING_F0 && h == 1)) {
            a = 0.0;
        } else if (fx->kind == FIX_STRONG_H2 && h == 2) {
            a *= 3.0;
        }
        fx->phase[h] += 2.0 * M_PI * hz / 8000.0;
        v += a * sin(fx->phase[h]);
    }
    return v * fx->level;
}

static void
fixture_frame(struct fixture* fx, int frame, float pcm[160]) {
    const double f0 = fixture_f0(fx, frame);
    for (int i = 0; i < 160; i++) {
        double v;
        if (fx->kind == FIX_NOISE || (fx->kind == FIX_ONSET && frame < 40)) {
            v = fx->level * gauss_noise();
        } else if (fx->kind == FIX_COLORED_NOISE) {
            fx->lowpass = (0.8 * fx->lowpass) + (fx->level * gauss_noise()); /* -6 dB/oct above ~300 Hz */
            v = fx->lowpass;
        } else {
            v = fixture_harmonics(fx, f0);
            if (fx->kind == FIX_MIXED) {
                v += 0.05 * fx->level * gauss_noise(); /* about 30 dB below the harmonics */
            }
        }
        pcm[i] = (float)v;
    }
}

struct fixture_stats {
    int frames;
    int voiced_harmonics;
    int harmonics;
    int band_voiced[4];
    int mixed_rows;
    int b0_close;
    int octave_errors;
};

static int
ideal_b0(double hz) {
    return (int)lround(((log2(hz / 8000.0) + 4.24738) / -0.0217705) - 0.5);
}

/* Encode a fixture and count decisions on settled voice frames. */
static int
run_fixture(mbe_ambe2400_encoder* enc, struct fixture* fx, int frames, int settle, struct fixture_stats* st) {
    mbe_parms cur, prev, enhanced;
    memset(st, 0, sizeof(*st));
    mbe_ambe2400EncoderReset(enc);
    mbe_initMbeParms(&cur, &prev, &enhanced);
    for (int f = 0; f < frames; f++) {
        float pcm[160];
        char d[49];
        fixture_frame(fx, f, pcm);
        int r = mbe_encodeAmbe2400Parms(enc, pcm, d, &cur, &prev);
        if (r < 0) {
            return 1;
        }
        if (r == 0 && f >= settle) {
            int b0 = (unsigned char)d[48];
            for (int i = 0; i < 6; i++) {
                b0 |= (int)(unsigned char)d[i] << (6 - i);
            }
            int b1 = b1_of(d);
            int want = ideal_b0(fixture_f0(fx, f));
            st->frames++;
            for (int l = 1; l <= cur.L; l++) {
                st->voiced_harmonics += cur.Vl[l];
                st->harmonics++;
            }
            for (int band = 0; band < 4; band++) {
                st->band_voiced[band] += (b1 >> (3 - band)) & 1;
            }
            st->mixed_rows += (b1 == 0x0c);
            st->b0_close += (b0 >= want - 1 && b0 <= want + 1);
            int distance = (b0 > want) ? b0 - want : want - b0;
            st->octave_errors += (distance > 30); /* 2^(30 * 0.021336) is about 1.56 */
        }
        mbe_moveMbeParms(&cur, &prev);
    }
    return 0;
}

/* Noise of any colour and level is unvoiced (the old encoder voiced all of it). */
static int
test_noise_unvoiced(mbe_ambe2400_encoder* enc) {
    const struct {
        enum fixture_kind kind;
        double level;
    } cases[] = {{FIX_NOISE, 0.1}, {FIX_NOISE, 0.0056}, {FIX_COLORED_NOISE, 0.03}};

    for (size_t c = 0; c < sizeof(cases) / sizeof(cases[0]); c++) {
        for (int seed = 0; seed < 3; seed++) {
            struct fixture fx = {.kind = cases[c].kind, .level = cases[c].level};
            struct fixture_stats st;
            rng = 0x1234u + (uint32_t)(seed * 7919);
            if (run_fixture(enc, &fx, 200, 50, &st) != 0 || st.harmonics == 0) {
                return 1;
            }
            if (st.voiced_harmonics * 20 > st.harmonics) {
                printf("noise case %zu seed %d: %d/%d voiced harmonics\n", c, seed, st.voiced_harmonics, st.harmonics);
                return 1;
            }
        }
    }
    puts("noise (white -20/-45 dBFS, coloured): at most 5% voiced harmonics");
    return 0;
}

/* Steady vowels across the pitch range are voiced and on pitch. */
static int
test_vowels_voiced(mbe_ambe2400_encoder* enc) {
    const double f0s[] = {66.0, 70.0, 95.0, 120.0, 150.0, 200.0, 240.0, 310.0};
    for (size_t i = 0; i < sizeof(f0s) / sizeof(f0s[0]); i++) {
        struct fixture fx = {.kind = FIX_VOWEL, .f0 = f0s[i], .level = 0.05};
        struct fixture_stats st;
        if (run_fixture(enc, &fx, 150, 50, &st) != 0 || st.frames == 0) {
            return 1;
        }
        for (int band = 0; band < 4; band++) {
            if (st.band_voiced[band] * 20 < st.frames * 19) {
                printf("vowel %.0f Hz: band %d voiced in %d/%d frames\n", f0s[i], band, st.band_voiced[band],
                       st.frames);
                return 1;
            }
        }
        if (st.b0_close * 20 < st.frames * 19) {
            printf("vowel %.0f Hz: b0 within 1 in %d/%d frames\n", f0s[i], st.b0_close, st.frames);
            return 1;
        }
    }
    puts("vowels 66-310 Hz: voiced in all bands, b0 within 1");
    return 0;
}

/* Harmonics below 2 kHz with noise above are voiced only below 2 kHz. */
static int
test_mixed_bands(mbe_ambe2400_encoder* enc) {
    struct fixture fx = {.kind = FIX_MIXED, .f0 = 200.0, .level = 0.05};
    struct fixture_stats st;
    rng = 0xBEEFu;
    if (run_fixture(enc, &fx, 150, 50, &st) != 0 || st.frames == 0) {
        return 1;
    }
    printf("harmonics below 2 kHz, noise above: b1 = 0x0c in %d/%d frames\n", st.mixed_rows, st.frames);
    return st.mixed_rows * 10 < st.frames * 9;
}

/*
 * A voice goes on by the bits that were sent. A quiet 100 Hz vowel under a 650 Hz tone and two strong tones near 2.6
 * kHz fits in its lowest 500 Hz, but the tone outweighs that half of the first kilohertz, and no bit is set. Then the
 * vowel and the tone alone grow, and the next frame, the first that holds more of them than of what was before, is
 * tracked below 68 Hz: strongly periodic, but at no pitch near the one before, it may go on with a voice and not start
 * one. It is not voiced. Without the two strong tones the quiet part is sent voiced, and that frame goes on from it.
 * Every frame after the growth is half periodic, E(P) 0.50, and unvoiced.
 */
static int
test_going_on_by_bits(mbe_ambe2400_encoder* enc) {
    enum { FRAMES = 33, GROWN = 21, GROWS_AT = ((GROWN - 1) * 160) + 120, SETTLED = GROWN + 2 };

    int fails = 0;
    for (int over = 0; over <= 1; over++) {
        struct enc_fixture fx = {.kind = ENC_VOWEL, .f0 = 100.0, .level = 0.05};
        mbe_parms cur, prev, enhanced;
        int quiet = 0, grown = 0, later = 0;
        mbe_ambe2400EncoderReset(enc);
        mbe_initMbeParms(&cur, &prev, &enhanced);
        for (int f = 0; f < FRAMES; f++) {
            float pcm[160];
            char d[49];
            enc_fixture_frame(&fx, f, pcm);
            for (int i = 0; i < 160; i++) {
                const int n = (f * 160) + i;
                const double t = 2.0 * M_PI * n / 8000.0;
                double v = pcm[i];
                if (n >= GROWS_AT) {
                    v += 0.0629 * sin(650.0 * t);
                } else {
                    v = (0.2 * v) + (0.0065 * sin(650.0 * t));
                    v += over ? (0.08 * sin(2650.0 * t)) + (0.048 * sin(2550.0 * t)) : 0.0;
                }
                pcm[i] = (float)v;
            }
            if (mbe_encodeAmbe2400Parms(enc, pcm, d, &cur, &prev) != 0) {
                return 1;
            }
            quiet += f >= 2 && f < GROWN && b1_of(d) != 0;
            grown += f == GROWN && b1_of(d) != 0;
            later += f >= SETTLED && b1_of(d) != 0;
            mbe_moveMbeParms(&cur, &prev);
        }
        printf("a voice that grows after a quiet one %s: %d of 19 quiet frames voiced, the grown one after them %s, %d "
               "later\n",
               over ? "under strong tones" : "alone", quiet, grown ? "voiced" : "not", later);
        fails += quiet != (over ? 0 : 19) || grown != (over ? 0 : 1) || later != 0;
    }
    return fails != 0;
}

/*
 * The noise limit only lowers eq (37)'s threshold. Noise from 3 to 4 kHz stops where a 200 Hz voice begins that is as
 * loud there and faint below. For such a voice eq (37) allows a fit error of 0.1, a third of what it does for most, and
 * the limit alone would allow 0.25. With a tenth of the voice's high part between its harmonics the error there is 0.15
 * and the last bit is not set; with none it is. The others always are.
 */
static int
test_noise_limit_only_lowers(mbe_ambe2400_encoder* enc) {
    enum { FRAMES = 90, VOICE_FROM = 60 };

    static float noise[FRAMES * 160];
    int fails = 0;
    enc_rng = 0x5eedu;
    enc_band_noise(noise, FRAMES * 160, 3000.0, 3950.0, 0.02);
    for (int between = 0; between <= 1; between++) {
        const double high = 0.02 * sqrt(2.0 / 5.0); /* five harmonics from 3 kHz on */
        mbe_parms cur, prev, enhanced;
        int last = 0, others = 0;
        mbe_ambe2400EncoderReset(enc);
        mbe_initMbeParms(&cur, &prev, &enhanced);
        for (int f = 0; f < FRAMES; f++) {
            float pcm[160];
            char d[49];
            for (int i = 0; i < 160; i++) {
                const double t = 2.0 * M_PI * ((f * 160) + i) / 8000.0;
                double v = 0.0;
                for (int h = 1; h <= 19; h++) {
                    v += ((h < 15) ? 0.007 : high) * sin((200.0 * h * t) + (0.7 * h * h));
                    v += (between && h >= 15) ? sqrt(0.1) * high * sin((((200.0 * h) + 100.0) * t) + (0.4 * h * h))
                                              : 0.0;
                }
                pcm[i] = (f < VOICE_FROM) ? noise[(f * 160) + i] : (float)v;
            }
            if (mbe_encodeAmbe2400Parms(enc, pcm, d, &cur, &prev) != 0) {
                return 1;
            }
            last += f >= VOICE_FROM + 3 && (b1_of(d) & 1) != 0;
            others += f >= VOICE_FROM + 3 && (b1_of(d) >> 1) == 7;
            mbe_moveMbeParms(&cur, &prev);
        }
        printf("a voice at the level of the noise before it, %s between its harmonics: above 3 kHz %d of 27 frames "
               "voiced, below %d\n",
               between ? "a tenth" : "nothing", last, others);
        fails += last != (between ? 0 : 27) || others != 27;
    }
    return fails != 0;
}

/* Frame f of a 100 Hz voice with four harmonics in each 500 Hz column, none on an edge, at 8 times `level` below 2 kHz
 * and 3 times above. `column` holds only the power of harmonics at `level`, the share `between` of it half way between
 * them, with alternating signs, so that no harmonic takes any of it up; the other column of its kilohertz is empty. */
static void
column_voice_frame(int f, int column, double level, double between, float pcm[160]) {
    for (int i = 0; i < 160; i++) {
        const double t = 2.0 * M_PI * ((f * 160) + i) / 8000.0;
        double v = 0.0;
        for (int h = 1; h < 40; h++) {
            const int k = h / 5;
            const double harmonic = sin((100.0 * h * t) + (0.7 * h * h));
            if (h % 5 == 0 || (k != column && k / 2 == column / 2)) {
                continue;
            }
            if (k == column) {
                v += sqrt(1.0 - between) * harmonic;
                v += sqrt(between) * ((h % 2) ? -1.0 : 1.0) * sin(((100.0 * h) + 50.0) * t);
            } else {
                v += ((k < 4) ? 8.0 : 3.0) * harmonic;
            }
        }
        pcm[i] = (float)(level * v);
    }
}

/*
 * The noise limit holds in each 500 Hz column. White noise is learned, and a 100 Hz voice starts 10 to 18 dB over it
 * but for one column, which is as loud as the noise was and a part of which lies between the harmonics. The fit error
 * there, 0.20 to 0.27, passes eq (37), which allows 0.32 to 0.38, and not the limit of 0.13 to 0.16: the bit of that
 * kilohertz is not set, as it is where silence came before. The other three always are.
 */
static int
test_noise_limit_each_column(mbe_ambe2400_encoder* enc) {
    enum { FRAMES = 84, VOICE_FROM = 60 };

    static const double between[8] = {0.22, 0.22, 0.22, 0.22, 0.22, 0.22, 0.28, 0.35}; /* for errors about alike */
    const double level = 0.01 * sqrt(2.0 / 8.0 / 4.0); /* four harmonics for an eighth of noise at 0.01 */
    int fails = 0;
    for (int column = 0; column < 8; column++) {
        for (int noise = 0; noise <= 1; noise++) {
            const int want = noise ? 15 & ~(8 >> (column / 2)) : 15;
            mbe_parms cur, prev, enhanced;
            int wrong = 0;
            enc_rng = 0x5eedu;
            mbe_ambe2400EncoderReset(enc);
            mbe_initMbeParms(&cur, &prev, &enhanced);
            for (int f = 0; f < FRAMES; f++) {
                float pcm[160] = {0};
                char d[49];
                if (f >= VOICE_FROM) {
                    column_voice_frame(f, column, level, between[column], pcm);
                }
                for (int i = 0; noise && f < VOICE_FROM && i < 160; i++) {
                    pcm[i] = (float)(0.01 * enc_gauss());
                }
                if (mbe_encodeAmbe2400Parms(enc, pcm, d, &cur, &prev) != 0) {
                    return 1;
                }
                wrong += f >= VOICE_FROM + 3 && b1_of(d) != want;
                mbe_moveMbeParms(&cur, &prev);
            }
            if (wrong != 0) {
                printf("noise limit in column %d after %s: %d frames not sent as b1 %d\n", column,
                       noise ? "noise" : "silence", wrong, want);
                fails++;
            }
        }
    }
    printf("the noise limit in each 500 Hz column: %d of 16 voices wrong\n", fails);
    return fails != 0;
}

/* Pitch cases that trip simple trackers: no octave errors once settled. */
static int
test_pitch_cases(mbe_ambe2400_encoder* enc) {
    const struct {
        double f0;
        const char* name;
        enum fixture_kind kind;
        int settle;
    } cases[] = {{240.0, "240 Hz", FIX_VOWEL, 3},
                 {120.0, "missing fundamental", FIX_MISSING_F0, 3},
                 {150.0, "dominant 2nd harmonic", FIX_STRONG_H2, 3},
                 {100.0, "100-200 Hz glide", FIX_GLIDE, 3},
                 {150.0, "onset after noise", FIX_ONSET, 43}};

    for (size_t c = 0; c < sizeof(cases) / sizeof(cases[0]); c++) {
        struct fixture fx = {.kind = cases[c].kind, .f0 = cases[c].f0, .level = 0.05};
        struct fixture_stats st;
        rng = 0xC0DEu;
        if (run_fixture(enc, &fx, 150, cases[c].settle, &st) != 0 || st.frames == 0) {
            return 1;
        }
        if (st.octave_errors != 0 || st.b0_close * 20 < st.frames * 19) {
            printf("%s: %d octave errors, b0 within 1 in %d/%d frames\n", cases[c].name, st.octave_errors, st.b0_close,
                   st.frames);
            return 1;
        }
    }
    puts("pitch: 240 Hz, missing fundamental, strong 2nd harmonic, glide, onset: on pitch");
    return 0;
}

/* Level of a steady 140 Hz voice, amplitude * sum sin(h x) / h over the given
 * number of harmonics, encoded and then decoded by the process path, in dB re
 * an RMS of 32768 on the int16 scale (float output is int16 / 7). The first 20
 * frames are skipped. */
static double
decoded_level_db(mbe_ambe2400_encoder* enc, double amplitude, int harmonics) {
    mbe_ambe2400EncoderReset(enc);
    mbe_parms ec, ep, eh, dc, dp, dh;
    mbe_initMbeParms(&ec, &ep, &eh);
    mbe_initMbeParms(&dc, &dp, &dh);
    double phase = 0.0, sum = 0.0;
    int n = 0;
    for (int frame = 0; frame < 80; frame++) {
        float pcm[160], out[160];
        char bits[49];
        for (int i = 0; i < 160; i++) {
            phase += 2.0 * M_PI * 140.0 / 8000.0;
            double v = 0.0;
            for (int h = 1; h <= harmonics; h++) {
                v += sin(h * phase) / h;
            }
            pcm[i] = (float)(amplitude * v);
        }
        if (mbe_encodeAmbe2400Parms(enc, pcm, bits, &ec, &ep) != 0
            || mbe_processAmbe2400Dataf(out, NULL, bits, &dc, &dp, &dh) < 0) {
            return 1e9;
        }
        mbe_moveMbeParms(&ec, &ep);
        for (int i = 0; frame >= 20 && i < 160; i++) {
            double x = 7.0 * (double)out[i];
            sum += x * x;
            n++;
        }
    }
    return 10.0 * log10((sum / n) + 1e-30) - (20.0 * log10(32768.0));
}

/* The encoder keeps the input level, as DVSI's does: the decoded level follows
 * the input down 20 and 40 dB, and a -21 dBFS voice decodes near its own level. */
static int
test_level_follows_input(mbe_ambe2400_encoder* enc) {
    const double input_db = 20.0 * log10(0.1 * sqrt(1.5962 / 2.0)); /* RMS of 0.1 sum sin(h x)/h, h 1..20 */
    double loud = decoded_level_db(enc, 0.1, 20);
    double quiet = decoded_level_db(enc, 0.01, 20);
    double faint = decoded_level_db(enc, 0.001, 20);
    printf("level: input %.1f dB decodes at %.1f, -20 dB at %.1f, -40 dB at %.1f\n", input_db, loud, quiet - loud,
           faint - loud);
    return fabs(loud - input_db) > 2.0 || fabs((quiet - loud) + 20.0) > 1.0 || fabs((faint - loud) + 40.0) > 2.0;
}

/* A quiet pure tone has a far lower mean log magnitude than the lowest gain
 * the codec can send. The envelope is flattened just enough that the frame
 * still decodes at the input level instead of putting the excess in the peak. */
static int
test_quiet_tone_level(mbe_ambe2400_encoder* enc) {
    int fails = 0;
    const double amplitudes[] = {0.03, 0.003, 0.0003};
    for (size_t k = 0; k < sizeof(amplitudes) / sizeof(amplitudes[0]); k++) {
        double input_db = 20.0 * log10(amplitudes[k] / sqrt(2.0));
        double decoded = decoded_level_db(enc, amplitudes[k], 1);
        printf("quiet tone: %.1f dBFS decodes at %.1f\n", input_db, decoded);
        fails += fabs(decoded - input_db) > 3.0;
    }
    return fails != 0;
}

/* Quiet and silent input is coded as voice frames, as DVSI's encoder codes it,
 * never as tone or silence frames, and decodes near silence. */
static int
test_quiet_input(mbe_ambe2400_encoder* enc) {
    mbe_ambe2400EncoderReset(enc);
    mbe_parms ec, ep, eh, dc, dp, dh;
    mbe_initMbeParms(&ec, &ep, &eh);
    mbe_initMbeParms(&dc, &dp, &dh);
    double peak = 0.0;
    for (int frame = 0; frame < 60; frame++) {
        float pcm[160], out[160];
        char bits[49];
        for (int i = 0; i < 160; i++) {
            pcm[i] = frame < 30 ? 0.0f : 3e-4f * (float)(((rnd() & 0xffff) / 32768.0) - 1.0); /* -70 dBFS */
        }
        mbe_process_result result;
        mbe_initProcessResult(&result);
        if (mbe_encodeAmbe2400Parms(enc, pcm, bits, &ec, &ep) != 0
            || mbe_processAmbe2400Dataf(out, &result, bits, &dc, &dp, &dh) < 0
            || (result.flags & MBE_PROCESS_FLAG_TONE) != 0) {
            printf("quiet input: frame %d was not coded as voice\n", frame);
            return 1;
        }
        mbe_moveMbeParms(&ec, &ep);
        for (int i = 0; i < 160; i++) {
            peak = running_max(peak, fabs(7.0 * (double)out[i]));
        }
    }
    printf("quiet input: voice frames, decoded peak %.1f\n", peak);
    return peak > 64.0;
}

static void*
dstar_codec_alloc(void) {
    return mbe_ambe2400EncoderAlloc();
}

static void
dstar_codec_reset(void* enc) {
    mbe_ambe2400EncoderReset(enc);
}

static void
dstar_codec_release(void* enc) {
    mbe_ambe2400EncoderFree(enc);
}

static int
dstar_codec_encode(void* enc, const float* pcm, char* bits, mbe_parms* cur, const mbe_parms* prev) {
    return mbe_encodeAmbe2400Parms(enc, pcm, bits, cur, prev);
}

static int
dstar_codec_encode_short(void* enc, const short* pcm, char* bits, mbe_parms* cur, const mbe_parms* prev) {
    return mbe_encodeAmbe2400ParmsShort(enc, pcm, bits, cur, prev);
}

static int
dstar_codec_decode(const char* bits, mbe_parms* cur, mbe_parms* prev) {
    return mbe_decodeAmbe2400Parms(bits, cur, prev);
}

static int
dstar_codec_process(float* out, mbe_process_result* result, const char* bits, mbe_parms* cur, mbe_parms* prev,
                    mbe_parms* enhanced) {
    return mbe_processAmbe2400Dataf(out, result, bits, cur, prev, enhanced);
}

/* The tone index a tone frame (b0 126) carries. */
static int
dstar_codec_tone_id(const char* bits) {
    return (b0_of(bits) == 126) ? mbe_ambe2400_tone_index(bits) : -1;
}

/* The D-STAR encoder for the shared checks of encoder_test_support.h. It
 * returns 0 for tone frames too, so tone_id tells them apart. */
static const struct enc_codec dstar_codec = {
    "D-STAR",
    49,
    -1,
    dstar_codec_alloc,
    dstar_codec_reset,
    dstar_codec_release,
    dstar_codec_encode,
    dstar_codec_encode_short,
    dstar_codec_decode,
    dstar_codec_process,
    "1110111111111111111110110010000000000000001111110",
    dstar_codec_tone_id,
    NULL,
    0.0,
};

/* Every tone index is written with the selector (bits 6..8) the decoder's
 * original tables map to its three high bits, its low five bits at 9, 42, 43,
 * 10 and 11 and nothing else, and reads back; likewise every volume at bits
 * 12..16, 44, 45 and 17. */
static int
test_tone_layout(void) {
    static const int t7[8] = {1, 0, 0, 0, 0, 1, 1, 1};
    static const int t6[8] = {0, 0, 0, 1, 1, 1, 1, 0};
    static const int t5[8] = {0, 0, 1, 0, 1, 1, 0, 1};
    static const int low[5] = {9, 42, 43, 10, 11};
    static const int volume_bits[8] = {12, 13, 14, 15, 16, 44, 45, 17};
    for (int value = 0; value < 256; value++) {
        char d[49] = {0};
        char v[49] = {0};
        mbe_ambe2400_set_tone_index(d, value);
        int selector = (d[6] << 2) | (d[7] << 1) | d[8];
        int ok = ((t7[selector] << 2) | (t6[selector] << 1) | t5[selector]) == (value >> 5)
                 && mbe_ambe2400_tone_index(d) == value;
        for (int k = 0; k < 5; k++) {
            ok = ok && d[low[k]] == ((value >> (4 - k)) & 1);
        }
        mbe_tone_dstar_set_volume(v, value);
        ok = ok && mbe_tone_dstar_volume(v) == value;
        for (int k = 0; k < 8; k++) {
            ok = ok && v[volume_bits[k]] == ((value >> (7 - k)) & 1);
        }
        for (int i = 0; i < 49; i++) {
            int index_bit = (i >= 6 && i <= 11) || i == 42 || i == 43;
            int volume_bit = (i >= 12 && i <= 17) || i == 44 || i == 45;
            ok = ok && (index_bit || d[i] == 0) && (volume_bit || v[i] == 0);
        }
        if (!ok) {
            printf("tone layout: value %d written wrongly\n", value);
            return 1;
        }
    }
    puts("D-STAR tone frame layout: every index and volume in the decoder's bits");
    return 0;
}

struct tone_case {
    double f1, f2; /* Hz; f2 0 for a single tone */
    int index;     /* D-STAR tone index, or -1 for voice */
    const char* name;
};

/* A frame-aligned tone, continuous over frames, at the given phase. */
static void
tone_frame(float pcm[160], int frame, const struct tone_case* t, double amplitude, double phase) {
    for (int i = 0; i < 160; i++) {
        double n = (double)((frame * 160) + i);
        double v = sin((2.0 * M_PI * t->f1 * n / 8000.0) + phase);
        if (t->f2 > 0.0) {
            v += sin((2.0 * M_PI * t->f2 * n / 8000.0) + (2.0 * phase));
        }
        pcm[i] = (float)(amplitude * v);
    }
}

/* A tone frame as DVSI's encoder sends it: b0 126, and nothing outside the
 * index (6..11, 42, 43) and volume (12..17, 44, 45) fields; the decoder plays
 * index within half a single-tone step (31.25 Hz) of the case's frequencies. */
static int
tone_frame_ok(const char d[49], int index, const struct tone_case* t) {
    float g1, g2;
    if (b0_of(d) != 126 || !mbe_tone_lookup_dstar_freqs(index, &g1, &g2)) {
        return 0;
    }
    for (int i = 18; i < 49; i++) {
        if (d[i] != 0 && (i < 42 || i > 45)) {
            return 0;
        }
    }
    double f2 = (t->f2 > 0.0) ? t->f2 : t->f1;
    return fabs(fmin(t->f1, f2) - fmin((double)g1, (double)g2)) < 15.625
           && fabs(fmax(t->f1, f2) - fmax((double)g1, (double)g2)) < 15.625;
}

/*
 * Encode 25 frames of a tone; every frame after the first two must be a tone
 * frame with the case's index, cur_mp a copy of prev_mp, and the decoder must
 * play it at the input level. A call-progress tone fills the span from frame
 * 1, so it is voice until it has filled MBE_TONE_CP_CONFIRM of them. Returns
 * the decoded level (dB on the 16-bit scale) of frames 5 on.
 */
static int
run_tone(mbe_ambe2400_encoder* enc, const struct tone_case* t, double amplitude, double phase, double* level_db) {
    mbe_parms ec, ep, eh, dc, dp, dh;
    double sum = 0.0;
    int n = 0;
    mbe_ambe2400EncoderReset(enc);
    mbe_initMbeParms(&ec, &ep, &eh);
    mbe_initMbeParms(&dc, &dp, &dh);
    for (int frame = 0; frame < 25; frame++) {
        float pcm[160], out[160];
        char d[49];
        mbe_process_result result;
        tone_frame(pcm, frame, t, amplitude, phase);
        mbe_initProcessResult(&result);
        ec.gamma = (float)(-1 - frame); /* a tone frame returns prev_mp whole, not cur_mp */
        if (mbe_encodeAmbe2400Parms(enc, pcm, d, &ec, &ep) != 0
            || mbe_processAmbe2400Dataf(out, &result, d, &dc, &dp, &dh) < 0) {
            return 1;
        }
        mbe_parms scratch_cur = dc;
        mbe_parms scratch_prev = dp;
        int index = mbe_decodeAmbe2400Parms(d, &scratch_cur, &scratch_prev);
        const int call_progress = t->index >= 144 && t->index <= 147;
        const int first = call_progress ? MBE_TONE_CP_CONFIRM : 2;
        if (frame < first && call_progress && b0_of(d) >= 126) {
            printf("  %s at phase %.2f: frame %d is b0 %d before confirmation\n", t->name, phase, frame, b0_of(d));
            return 1;
        }
        if (frame >= first) {
            if (index != t->index || !tone_frame_ok(d, index, t) || !parms_identical(&ec, &ep)
                || !(result.flags & MBE_PROCESS_FLAG_TONE)) {
                printf("  %s at phase %.2f: frame %d is b0 %d, index %d\n", t->name, phase, frame, b0_of(d), index);
                return 1;
            }
            for (int i = 0; frame >= 5 && i < 160; i++) {
                double x = 7.0 * (double)out[i];
                sum += x * x;
                n++;
            }
        }
        mbe_moveMbeParms(&ec, &ep);
    }
    *level_db = 10.0 * log10((sum / n) + 1e-30);
    return 0;
}

/* DTMF (all 16 digits), call-progress and single tones at several phases
 * become tone frames with the decoder's index for their frequencies, which the
 * decoder plays at the input's per-component level within 0.5 dB. */
static int
test_tones(mbe_ambe2400_encoder* enc) {
    static const double rows[4] = {697, 770, 852, 941};
    static const double columns[4] = {1209, 1336, 1477, 1633};
    static const struct tone_case others[] = {
        {350, 440, 144, "dial"},    {440, 480, 145, "ringback"},         {480, 620, 146, "busy"},
        {350, 490, 147, "350+490"}, {156.25, 0, 5, "156.25 Hz"},         {406.25, 0, 13, "406.25 Hz"},
        {1000, 0, 32, "1000 Hz"},   {1014, 0, 32, "1014 Hz (off grid)"}, {2000, 0, 64, "2000 Hz"},
        {3500, 0, 112, "3500 Hz"},
    };
    struct tone_case cases[16 + (sizeof(others) / sizeof(others[0]))];
    for (int k = 0; k < 16; k++) {
        cases[k] = (struct tone_case){rows[k & 3], columns[k >> 2], 128 + k, "DTMF"};
    }
    for (size_t k = 0; k < sizeof(others) / sizeof(others[0]); k++) {
        cases[16 + k] = others[k];
    }
    double worst = 0.0;
    for (size_t k = 0; k < sizeof(cases) / sizeof(cases[0]); k++) {
        for (int p = 0; p < 4; p++) {
            const double amplitude = 3000.0 / 32768.0;
            double level_db;
            if (run_tone(enc, &cases[k], amplitude, 0.7 * p, &level_db) != 0) {
                return 1;
            }
#ifdef MBELIB_TEST_NOTONES
            if (level_db > 0.0) {
                printf("  %s: NOTONES output not silent\n", cases[k].name);
                return 1;
            }
#else
            double components = (cases[k].f2 > 0.0) ? 2.0 : 1.0;
            double error = level_db - (10.0 * log10(components * 3000.0 * 3000.0 / 2.0));
            worst = running_max(worst, fabs(error));
            if (fabs(error) > 0.5) {
                printf("  %s (index %d): decoded %.2f dB from the input\n", cases[k].name, cases[k].index, error);
                return 1;
            }
#endif
        }
    }
#ifdef MBELIB_TEST_NOTONES
    (void)worst;
    puts("D-STAR tones: DTMF, call progress and single tones sent as tone frames, played silent (NOTONES)");
#else
    printf("D-STAR tones: DTMF, call progress and single tones sent as tone frames, decoded within %.2f dB\n", worst);
#endif
    return 0;
}

/* KNOX tones have no D-STAR index; DVSI's D-STAR encoder sends them as voice. */
static int
test_knox_voice(mbe_ambe2400_encoder* enc) {
    static const struct tone_case cases[] = {{606, 1052, -1, "KNOX 1"}, {820, 1279, -1, "KNOX #"}};
    for (size_t k = 0; k < sizeof(cases) / sizeof(cases[0]); k++) {
        mbe_parms ec, ep, eh;
        mbe_ambe2400EncoderReset(enc);
        mbe_initMbeParms(&ec, &ep, &eh);
        for (int frame = 0; frame < 20; frame++) {
            float pcm[160];
            char d[49];
            tone_frame(pcm, frame, &cases[k], 0.1, 0.3);
            if (mbe_encodeAmbe2400Parms(enc, pcm, d, &ec, &ep) != 0 || b0_of(d) >= 126) {
                printf("  %s: frame %d is b0 %d\n", cases[k].name, frame, b0_of(d));
                return 1;
            }
            mbe_moveMbeParms(&ec, &ep);
        }
    }
    puts("D-STAR tones: KNOX tones are coded as voice");
    return 0;
}

/* Voice, then a tone, then voice again: the voice after the tone predicts from
 * the voice before it, exactly as the decoder does. */
static int
test_voice_tone_voice(mbe_ambe2400_encoder* enc) {
    static const struct tone_case dtmf = {770, 1336, 133, "DTMF 5"};
    static short speech[40 * 160];
    mbe_parms ec, ep, eh, dc, dp, dh;
    int tones = 0;
    gen_signal(speech, 40 * 160);
    mbe_ambe2400EncoderReset(enc);
    mbe_initMbeParms(&ec, &ep, &eh);
    mbe_initMbeParms(&dc, &dp, &dh);
    for (int frame = 0; frame < 40; frame++) {
        float pcm[160];
        char d[49];
        if (frame >= 15 && frame < 25) {
            tone_frame(pcm, frame, &dtmf, 0.1, 0.3);
        } else {
            for (int i = 0; i < 160; i++) {
                pcm[i] = (float)speech[(frame * 160) + i] / 32768.0f;
            }
        }
        if (mbe_encodeAmbe2400Parms(enc, pcm, d, &ec, &ep) != 0) {
            return 1;
        }
        int kind = mbe_decodeAmbe2400Parms(d, &dc, &dp);
        tones += (kind == dtmf.index);
        if (kind == 0) {
            for (int l = 1; l <= dc.L; l++) {
                if (!float_bits_equal(dc.log2Ml[l], ec.log2Ml[l])) {
                    printf("voice-tone-voice: frame %d diverged from the decoder\n", frame);
                    return 1;
                }
            }
            mbe_moveMbeParms(&dc, &dp);
        } else if (kind != dtmf.index) {
            printf("voice-tone-voice: frame %d decoded as %d\n", frame, kind);
            return 1;
        }
        mbe_moveMbeParms(&ec, &ep);
    }
    if (tones < 8) {
        printf("voice-tone-voice: %d tone frames\n", tones);
        return 1;
    }
    puts("D-STAR voice-tone-voice: prediction stays with the decoder's");
    return 0;
}

/* A tone frame returns the history as its model, so a history whose model is
 * not finite (w0 or an amplitude) is rejected there too, with cur_mp and the
 * stream untouched. The rejected frame is louder than the one retried, so an
 * analysis it left behind would change the stream. */
static int
test_tone_bad_history(mbe_ambe2400_encoder* enc) {
    static const struct tone_case tone = {1000, 0, 32, "1000 Hz"};
    for (int b = 0; b < 3; b++) {
        char reference[12][49];
        char observed[12][49];
        for (int pass = 0; pass < 2; pass++) {
            mbe_parms cur, prev, enhanced;
            mbe_ambe2400EncoderReset(enc);
            mbe_initMbeParms(&cur, &prev, &enhanced);
            for (int f = 0; f < 12; f++) {
                float pcm[160];
                tone_frame(pcm, f, &tone, 0.1, 0.0);
                if (pass == 1 && f == 6) {
                    mbe_parms bad = prev;
                    const mbe_parms before = cur;
                    char unused[49];
                    float louder[160];
                    tone_frame(louder, f, &tone, 0.11, 0.0);
                    if (b == 0) {
                        bad.w0 = NAN;
                    } else if (b == 1) {
                        bad.Ml[1] = INFINITY;
                    } else {
                        bad.log2Ml[2] = -INFINITY;
                    }
                    if (mbe_encodeAmbe2400Parms(enc, louder, unused, &cur, &bad) != MBE_STATUS_INVALID_ARGUMENT
                        || !parms_identical(&cur, &before)) {
                        printf("tone bad history %d was not rejected cleanly\n", b);
                        return 1;
                    }
                }
                char* d = (pass == 0) ? reference[f] : observed[f];
                if (mbe_encodeAmbe2400Parms(enc, pcm, d, &cur, &prev) != 0 || (f >= 2 && b0_of(d) != 126)) {
                    printf("tone bad history %d: frame %d failed\n", b, f);
                    return 1;
                }
                mbe_moveMbeParms(&cur, &prev);
            }
        }
        if (memcmp(reference, observed, sizeof(reference)) != 0) {
            printf("tone bad history %d changed the stream\n", b);
            return 1;
        }
    }
    puts("D-STAR tones: a history with a non-finite model is rejected without touching state");
    return 0;
}

/* Compare interleaved streams with standalone replays, then replay after reset.
 * The sequence exercises pitch, voicing, PCM history and silent input. */
static int
test_context_stream(mbe_ambe2400_encoder* stream, mbe_ambe2400_encoder* neighbor) {
    mbe_parms cur, prev, enhanced, other_cur, other_prev, other_enhanced;
    char expected[24][49];
    mbe_initMbeParms(&cur, &prev, &enhanced);
    mbe_initMbeParms(&other_cur, &other_prev, &other_enhanced);
    mbe_ambe2400EncoderReset(stream);
    mbe_ambe2400EncoderReset(neighbor);
    for (int pass = 0; pass < 2; pass++) {
        if (pass == 1) {
            mbe_ambe2400EncoderReset(stream);
            mbe_initMbeParms(&cur, &prev, &enhanced);
        }
        for (int frame = 0; frame < 24; frame++) {
            float pcm[160], noise[160];
            char bits[49], other_bits[49];
            for (int i = 0; i < 160; i++) {
                pcm[i] = frame % 12 < 6 ? 0.01f * sinf(0.1f * (float)(frame * 160 + i)) : 0.0f;
                noise[i] = 0.2f * cosf(0.23f * (float)(frame * 160 + i));
            }
            if (mbe_encodeAmbe2400Parms(stream, pcm, bits, &cur, &prev) < 0) {
                return 1;
            }
            if (pass == 0) {
                memcpy(expected[frame], bits, sizeof(bits));
                if (mbe_encodeAmbe2400Parms(neighbor, noise, other_bits, &other_cur, &other_prev) < 0) {
                    return 1;
                }
                mbe_moveMbeParms(&other_cur, &other_prev);
            } else if (memcmp(expected[frame], bits, sizeof(bits)) != 0) {
                return 1;
            }
            mbe_moveMbeParms(&cur, &prev);
        }
    }
    return 0;
}

static int
test_contexts(mbe_ambe2400_encoder* enc) {
    mbe_ambe2400_encoder* other = mbe_ambe2400EncoderAlloc();
    if (other == NULL) {
        return 1;
    }
    int fails = test_context_stream(enc, other);
    fails += test_context_stream(other, enc);
    mbe_ambe2400EncoderFree(other);
    mbe_ambe2400EncoderFree(NULL);
    mbe_ambe2400EncoderReset(NULL);
    printf("independent contexts and reset replay: %s\n", fails ? "FAIL" : "ok");
    return fails;
}

int
main(void) {
    mbe_ambe2400_encoder* enc = mbe_ambe2400EncoderAlloc();
    if (enc == NULL) {
        return 1;
    }
    int fails = 0;
    fails += test_invalid_arguments(enc);
    fails += test_invalid_samples(enc);
    fails += test_bad_history(enc);
    fails += test_gain_quantizer();
    fails += test_reachable_history(enc);
    fails += test_fit_floor_range();
    fails += test_c1_parity();
    fails += test_golay();
    fails += test_frame_roundtrip();
    fails += test_frame_single_bit_errors();
    fails += test_dv_bytes();
    fails += test_state_parity(enc);
    fails += enc_test_stale_mark(&dstar_codec, enc);
    fails += test_prediction_boundaries(enc);
    fails += test_pitch_law();
    /* 400 Hz, the shortest analysed period, is b0 3; b0 0..2 reach 402..418 Hz. */
    fails += test_pitch_endpoint(enc, 20, 3);
    fails += test_pitch_endpoint(enc, 127, 123);
    fails += test_dc_noise(enc);
    fails += test_noise_unvoiced(enc);
    fails += enc_test_hum_unvoiced(&dstar_codec, enc);
    fails += test_vowels_voiced(enc);
    fails += test_mixed_bands(enc);
    fails += enc_test_noise_voicing(&dstar_codec, enc);
    fails += test_going_on_by_bits(enc);
    fails += test_noise_limit_only_lowers(enc);
    fails += test_noise_limit_each_column(enc);
    fails += test_pitch_cases(enc);
    fails += test_contexts(enc);
    fails += test_level_follows_input(enc);
    fails += test_quiet_tone_level(enc);
    fails += test_quiet_input(enc);
    fails += test_tone_layout();
    fails += test_tones(enc);
    fails += test_knox_voice(enc);
    fails += test_voice_tone_voice(enc);
    fails += test_tone_bad_history(enc);
    fails += enc_test_call_progress(&dstar_codec, enc, 144);
    fails += enc_test_tone_edges(&dstar_codec, enc, 138);
    {
        /* A frame with no voiced band is sent at b0 123, 56 harmonics. */
        const struct enc_unvoiced_code unvoiced = {b0_of, 123, 56};
        fails += enc_test_unvoiced_code(&dstar_codec, enc, &unvoiced);
    }
    mbe_ambe2400EncoderFree(enc);
    printf("%s\n", fails ? "SOME TESTS FAILED" : "ALL OK");
    return fails ? 1 : 0;
}

#endif
