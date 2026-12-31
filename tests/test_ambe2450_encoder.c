// SPDX-License-Identifier: GPL-2.0-or-later
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 *
 * Copyright (C) 2026 Rhizomatica
 * Author: Rafael Diniz <rafael@rhizomatica.org>
 */

/* AMBE+2 3600x2450 encoder: frame FEC, the quantizers against the decoder,
 * tone frames, and the codec-neutral checks of encoder_test_support.h. */
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "ambe3600x2450_internal.h"
#include "ambe_encoder.h"
#include "encoder_test_support.h"
#include "mbe_speech_analysis.h"
#include "mbe_tone_detect.h"
#include "mbelib-neo/mbelib.h"
#include "running_extrema.h"

static void*
codec_alloc(void) {
    return mbe_ambe2450EncoderAlloc();
}

static void
codec_reset(void* enc) {
    mbe_ambe2450EncoderReset(enc);
}

static void
codec_release(void* enc) {
    mbe_ambe2450EncoderFree(enc);
}

static int
codec_encode(void* enc, const float* pcm, char* bits, mbe_parms* cur, const mbe_parms* prev) {
    return mbe_encodeAmbe2450Parms(enc, pcm, bits, cur, prev);
}

static int
codec_encode_short(void* enc, const short* pcm, char* bits, mbe_parms* cur, const mbe_parms* prev) {
    return mbe_encodeAmbe2450ParmsShort(enc, pcm, bits, cur, prev);
}

static int
codec_decode(const char* bits, mbe_parms* cur, mbe_parms* prev) {
    return mbe_decodeAmbe2450Parms(bits, cur, prev);
}

static int
codec_process(float* out, mbe_process_result* result, const char* bits, mbe_parms* cur, mbe_parms* prev,
              mbe_parms* enhanced) {
    return mbe_processAmbe2450Dataf(out, result, bits, cur, prev, enhanced);
}

/* The Table 9 index a tone frame carries (7.2 Table 10, bits 12..19). */
static int
codec_tone_id(const char* bits) {
    int id = 0;
    if (mbe_classifyAmbe2450Frame(bits) != MBE_AMBE2450_FRAME_TONE) {
        return -1;
    }
    for (int i = 12; i < 20; i++) {
        id = (id << 1) | bits[i];
    }
    return id;
}

/* Repeated, this voice frame takes the decoder's log2Ml to 29.6 (30.3 before
 * rate 33's gain cap held the gain at 13), about the highest a search over
 * repeated frames found (before the cap). */
static const struct enc_codec ambe2450_codec = {
    "AMBE+2",
    49,
    MBE_AMBE2450_FRAME_TONE,
    codec_alloc,
    codec_reset,
    codec_release,
    codec_encode,
    codec_encode_short,
    codec_decode,
    codec_process,
    "1100100011111110000110100000010101001100010110110",
    codec_tone_id,
    NULL,
    29.0,
};

static void
random_bits(char d[49]) {
    for (int i = 0; i < 49; i++) {
        d[i] = (char)((enc_rnd() >> 12) & 1); /* a high bit: the LCG's low bits repeat quickly */
    }
}

/* All 49 bits survive the frame FEC, bit 24 included. */
static int
test_frame_roundtrip(void) {
    for (int it = 0; it < 4096; it++) {
        char d[49], fr[4][24], out[49];
        random_bits(d);
        if (mbe_encodeAmbe3600x2450Frame(d, fr) != 0
            || mbe_decodeAmbe3600x2450Frame((const char (*)[24])fr, out, NULL) != 0 || memcmp(d, out, 49) != 0) {
            printf("frame FEC round trip failed at %d\n", it);
            return 1;
        }
    }
    puts("AMBE+2 frame FEC: all 49 bits round-trip (4096 frames)");
    return 0;
}

/* The frame may be written over the parameter bits it encodes. */
static int
test_frame_overlap(void) {
    for (int it = 0; it < 64; it++) {
        char d[49], expected[4][24], out[49];

        union {
            char bits[49];
            char frame[4][24];
        } shared;

        random_bits(d);
        memcpy(shared.bits, d, sizeof(shared.bits));
        if (mbe_encodeAmbe3600x2450Frame(d, expected) != 0
            || mbe_encodeAmbe3600x2450Frame(shared.bits, shared.frame) != 0
            || memcmp(expected, shared.frame, sizeof(expected)) != 0
            || mbe_decodeAmbe3600x2450Frame((const char (*)[24])shared.frame, out, NULL) != 0
            || memcmp(d, out, 49) != 0) {
            puts("AMBE+2 frame FEC: overlapping input and output differ");
            return 1;
        }
    }
    puts("AMBE+2 frame FEC: output may overlap the input bits");
    return 0;
}

/* One error in any protected C0 or C1 position is corrected; the decoder
 * counts every error it corrects in a data position. */
static int
test_frame_single_bit_errors(void) {
    for (int it = 0; it < 64; it++) {
        char d[49], fr[4][24], damaged[4][24], out[49];
        random_bits(d);
        if (mbe_encodeAmbe3600x2450Frame(d, fr) != 0) {
            return 1;
        }
        for (int plane = 0; plane < 2; plane++) {
            for (int bit = 0; bit < 24 - plane; bit++) {
                memcpy(damaged, fr, sizeof(fr));
                damaged[plane][bit] ^= 1;
                int errors = mbe_decodeAmbe3600x2450Frame((const char (*)[24])damaged, out, NULL);
                int data = bit >= 12 - plane; /* C0 data at 12..23, C1 data at 11..22 */
                if ((data ? errors != 1 : (errors < 0 || errors > 1)) || memcmp(d, out, 49) != 0) {
                    printf("single-bit error at plane %d bit %d not corrected\n", plane, bit);
                    return 1;
                }
            }
        }
    }
    puts("AMBE+2 frame FEC: every single C0/C1 error corrected");
    return 0;
}

/* b0..b8 of a voice frame (TIA-102.BABA-1 Tables 5-8). */
static int
field(const char d[49], const int* positions, int count) {
    int value = 0;
    for (int i = 0; i < count; i++) {
        value = (value << 1) | d[positions[i]];
    }
    return value;
}

static int
frame_b0(const char d[49]) {
    static const int positions[7] = {0, 1, 2, 3, 37, 38, 39};
    return field(d, positions, 7);
}

static int
frame_b1(const char d[49]) {
    static const int positions[5] = {4, 5, 6, 7, 35};
    return field(d, positions, 5);
}

/*
 * Quantizing a decoded model again gives the same model: random voice frames
 * are decoded, their log2 amplitudes requantized at the same b0 and b1 against
 * the same history, and the result decoded again. This checks the gain,
 * prediction, block DCTs, PRBA and higher-order quantizers and the packing
 * independently of the analysis.
 */
static int
test_requantize(void) {
    int frames = 0;
    double worst = 0.0;
    mbe_parms prev, cur, enhanced;
    mbe_initMbeParms(&cur, &prev, &enhanced);
    for (int it = 0; it < 3000; it++) {
        char d[49], again[49];
        mbe_parms decoded = cur, history = prev, redecoded = cur, history2 = prev;
        random_bits(d);
        int b0 = frame_b0(d);
        if (b0 >= 120 || frame_b1(d) > 16 || (d[0] & d[1] & d[2] & d[3] & d[4] & d[5])) {
            continue;
        }
        if (mbe_decodeAmbe2450Parms(d, &decoded, &history) != MBE_AMBE2450_FRAME_VOICE) {
            return 1;
        }
        mbe_ambe2450_quantize_amplitudes(b0, frame_b1(d), decoded.log2Ml, &prev, again);
        if (mbe_decodeAmbe2450Parms(again, &redecoded, &history2) != MBE_AMBE2450_FRAME_VOICE
            || redecoded.L != decoded.L || !enc_float_bits_equal(redecoded.gamma, decoded.gamma)) {
            printf("requantize: frame %d changed L or gamma\n", it);
            return 1;
        }
        for (int l = 1; l <= decoded.L; l++) {
            worst = running_max(worst, fabs((double)redecoded.log2Ml[l] - (double)decoded.log2Ml[l]));
            if (redecoded.Vl[l] != decoded.Vl[l]) {
                return 1;
            }
        }
        frames++;
        prev = decoded; /* walk the history through the decoded frames */
    }
    printf("AMBE+2 requantization of %d decoded frames: worst log2 amplitude change %.2g\n", frames, worst);
    return frames < 1000 || worst > 1e-3;
}

/* eq 4 weighs disagreement by squared amplitude: with voicing 111000111 over
 * nine harmonics the squared-error choice differs from a linear one. */
static int
test_vuv_quantizer(void) {
    unsigned char bands[MBE_ANALYSIS_BANDS] = {1, 0, 1};
    const float m[57] = {0, 10, 2, 2, 2, 10, 3, 2, 1, 1};
    int b1 = mbe_ambe2450_quantize_vuv(0, m, bands);
    /* Independent evaluation of eq 4 over the first 17 vectors. */
    int best = -1;
    double best_distance = 0.0;
    for (int n = 0; n < 17; n++) {
        char d[49] = {0};
        mbe_parms cur, prev, enhanced;
        mbe_initMbeParms(&cur, &prev, &enhanced);
        for (int i = 0; i < 4; i++) {
            d[4 + i] = (char)((n >> (4 - i)) & 1);
        }
        d[35] = (char)(n & 1);
        if (mbe_decodeAmbe2450Parms(d, &cur, &prev) != MBE_AMBE2450_FRAME_VOICE || cur.L != 9) {
            return 1;
        }
        double distance = 0.0;
        for (int l = 1; l <= 9; l++) {
            int voiced = bands[(l - 1) / 3];
            distance += (cur.Vl[l] != voiced) ? (double)m[l] * (double)m[l] : 0.0;
        }
        if (best < 0 || distance < best_distance) {
            best = n;
            best_distance = distance;
        }
    }
    printf("AMBE+2 V/UV quantizer: b1 %d, eq 4 by the decoder's vectors %d\n", b1, best);
    return b1 != best;
}

/*
 * Vectors that weigh alike in eq 4. With no voiced band the vector is row 16, the one without a voiced band, at every
 * pitch and whatever the amplitudes: digital silence, where every vector weighs 0, used to go out as row 0 with every
 * harmonic voiced. Any other tie keeps the lowest index, here row 0, which voices every harmonic. The bands that count
 * are those of the pitch's harmonics, each of them by itself, the last one's included and none above it.
 */
static int
test_vuv_ties(void) {
    const unsigned char none[MBE_ANALYSIS_BANDS] = {0};
    const unsigned char first[MBE_ANALYSIS_BANDS] = {1};
    int fails = 0, choices = 0;
    for (int b0 = 0; b0 < MBE_AMBE2450_PITCH_CODES; b0++) {
        const int L = mbe_ambe2450_harmonic_count(b0);
        const float silent[57] = {0};
        float one[57] = {0}, last[57] = {0}, all[57] = {0};
        one[1] = 4.0f;
        last[L] = 4.0f; /* weighs alike in every vector without the top column */
        for (int l = 1; l <= 56; l++) {
            all[l] = 1.0f + (float)(l % 3);
        }
        fails += mbe_ambe2450_quantize_vuv(b0, silent, none) != 16;
        fails += mbe_ambe2450_quantize_vuv(b0, one, none) != 16;
        fails += mbe_ambe2450_quantize_vuv(b0, last, none) != 16;
        fails += mbe_ambe2450_quantize_vuv(b0, all, none) != 16;
        fails += mbe_ambe2450_quantize_vuv(b0, silent, first) != 0;
        fails += mbe_ambe2450_quantize_vuv(b0, one, first) != 0;
        choices += 6;
        for (int k = 1; k <= MBE_ANALYSIS_BANDS; k++) {
            unsigned char band[MBE_ANALYSIS_BANDS] = {0};
            band[k - 1] = 1;
            fails += mbe_ambe2450_quantize_vuv(b0, silent, band) != ((k <= mbe_analysis_band_of(L)) ? 0 : 16);
            choices++;
        }
    }
    printf("AMBE+2 V/UV ties: %d of %d choices wrong\n", fails, choices);
    return fails != 0;
}

/* Digital silence, from a reset and after a vowel, is sent as row 16 at its pitch code once nothing of the vowel is in
 * the analysis window, and the model handed back has no voiced harmonic; the next vowel is voiced as the first was. */
static int
test_silence_row(void* enc) {
    enum { SEGMENT = 20, FRAMES = 4 * SEGMENT };

    mbe_parms cur, prev, enhanced;
    int wrong = 0, silent = 0, voiced[2] = {0, 0};
    struct enc_fixture fx = {.kind = ENC_VOWEL, .f0 = 150.0, .level = 0.05};
    codec_reset(enc);
    mbe_initMbeParms(&cur, &prev, &enhanced);
    for (int f = 0; f < FRAMES; f++) {
        const int vowel = (f / SEGMENT) % 2;
        float pcm[160] = {0};
        char d[49];
        int b[9];
        if (vowel) {
            enc_fixture_frame(&fx, f, pcm);
        }
        if (codec_encode(enc, pcm, d, &cur, &prev) != 0) {
            return 1;
        }
        mbe_ambe2450_unpack(d, b);
        if (vowel) {
            voiced[f / (2 * SEGMENT)] += !enc_no_voiced_band(&cur);
        } else if (f < SEGMENT || f % SEGMENT >= 2) {
            silent++;
            wrong += b[1] != 16 || b[0] != 119 || !enc_no_voiced_band(&cur);
        }
        mbe_moveMbeParms(&cur, &prev);
    }
    printf("AMBE+2 digital silence: %d of %d frames not sent as row 16; vowel frames voiced %d and %d\n", wrong, silent,
           voiced[0], voiced[1]);
    return wrong != 0 || silent != (2 * SEGMENT) - 2 || voiced[0] < SEGMENT - 1 || voiced[1] != voiced[0];
}

/*
 * What keeps a voice going is the encoder's own decision on the frame before, not the V/UV vector sent for it. For ten
 * frames after a vowel, the first eight harmonics have partials between them and four strong partials lie above 2 kHz,
 * which lowers eq (37)'s threshold: E(P) is 0.25, but only a band of weaker harmonics fits, and eq 4 sends row 16. The
 * next frame is half periodic (enc_half_periodic_tone()), E 0.45: it is voiced after them, though by the vectors sent
 * it could not be. The one after it is not.
 */
static int
test_going_on_after_row_16(void* enc) {
    enum { VOWEL = 10, STRETCH_TO = (20 * 160) + 121, WEAK = 21, FRAMES = 34 };

    static const double harmonic[12] = {31.0, 29.0, 20.0, 35.0, 20.0, 29.0, 22.0, 18.0, 33.0, 17.0, 15.0, 7.0};
    static const double between[8] = {13.0, 13.0, 8.0, 8.0, 8.0, 8.0, 9.0, 11.0}; /* 50 Hz over the first eight */
    static const double high[4][2] = {{2139.0, 85.0}, {2854.0, 114.0}, {2975.0, 127.0}, {3310.0, 74.0}};
    struct enc_fixture fx = {.kind = ENC_VOWEL, .f0 = 100.0, .level = 0.05};
    mbe_parms cur, prev, enhanced;
    int row_16 = 0, after = 0, weak = -1;
    codec_reset(enc);
    mbe_initMbeParms(&cur, &prev, &enhanced);
    for (int f = 0; f < FRAMES; f++) {
        float pcm[160];
        char d[49];
        int b[9];
        enc_fixture_frame(&fx, f, pcm);
        for (int i = 0; i < 160 && f >= VOWEL; i++) {
            const int n = (f * 160) + i;
            const double t = 2.0 * M_PI * n / 8000.0;
            double v = (double)pcm[i] + enc_half_periodic_tone(n, STRETCH_TO, 0);
            if (n < STRETCH_TO) {
                v = 0.0;
                for (int h = 0; h < 12; h++) {
                    v += 0.001 * harmonic[h] * sin((100.0 * (h + 1) * t) + (0.7 * h * h));
                    v += (h < 8) ? 0.001 * between[h] * sin((((100.0 * h) + 150.0) * t) + (1.1 * h * h)) : 0.0;
                    v += (h < 4) ? 0.001 * high[h][1] * sin((high[h][0] * t) + h) : 0.0;
                }
            }
            pcm[i] = (float)v;
        }
        if (codec_encode(enc, pcm, d, &cur, &prev) != 0) {
            return 1;
        }
        mbe_ambe2450_unpack(d, b);
        row_16 += f > VOWEL && f < WEAK && b[1] == 16;
        weak = (f == WEAK) ? b[1] : weak;
        after += f > WEAK && b[1] != 16;
        mbe_moveMbeParms(&cur, &prev);
    }
    printf(
        "AMBE+2 going on after row 16: %d of %d frames sent as row 16, the weak frame after them as row %d, %d voiced "
        "after it\n",
        row_16, WEAK - VOWEL - 1, weak, after);
    return row_16 != WEAK - VOWEL - 1 || weak == 16 || after != 0;
}

struct tone_case {
    double f1, f2;
    int id;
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

static int
tone_id_of(const char d[49]) {
    int id = 0;
    for (int i = 12; i < 20; i++) {
        id = (id << 1) | d[i];
    }
    return id;
}

/*
 * Encode 25 frames of a tone; every frame after the first two must be a tone
 * frame with the right index and a self-consistent Table 10 layout, cur_mp a
 * copy of prev_mp, and the decoder must play it at about the input level. A
 * call-progress tone fills the span from frame 1, so it is voice until it has
 * filled MBE_TONE_CP_CONFIRM of them.
 */
static int
run_tone(void* enc, const struct tone_case* t, double amplitude, double phase, double* level_db) {
    mbe_parms ec, ep, eh, dc, dp, dh;
    double sum = 0.0;
    int n = 0;
    mbe_ambe2450EncoderReset(enc);
    mbe_initMbeParms(&ec, &ep, &eh);
    mbe_initMbeParms(&dc, &dp, &dh);
    for (int frame = 0; frame < 25; frame++) {
        float pcm[160], out[160];
        char d[49];
        mbe_process_result result;
        tone_frame(pcm, frame, t, amplitude, phase);
        int r = mbe_encodeAmbe2450Parms(enc, pcm, d, &ec, &ep);
        mbe_initProcessResult(&result);
        if (mbe_processAmbe2450Dataf(out, &result, d, &dc, &dp, &dh) < 0) {
            return 1;
        }
        const int first = (t->id >= 160) ? MBE_TONE_CP_CONFIRM : 2;
        if (frame < first && t->id >= 160 && r != MBE_AMBE2450_FRAME_VOICE) {
            printf("  %s at phase %.2f: frame %d returned %d before confirmation\n", t->name, phase, frame, r);
            return 1;
        }
        if (frame >= first) {
            if (r != MBE_AMBE2450_FRAME_TONE || tone_id_of(d) != t->id || !enc_parms_identical(&ec, &ep)
                || mbe_classifyAmbe2450Frame(d) != MBE_AMBE2450_FRAME_TONE || !(result.flags & MBE_PROCESS_FLAG_TONE)) {
                printf("  %s at phase %.2f: frame %d returned %d, id %d\n", t->name, phase, frame, r, tone_id_of(d));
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

/* DTMF, KNOX, call-progress and single tones at several phases become tone
 * frames with their Table 9 index; the decoder plays each at the input's
 * per-component level within 1.5 dB. */
static int
test_tones(void* enc) {
    static const struct tone_case cases[] = {
        {697, 1209, 129, "DTMF 1"},  {941, 1336, 128, "DTMF 0"},   {941, 1633, 141, "DTMF D"},
        {852, 1477, 137, "DTMF 9"},  {606, 1052, 145, "KNOX 1"},   {820, 1279, 159, "KNOX #"},
        {350, 440, 160, "dial"},     {440, 480, 161, "ringback"},  {480, 620, 162, "busy"},
        {156.25, 0, 5, "156.25 Hz"}, {1000, 0, 32, "1000 Hz"},     {1014, 0, 32, "1014 Hz (off grid)"},
        {3500, 0, 112, "3500 Hz"},   {406.25, 0, 13, "406.25 Hz"}, {468.75, 0, 15, "468.75 Hz"},
    };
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
            double input_db = 10.0 * log10(components * 3000.0 * 3000.0 / 2.0);
            if (fabs(level_db - input_db) > 1.5) {
                printf("  %s: decoded at %.1f dB, input %.1f dB\n", cases[k].name, level_db, input_db);
                return 1;
            }
#endif
        }
    }
    puts("AMBE+2 tones: DTMF, KNOX, call progress and single tones sent as tone frames at the input level");
    return 0;
}

/* DTMF with 8 dB of twist or 1.5% off frequency is sent as its digit from the
 * second frame on; 4% off, or one component 20 dB below the other, never
 * becomes a dual-tone frame (the dominant component alone may still be a
 * single tone). */
static int
test_tone_limits(void* enc) {
    const struct {
        double f1, f2, a2;
        int want; /* the digit's index, or -1 for no dual-tone frame */
    } cases[] = {{697, 1209, 0.4, 129},
                 {697 * 1.015, 1209 * 0.985, 1.0, 129},
                 {697 * 1.04, 1209 * 1.04, 1.0, -1},
                 {697, 1209, 0.1, -1}};

    for (size_t k = 0; k < sizeof(cases) / sizeof(cases[0]); k++) {
        mbe_parms ec, ep, eh;
        int expected = 0, dual = 0;
        mbe_ambe2450EncoderReset(enc);
        mbe_initMbeParms(&ec, &ep, &eh);
        for (int frame = 0; frame < 20; frame++) {
            float pcm[160];
            char d[49];
            for (int i = 0; i < 160; i++) {
                double n = (double)((frame * 160) + i);
                pcm[i] = (float)(0.1
                                 * (sin(2.0 * M_PI * cases[k].f1 * n / 8000.0)
                                    + (cases[k].a2 * sin(2.0 * M_PI * cases[k].f2 * n / 8000.0))));
            }
            int r = mbe_encodeAmbe2450Parms(enc, pcm, d, &ec, &ep);
            if (r < 0) {
                return 1;
            }
            int tone = (r == MBE_AMBE2450_FRAME_TONE) ? tone_id_of(d) : -1;
            expected += (frame >= 1 && tone == cases[k].want);
            dual += (tone >= 128);
            mbe_moveMbeParms(&ec, &ep);
        }
        if ((cases[k].want > 0) ? expected != 19 : dual != 0) {
            printf("  DTMF limits case %zu: %d frames as the digit, %d dual-tone frames\n", k, expected, dual);
            return 1;
        }
    }
    puts("AMBE+2 tones: DTMF with 8 dB twist or 1.5% off sent as its digit; 4% off and 20 dB twist never dual");
    return 0;
}

/* Voice, then a tone, then voice again: the voice after the tone predicts from
 * the voice before it, exactly as the decoder does. */
static int
test_voice_tone_voice(void* enc) {
    static const struct tone_case dtmf = {770, 1336, 133, "DTMF 5"};
    mbe_parms ec, ep, eh, dc, dp, dh;
    static short speech[40 * 160];
    enc_speech_like(speech, 40 * 160);
    mbe_ambe2450EncoderReset(enc);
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
        int r = mbe_encodeAmbe2450Parms(enc, pcm, d, &ec, &ep);
        int kind = mbe_decodeAmbe2450Parms(d, &dc, &dp);
        if (r < 0 || r != kind) {
            return 1;
        }
        if (r == MBE_AMBE2450_FRAME_VOICE) {
            for (int l = 1; l <= dc.L; l++) {
                if (!enc_float_bits_equal(dc.log2Ml[l], ec.log2Ml[l])) {
                    printf("voice-tone-voice: frame %d diverged from the decoder\n", frame);
                    return 1;
                }
            }
            mbe_moveMbeParms(&dc, &dp);
        }
        mbe_moveMbeParms(&ec, &ep);
    }
    puts("AMBE+2 voice-tone-voice: prediction stays with the decoder's");
    return 0;
}

/* A tone frame returns the history as its model, so a history whose model is
 * not finite (w0 or an amplitude) is rejected there too, with cur_mp and the
 * stream untouched. The rejected frame is louder than the one retried, so an
 * analysis it left behind would change the stream. */
static int
test_tone_bad_history(void* enc) {
    static const struct tone_case tone = {1000, 0, 32, "1000 Hz"};
    for (int b = 0; b < 3; b++) {
        char reference[12][49];
        char observed[12][49];
        for (int pass = 0; pass < 2; pass++) {
            mbe_parms cur, prev, enhanced;
            mbe_ambe2450EncoderReset(enc);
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
                    if (mbe_encodeAmbe2450Parms(enc, louder, unused, &cur, &bad) != MBE_STATUS_INVALID_ARGUMENT
                        || !enc_parms_identical(&cur, &before)) {
                        printf("tone bad history %d was not rejected cleanly\n", b);
                        return 1;
                    }
                }
                int r = mbe_encodeAmbe2450Parms(enc, pcm, (pass == 0) ? reference[f] : observed[f], &cur, &prev);
                if (r < 0 || (f >= 2 && r != MBE_AMBE2450_FRAME_TONE)) {
                    printf("tone bad history %d: frame %d returned %d\n", b, f, r);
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
    puts("AMBE+2 tones: a history with a non-finite model is rejected without touching state");
    return 0;
}

static int
test_invalid_arguments(void* enc) {
    float pcm[160] = {0};
    short shorts[160] = {0};
    char d[49] = {0}, fr[4][24] = {{0}};
    mbe_parms c, p, h;
    mbe_initMbeParms(&c, &p, &h);
    const int cases[] = {
        mbe_encodeAmbe2450Parms(NULL, pcm, d, &c, &p),
        mbe_encodeAmbe2450ParmsShort(NULL, shorts, d, &c, &p),
        mbe_encodeAmbe2450Parms(enc, NULL, d, &c, &p),
        mbe_encodeAmbe2450Parms(enc, pcm, NULL, &c, &p),
        mbe_encodeAmbe2450Parms(enc, pcm, d, NULL, &p),
        mbe_encodeAmbe2450Parms(enc, pcm, d, &c, NULL),
        mbe_encodeAmbe2450Parms(enc, pcm, d, &p, &p),
        mbe_encodeAmbe2450ParmsShort(enc, NULL, d, &c, &p),
        mbe_encodeAmbe2450ParmsShort(enc, shorts, NULL, &c, &p),
        mbe_encodeAmbe2450ParmsShort(enc, shorts, d, NULL, &p),
        mbe_encodeAmbe2450ParmsShort(enc, shorts, d, &c, NULL),
        mbe_encodeAmbe3600x2450Frame(NULL, fr),
        mbe_encodeAmbe3600x2450Frame(d, NULL),
    };
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
        if (cases[i] != MBE_STATUS_INVALID_ARGUMENT) {
            printf("invalid arguments: case %zu returned %d\n", i, cases[i]);
            return 1;
        }
    }
    for (int i = 0; i < 49; i++) {
        d[i] = 2;
        if (mbe_encodeAmbe3600x2450Frame(d, fr) != MBE_STATUS_INVALID_BITS) {
            return 1;
        }
        d[i] = 0;
    }
    puts("AMBE+2 invalid arguments and bits rejected");
    return 0;
}

/* The pitch quantizer picks the code nearest in log2 f0 on DVSI's law: each
 * code's own f0 maps back to it, and the decision point between neighbours is
 * their geometric mean (the arithmetic mean of linear f0, as the Annex A
 * search used, sits about 2.9e-5 relative higher). */
static int
test_pitch_code(void) {
    for (int b0 = 0; b0 < MBE_AMBE2450_PITCH_CODES; b0++) {
        if (mbe_ambe2450_pitch_code(mbe_ambe2450_f0(b0)) != b0) {
            printf("pitch code: f0 of b0 %d quantized to %d\n", b0, mbe_ambe2450_pitch_code(mbe_ambe2450_f0(b0)));
            return 1;
        }
    }
    for (int b0 = 0; b0 + 1 < MBE_AMBE2450_PITCH_CODES; b0++) {
        double mid = sqrt((double)mbe_ambe2450_f0(b0) * (double)mbe_ambe2450_f0(b0 + 1));
        if (mbe_ambe2450_pitch_code((float)(mid * 1.00002)) != b0
            || mbe_ambe2450_pitch_code((float)(mid / 1.00002)) != b0 + 1) {
            printf("pitch code: decision point between %d and %d misplaced\n", b0, b0 + 1);
            return 1;
        }
    }
    if (mbe_ambe2450_pitch_code(0.25f) != 0 || mbe_ambe2450_pitch_code(1e-4f) != 119
        || mbe_ambe2450_pitch_code(0.0f) != 119 || mbe_ambe2450_pitch_code(-1.0f) != 119) {
        puts("pitch code: out-of-range f0 not clamped");
        return 1;
    }
    puts("AMBE+2 pitch quantizer follows the law");
    return 0;
}

/*
 * Rate 33's gain cap in the encoder's history: an overloaded input (a 100 Hz
 * square wave at twice full scale) drives the gain index to its top (31); the
 * encoder's returned model, which the public decoder gives the emitted bits,
 * reaches 13.0 and then alternates between 13.0 and 12.277581 (index 30), the
 * nearer played level frame by frame, never above 13 (the fixture of amplitude
 * 2.18 below holds 13.0); encoder and decoder predict identically frame by
 * frame (gamma, w0, L, log2Ml, Ml and voicing by their bits); every frame of it
 * is a voice frame.
 */
static int
test_gain_cap_history(void* enc) {
    enum { FRAMES = 60 };

    mbe_parms ec, ep, eh, dc, dp, dh;
    int top = 0, capped = 0, mismatches = 0, over = 0;
    mbe_ambe2450EncoderReset(enc);
    mbe_initMbeParms(&ec, &ep, &eh);
    mbe_initMbeParms(&dc, &dp, &dh);
    for (int f = 0; f < FRAMES; f++) {
        float pcm[160];
        char d[49];
        for (int i = 0; i < 160; i++) {
            /* a 100 Hz square wave at twice full scale, 80 samples a period */
            const int n = (f * 160 + i) % 80;
            pcm[i] = (n < 40) ? 2.0f : -2.0f;
        }
        const int r = mbe_encodeAmbe2450Parms(enc, pcm, d, &ec, &ep);
        if (r != MBE_AMBE2450_FRAME_VOICE) {
            printf("AMBE+2 gain cap: frame %d returned %d, not a voice frame\n", f, r);
            return 1; /* every frame of the fixture is a voice frame */
        }
        int b[9];
        mbe_ambe2450_unpack(d, b);
        top += b[2] == 31;
        uint32_t g;
        memcpy(&g, &ec.gamma, sizeof(g));
        capped += g == 0x41500000u;
        over += (g > 0x41500000u && g < 0x80000000u);
        if (mbe_decodeAmbe2450Parms(d, &dc, &dp) != MBE_AMBE2450_FRAME_VOICE) {
            return 1;
        }
        int bad = dc.L != ec.L || !enc_float_bits_equal(dc.w0, ec.w0) || !enc_float_bits_equal(dc.gamma, ec.gamma);
        for (int l = 1; l <= dc.L && l <= 56; l++) {
            bad |= dc.Vl[l] != ec.Vl[l] || !enc_float_bits_equal(dc.log2Ml[l], ec.log2Ml[l])
                   || !enc_float_bits_equal(dc.Ml[l], ec.Ml[l]);
        }
        mismatches += bad;
        mbe_moveMbeParms(&dc, &dp);
        mbe_moveMbeParms(&ec, &ep);
    }
    printf("AMBE+2 gain cap: %d frames at gain index 31, %d with gamma 13.0, %d above, %d parity mismatches\n", top,
           capped, over, mismatches);
    return top == 0 || capped == 0 || over != 0 || mismatches != 0;
}

/* A frame of the gain step's input: its gain in the level domain (mean_a + 0.5
 * log2 L, L 30) and a history. */
static int
gain_index(float gamma_raw, float history, int shared_only) {
    struct ambe_enc_frame q = {0};
    mbe_parms prev;
    memset(&prev, 0, sizeof(prev));
    prev.gamma = history;
    q.L = 30;
    q.mean_a = gamma_raw - mbe_ambe2400_enc_half_log2(30);
    if (shared_only) {
        ambe_enc_quantize_gain(&q, mbe_ambe2450_enc_tables(), &prev);
    } else {
        mbe_ambe2450_enc_quantize_gain(&q, &prev);
    }
    return q.b[2];
}

/* The level the decoder plays for index k from a history (the decoder's own
 * cap: what the encoder is to pick the nearest of). */
static float
played_level(int k, float history) {
    volatile float half = 0.5f * history;
    volatile float sum = mbe_ambe2450_enc_tables()->dg[k] + half;
    return mbe_ambe2450_capped_gain(sum);
}

/* The largest history whose top sum Dg[31] + 0.5 h stays at or under 13, by
 * search on its bits from 12.25. */
static float
gain_cap_edge(void) {
    uint32_t b = 0x41440000u;
    for (;;) {
        float next;
        const uint32_t nb = b + 1u;
        memcpy(&next, &nb, sizeof(next));
        volatile float top = mbe_ambe2450_enc_tables()->dg[31] + 0.5f * next;
        if (top > 13.0f) {
            float h;
            memcpy(&h, &b, sizeof(h));
            return h;
        }
        b = nb;
    }
}

/* The steady square wave (100 Hz, amplitude 2.18): once the model reaches 13,
 * every later frame sends index 31 and holds 13.0. */
static int
gain_cap_square_wave(void* enc, int* reached, int* held, int* frames) {
    mbe_parms ec, ep, eh;
    *reached = -1;
    *held = 0;
    *frames = 0;
    mbe_ambe2450EncoderReset(enc);
    mbe_initMbeParms(&ec, &ep, &eh);
    for (int f = 0; f < 80; f++) {
        float pcm[160];
        char d[49];
        for (int i = 0; i < 160; i++) {
            pcm[i] = (((f * 160 + i) % 80) < 40) ? 2.18f : -2.18f;
        }
        if (mbe_encodeAmbe2450Parms(enc, pcm, d, &ec, &ep) != MBE_AMBE2450_FRAME_VOICE) {
            return 1;
        }
        int b[9];
        mbe_ambe2450_unpack(d, b);
        uint32_t g;
        memcpy(&g, &ec.gamma, sizeof(g));
        if (*reached < 0 && g == 0x41500000u) {
            *reached = f;
        } else if (*reached >= 0) {
            (*frames)++;
            *held += (b[2] == 31 && g == 0x41500000u);
        }
        mbe_moveMbeParms(&ec, &ep);
    }
    return *reached < 0 || *frames == 0 || *held != *frames;
}

/*
 * Rate 33's gain step under its decoder's cap: (1) wherever Dg[31] + 0.5
 * gamma(-1) is at or under 13 (a history at or under 12.251008) it is the
 * shared quantizer's choice, over histories on both sides of that edge (its
 * two neighbouring floats among them) and targets across the levels; (2)
 * beyond the edge it is the index whose played level is nearest the target,
 * checked against every level the decoder plays, ties to the lower index; (3)
 * the review's frame of lvl.pcm (frame 24: history 13, target 12.819135) sends
 * 31 (plays 13.0, error 0.181) where the shared quantizer sends 30 (12.277581,
 * error 0.542); (4) a steady square wave of amplitude 2.18 at 100 Hz holds
 * index 31 and a level of 13 on every frame once 13 is reached, where pricing
 * 31 at its uncapped level alternated 30 and 31.
 */
static int
test_gain_cap_decision(void* enc) {
    int fails = 0, compared = 0, beyond = 0;
    const float edge = gain_cap_edge();
    const float histories[] = {0.0f,  6.0f,  12.0f, nextafterf(edge, 0.0f), edge, nextafterf(edge, 100.0f), 12.5f,
                               13.0f, 20.0f, 26.0f};
    for (size_t h = 0; h < sizeof(histories) / sizeof(histories[0]); ++h) {
        volatile float top = mbe_ambe2450_enc_tables()->dg[31] + 0.5f * histories[h];
        const int capped = top > 13.0f;
        for (int t = -400; t <= 1600; ++t) {
            const float target = (float)t * 0.01f;
            const int got = gain_index(target, histories[h], 0);
            int want;
            if (!capped) {
                compared++;
                want = gain_index(target, histories[h], 1);
            } else {
                beyond++;
                want = 0;
                double best = fabs((double)played_level(0, histories[h]) - (double)target);
                for (int k = 1; k < 32; ++k) {
                    const double e = fabs((double)played_level(k, histories[h]) - (double)target);
                    if (e < best) {
                        best = e;
                        want = k;
                    }
                }
            }
            if (got != want) {
                printf("AMBE+2 gain cap: history %.9g target %.2f: %d, expected %d\n", (double)histories[h],
                       (double)target, got, want);
                fails++;
            }
        }
    }
    const int lvl_frame = gain_index(12.819135f, 13.0f, 0), lvl_shared = gain_index(12.819135f, 13.0f, 1);
    if (lvl_frame != 31 || lvl_shared != 30) {
        printf("AMBE+2 gain cap: lvl frame 24 sends %d (shared %d), not 31\n", lvl_frame, lvl_shared);
        fails++;
    }
    int reached, held, frames;
    if (gain_cap_square_wave(enc, &reached, &held, &frames) != 0) {
        printf("AMBE+2 gain cap: square wave reached 13 at %d, held index 31 at 13 on %d of %d frames after\n", reached,
               held, frames);
        fails++;
    }
    printf("AMBE+2 gain cap decision: %d targets equal to the shared quantizer's (histories up to %.9g), %d "
           "beyond the edge at the nearest played level; lvl frame 24 sends %d (shared %d); the square wave holds "
           "31 at 13 on %d of %d frames after frame %d\n",
           compared, (double)edge, beyond, lvl_frame, lvl_shared, held, frames, reached);
    return fails != 0;
}

/* The gain step on a frame of L harmonics, log2 amplitudes a (NULL: mean_a
 * alone) and a history; returns the frame. */
static struct ambe_enc_frame
gain_step(int L, float mean_a, const float* a, float history) {
    struct ambe_enc_frame q = {0};
    mbe_parms prev;
    memset(&prev, 0, sizeof(prev));
    prev.gamma = history;
    q.L = L;
    q.mean_a = mean_a;
    if (a != NULL) {
        memcpy(q.a, a, sizeof(q.a));
    }
    mbe_ambe2450_enc_quantize_gain(&q, &prev);
    return q;
}

/* The gain the public decoder stores for gain index b2 from a history. */
static float
decoded_gain(int b2, float history) {
    mbe_parms cur, prev, enhanced;
    char d[49];
    const int b[9] = {40, 0, b2, 0, 0, 0, 0, 0, 0};
    mbe_initMbeParms(&cur, &prev, &enhanced);
    prev.gamma = history;
    mbe_ambe2450_pack(b, d);
    if (mbe_decodeAmbe2450Parms(d, &cur, &prev) != MBE_AMBE2450_FRAME_VOICE) {
        return NAN;
    }
    return cur.gamma;
}

static int
float_bits_same(float a, float b) {
    uint32_t x, y;
    memcpy(&x, &a, sizeof(x));
    memcpy(&y, &b, sizeof(y));
    return x == y;
}

/*
 * The gain step's other properties under the cap (the review's second pass):
 * gamma_q is the level the decoder plays for the index sent, by bits, from
 * histories under and over the edge and over a grid of gains (lvl's frame 22
 * kept 13.15182495 where the decoder plays 13.0; a history of 20, 13.02062988);
 * from a history of 40, where every index plays 13, a frame of L 16 with log
 * amplitudes alternating 11 and 13 (gain 14, above every playable level) keeps
 * its envelope and sends index 0 at 13.0, and through the public encoder the
 * first frame of a 100 Hz square wave of amplitude 8 sends the same residual
 * indices from a history of 30 and of 40 (b3, b4), every index playing 13 in
 * both; mean_a of 2^60 and -2^60 at L 9 from a history of 13 send 31 and 0 (the
 * ends decided first: in binary64 every distance to 2^60 rounds alike); the
 * cap's guard: at the last history whose top sum is exactly 13
 * (12.251008987426758) with L 16 and mean_a 3.9394750595092773 the step is
 * the shared quantizer's, index 2 (deciding among played levels there sends
 * 1); one history float above, at mean_a 3.9394755363464355, levels 1 and 2
 * are exactly equidistant and index 1 is sent, the lower: the rule is ties
 * low, not continuity at a tie.
 */
static int
test_gain_cap_step(void* enc) {
    int fails = 0, checked = 0;
    const float histories[] = {6.0f, 12.0f, 12.5f, 13.0f, 13.5f, 14.0f, 20.0f, 30.0f, 40.0f};
    for (size_t h = 0; h < sizeof(histories) / sizeof(histories[0]); ++h) {
        for (int t = -500; t <= 2000; t += 7) {
            const float gain = (float)t * 0.01f;
            const struct ambe_enc_frame q = gain_step(30, gain - mbe_ambe2400_enc_half_log2(30), NULL, histories[h]);
            const float want = decoded_gain(q.b[2], histories[h]);
            checked++;
            if (!float_bits_same(q.gamma_q, want)) {
                printf("AMBE+2 gain step: history %g gain %g: gamma_q %.9g, the decoder plays %.9g\n",
                       (double)histories[h], (double)gain, (double)q.gamma_q, (double)want);
                fails++;
            }
        }
    }
    {
        float a[57] = {0};
        for (int l = 1; l <= 16; ++l) {
            a[l] = (l % 2) ? 11.0f : 13.0f;
        }
        const struct ambe_enc_frame q = gain_step(16, 12.0f, a, 40.0f);
        int kept = float_bits_same(q.mean_a, 12.0f) && q.b[2] == 0 && float_bits_same(q.gamma_q, 13.0f);
        for (int l = 1; l <= 16; ++l) {
            kept &= float_bits_same(q.a[l], a[l]);
        }
        if (!kept) {
            printf("AMBE+2 gain step: a history of 40 flattened the envelope or sent %d at %.9g\n", q.b[2],
                   (double)q.gamma_q);
            fails++;
        }
    }
    {
        int b34[2][2];
        const float hist[2] = {30.0f, 40.0f};
        for (int k = 0; k < 2; ++k) {
            mbe_parms ec, ep, eh;
            float pcm[160];
            char d[49];
            int b[9];
            mbe_ambe2450EncoderReset(enc);
            mbe_initMbeParms(&ec, &ep, &eh);
            ep.gamma = hist[k];
            for (int i = 0; i < 160; ++i) {
                pcm[i] = ((i % 80) < 40) ? 8.0f : -8.0f;
            }
            if (mbe_encodeAmbe2450Parms(enc, pcm, d, &ec, &ep) != MBE_AMBE2450_FRAME_VOICE) {
                fails++;
                break;
            }
            mbe_ambe2450_unpack(d, b);
            b34[k][0] = b[3];
            b34[k][1] = b[4];
        }
        if (b34[0][0] != b34[1][0] || b34[0][1] != b34[1][1]) {
            printf("AMBE+2 gain step: b3, b4 %d, %d from a history of 30 and %d, %d from 40\n", b34[0][0], b34[0][1],
                   b34[1][0], b34[1][1]);
            fails++;
        }
    }
    {
        const struct ambe_enc_frame up = gain_step(9, 0x1p60f, NULL, 13.0f);
        const struct ambe_enc_frame down = gain_step(9, -0x1p60f, NULL, 13.0f);
        if (up.b[2] != 31 || down.b[2] != 0) {
            printf("AMBE+2 gain step: mean_a +-2^60 sends %d and %d\n", up.b[2], down.b[2]);
            fails++;
        }
    }
    {
        const float edge = 12.251008987426758f, above = nextafterf(12.251008987426758f, 100.0f);
        const struct ambe_enc_frame at_edge = gain_step(16, 3.9394750595092773f, NULL, edge);
        struct ambe_enc_frame shared = {0};
        mbe_parms prev;
        memset(&prev, 0, sizeof(prev));
        prev.gamma = edge;
        shared.L = 16;
        shared.mean_a = 3.9394750595092773f;
        ambe_enc_quantize_gain(&shared, mbe_ambe2450_enc_tables(), &prev);
        const struct ambe_enc_frame tie = gain_step(16, 3.9394755363464355f, NULL, above);
        if (at_edge.b[2] != 2 || shared.b[2] != 2 || tie.b[2] != 1) {
            printf("AMBE+2 gain step: at the edge %d (shared %d), the tie above it %d\n", at_edge.b[2], shared.b[2],
                   tie.b[2]);
            fails++;
        }
    }
    printf("AMBE+2 gain step: gamma_q the played level on %d gains, the envelope kept and the residual alike from "
           "histories of 30 and 40, the ends decided first, the guard at the edge (%d failures)\n",
           checked, fails);
    return fails != 0;
}

int
main(void) {
    void* enc = mbe_ambe2450EncoderAlloc();
    if (enc == NULL) {
        return 1;
    }
    int fails = 0;
    fails += test_invalid_arguments(enc);
    fails += test_pitch_code();
    fails += test_frame_roundtrip();
    fails += test_frame_single_bit_errors();
    fails += test_frame_overlap();
    fails += test_requantize();
    fails += test_vuv_quantizer();
    fails += test_vuv_ties();
    fails += test_silence_row(enc);
    fails += test_going_on_after_row_16(enc);
    fails += enc_run_common(&ambe2450_codec, enc);
    fails += test_tones(enc);
    fails += test_tone_limits(enc);
    fails += test_voice_tone_voice(enc);
    fails += test_tone_bad_history(enc);
    fails += test_gain_cap_history(enc);
    fails += test_gain_cap_decision(enc);
    fails += test_gain_cap_step(enc);
    fails += enc_test_call_progress(&ambe2450_codec, enc, 160);
    fails += enc_test_tone_edges(&ambe2450_codec, enc, 137);
    {
        /* A frame with no voiced band (V/UV row 16) is sent at b0 119, 56 harmonics. */
        const struct enc_unvoiced_code unvoiced = {frame_b0, 119, 56};
        fails += enc_test_unvoiced_code(&ambe2450_codec, enc, &unvoiced);
    }
    mbe_ambe2450EncoderFree(enc);
    printf("%s\n", fails ? "SOME TESTS FAILED" : "ALL OK");
    return fails ? 1 : 0;
}
