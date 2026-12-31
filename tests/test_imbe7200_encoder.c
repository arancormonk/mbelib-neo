// SPDX-License-Identifier: GPL-2.0-or-later
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 *
 * Copyright (C) 2026 Rhizomatica
 * Author: Rafael Diniz <rafael@rhizomatica.org>
 */

/* IMBE 7200x4400 encoder: Hamming and frame FEC, the synchronization bit, the
 * quantizers against the decoder, and the codec-neutral checks of
 * encoder_test_support.h. */
#include <math.h>
#include <stdio.h>
#include <string.h>

#include "encoder_test_support.h"
#include "imbe4400_internal.h"
#include "mbe_ecc.h"
#include "mbe_tone.h"
#include "mbelib-neo/mbelib.h"
#include "running_extrema.h"

static void*
codec_alloc(void) {
    return mbe_imbe4400EncoderAlloc();
}

static void
codec_reset(void* enc) {
    mbe_imbe4400EncoderReset(enc);
}

static void
codec_release(void* enc) {
    mbe_imbe4400EncoderFree(enc);
}

static int
codec_encode(void* enc, const float* pcm, char* bits, mbe_parms* cur, const mbe_parms* prev) {
    return mbe_encodeImbe4400Parms(enc, pcm, bits, cur, prev);
}

static int
codec_encode_short(void* enc, const short* pcm, char* bits, mbe_parms* cur, const mbe_parms* prev) {
    return mbe_encodeImbe4400ParmsShort(enc, pcm, bits, cur, prev);
}

static int
codec_decode(const char* bits, mbe_parms* cur, mbe_parms* prev) {
    return mbe_decodeImbe4400Parms(bits, cur, prev);
}

static int
codec_process(float* out, mbe_process_result* result, const char* bits, mbe_parms* cur, mbe_parms* prev,
              mbe_parms* enhanced) {
    return mbe_processImbe4400Dataf(out, result, bits, cur, prev, enhanced);
}

/* Repeated, this voice frame takes the decoder's log2Ml to 34.8, about the
 * highest a search over repeated frames found. */
/* The loss P25's decoder is predicted to apply to a frame, in dB, by the test's
 * own arithmetic: 20 log10 2 times -clamp(1.84 (x + 1.73), -2, 0), x the mean
 * of the frame's decoded log2 magnitudes (the documented law of P25's quiet
 * frames; docs/dvsi-parity.md, "P25: quiet frames"). */
static double
codec_predicted_loss_db(const mbe_parms* decoded) {
    double sum = 0.0;
    for (int l = 1; l <= decoded->L; l++) {
        sum += (double)decoded->log2Ml[l];
    }
    double exponent = 1.84 * ((sum / (double)decoded->L) + 1.73);
    exponent = (exponent > 0.0) ? 0.0 : ((exponent < -2.0) ? -2.0 : exponent);
    return -20.0 * log10(2.0) * exponent;
}

static const struct enc_codec imbe_codec = {
    "IMBE",
    88,
    -1,
    codec_alloc,
    codec_reset,
    codec_release,
    codec_encode,
    codec_encode_short,
    codec_decode,
    codec_process,
    "0100101111111111111111111100111111111110010000111101001001111111111111110101100001001011",
    NULL,
    codec_predicted_loss_db,
    0.0,
};

/* Every data word encodes to a codeword the decoder accepts unchanged, and
 * every single error is corrected. */
static int
test_hamming(void) {
    for (int word = 0; word < 2048; word++) {
        char in[11], cw[15], damaged[15], out[15];
        for (int i = 0; i < 11; i++) {
            in[i] = (char)((word >> (10 - i)) & 1);
        }
        mbe_hamming1511_encode(in, cw);
        if (mbe_hamming1511(cw, out) != 0 || memcmp(cw, out, 15) != 0) {
            printf("Hamming: word %d is not a codeword\n", word);
            return 1;
        }
        for (int i = 0; i < 11; i++) {
            if (out[14 - i] != in[i]) {
                return 1;
            }
        }
        for (int bit = 0; bit < 15; bit++) {
            memcpy(damaged, cw, sizeof(cw));
            damaged[bit] ^= 1;
            if (mbe_hamming1511(damaged, out) != 1 || memcmp(cw, out, 15) != 0) {
                printf("Hamming: word %d bit %d not corrected\n", word, bit);
                return 1;
            }
        }
    }
    puts("IMBE (15,11) Hamming: all 2048 words, every single error corrected");
    return 0;
}

static void
random_bits(char d[88]) {
    for (int i = 0; i < 88; i++) {
        d[i] = (char)((enc_rnd() >> 12) & 1); /* a high bit: the LCG's low bits repeat quickly */
    }
}

/* All 88 bits survive the frame FEC; cells past each vector are 0; one error
 * anywhere in a Golay or Hamming vector is corrected (the Golay decoder counts
 * the errors it corrects in data positions, the Hamming decoder any). */
static int
test_frame_fec(void) {
    static const int lengths[8] = {23, 23, 23, 23, 15, 15, 15, 7};
    for (int it = 0; it < 512; it++) {
        char d[88], fr[8][23], damaged[8][23], out[88];
        random_bits(d);
        if (mbe_encodeImbe7200x4400Frame(d, fr) != 0
            || mbe_decodeImbe7200x4400Frame((const char (*)[23])fr, out, NULL) != 0 || memcmp(d, out, 88) != 0) {
            printf("IMBE frame FEC: round trip failed at %d\n", it);
            return 1;
        }
        for (int v = 0; v < 8; v++) {
            for (int j = lengths[v]; j < 23; j++) {
                if (fr[v][j] != 0) {
                    return 1;
                }
            }
        }
        for (int v = 0; v < 7 && it < 64; v++) {
            for (int j = 0; j < lengths[v]; j++) {
                memcpy(damaged, fr, sizeof(fr));
                damaged[v][j] ^= 1;
                int counted = (v >= 4) || (j >= 11); /* Golay counts data errors, Hamming any */
                if (mbe_decodeImbe7200x4400Frame((const char (*)[23])damaged, out, NULL) != counted
                    || memcmp(d, out, 88) != 0) {
                    printf("IMBE frame FEC: error in vector %d bit %d not corrected\n", v, j);
                    return 1;
                }
            }
        }
    }
    puts("IMBE frame FEC: all 88 bits round-trip, every single error in u0..u6 corrected");
    return 0;
}

/* The frame may be written over the parameter bits it encodes. */
static int
test_frame_overlap(void) {
    for (int it = 0; it < 64; it++) {
        char d[88], expected[8][23], out[88];

        union {
            char bits[88];
            char frame[8][23];
        } shared;

        random_bits(d);
        memcpy(shared.bits, d, sizeof(shared.bits));
        if (mbe_encodeImbe7200x4400Frame(d, expected) != 0
            || mbe_encodeImbe7200x4400Frame(shared.bits, shared.frame) != 0
            || memcmp(expected, shared.frame, sizeof(expected)) != 0
            || mbe_decodeImbe7200x4400Frame((const char (*)[23])shared.frame, out, NULL) != 0
            || memcmp(d, out, 88) != 0) {
            puts("IMBE frame FEC: overlapping input and output differ");
            return 1;
        }
    }
    puts("IMBE frame FEC: output may overlap the input bits");
    return 0;
}

/* TIA-102.BABA 6.5: the synchronization bit is 0 after allocation and reset,
 * alternates with every encoded frame, and a rejected frame does not advance it. */
static int
test_sync_bit(void* enc) {
    mbe_parms cur, prev, enhanced;
    float pcm[160] = {0}, bad[160] = {0};
    char d[88];
    bad[3] = NAN;
    for (int pass = 0; pass < 2; pass++) {
        mbe_imbe4400EncoderReset(enc);
        mbe_initMbeParms(&cur, &prev, &enhanced);
        for (int frame = 0; frame < 9; frame++) {
            if (frame == 4 && mbe_encodeImbe4400Parms(enc, bad, d, &cur, &prev) != MBE_STATUS_INVALID_ARGUMENT) {
                return 1;
            }
            if (mbe_encodeImbe4400Parms(enc, pcm, d, &cur, &prev) != 0 || d[87] != (frame & 1)) {
                printf("IMBE sync bit: frame %d sent %d\n", frame, d[87]);
                return 1;
            }
            mbe_moveMbeParms(&cur, &prev);
        }
    }
    puts("IMBE synchronization bit: 0, 1, 0, ... from allocation and reset");
    return 0;
}

static int
frame_b0(const char d[88]) {
    static const int positions[8] = {0, 1, 2, 3, 4, 5, 85, 86};
    int b0 = 0;
    for (int i = 0; i < 8; i++) {
        b0 = (b0 << 1) | d[positions[i]];
    }
    return b0;
}

/*
 * Quantizing a decoded model again gives the same bits: random voice frames
 * are decoded and their log2 amplitudes and voicing requantized against the
 * same history. Every uniform quantizer's cell centre and the gain table's
 * levels map back to their own codes, so all 88 bits must match; this checks
 * the residual, the block and gain DCTs, the quantizers and the bit layout for
 * every reachable harmonic count independently of the analysis.
 */
static int
test_requantize(void) {
    int frames = 0;
    int counts[57] = {0};
    mbe_parms prev, cur, enhanced;
    mbe_initMbeParms(&cur, &prev, &enhanced);
    for (int it = 0; it < 20000; it++) {
        char d[88], again[88];
        unsigned char bands[12] = {0};
        mbe_parms decoded = cur, history = prev;
        random_bits(d);
        if (frame_b0(d) > 207 || mbe_decodeImbe4400Parms(d, &decoded, &history) != 0) {
            continue;
        }
        for (int l = 1; l <= decoded.L; l++) {
            bands[((l <= 36) ? (l + 2) / 3 : 12) - 1] = (unsigned char)decoded.Vl[l];
        }
        mbe_imbe4400_quantize_amplitudes(frame_b0(d), bands, decoded.log2Ml, &prev, d[87], again);
        if (memcmp(d, again, 88) != 0) {
            int first = 0;
            while (d[first] == again[first]) {
                first++;
            }
            printf("IMBE requantize: frame %d (L %d) differs first at bit %d\n", it, decoded.L, first);
            return 1;
        }
        counts[decoded.L]++;
        frames++;
        prev = decoded;
    }
    for (int L = 9; L <= 56; L++) {
        if (counts[L] == 0) {
            printf("IMBE requantize: no frame with L %d\n", L);
            return 1;
        }
    }
    printf("IMBE requantization of %d decoded frames (L 9..56): bits identical\n", frames);
    return 0;
}

/* The test's own copy of Annex J's harmonic number of a single tone (TIA-102.BABA-1). */
static int
annex_j_single_harmonic(int id) {
    return (id <= 12)    ? 1
           : (id <= 25)  ? 2
           : (id <= 38)  ? 3
           : (id <= 51)  ? 4
           : (id <= 64)  ? 5
           : (id <= 76)  ? 6
           : (id <= 89)  ? 7
           : (id <= 102) ? 8
           : (id <= 115) ? 9
                         : 10;
}

/*
 * Every tone index's row (mbe_imbe4400_tone_row_of_id()), against the decoder's table (mbe_imbe4400_tone_row()): a
 * row for every single tone 5..119 and every dual tone 128..163, none for single tones 120..122 (their harmonic lies
 * past their code's L), for 0..4, 123..127 or 164..255; each row the table's (its code, word, harmonics and kind);
 * every row of the table some index's; the code floor(4 pi / w0 - 39) of the fundamental, computed here in double
 * (a single tone's 31.25 ID / l Hz at Annex J's l, a dual tone's Annex J fundamental on the 2^-19 grid of mbe_tone.h,
 * the library's table), equal to the lookup's integer form at every index.
 */
static int
test_tone_rows(void) {
    int rows = 0;
    while (mbe_imbe4400_tone_row(rows, NULL, NULL, NULL, NULL)) {
        rows++;
    }
    int used[256] = {0}, found = 0;
    for (int id = 0; id < 256; id++) {
        int b0 = -1, b1 = -1, l1 = -1, l2 = -1, progress = -1;
        const int has = mbe_imbe4400_tone_row_of_id(id, &b0, &b1, &l1, &l2, &progress);
        const int expect = (id >= 5 && id <= 119) || (id >= 128 && id <= 163);
        if (has != expect) {
            printf("IMBE tone rows: index %d has a row %d\n", id, has);
            return 1;
        }
        if (!has) {
            continue;
        }
        double f0;
        int h1, h2;
        struct mbe_tone_harmonics dual = {0, 0, 0};
        if (id <= 122) {
            h1 = annex_j_single_harmonic(id);
            h2 = h1;
            f0 = 31.25 * id / h1;
        } else {
            (void)mbe_tone_dual_harmonics(id, &dual);
            h1 = dual.l1;
            h2 = dual.l2;
            f0 = dual.f0 * 8000.0 / 524288.0;
        }
        const int code = (int)floor((2.0 * 8000.0 / f0) - 39.0);
        int row = -1;
        for (int i = 0; i < rows; i++) {
            int rb0, rb1, rl1, rl2;
            (void)mbe_imbe4400_tone_row(i, &rb0, &rb1, &rl1, &rl2);
            if (rb0 == b0 && rb1 == b1 && rl1 == l1 && rl2 == l2) {
                row = i;
            }
        }
        if (row < 0 || code != b0 || l1 != h1 || l2 != h2 || progress != mbe_imbe4400_tone_row_progress(row)
            || progress != (id >= 160)) {
            printf("IMBE tone rows: index %d gives code %d (%d), harmonics %d %d (%d %d), row %d\n", id, b0, code, l1,
                   l2, h1, h2, row);
            return 1;
        }
        found += !used[row];
        used[row] = 1;
    }
    if (found != rows) {
        printf("IMBE tone rows: %d of %d rows reached by an index\n", found, rows);
        return 1;
    }
    printf("IMBE tone rows: 151 indices, each its own row of the decoder's %d, every row reached, the codes those of "
           "floor(4 pi / w0 - 39)\n",
           rows);
    return 0;
}

/* A tone stream through the IMBE encoder and the P25 process path: `frames` frames of the input pcm (160 each, 16-bit
 * scale as floats in [-1, 1)), recording each emitted frame's pitch code, tone word in the encoder's returned model
 * (Vl[0], the public decoder's word; 0 if none) and the decoded output (float, int16 scale). */
#define TONE_FRAMES 60

struct tone_run {
    int b0[TONE_FRAMES];
    int word[TONE_FRAMES];
    double loss[TONE_FRAMES];  /* the decoder's quiet-frame loss on the frame's model, by the test's copy of the law */
    double mean[TONE_FRAMES];  /* the mean of the frame's decoded log2 magnitudes */
    int bands[TONE_FRAMES];    /* the decoded band voicing word, band 1 the most significant bit */
    double share[TONE_FRAMES]; /* a tone model's other decoded magnitudes' rms over its tone harmonics', else -1 */
    double tone[TONE_FRAMES];  /* a tone model's tone harmonics' decoded rms, else -1 */
    float out[TONE_FRAMES * 160]; /* one flat buffer, which the frequency search reads across frames */
};

static int
tone_run(void* enc, const float* pcm, int frames, struct tone_run* r) {
    mbe_parms ec, ep, eh, dc, dp, dh;
    mbe_imbe4400EncoderReset(enc);
    mbe_initMbeParms(&ec, &ep, &eh);
    mbe_initMbeParms(&dc, &dp, &dh);
    for (int f = 0; f < frames; f++) {
        char bits[88];
        mbe_parms history = ep, model = ec;
        if (mbe_encodeImbe4400Parms(enc, pcm + (size_t)160 * (size_t)f, bits, &ec, &ep) != 0
            || mbe_processImbe4400Dataf(r->out + (size_t)160 * (size_t)f, NULL, bits, &dc, &dp, &dh) < 0
            || mbe_decodeImbe4400Parms(bits, &model, &history) != 0 || !enc_parms_identical(&model, &ec)) {
            printf("IMBE tone run: frame %d failed or its returned model is not the public decoder's\n", f);
            return 1;
        }
        r->b0[f] = frame_b0(bits);
        r->word[f] = ec.Vl[0];
        r->loss[f] = codec_predicted_loss_db(&ec);
        r->mean[f] = 0.0;
        for (int l = 1; l <= ec.L; l++) {
            r->mean[f] += (double)ec.log2Ml[l] / (double)ec.L;
        }
        r->bands[f] = 0;
        for (int k = 1; k <= ec.K; k++) {
            r->bands[f] = (r->bands[f] << 1) | (ec.Vl[(3 * k) - 2] != 0);
        }
        r->share[f] = -1.0;
        r->tone[f] = -1.0;
        if ((ec.Vl[0] >> 24) == 1) {
            const int l1 = ec.Vl[0] & 0xFF, l2 = (ec.Vl[0] >> 8) & 0xFF;
            double others = 0.0;
            int n = 0;
            for (int l = 1; l <= ec.L; l++) {
                if (l != l1 && l != l2) {
                    others += (double)ec.Ml[l] * ec.Ml[l];
                    n++;
                }
            }
            const double tone = 0.5 * (((double)ec.Ml[l1] * ec.Ml[l1]) + ((double)ec.Ml[l2] * ec.Ml[l2]));
            r->share[f] = (n > 0 && tone > 0.0) ? sqrt(others / n / tone) : -1.0;
            r->tone[f] = sqrt(tone);
        }
        for (int i = 0; i < 160; i++) {
            r->out[(160 * f) + i] *= 7.0f;
        }
        mbe_moveMbeParms(&ec, &ep);
    }
    return 0;
}

/* The sum of sines at freqs[0..count-1], each of peak `peak` (int16 scale), into samples [first, last) of pcm. */
static void
add_tone(float* pcm, int first, int last, const double* freqs, int count, double peak) {
    for (int n = first; n < last; n++) {
        double v = 0.0;
        for (int c = 0; c < count; c++) {
            v += sin(2.0 * M_PI * freqs[c] * n / 8000.0);
        }
        pcm[n] += (float)(peak * v / 32768.0);
    }
}

/* The power of x[0..n) at frequency f (Goertzel), and the frequency within +-60 Hz of f, by 0.25 Hz, of the most. */
static double
tone_power(const float* x, int n, double f) {
    const double w = 2.0 * M_PI * f / 8000.0, k = 2.0 * cos(w);
    double s1 = 0.0, s2 = 0.0;
    for (int i = 0; i < n; i++) {
        const double s0 = (double)x[i] + (k * s1) - s2;
        s2 = s1;
        s1 = s0;
    }
    return ((s1 * s1) + (s2 * s2) - (k * s1 * s2)) / ((double)n * (double)n / 4.0);
}

static double
tone_peak(const float* x, int n, double f, double* power) {
    double best = f, most = -1.0;
    for (int k = -240; k <= 240; k++) {
        const double g = f + (0.25 * k);
        const double p = tone_power(x, n, g);
        if (p > most) {
            most = p;
            best = g;
        }
    }
    *power = most;
    return best;
}

/*
 * Each kind of tone through the IMBE encoder and the P25 decoder, at -13, -33, -53 and -73 dBFS (the peak of each
 * component; a pair's components at one peak): a single tone (ID 32, 1000 Hz), DTMF "1" (697 + 1209 Hz), DTMF "2"
 * (697 + 1336 Hz, code 189 of 52 harmonics, where DVSI's pair share leaves the tone level under its target), KNOX ID
 * 144 (820 + 1162 Hz, code 195 of 53 harmonics) and the dial tone (350 + 440 Hz), 1.2 s. At -13 to -53 dBFS: from
 * frame 3 of the tone on every frame carries the row's code and the decoder's tone word names it (the encoder's
 * returned model, the public decoder's); over frames 20 to 49 the played components lie within 1.5% of the nominal
 * frequencies (a DTMF receiver's acceptance; P25's decoder plays a tone at its code's pitch, 989.8 Hz for 1000 Hz,
 * as DVSI's does), a pair's two components within 3 dB of each other (receivers accept a twist of 4 to 8 dB), the
 * other harmonics' decoded share (below) near DVSI's, the played level within 3 dB of the input's (the level
 * constants are calibrated against DVSI's decode of DVSI's bits, not against the input), the decoded tone level within
 * 1 dB of the encoder's target, the kind's level times the tone's peak (the test's own copy of the levels), and the
 * dial tone played at least 0.4 dB over DTMF "1" at each level (the call-progress level is 0.54 dB over the others';
 * the dial tone plays 0.49 to 0.79 dB over, and 0.09 to 0.26 dB with a call-progress level equal to the others',
 * which fails). At -73 dBFS, under the
 * tracker's limit, no frame decodes with a tone word of any row, and the tone, coded as speech, plays within 2 dB of
 * the input less the decoder's quiet-frame loss (the test's own copy of the law on the frames' decoded models).
 */
static int
test_tone_kinds(void* enc) {
    static const struct {
        const char* name;
        double f[2];
        double share_limit;
        int id;
        int count;
    } tones[] = {{"single 1000 Hz", {1000.0, 0.0}, 0.006, 32, 1},
                 {"DTMF 1", {697.0, 1209.0}, 0.035, 129, 2},
                 {"DTMF 2", {697.0, 1336.0}, 0.06, 130, 2},
                 {"KNOX 144", {820.0, 1162.0}, 0.06, 144, 2},
                 {"dial tone", {350.0, 440.0}, 0.15, 160, 2}};

    static const double levels[] = {-13.0, -33.0, -53.0, -73.0};
    static float pcm[TONE_FRAMES * 160];
    static struct tone_run r;
    double played[5][4] = {{0.0}};
    int fails = 0;
    for (size_t t = 0; t < sizeof(tones) / sizeof(tones[0]); t++) {
        int b0 = 0;
        (void)mbe_imbe4400_tone_row_of_id(tones[t].id, &b0, NULL, NULL, NULL, NULL);
        for (size_t k = 0; k < sizeof(levels) / sizeof(levels[0]); k++) {
            const double peak = 32768.0 * pow(10.0, levels[k] / 20.0);
            memset(pcm, 0, sizeof(pcm));
            add_tone(pcm, 0, TONE_FRAMES * 160, tones[t].f, tones[t].count, peak);
            if (tone_run(enc, pcm, TONE_FRAMES, &r) != 0) {
                return 1;
            }
            int coded = 0, worded = 0, any_word = 0;
            for (int f = 0; f < TONE_FRAMES; f++) {
                any_word += r.word[f] != 0; /* every frame, the first three included */
                if (f >= 3) {
                    coded += r.b0[f] == b0;
                    worded += (r.word[f] >> 24) == 1 && ((r.word[f] >> 16) & 0xFF) == b0;
                }
            }
            double in = 0.0, out = 0.0, p[2] = {0.0, 0.0}, g[2] = {0.0, 0.0}, loss = 0.0;
            for (int f = 20; f < 50; f++) {
                loss += r.loss[f] / 30.0;
                for (int i = 0; i < 160; i++) {
                    in += (double)pcm[(160 * (f - 1)) + i] * pcm[(160 * (f - 1)) + i] * 32768.0 * 32768.0;
                    out += (double)r.out[(160 * f) + i] * r.out[(160 * f) + i];
                }
            }
            for (int c = 0; c < tones[t].count; c++) {
                g[c] = tone_peak(r.out + (size_t)160 * 20u, 30 * 160, tones[t].f[c], &p[c]);
            }
            const double level = 10.0 * log10((out + 1e-30) / (in + 1e-30));
            played[t][k] = level;
            double shares[30];
            int counted = 0;
            for (int f = 20; f < 50; f++) {
                if (r.share[f] >= 0.0) {
                    shares[counted++] = r.share[f];
                }
            }
            for (int i = 1; i < counted; i++) { /* sorted, for the median */
                for (int j = i; j > 0 && shares[j - 1] > shares[j]; j--) {
                    const double swap = shares[j];
                    shares[j] = shares[j - 1];
                    shares[j - 1] = swap;
                }
            }
            const double share = (counted > 0) ? shares[counted / 2] : -1.0;
            /* the decoded tone level against the encoder's target, the kind's level times the detector's
             * amplitude, which for a clean tone is its peak (the test's own copy of the levels) */
            double tones_db[30];
            int tcount = 0;
            const double kind_level = (tones[t].id >= 160) ? 0.549 : 0.516;
            for (int f = 20; f < 50; f++) {
                if (r.tone[f] > 0.0) {
                    tones_db[tcount++] = 20.0 * log10(r.tone[f] / (kind_level * peak));
                }
            }
            for (int i = 1; i < tcount; i++) {
                for (int j = i; j > 0 && tones_db[j - 1] > tones_db[j]; j--) {
                    const double swap = tones_db[j];
                    tones_db[j] = tones_db[j - 1];
                    tones_db[j - 1] = swap;
                }
            }
            const double reach = (tcount > 0) ? tones_db[tcount / 2] : -99.0;
            const double twist = (tones[t].count == 2) ? 10.0 * log10((p[0] + 1e-30) / (p[1] + 1e-30)) : 0.0;
            int bad = 0;
            if (levels[k] > -60.0) {
                /* the other harmonics' decoded share (median of the frames played as tone models), beside DVSI's
                 * medians on its steady frames (single 0.0026, pair 0.0212, call progress 0.0133): DTMF "1"'s code
                 * reaches DVSI's pair share, KNOX 144's (195, 53 harmonics) the ceiling of 0.05; the
                 * call-progress frames keep 0.1 */
                const double share_limit = tones[t].share_limit;
                bad = coded != TONE_FRAMES - 3 || worded != TONE_FRAMES - 3 || !(fabs(level) <= 3.0)
                      || !(fabs(twist) <= 3.0) || !(share >= 0.0 && share <= share_limit) || !(fabs(reach) <= 1.0);
                for (int c = 0; c < tones[t].count; c++) {
                    bad |= !(fabs(g[c] - tones[t].f[c]) <= 0.015 * tones[t].f[c]);
                }
            } else {
                /* under the tracker's reach (-56 to -61 dBFS by kind, test_quiet_tone_frames()): no frame is played
                 * as a tone model, and the frames, coded as speech (some at the row's code by the speech analysis'
                 * own pitch: the dial tone's 87.5 Hz fundamental), play under the decoder's quiet-frame loss */
                bad = any_word != 0 || !(fabs(level + loss) <= 2.0);
            }
            printf("IMBE tone %s at %.0f dBFS: code %d on %d of %d frames, the tone word on %d, played %+.2f dB "
                   "from the input (the decoder's loss on its models %.2f dB) at %.1f Hz (and %.1f Hz; twist %+.2f "
                   "dB), the others' decoded share %.4f, the decoded tone level %+.2f dB from the target\n",
                   tones[t].name, levels[k], b0, coded, TONE_FRAMES - 3, worded, level, loss, g[0], g[1], twist, share,
                   reach);
            fails += bad;
        }
    }
    for (int k = 0; k < 3; k++) { /* the dial tone (row 4) over DTMF "1" (row 1) at one peak */
        printf("IMBE tone dial tone over DTMF 1 at %.0f dBFS: %+.2f dB\n", levels[k], played[4][k] - played[1][k]);
        fails += !(played[4][k] - played[1][k] >= 0.4);
    }
    return fails != 0;
}

/*
 * The frame after a DTMF tone that no tone follows keeps the row's code and word once, at the gain table's lowest
 * level (silence, as DVSI's trailing frames decode), and the frame after it is speech again; a single tone has no
 * trailing frame. DTMF "1" at -23 dBFS for 0.6 s, then silence; a single tone (1000 Hz) likewise.
 */
static int
test_tone_trailing(void* enc) {
    static float pcm[TONE_FRAMES * 160];
    static struct tone_run r;
    static const double dtmf[2] = {697.0, 1209.0}, single[1] = {1000.0};
    int fails = 0;
    for (int kind = 0; kind < 2; kind++) {
        int b0 = 0, b1 = 0;
        (void)mbe_imbe4400_tone_row_of_id(kind ? 32 : 129, &b0, &b1, NULL, NULL, NULL);
        memset(pcm, 0, sizeof(pcm));
        add_tone(pcm, 0, 30 * 160, kind ? single : dtmf, kind ? 1 : 2, 32768.0 * pow(10.0, -23.0 / 20.0));
        if (tone_run(enc, pcm, TONE_FRAMES, &r) != 0) {
            return 1;
        }
        int last = -1;
        for (int f = 0; f < TONE_FRAMES; f++) {
            if ((r.word[f] >> 24) == 1) {
                last = f;
            }
        }
        /* the tone ends with frame 29 of the input: its last tone model lies there or a frame or two on */
        if (last < 27 || last > 33) {
            printf("IMBE tone trailing frame, %s: the last tone model at frame %d\n", kind ? "single" : "DTMF", last);
            fails++;
            continue;
        }
        double tone = 0.0, trail = 0.0;
        for (int i = 0; i < 160; i++) {
            tone += (double)r.out[(160 * last) + i] * r.out[(160 * last) + i];
            trail += (double)r.out[(160 * (last + 2)) + i] * r.out[(160 * (last + 2)) + i];
        }
        /* the trailing frame decodes at the gain table's floor (B2[0] -2.842 flat, quantized) */
        const int trailing =
            r.b0[last + 1] == b0 && r.bands[last + 1] == b1 && r.b0[last + 2] != b0 && r.mean[last + 1] < -2.7;
        printf("IMBE tone trailing frame, %s: the last tone frame %d, the frame after %s the row's code (%d, %d); "
               "frame %d, after it, %.1f dB under the last tone frame's; the trailing frame's decoded mean %.3f, its "
               "voicing word %s the row's\n",
               kind ? "single" : "DTMF", last, (r.b0[last + 1] == b0) ? "keeps" : "leaves", r.b0[last + 1],
               r.b0[last + 2], last + 2, 10.0 * log10((tone + 1e-30) / (trail + 1e-30)), r.mean[last + 1],
               (r.bands[last + 1] == b1) ? "is" : "is not");
        fails += kind ? (r.b0[last + 1] == b0) : !trailing;
    }
    return fails != 0;
}

/*
 * The trailing frame is a tone's, though it is sent when the tone is over: it ends a voice as the tone frames do. A
 * vowel, a dial tone (350 and 440 Hz) from inside the vowel's last frame, the vowel alone for two frames, so that E(P)
 * is 0.21 in the trailing frame, and then the half periodic mixture of enc_half_periodic_tone(). Its first frame would
 * go on with a voice, and does not start one: nothing is voiced after the trailing frame.
 */
static int
test_voice_after_trailing(void* enc) {
    enum { FRAMES = 44, TONE_FROM = 1510, TONE_TO = 3860, MIXTURE_FROM = TONE_TO + 320 };

    static float pcm[FRAMES * 160];
    static struct tone_run r;
    static const double dial[2] = {350.0, 440.0}, between[1] = {650.0};
    int b0 = 0, b1 = 0;
    (void)mbe_imbe4400_tone_row_of_id(160, &b0, &b1, NULL, NULL, NULL);
    struct enc_fixture fx = {.kind = ENC_VOWEL, .f0 = 100.0, .level = 0.05};
    for (int f = 0; f < FRAMES; f++) {
        enc_fixture_frame(&fx, f, pcm + (size_t)160 * (size_t)f);
    }
    for (int n = TONE_FROM; n < TONE_TO; n++) {
        pcm[n] = 0.0f;
    }
    add_tone(pcm, TONE_FROM, TONE_TO, dial, 2, 0.1 * 32768.0);
    add_tone(pcm, MIXTURE_FROM, FRAMES * 160, between, 1, 0.0629 * 32768.0);
    if (tone_run(enc, pcm, FRAMES, &r) != 0) {
        return 1;
    }
    int last = -1, voiced_before = 0, voiced_after = 0;
    for (int f = 0; f < FRAMES; f++) {
        last = (r.b0[f] == b0 && r.bands[f] == b1) ? f : last;
    }
    const int trailing = last > 0 && r.mean[last] < -2.7; /* the gain table's floor, as in test_tone_trailing() */
    for (int f = 0; f < FRAMES; f++) {
        voiced_before += f < TONE_FROM / 160 && r.bands[f] != 0;
        voiced_after += f > last && r.bands[f] != 0;
    }
    printf("IMBE voice after a trailing frame: frame %d is %s, %d vowel frames voiced before the tone, %d of %d half "
           "periodic frames after it\n",
           last, trailing ? "the trailing one" : "no trailing frame", voiced_before, voiced_after, FRAMES - 1 - last);
    return !trailing || last < TONE_TO / 160 || last > FRAMES - 12 || voiced_before < 8 || voiced_after != 0;
}

/* One pass of test_tone_inside_speech(): the stream's bits into out, with a rejected call before each frame whose
 * inject[] entry is set (1..6 the bad-history test's classes, 7 a history whose model overflows, log2 magnitudes
 * +1000 over the lower half and -1000 over the rest, which passes the history's own check and fails the returned
 * model's, after the frame's analysis and tracker have moved). Returns 0, or 1 on a failure. */
static int
tone_speech_pass(void* enc, const float* pcm, const int inject[TONE_FRAMES], char out[TONE_FRAMES][88]) {
    static const float values[6] = {NAN, INFINITY, 3e9f, NAN, -INFINITY, -3e9f};
    mbe_parms cur, prev, enhanced;
    mbe_imbe4400EncoderReset(enc);
    mbe_initMbeParms(&cur, &prev, &enhanced);
    for (int f = 0; f < TONE_FRAMES; f++) {
        const float* x = pcm + (size_t)160 * (size_t)f;
        if (inject[f]) {
            mbe_parms bad = prev;
            const mbe_parms before = cur;
            char unused[88];
            if (inject[f] == 7) {
                for (int l = 0; l <= 56; l++) {
                    bad.log2Ml[l] = (2 * l <= bad.L) ? 1000.0f : -1000.0f;
                }
            } else if (inject[f] <= 3) {
                bad.log2Ml[inject[f]] = values[inject[f] - 1];
            } else {
                bad.gamma = values[inject[f] - 1];
            }
            if (mbe_encodeImbe4400Parms(enc, x, unused, &cur, &bad) != MBE_STATUS_INVALID_ARGUMENT
                || !enc_parms_identical(&cur, &before)) {
                printf("IMBE tone inside speech: the untrusted history (class %d) of frame %d was not rejected\n",
                       inject[f], f);
                return 1;
            }
        }
        if (mbe_encodeImbe4400Parms(enc, x, out[f], &cur, &prev) != 0) {
            return 1;
        }
        mbe_moveMbeParms(&cur, &prev);
    }
    return 0;
}

/*
 * A DTMF burst and a dial-tone burst inside a voice: the encoder sends the tone's row only on the tone's frames and
 * the one trailing frame after it, by the input's construction and the tracker's timing (below), returns to speech
 * codes after it (no stuck tone), and frames rejected for an
 * untrusted history change nothing that follows: the stream with the rejected calls is the stream without them, frame
 * for frame.
 * The classes of the bad-history test, one per frame inside the tone (rejected before any state moves), and a
 * history whose model overflows (rejected after the analysis and the tracker have moved, so that both must be rolled
 * back: a call-progress tone is sent once the tracker has seen it in three spans) before the two frames ahead of the
 * tone's first, its first and second, its last and the trailing frame.
 */
static int
test_tone_inside_speech(void* enc) {
    static float pcm[TONE_FRAMES * 160];

    static const struct {
        const char* name;
        double f[2];
        int id;
    } bursts[] = {{"DTMF 1", {697.0, 1209.0}, 129}, {"dial tone", {350.0, 440.0}, 160}};

    static char reference[TONE_FRAMES][88], observed[TONE_FRAMES][88];
    int fails = 0;
    for (size_t t = 0; t < sizeof(bursts) / sizeof(bursts[0]); t++) {
        int b0 = 0, inject[TONE_FRAMES] = {0};
        (void)mbe_imbe4400_tone_row_of_id(bursts[t].id, &b0, NULL, NULL, NULL, NULL);
        memset(pcm, 0, sizeof(pcm));
        for (int n = 0; n < TONE_FRAMES * 160; n++) {
            const double phase = 2.0 * M_PI * 130.0 * n / 8000.0;
            const int voiced = (n < 20 * 160) || (n >= 40 * 160);
            pcm[n] = voiced ? (float)(0.05 * (sin(phase) + 0.5 * sin(2.0 * phase) + 0.3 * sin(3.0 * phase))) : 0.0f;
        }
        add_tone(pcm, 20 * 160, 40 * 160, bursts[t].f, 2, 32768.0 * pow(10.0, -20.0 / 20.0));
        if (tone_speech_pass(enc, pcm, inject, reference) != 0) {
            return 1;
        }
        /* The tone fills input frames 20 to 39: the tracker sends a DTMF tone from its first span (frame 20 or
         * 21), a call-progress tone once it has filled three spans (frame 23 or 24; the speech analysis can code the
         * dial tone's frames before at its 87.5 Hz fundamental, the row's code, as speech), each to its last span
         * (a call-progress tone held up to two frames after), and the trailing frame follows: every frame from 22
         * (24) to 38 must carry the row, none before 20 or after 44. */
        const int from = (bursts[t].id >= 160) ? 24 : 22;
        int first = -1, last = -1, inside = 0, outside = 0;
        for (int f = 0; f < TONE_FRAMES; f++) {
            if (frame_b0(reference[f]) == b0) {
                first = (first < 0) ? f : first;
                last = f;
                inside += f >= from && f <= 38;
                outside += f < 20 || f > 44;
            }
        }
        if (inside != 39 - from || outside != 0 || first < 20 || last > 44) {
            printf("IMBE tone inside speech, %s: the row's code on %d of frames %d to 38, %d outside 20 to 44:",
                   bursts[t].name, inside, from, outside);
            for (int f = 18; f < 46; f++) {
                printf(" %d", frame_b0(reference[f]));
            }
            printf("\n");
            return 1;
        }
        for (int c = 1; c <= 6; c++) {
            inject[first + 3 + c] = c;
        }
        inject[first - 2] = inject[first - 1] = inject[first] = inject[first + 1] = inject[last - 1] = inject[last] = 7;
        if (tone_speech_pass(enc, pcm, inject, observed) != 0) {
            return 1;
        }
        int differ = 0;
        for (int f = 0; f < TONE_FRAMES; f++) {
            differ += memcmp(reference[f], observed[f], 88) != 0;
        }
        printf("IMBE tone inside speech, %s: the row's code on frames %d to %d (the last the trailing frame), none "
               "outside 20 to 44; rejected calls before 12 of them change %d frames\n",
               bursts[t].name, first, last, differ);
        fails += differ != 0;
    }
    return fails != 0;
}

/*
 * Quiet one-amplitude tones, single 1000 Hz and DTMF "1" from -53 to -71 dBFS (frames 20 to 49): how many frames the
 * tracker sends at the row's code, how many the decoder plays as tone models, and the played level, printed. Where the
 * tracker takes the tone the frames play as tone models at the input's level; under its reach (about -57 dBFS for the
 * single tone, -60 for the pair) the tone is coded as speech and plays under the quiet-frame gain, as before. A tone
 * frame flattened at the gain table's floor (which would spoil the decoder's tone test) is not reached here: the
 * tracker's limit lies above it. No check: a measurement (the checks are test_tone_kinds()'s).
 */
static int
test_quiet_tone_frames(void* enc) {
    static float pcm[TONE_FRAMES * 160];
    static struct tone_run r;

    static const struct {
        const char* name;
        double f[2];
        int id;
        int count;
    } tones[] = {{"single 1000 Hz", {1000.0, 0.0}, 32, 1},
                 {"DTMF 1", {697.0, 1209.0}, 129, 2},
                 {"dial tone", {350.0, 440.0}, 160, 2}};

    for (size_t t = 0; t < sizeof(tones) / sizeof(tones[0]); t++) {
        int b0 = 0;
        (void)mbe_imbe4400_tone_row_of_id(tones[t].id, &b0, NULL, NULL, NULL, NULL);
        for (int db = -53; db >= -71; db -= 3) {
            memset(pcm, 0, sizeof(pcm));
            add_tone(pcm, 0, TONE_FRAMES * 160, tones[t].f, tones[t].count, 32768.0 * pow(10.0, db / 20.0));
            if (tone_run(enc, pcm, TONE_FRAMES, &r) != 0) {
                return 1;
            }
            int coded = 0, worded = 0;
            double in = 0.0, out = 0.0, loss = 0.0;
            for (int f = 20; f < 50; f++) {
                coded += r.b0[f] == b0;
                worded += (r.word[f] >> 24) == 1;
                loss += r.loss[f] / 30.0;
                for (int i = 0; i < 160; i++) {
                    in += (double)pcm[(160 * (f - 1)) + i] * pcm[(160 * (f - 1)) + i] * 32768.0 * 32768.0;
                    out += (double)r.out[(160 * f) + i] * r.out[(160 * f) + i];
                }
            }
            printf("IMBE quiet tone frames: %s at %d dBFS: %d of 30 frames at the row's code, %d tone models, played "
                   "%+.2f dB from the input (the decoder's loss on its models %.2f dB)\n",
                   tones[t].name, db, coded, worded, 10.0 * log10((out + 1e-30) / (in + 1e-30)), loss);
        }
    }
    return 0;
}

/*
 * A call-progress tone model takes the decoder's quiet-frame gain, which would play a frame whose decoded mean lies
 * under the knee (-1.73) lower; the encoder does not raise such frames because, on the histories its own decoded
 * frames leave (a stream from the initial state, as here), the tracker takes none of them (a caller's extreme history
 * can bring one under the knee, and the frame then plays as speech, under the gain): each
 * call-progress tone (IDs 160 to 163, the nominal pairs at one peak per component) from -45 dBFS down in steps of 1 dB
 * to past the level where the tracker stops taking it, and every frame sent at the row's code and word but the
 * trailing frame (the last of the run, at the gain table's floor), from frame 3 on, decodes with its mean over the knee by at least
 * 0.5 in log2 (the least margin printed; a frame there would play 0.9 dB under its level at most). The speech analysis can send
 * a quiet dial tone at its row's code (b0 143) with another word; those frames are speech, and not counted.
 */
static int
test_progress_over_the_knee_on_own_histories(void* enc) {
    static float pcm[TONE_FRAMES * 160];
    static struct tone_run r;
    double least = 1e9;
    int fails = 0;
    for (int id = 160; id <= 163; id++) {
        float f1 = 0.0f, f2 = 0.0f;
        int b0 = 0, b1 = 0, lowest = 0;
        (void)mbe_tone_lookup_freqs(id, &f1, &f2);
        (void)mbe_imbe4400_tone_row_of_id(id, &b0, &b1, NULL, NULL, NULL);
        const double freqs[2] = {f1, f2};
        for (int db = -45; db >= -70; db--) {
            memset(pcm, 0, sizeof(pcm));
            add_tone(pcm, 0, TONE_FRAMES * 160, freqs, 2, 32768.0 * pow(10.0, db / 20.0));
            if (tone_run(enc, pcm, TONE_FRAMES, &r) != 0) {
                return 1;
            }
            int taken = 0;
            for (int f = 3; f + 1 < TONE_FRAMES; f++) {
                if (r.b0[f] == b0 && r.bands[f] == b1 && r.b0[f + 1] == b0) {
                    taken++;
                    least = running_min(least, r.mean[f] + 1.73);
                    fails += !(r.mean[f] >= -1.73 + 0.5);
                }
            }
            if (taken == 0) {
                break;
            }
            lowest = db;
        }
        printf("IMBE call progress %d: taken down to %d dBFS\n", id, lowest);
        fails += lowest == 0;
    }
    printf("IMBE call progress over the knee: the least decoded mean %.2f over it\n", least);
    return fails != 0;
}

/*
 * The single tones with no row (IDs 120, 121 and 122: 3,750, 3,781.25 and 3,812.5 Hz, past their code's harmonic
 * count): the tracker takes them (at -13 dBFS on every frame after its start), the encoder codes them as speech,
 * every frame encodes and none decodes with a tone word.
 */
static int
test_tone_without_row(void* enc) {
    static float pcm[TONE_FRAMES * 160];
    static struct tone_run r;
    int fails = 0;
    for (int id = 120; id <= 122; id++) {
        const double f[1] = {31.25 * id};
        memset(pcm, 0, sizeof(pcm));
        add_tone(pcm, 0, TONE_FRAMES * 160, f, 1, 32768.0 * pow(10.0, -13.0 / 20.0));
        if (mbe_imbe4400_tone_row_of_id(id, NULL, NULL, NULL, NULL, NULL) != 0
            || tone_run(enc, pcm, TONE_FRAMES, &r) != 0) {
            printf("IMBE tone without a row, ID %d: a row, or a frame failed\n", id);
            fails++;
            continue;
        }
        int words = 0;
        for (int f2 = 0; f2 < TONE_FRAMES; f2++) {
            words += r.word[f2] != 0;
        }
        printf("IMBE tone without a row, ID %d (%.2f Hz): %d frames encoded, %d with a tone word\n", id, f[0],
               TONE_FRAMES, words);
        fails += words != 0;
    }
    return fails != 0;
}

/*
 * A prediction history the encoder admits (every log2 magnitude within 2^20) whose prediction overflows a tone
 * frame's harmonics: log2 magnitudes +1000 over the lower half and -1000 over the rest, before a tone frame of a
 * DTMF "1" stream. No trial of the tone frame gives a usable model, so the call fails, leaves cur_mp as it was, and
 * the stream after it is the stream without it; no trial's infinite or not-a-number level reaches the quantizer
 * (run in the sanitizer configuration).
 */
static int
test_tone_overflowing_history(void* enc) {
    static float pcm[TONE_FRAMES * 160];
    static const double dtmf[2] = {697.0, 1209.0};
    static char reference[TONE_FRAMES][88], observed[TONE_FRAMES][88];
    int inject[TONE_FRAMES] = {0};
    memset(pcm, 0, sizeof(pcm));
    add_tone(pcm, 0, TONE_FRAMES * 160, dtmf, 2, 32768.0 * pow(10.0, -20.0 / 20.0));
    if (tone_speech_pass(enc, pcm, inject, reference) != 0) {
        return 1;
    }
    for (int f = 10; f < 20; f++) {
        inject[f] = 7;
    }
    if (tone_speech_pass(enc, pcm, inject, observed) != 0) {
        return 1;
    }
    int differ = 0;
    for (int f = 0; f < TONE_FRAMES; f++) {
        differ += memcmp(reference[f], observed[f], 88) != 0;
    }
    printf("IMBE tone frames on an overflowing history: 10 calls refused, the stream changed on %d frames\n", differ);
    return differ != 0;
}

/*
 * A history the encoder admits under which a tone harmonic decodes to no usable magnitude: ten frames of DTMF "1" at
 * -23 dBFS, then a history whose log2 magnitudes are all 0 but harmonic 4's, -400 (a tone harmonic of the row's code
 * 53). Every trial of frame 10 decodes harmonic 4 to 0, so the call is refused and cur_mp keeps what it held; without
 * the trials' validation the frame went out with Ml[4] 0 and no tone word.
 */
static int
test_tone_unusable_harmonic(void* enc) {
    static float pcm[11 * 160];
    static const double dtmf[2] = {697.0, 1209.0};
    mbe_parms cur, prev, enhanced;
    char bits[88];
    memset(pcm, 0, sizeof(pcm));
    add_tone(pcm, 0, 11 * 160, dtmf, 2, 32768.0 * pow(10.0, -23.0 / 20.0));
    mbe_imbe4400EncoderReset(enc);
    mbe_initMbeParms(&cur, &prev, &enhanced);
    for (int f = 0; f < 10; f++) {
        if (mbe_encodeImbe4400Parms(enc, pcm + (size_t)160 * (size_t)f, bits, &cur, &prev) != 0) {
            printf("IMBE tone on an unusable harmonic: frame %d failed\n", f);
            return 1;
        }
        mbe_moveMbeParms(&cur, &prev);
    }
    for (int l = 0; l <= 56; l++) {
        prev.log2Ml[l] = (l == 4) ? -400.0f : 0.0f;
    }
    const mbe_parms before = cur;
    const int status = mbe_encodeImbe4400Parms(enc, pcm + (size_t)160 * 10u, bits, &cur, &prev);
    const int kept = enc_parms_identical(&before, &cur);
    printf("IMBE tone on an unusable harmonic: frame 10 %s, cur_mp %s\n", (status != 0) ? "refused" : "encoded",
           kept ? "kept" : "changed");
    return status == 0 || !kept;
}

/*
 * The share's ladder sends, of every trial of every share, the one nearest its target: each tone frame from the
 * third of the tone on decodes its tone level within the case's bound of the target, the pair's level times the
 * tone's peak (the test's own copy; the encoder's own target is the detector's amplitude, which lies a little off the
 * peak). DTMF "0" (941 + 1336 Hz) at -29 dBFS, the review's case: frame 13 lay 1.67 dB under its target at the
 * pair's first share and 2.35 dB over at the next, and the rule that took any trial over the target as reached sent
 * a frame 1.79 dB over (bound 1.3 dB). DTMF "2" (697 + 1336 Hz) at -13 dBFS, code 189 of 52 harmonics: frame 2's
 * best trial comes from an earlier share, 1.28 dB off where the last share's best lies 2.89 dB off (bound 2 dB, which
 * a ladder that forgets the earlier shares' trials fails). The dial tone at -33 dBFS, the call-progress share's one
 * share: full corrections oscillate on frame 33 between two levels 3.3 dB either side of the target, and the halved
 * correction after a pass that steps past it brings every frame within 2.03 dB (bound 2.5 dB). Every case's tone
 * frames from frame 2 on are counted, at least the frames from the third on (the tracker takes a call-progress tone
 * a frame later).
 */
static int
test_tone_nearest_trial(void* enc) {
    static float pcm[TONE_FRAMES * 160];
    static struct tone_run r;

    static const struct {
        double f1, f2, dbfs, level, bound;
        const char* name;
    } cases[3] = {{941.0, 1336.0, -29.0, 0.516, 1.3, "DTMF 0"},
                  {697.0, 1336.0, -13.0, 0.516, 2.0, "DTMF 2"},
                  {350.0, 440.0, -33.0, 0.549, 2.5, "dial tone"}};

    int fails = 0;
    for (int c = 0; c < 3; c++) {
        const double dtmf[2] = {cases[c].f1, cases[c].f2};
        const double peak = 32768.0 * pow(10.0, cases[c].dbfs / 20.0);
        memset(pcm, 0, sizeof(pcm));
        add_tone(pcm, 0, TONE_FRAMES * 160, dtmf, 2, peak);
        if (tone_run(enc, pcm, TONE_FRAMES, &r) != 0) {
            return 1;
        }
        double worst = 0.0;
        int frames = 0, at = -1;
        for (int f = 2; f < TONE_FRAMES; f++) {
            if (r.tone[f] > 0.0) {
                const double db = 20.0 * log10(r.tone[f] / (cases[c].level * peak));
                if (fabs(db) > fabs(worst)) {
                    worst = db;
                    at = f;
                }
                frames++;
            }
        }
        printf("IMBE tone nearest trial: %s at %.0f dBFS, %d tone frames from frame 2, the decoded tone level at most "
               "%+.2f dB from the target (frame %d)\n",
               cases[c].name, cases[c].dbfs, frames, worst, at);
        fails += frames < TONE_FRAMES - 3 || !(fabs(worst) <= cases[c].bound);
    }
    return fails != 0;
}

static int
test_invalid_arguments(void* enc) {
    float pcm[160] = {0};
    short shorts[160] = {0};
    char d[88] = {0}, fr[8][23] = {{0}};
    mbe_parms c, p, h;
    mbe_initMbeParms(&c, &p, &h);
    const int cases[] = {
        mbe_encodeImbe4400Parms(NULL, pcm, d, &c, &p),
        mbe_encodeImbe4400ParmsShort(NULL, shorts, d, &c, &p),
        mbe_encodeImbe4400Parms(enc, NULL, d, &c, &p),
        mbe_encodeImbe4400Parms(enc, pcm, NULL, &c, &p),
        mbe_encodeImbe4400Parms(enc, pcm, d, NULL, &p),
        mbe_encodeImbe4400Parms(enc, pcm, d, &c, NULL),
        mbe_encodeImbe4400Parms(enc, pcm, d, &p, &p),
        mbe_encodeImbe4400ParmsShort(enc, NULL, d, &c, &p),
        mbe_encodeImbe4400ParmsShort(enc, shorts, NULL, &c, &p),
        mbe_encodeImbe4400ParmsShort(enc, shorts, d, NULL, &p),
        mbe_encodeImbe4400ParmsShort(enc, shorts, d, &c, NULL),
        mbe_encodeImbe7200x4400Frame(NULL, fr),
        mbe_encodeImbe7200x4400Frame(d, NULL),
    };
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
        if (cases[i] != MBE_STATUS_INVALID_ARGUMENT) {
            printf("invalid arguments: case %zu returned %d\n", i, cases[i]);
            return 1;
        }
    }
    for (int i = 0; i < 88; i++) {
        d[i] = 2;
        if (mbe_encodeImbe7200x4400Frame(d, fr) != MBE_STATUS_INVALID_BITS) {
            return 1;
        }
        d[i] = 0;
    }
    puts("IMBE invalid arguments and bits rejected");
    return 0;
}

int
main(void) {
    void* enc = mbe_imbe4400EncoderAlloc();
    if (enc == NULL) {
        return 1;
    }
    int fails = 0;
    fails += test_invalid_arguments(enc);
    fails += test_hamming();
    fails += test_frame_fec();
    fails += test_frame_overlap();
    fails += test_sync_bit(enc);
    fails += test_requantize();
    fails += test_tone_rows();
    fails += test_progress_over_the_knee_on_own_histories(enc);
    fails += test_tone_kinds(enc);
    fails += test_tone_trailing(enc);
    fails += test_voice_after_trailing(enc);
    fails += test_tone_without_row(enc);
    fails += test_tone_nearest_trial(enc);
    fails += test_tone_overflowing_history(enc);
    fails += test_tone_unusable_harmonic(enc);
    fails += test_tone_inside_speech(enc);
    fails += test_quiet_tone_frames(enc);
    fails += enc_run_common(&imbe_codec, enc);
    {
        /* A frame with no voiced band is sent at b0 127, 37 harmonics. */
        const struct enc_unvoiced_code unvoiced = {frame_b0, 127, 37};
        fails += enc_test_unvoiced_code(&imbe_codec, enc, &unvoiced);
    }
    mbe_imbe4400EncoderFree(enc);
    printf("%s\n", fails ? "SOME TESTS FAILED" : "ALL OK");
    return fails ? 1 : 0;
}
