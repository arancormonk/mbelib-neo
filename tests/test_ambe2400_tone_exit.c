// SPDX-License-Identifier: GPL-2.0-or-later
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 */

/**
 * @file
 * @brief D-STAR: the word a held tone leaves in prev_mp, and what ends it.
 *
 * D-STAR keeps a tone it plays in prev_mp's Vl[0] (the index, the volume and
 * the held bit), and the first voice frame after it fades that tone out over
 * its first 80 samples. These tests pin what ends the held tone when another
 * codec's frame runs on the same states (a rate-33 frame ends it, and leaves
 * every other word it finds there as it was), and what a model the AMBE
 * encoders and staged decoders return carries into prev_mp when the caller
 * commits it (no word: the tone is over).
 */

#include <assert.h>
#include <fenv.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "ambe3600x2400_internal.h"
#include "imbe4400_internal.h"
#include "mbe_adaptive.h"
#include "mbe_tone.h"
#include "mbelib-neo/mbelib.h"

struct triple {
    mbe_parms cur, prev, enh;
};

static void
assert_status(int got, int want) {
    assert(got == want);
}

static void
put_b0(char d[49], int b0) {
    for (int i = 0; i < 6; ++i) {
        d[i] = (char)((b0 >> (6 - i)) & 1);
    }
    d[48] = (char)(b0 & 1);
}

static void
put_b1(char d[49], int b1) {
    for (int i = 0; i < 4; ++i) {
        d[38 + i] = (char)((b1 >> (3 - i)) & 1);
    }
}

static void
put_b2(char d[49], int b2) {
    static const int bits[6] = {6, 7, 8, 9, 42, 43};
    for (int i = 0; i < 6; ++i) {
        d[bits[i]] = (char)((b2 >> (5 - i)) & 1);
    }
}

/* A D-STAR voice frame of pitch code b0 and voicing b1, its envelope bits
 * varied by `seed`. */
static void
pack_voice(char d[49], int b0, int b1, int seed) {
    memset(d, 0, 49);
    put_b0(d, b0);
    put_b2(d, 36 + (seed % 9));
    for (int i = 18; i < 38; ++i) {
        d[i] = (char)(((i * 5) + seed) % 3 == 0);
    }
    put_b1(d, b1);
}

static void
pack_tone(char d[49], int index, int volume) {
    memset(d, 0, 49);
    put_b0(d, 126);
    mbe_ambe2400_set_tone_index(d, index);
    mbe_tone_dstar_set_volume(d, volume);
}

/* Rate 33's frames as 49 parameter bits: a tone frame of ID `id` (u0's first
 * six bits all ones, the tone's amplitude, the ID), and an erasure. */
static void
pack_r33_tone(char d[49], int id) {
    memset(d, 0, 49);
    for (int i = 0; i < 6; ++i) {
        d[i] = 1;
    }
    d[6] = 1;
    for (int i = 0; i < 8; ++i) {
        d[12 + i] = (char)((id >> (7 - i)) & 1);
    }
}

static void
pack_r33_erasure(char d[49]) {
    memset(d, 1, 49);
}

/* Quantizer values b0..b8 of a rate-33 frame packed MSB first into its 49
 * parameter bits (TIA-102.BABA-1 Table 15's positions). */
static void
pack_r33(char d[49], const int b[9]) {
    static const int b0_bits[] = {0, 1, 2, 3, 37, 38, 39};
    static const int b1_bits[] = {4, 5, 6, 7, 35};
    static const int b2_bits[] = {8, 9, 10, 11, 36};
    static const int b3_bits[] = {12, 13, 14, 15, 16, 17, 18, 19, 40};
    static const int b4_bits[] = {20, 21, 22, 23, 41, 42, 43};
    static const int b5_bits[] = {24, 25, 26, 27, 44};
    static const int b6_bits[] = {28, 29, 30, 45};
    static const int b7_bits[] = {31, 32, 33, 46};
    static const int b8_bits[] = {34, 47, 48};
    static const int* const bits[9] = {b0_bits, b1_bits, b2_bits, b3_bits, b4_bits, b5_bits, b6_bits, b7_bits, b8_bits};
    static const int counts[9] = {7, 5, 5, 9, 7, 5, 4, 4, 3};
    memset(d, 0, 49);
    for (int q = 0; q < 9; ++q) {
        for (int i = 0; i < counts[q]; ++i) {
            d[bits[q][i]] = (char)((b[q] >> (counts[q] - 1 - i)) & 1);
        }
    }
}

/* A D-STAR frame through the processing path, with `flags` beside
 * MBE_PROCESS_FLAG_C0_VALID; returns the result's flags. */
static unsigned
dstar_flagged(float out[160], const char d[49], struct triple* t, unsigned flags) {
    mbe_process_result r;
    mbe_initProcessResult(&r);
    r.flags = MBE_PROCESS_FLAG_C0_VALID | flags;
    assert_status(mbe_processAmbe2400Dataf(out, &r, d, &t->cur, &t->prev, &t->enh), 0);
    return r.flags;
}

static void
dstar(float out[160], const char d[49], struct triple* t) {
    (void)dstar_flagged(out, d, t, 0u);
}

static unsigned
r33(float out[160], const char d[49], struct triple* t) {
    mbe_process_result r;
    mbe_initProcessResult(&r);
    const int rc = mbe_processAmbe2450Dataf(out, &r, d, &t->cur, &t->prev, &t->enh);
    assert(rc >= 0);
    (void)rc;
    return r.flags;
}

/* A rate-33 silence frame: b0 124 and V/UV row 17 (a silence row), the other
 * fields 0 (TIA-102.BABA-1 Table 15's positions of b0 and b1). */
static void
pack_r33_silence(char d[49]) {
    static const int b0_bits[7] = {0, 1, 2, 3, 37, 38, 39}, b1_bits[5] = {4, 5, 6, 7, 35};
    memset(d, 0, 49);
    for (int i = 0; i < 7; ++i) {
        d[b0_bits[i]] = (char)((124 >> (6 - i)) & 1);
    }
    for (int i = 0; i < 5; ++i) {
        d[b1_bits[i]] = (char)((17 >> (4 - i)) & 1);
    }
}

static int
same_pcm(const float* a, const float* b, size_t n) {
    return memcmp(a, b, n * sizeof(float)) == 0;
}

/* Four voiced D-STAR frames (b0 51, b1 15), then `count` frames of tone
 * `index`, from reset. */
static void
tone_after_voice(struct triple* t, int index, int count) {
    char d[49];
    float out[160];
    mbe_initMbeParms(&t->cur, &t->prev, &t->enh);
    for (int f = 0; f < 4; ++f) {
        pack_voice(d, 51, 15, f);
        dstar(out, d, t);
    }
    pack_tone(d, index, 180);
    for (int f = 0; f < count; ++f) {
        dstar(out, d, t);
    }
}

/* A rate-33 frame between a D-STAR tone and what follows ends the held tone:
 * the stream plays as the same stream with prev_mp's word cleared after the
 * rate-33 frame (a tone after voice holds no mute or history bits), whether
 * D-STAR's voice follows or its tone again. */
static void
test_rate33_frame_ends_a_held_tone(void) {
    static const char* const between[2] = {"a rate-33 tone frame", "a rate-33 erasure"};
    for (int kind = 0; kind < 2; ++kind) {
        for (int next_tone = 0; next_tone < 2; ++next_tone) {
            char r33_d[49], d[49];
            if (kind == 0) {
                pack_r33_tone(r33_d, 70);
            } else {
                pack_r33_erasure(r33_d);
            }
            struct triple got, want;
            float out_got[160], out_want[160];
            tone_after_voice(&got, 32, 4);
            want = got;
            const unsigned flags = r33(out_got, r33_d, &got);
            assert((flags & ((kind == 0) ? MBE_PROCESS_FLAG_TONE : MBE_PROCESS_FLAG_ERASURE)) != 0u);
            (void)r33(out_want, r33_d, &want);
            assert(same_pcm(out_got, out_want, 160));
            assert(got.prev.Vl[0] == 0);
            want.prev.Vl[0] = 0;
            for (int f = 0; f < 3; ++f) {
                if (next_tone && f < 2) {
                    pack_tone(d, 32, 180);
                } else {
                    pack_voice(d, 51, 15, 4 + f);
                }
                dstar(out_got, d, &got);
                dstar(out_want, d, &want);
                if (!same_pcm(out_got, out_want, 160)) {
                    printf("%s, then D-STAR %s: frame %d differs from the cleared word's\n", between[kind],
                           next_tone ? "tone" : "voice", f);
                    assert(0);
                }
            }
        }
    }
    puts("tone exit: a rate-33 frame clears the word of a D-STAR tone it follows");
}

/* The rate-33 frames that leave prev_mp's model as it stands: a tone, an
 * erasure and a silence frame. */
static void
pack_r33_kind(char d[49], int kind) {
    if (kind == 0) {
        pack_r33_tone(d, 70);
    } else if (kind == 1) {
        pack_r33_erasure(d);
    } else {
        pack_r33_silence(d);
    }
}

/* The D-STAR model the voice frame `d` decodes on a copy of `t` (the staged
 * decode, which predicts from prev_mp's history as the processing path does). */
static void
staged_model(mbe_parms* out, const char d[49], const struct triple* t) {
    mbe_parms c = t->cur, p = t->prev;
    assert_status(mbe_decodeAmbe2400Parms(d, &c, &p), 0);
    *out = c;
}

/*
 * Every other word a rate-33 frame meets in prev_mp's Vl[0] it leaves as it
 * was, but for a held D-STAR tone's bits, which it clears where D-STAR's own
 * test takes the word for a held tone and bit 24 (the flag of P25's tone
 * words) is clear: D-STAR's prediction history after a frame with an
 * uncorrectable C0 word (its harmonic count, which describes prev_mp's
 * log2Ml: code 40, then code 100 uncorrectable, so prev_mp repeats code 40's
 * model and holds code 100's 40 amplitudes), with a tone held over a history
 * of fewer than 32 harmonics (code 60's: the history stays, the tone goes)
 * and over code 100's (the documented limit: its harmonic count's top bit is
 * bit 24, and the word stays), the error level's mute (alone and with a held
 * tone: the mute stays), a P25 tone model committed by P25's staged decode
 * (b0 189, odd, whose bits a D-STAR reader takes for tone 10: P25's word, as
 * P25 wrote it), and two words with the held bit and an index D-STAR does not
 * play (rate 33's word after its tone ID 160, its model moved into prev_mp,
 * and index 255 in a caller's state). After each, the next D-STAR voice frame
 * (code 75) predicts from the amplitudes and harmonic count the history
 * names, as on the states before the rate-33 frame.
 */
enum held_word {
    WORD_HISTORY,
    WORD_HISTORY_TONE,
    WORD_LONG_HISTORY_TONE,
    WORD_MUTED,
    WORD_MUTED_TONE,
    WORD_P25,
    WORD_R33_TONE,
    WORD_UNPLAYED_INDEX,
    WORDS
};

static const char* const word_names[WORDS] = {
    "a held history",
    "a tone over a held history",
    "a tone over a held history of 32 or more harmonics",
    "the error level's mute",
    "a tone the error level muted",
    "a committed P25 tone model",
    "rate 33's word after its tone ID 160",
    "a held index D-STAR does not play",
};

/* The P25 tone word of the model reach_word() commits (b0 189, l2 19, l1 10). */
#define P25_TONE_WORD ((1 << 24) | (189 << 16) | (19 << 8) | 10)

static void
reach_word(struct triple* t, enum held_word w) {
    char d[49];
    float out[160];
    mbe_initMbeParms(&t->cur, &t->prev, &t->enh);
    for (int f = 0; f < 4; ++f) {
        pack_voice(d, (w == WORD_P25) ? 51 : 40, 15, f);
        dstar(out, d, t);
    }
    if (w == WORD_HISTORY || w == WORD_HISTORY_TONE || w == WORD_LONG_HISTORY_TONE) {
        pack_voice(d, (w == WORD_HISTORY_TONE) ? 60 : 100, 15, 4);
        (void)dstar_flagged(out, d, t, MBE_PROCESS_FLAG_C0_UNCORRECTABLE);
    }
    if (w == WORD_MUTED || w == WORD_MUTED_TONE) {
        if (w == WORD_MUTED) {
            pack_voice(d, 40, 15, 4);
        } else {
            pack_tone(d, 32, 180);
        }
        t->prev.PSIl[0] = 400.0f;
        mbe_setThreadRngSeed(47);
        const unsigned flags = dstar_flagged(out, d, t, 0u);
        assert((flags & MBE_PROCESS_FLAG_MUTE) != 0u);
        (void)flags;
        t->prev.PSIl[0] = 0.0f;
    }
    if (w == WORD_HISTORY_TONE || w == WORD_LONG_HISTORY_TONE) {
        pack_tone(d, 32, 180);
        for (int f = 0; f < 2; ++f) {
            dstar(out, d, t);
        }
    }
    if (w == WORD_P25) {
        char imbe_d[88];
        float logm[57];
        for (int l = 0; l < 57; ++l) {
            logm[l] = (l == 10 || l == 19) ? 11.0f : 2.0f;
        }
        const unsigned char bands[12] = {0, 0, 1, 1, 1, 1, 1, 1, 0, 0, 1, 0};
        for (int k = 0; k < 2; ++k) {
            mbe_imbe4400_quantize_amplitudes(189, bands, logm, &t->prev, 0, imbe_d);
            const int rc = mbe_decodeImbe4400Parms(imbe_d, &t->cur, &t->prev);
            assert(rc == 0);
            (void)rc;
            mbe_moveMbeParms(&t->cur, &t->prev);
        }
    }
    if (w == WORD_R33_TONE) {
        pack_r33_tone(d, 160);
        (void)r33(out, d, t);
        mbe_moveMbeParms(&t->enh, &t->prev);
    }
    if (w == WORD_UNPLAYED_INDEX) {
        t->prev.Vl[0] = MBE_AMBE2400_TONE_HELD | (0x45 << 8) | 0xFF;
    }
}

static void
test_rate33_frame_keeps_other_words(void) {
    for (int w = 0; w < WORDS; ++w) {
        for (int kind = 0; kind < 3; ++kind) {
            struct triple t;
            reach_word(&t, (enum held_word)w);
            const int before = t.prev.Vl[0];
            const int history = before & MBE_AMBE2400_HISTORY_BITS, muted = before & MBE_AMBE2400_FRAME_MUTED;
            const int tone = before & (MBE_AMBE2400_TONE_HELD | 0xFFFF);
            const int history_l = (history >> MBE_AMBE2400_HISTORY_L_SHIFT) & 0x3F;
            /* Each state reached holds the word it is named for. */
            const int as_named[WORDS] = {
                (history & MBE_AMBE2400_HISTORY_HELD) != 0 && muted == 0 && tone == 0,
                (history & MBE_AMBE2400_HISTORY_HELD) != 0 && history_l < 32 && muted == 0 && (tone & 0xFF) == 32,
                (history & MBE_AMBE2400_HISTORY_HELD) != 0 && history_l >= 32 && muted == 0 && (tone & 0xFF) == 32,
                history == 0 && muted != 0 && tone == 0,
                history == 0 && muted != 0 && (tone & 0xFF) == 32,
                before == P25_TONE_WORD,
                before == 0x000340a0,
                before == 0x000145ff,
            };
            if (!as_named[w]) {
                printf("%s: the state reached holds %08x\n", word_names[w], (unsigned)before);
                assert(0);
            }
            const struct triple saved = t;
            char d[49];
            float out[160];
            pack_r33_kind(d, kind);
            const unsigned flags = r33(out, d, &t);
            const unsigned want_flag = (kind == 0)   ? MBE_PROCESS_FLAG_TONE
                                       : (kind == 1) ? MBE_PROCESS_FLAG_ERASURE
                                                     : MBE_PROCESS_FLAG_SILENCE;
            assert((flags & want_flag) != 0u);
            (void)want_flag;
            (void)flags;
            const int ends_tone = (w == WORD_HISTORY_TONE || w == WORD_MUTED_TONE);
            const int want = ends_tone ? (history | muted) : before;
            if (t.prev.Vl[0] != want) {
                printf("%s, rate-33 frame kind %d: prev_mp's word %08x, wanted %08x\n", word_names[w], kind,
                       (unsigned)t.prev.Vl[0], (unsigned)want);
                assert(0);
            }
            if (w == WORD_P25) {
                continue;
            }
            /* The next voice frame predicts from the history the word names:
             * as the staged decode on the states before the rate-33 frame. */
            mbe_parms predicted;
            pack_voice(d, 75, 15, 9);
            staged_model(&predicted, d, &saved);
            dstar(out, d, &t);
            if (t.prev.L != predicted.L || !same_pcm(&t.prev.log2Ml[1], &predicted.log2Ml[1], (size_t)predicted.L)) {
                printf("%s, rate-33 frame kind %d: the next frame's prediction differs (L %d, wanted %d)\n",
                       word_names[w], kind, t.prev.L, predicted.L);
                assert(0);
            }
        }
    }
    puts("tone exit: a rate-33 frame leaves every other word of prev_mp, a held history among them");
}

#ifdef FE_UPWARD
/* A P25 lost frame: b0 255, no pitch (the eight bits of b0 set). */
static void
pack_p25_lost(char imbe_d[88]) {
    static const int b0_bits[8] = {0, 1, 2, 3, 4, 5, 85, 86};
    memset(imbe_d, 0, 88);
    for (int i = 0; i < 8; ++i) {
        imbe_d[b0_bits[i]] = 1;
    }
}

/* P25's processing of the frame imbe_d on t, its status checked. */
static void
p25(float out[160], const char imbe_d[88], struct triple* t) {
    mbe_process_result r;
    mbe_initProcessResult(&r);
    const int rc = mbe_processImbe4400Dataf(out, &r, imbe_d, &t->cur, &t->prev, &t->enh);
    assert(rc >= 0);
    (void)rc;
}
#endif

/*
 * The decision to leave P25's word is made on its bits alone, so the reader's
 * rounding mode cannot move it: a P25 tone model committed under
 * round-to-nearest (b0 189), then a rate-33 tone frame processed under
 * FE_UPWARD, where the C library defines it and fesetround() sets it. The
 * word stays P25's, and the next P25 lost frame, the mode restored, plays as
 * on the same states with P25's word put back (the word the frame would have
 * cleared, its D-STAR bits gone, plays otherwise).
 */
static void
test_rate33_keeps_p25_word_in_any_rounding(void) {
    int ran = 0;
#ifdef FE_UPWARD
    struct triple t;
    reach_word(&t, WORD_P25);
    assert(t.prev.Vl[0] == P25_TONE_WORD);
    const int saved = fegetround();
    if (fesetround(FE_UPWARD) == 0) {
        char d[49], imbe_d[88];
        float out[160], ref_out[160], cleared_out[160];
        pack_r33_tone(d, 70);
        const unsigned flags = r33(out, d, &t);
        const int restored = fesetround(saved);
        assert(restored == 0 && (flags & MBE_PROCESS_FLAG_TONE) != 0u);
        (void)restored;
        (void)flags;
        if (t.prev.Vl[0] != P25_TONE_WORD) {
            printf("a rate-33 tone under FE_UPWARD: prev_mp's word %08x, wanted %08x\n", (unsigned)t.prev.Vl[0],
                   (unsigned)P25_TONE_WORD);
            assert(0);
        }
        struct triple ref = t, cleared = t;
        ref.prev.Vl[0] = P25_TONE_WORD;
        cleared.prev.Vl[0] = P25_TONE_WORD & ~(MBE_AMBE2400_TONE_HELD | 0xFFFF);
        pack_p25_lost(imbe_d);
        p25(out, imbe_d, &t);
        p25(ref_out, imbe_d, &ref);
        p25(cleared_out, imbe_d, &cleared);
        assert(same_pcm(out, ref_out, 160) && !same_pcm(ref_out, cleared_out, 160));
        ran = 1;
    }
#endif
    printf("tone exit: a rate-33 frame leaves P25's word in every rounding mode set (%s)\n",
           ran ? "FE_UPWARD run" : "no directed mode settable");
}

/* A rate-33 call the entry point rejects for aliased states writes nothing:
 * the D-STAR word it found stays. */
static void
test_rejected_rate33_call_keeps_the_states(void) {
    for (int arrangement = 0; arrangement < 4; ++arrangement) {
        struct triple t;
        tone_after_voice(&t, 32, 2);
        mbe_parms before[3] = {t.cur, t.prev, t.enh};
        mbe_parms *cur = &t.cur, *prev = &t.prev, *enh = &t.enh;
        if (arrangement == 0) {
            prev = cur;
        } else if (arrangement == 1) {
            enh = cur;
        } else if (arrangement == 2) {
            enh = prev;
        } else {
            prev = cur;
            enh = cur;
        }
        char d[49];
        float out[160];
        pack_r33_tone(d, 70);
        mbe_process_result r;
        mbe_initProcessResult(&r);
        assert_status(mbe_processAmbe2450Dataf(out, &r, d, cur, prev, enh), MBE_STATUS_INVALID_ARGUMENT);
        assert(memcmp(&before[0], &t.cur, sizeof(mbe_parms)) == 0);
        assert(memcmp(&before[1], &t.prev, sizeof(mbe_parms)) == 0);
        assert(memcmp(&before[2], &t.enh, sizeof(mbe_parms)) == 0);
    }
    puts("tone exit: an aliased rate-33 call leaves the states as they were");
}

/* The producers of a model on (cur_mp, prev_mp) other than the processing
 * paths: both AMBE encoders (on silent input) and the staged D-STAR and
 * rate-33 decodes (a voice frame; rate 33's silence frame too). */
enum producer { ENC_DSTAR, ENC_R33, DEC_DSTAR, DEC_R33, DEC_R33_SILENCE, PRODUCERS };

static const char* const producer_names[PRODUCERS] = {
    "the D-STAR encoder",
    "the rate-33 encoder",
    "the staged D-STAR decode",
    "the staged rate-33 decode",
    "the staged rate-33 decode of a silence frame",
};

static void
produce(enum producer p, mbe_parms* cur, mbe_parms* prev) {
    static const int r33_voice[9] = {60, 5, 20, 200, 90, 17, 11, 3, 6};
    static const int r33_silence[9] = {124, 17, 0, 40, 70, 9, 6, 5, 3};
    const float silent[160] = {0.0f};
    char d[49];
    if (p == ENC_DSTAR) {
        mbe_ambe2400_encoder* enc = mbe_ambe2400EncoderAlloc();
        assert(enc != NULL);
        assert_status(mbe_encodeAmbe2400Parms(enc, silent, d, cur, prev), 0);
        mbe_ambe2400EncoderFree(enc);
    } else if (p == ENC_R33) {
        mbe_ambe2450_encoder* enc = mbe_ambe2450EncoderAlloc();
        assert(enc != NULL);
        assert_status(mbe_encodeAmbe2450Parms(enc, silent, d, cur, prev), 0);
        mbe_ambe2450EncoderFree(enc);
    } else if (p == DEC_DSTAR) {
        pack_voice(d, 51, 15, 9);
        assert_status(mbe_decodeAmbe2400Parms(d, cur, prev), 0);
    } else {
        pack_r33(d, (p == DEC_R33) ? r33_voice : r33_silence);
        assert_status(mbe_decodeAmbe2450Parms(d, cur, prev), MBE_AMBE2450_FRAME_VOICE);
    }
}

/* After a D-STAR tone, each producer's model on (cur_mp, prev_mp) carries no
 * word and leaves prev_mp's held tone as it was. Committed (mbe_moveMbeParms()
 * into prev_mp), the next D-STAR voice frame plays as with prev_mp's word
 * cleared; not committed, prev_mp still holds the tone, and the voice frame
 * fades it out over its first 80 samples (a build without tones fades the
 * voice in from its silent tail alike), there alone different from the
 * cleared word's. Tone 20's components are even harmonics of its fundamental
 * (2), so the voice frame's train starts as after any frame. */
static void
test_produced_models_carry_no_word(void) {
    for (int p = 0; p < PRODUCERS; ++p) {
        for (int commit = 0; commit < 2; ++commit) {
            struct triple got, want;
            tone_after_voice(&got, 20, 3);
            const int held = got.prev.Vl[0];
            assert((held & MBE_AMBE2400_TONE_HELD) != 0 && (held & 0xFF) == 20);
            produce((enum producer)p, &got.cur, &got.prev);
            if (got.cur.Vl[0] != 0 || got.prev.Vl[0] != held) {
                printf("%s: cur_mp's word %08x, prev_mp's %08x (was %08x)\n", producer_names[p],
                       (unsigned)got.cur.Vl[0], (unsigned)got.prev.Vl[0], (unsigned)held);
                assert(0);
            }
            if (commit) {
                mbe_moveMbeParms(&got.cur, &got.prev);
            }
            want = got;
            want.prev.Vl[0] = 0;
            char d[49];
            float out_got[160], out_want[160];
            pack_voice(d, 51, 15, 7);
            dstar(out_got, d, &got);
            dstar(out_want, d, &want);
            int first = 160, last = -1;
            for (int n = 0; n < 160; ++n) {
                if (memcmp(&out_got[n], &out_want[n], sizeof(float)) != 0) {
                    first = (n < first) ? n : first;
                    last = n;
                }
            }
            const int as_wanted = commit ? (last < 0) : (first == 0 && last == 79);
            if (!as_wanted) {
                printf("%s, %s: the voice differs from the cleared word's at samples %d..%d\n", producer_names[p],
                       commit ? "committed" : "not committed", first, last);
                assert(0);
            }
        }
    }
    puts("tone exit: the encoders' and staged decodes' models carry no held tone into prev_mp");
}

int
main(void) {
    test_rate33_frame_ends_a_held_tone();
    test_rate33_frame_keeps_other_words();
    test_rate33_keeps_p25_word_in_any_rounding();
    test_rejected_rate33_call_keeps_the_states();
    test_produced_models_carry_no_word();
    return 0;
}
