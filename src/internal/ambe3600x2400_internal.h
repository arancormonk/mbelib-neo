// SPDX-License-Identifier: GPL-2.0-or-later AND ISC
/*
 * Copyright (C) 2025 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 *
 * Portions from mbelib (https://github.com/szechyjs/mbelib), ISC license:
 * Copyright (C) 2010 mbelib Author
 * GPG Key ID: 0xEA5EFE2C (9E7A 5527 9CDC EBF7 BF1B  D772 4F98 E863 EA5E FE2C)
 * Permission notice and disclaimer: docs/upstream-mbelib-attribution.md
 */

/** @file Shared AMBE 2400 DCT and spectral reconstruction (private API). */
#ifndef MBELIB_NEO_INTERNAL_AMBE3600X2400_H
#define MBELIB_NEO_INTERNAL_AMBE3600X2400_H

#include <math.h>
#include <stdint.h>

#include "mbe_math.h"
#include "mbe_tone.h"
#include "mbe_validation.h"
#include "mbelib-neo/mbelib.h"

/*
 * Weight of the previous frame's log2 spectral amplitudes in the D-STAR
 * prediction (log2Ml = Tl + rho * interpolated previous - mean terms).
 * mbelib took 0.65 from AMBE+2 (TIA-102.BABA-1). Decoding DVSI's own
 * AMBE-3000 D-STAR test vectors with 0.65 compresses the spectral envelope to
 * about 60% in the log domain and plays the 2-4 kHz bands 8-10 dB hotter than
 * DVSI's decoder relative to 0-1 kHz; 0.80 matches DVSI's output within about
 * 1 dB per band. The encoder predicts with the same value so that its frames
 * reconstruct the intended envelope in DVSI decoders.
 */
#define MBE_AMBE2400_PREDICTION_RHO 0.8f

/*
 * D-STAR's gain is absolute: gamma = SCALE * AmbePlusDg[b2] + OFFSET, with no
 * term from the previous frame. mbelib carried over rate 33's differential law
 * (TIA-102.BABA-1 eq 26, Dg[b2] + 0.5 gamma(-1)), whose steady state is the
 * same 2 Dg, so levels matched on average while onsets after silence came out
 * up to 2.6 log2 (16 dB) low. In DVSI's re-quantizations of its decoded
 * D-STAR frames into rate 33, the gain implied for fully voiced frames sits a
 * median 0.037 log2 from this law per index (0.35 from the differential one),
 * and the offset is where the rate-33 gain indices agree best.
 * The encoder quantizes the gain against the same levels.
 */
#define MBE_AMBE2400_GAIN_SCALE     2.0f
/* -0.09 as the float it is (0xbdb851ec), written out: the encoder reads it from
 * a float field, the decoder adds it to a float, and where float constants are
 * evaluated wider (FLT_EVAL_METHOD 2 with ISO C's excess precision, GCC's
 * -std=c99 or -fexcess-precision=standard on x87) the spelling -0.09f is
 * -0.09 itself there: the two then formed different gains from the same bits. */
#define MBE_AMBE2400_GAIN_OFFSET    (-0.0900000035762786865234375f)

/* The unvoiced bands' amplitude factor's numerator, 0.2046 as the float it is
 * (0x3e5182aa), written out for the same reason: the decoder, the encoder's
 * decoder-equivalent state and the resume after a mute form 0.2046 / sqrt(w0)
 * alike in every build. */
#define MBE_AMBE2400_UNVOICED_SCALE 0.2046000063419342041015625f

/*
 * D-STAR mutes a hard-decision stream while its error level is above
 * MBE_AMBE2400_MUTE_LEVEL: level = MBE_AMBE2400_MUTE_DECAY * level + the
 * frame's corrected bit errors, parity bits of C0 and of C1's (23,12) word
 * included. A constant count takes the level to 100 times that count: for a
 * constant count handed to the parameter-bit functions, 5 never takes it over
 * 510, and 6, 7 and 8 take it over on the 189th, 130th and 101st frame, the
 * first on which the float recurrence passes 510 (by at least 0.1). A hard
 * frame decode reports at most 3 + 3 corrected bits for a frame it plays, so 6
 * is the most a played hard stream reaches; a C0 word with four errors plays
 * as lost, and a run of them mutes at the repeat limit, on the 4th. The decay
 * and the sum are each rounded to float by themselves (mbe_separate_product(),
 * mbe_round_to_float()), so every build stores the same level and takes the
 * same decision on it, at the limit too. No standard asks for a D-STAR mute.
 * DVSI's AMBE-3000 mutes at about 342: on a DVMEGA DVstick 30 the output
 * drops at frames 201, 122 and 91 of streams with 4, 5 and 6 corrected bits a
 * frame from frame 8, never with 3, for data and parity bits alike (#155).
 * The library's limit is higher on purpose (#253): the chip's limit silences
 * speech that the decoder still renders intelligibly (docs/dvsi-parity.md,
 * "D-STAR muting under channel errors").
 * Soft decisions do not mute on it. The level lives in element 0 of PSIl,
 * which is indexed from 1, and carries across repeats with the rest of the
 * error state (mbe_repeat.h). A muted frame is synthesized as usual (model,
 * phase, overlap and noise state all advance) and played as mute noise at
 * DVSI's level (MBE_AMBE_MUTE_NOISE_AMPLITUDE, ambe_common.h).
 */
#define MBE_AMBE2400_MUTE_DECAY     0.99f
#define MBE_AMBE2400_MUTE_LEVEL     510.0f

/*
 * D-STAR pitch law: f0 = 2^(OFFSET - SLOPE * (b0 + 0.5)) cycles per sample.
 * mbelib's -4.311767578125 - 0.021336 * (b0 + 0.5) plays D-STAR flat, by 4%
 * at b0 13 down to 1% at b0 120. These constants fit the pitch of DVSI's own
 * decoded AMBE-3000 D-STAR test vectors (pulse trains and speech, b0 13..123)
 * within 1 cent; the pitch DVSI carries into its D-STAR to P25 rate conversion
 * and the pitch of the original input speech agree with them. The encoder
 * quantizes with the same law.
 */
#define MBE_AMBE2400_LOG2_F0_OFFSET (-4.24738f)
#define MBE_AMBE2400_LOG2_F0_SLOPE  0.0217705f

/* Fundamental (cycles per sample) of pitch code b0. The exponent and the
 * result are each rounded to float (mbe_round_to_float()): under x87 with
 * fast-math, GCC inlines exp2f() as x87 code, and without the rounding it
 * takes the exponent unrounded and hands every caller the result in 80 bits,
 * even after storing the rounded float, so the decoder's played pitch, the
 * harmonic count and the encoder's columns read a value no build stores. */
static inline float
mbe_ambe2400_f0(int b0) {
    const float exponent =
        mbe_round_to_float(MBE_AMBE2400_LOG2_F0_OFFSET - (MBE_AMBE2400_LOG2_F0_SLOPE * ((float)b0 + 0.5f)));
    return mbe_round_to_float(exp2f(exponent));
}

/*
 * The pitch voice code b0 (0..123) stores (ambe3600x2400.c): *f0 the code's
 * nominal fundamental, the pitch law above, which the harmonic count, the
 * decoded voicing and the encoder's analysis read, and *w0 the fundamental
 * DVSI's decoder plays for it, from a table of whole steps of 2^-19 cycle per
 * sample where the code was measured and the law's f0 2 pi where it was not
 * (docs/dvsi-parity.md, "D-STAR pitch"). One body, not inlined: the decoder,
 * the pulsed state's code lookup (mbe_ambe2400_pulsed_code()) and the encoder,
 * which stores the decoder's model of the bits it emits, call it alike.
 */
void mbe_ambe2400_code_pitch(int b0, float* f0, float* w0);

/*
 * Harmonic count for fundamental f0: every harmonic at or below 0.9254 of
 * Nyquist. The AMBE+2 L table is exactly floor(0.9254 * pi / w0) of its own w0
 * table; D-STAR's law gives a higher f0 for the same b0, and DVSI's D-STAR
 * decoder synthesizes harmonics only up to that same 3.70 kHz edge. Reusing the
 * AMBE+2 table put up to four harmonics too many into D-STAR's spectral blocks.
 * The block tables start at 9 harmonics, which caps f0 above 412 Hz (b0 0..1).
 */
static inline int
mbe_ambe2400_harmonic_count(float f0) {
    int L = (int)(0.9254f * 0.5f / f0);
    return (L < 9) ? 9 : ((L > 56) ? 56 : L);
}

/*
 * Voicing of harmonic l from b1, whose bits 3..0 voice the 1 kHz bands from
 * 0 Hz up. A harmonic is voiced when the bit of its band, or of the band
 * 250 Hz (half a 500 Hz column) above it, is set: on DVSI's AMBE-3000 each
 * voiced band also reaches 250 Hz into the band below, measured on a DVMEGA
 * DVstick 30 at 18 pitches (#157, docs/dvsi-parity.md "D-STAR voicing
 * bands"). The decoder and the encoder's decoder-equivalent model use it
 * alike; columns are rounded to float so x87 builds truncate them the same way
 * at both.
 */
static inline int
mbe_ambe2400_harmonic_voiced(int b1, int l, float f0) {
    const float column = mbe_round_to_float((float)l * 16.0f * f0);
    int own = (int)column;
    int above = (int)mbe_round_to_float(column + 0.5f);
    own = (own > 7) ? 7 : own;
    above = (above > 7) ? 7 : above;
    return ((b1 >> (3 - (own / 2))) | (b1 >> (3 - (above / 2)))) & 1;
}

/*
 * Tone frame (b0 126) index: bits 6..8 select its three most significant bits
 * through this table, and its five low bits sit at 9, 42, 43, 10 and 11. The
 * decoder reads and the encoder writes the index with these.
 */
static inline int
mbe_ambe2400_tone_high_bits(int selector) {
    static const unsigned char high[8] = {4, 0, 1, 2, 3, 7, 6, 5};
    return high[selector & 7];
}

static inline int
mbe_ambe2400_tone_index(const char* ambe_d) {
    int selector = (ambe_d[6] << 2) | (ambe_d[7] << 1) | ambe_d[8];
    return (mbe_ambe2400_tone_high_bits(selector) << 5) | (ambe_d[9] << 4) | (ambe_d[42] << 3) | (ambe_d[43] << 2)
           | (ambe_d[10] << 1) | ambe_d[11];
}

/*
 * What mbe_decodeAmbe2400Parms() returns besides 0 (voice) and a playable
 * tone index (5..122, 128..147). On DVSI's AMBE-3000, b0 125, a b0 126 tone
 * frame whose index has no tone, and each b0 127 frame measured play sample
 * for sample as a lost frame does, which repeats the last frame:
 * MBE_AMBE2400_FRAME_LOST. The index-128 fields of one of them play as a tone
 * under b0 126, so b0 127 is not read as a tone frame, and every b0 127 frame
 * is taken as lost. Among them is the all-ones DV frame (FF x 9), which DVSI's
 * host software writes into a bit file for a frame it does not send; only its
 * decoding side plays that frame as comfort noise, by flagging it to the chip
 * (docs/dvsi-parity.md).
 */
#define MBE_AMBE2400_FRAME_LOST   2

/* b0 124, the silence frame (the D-STAR null frame among them). */
#define MBE_AMBE2400_SILENCE_B0   124

/* The highest pitch code the encoder sends; DVSI's encoder sends none above it. */
#define MBE_AMBE2400_MAX_VOICE_B0 123

/* Write index 0..255 into a tone frame; every selector maps to a distinct
 * value, so each index has exactly one. */
static inline void
mbe_ambe2400_set_tone_index(char* ambe_d, int index) {
    int selector = 0;
    while (selector < 7 && mbe_ambe2400_tone_high_bits(selector) != ((index >> 5) & 7)) {
        selector++;
    }
    ambe_d[6] = (char)((selector >> 2) & 1);
    ambe_d[7] = (char)((selector >> 1) & 1);
    ambe_d[8] = (char)(selector & 1);
    ambe_d[9] = (char)((index >> 4) & 1);
    ambe_d[42] = (char)((index >> 3) & 1);
    ambe_d[43] = (char)((index >> 2) & 1);
    ambe_d[10] = (char)((index >> 1) & 1);
    ambe_d[11] = (char)(index & 1);
}

struct ambe_dct_cache {
    int inited;
    float ri_cos[9][9];         /* [m][i] for m=1..8, i=1..8 (index 0 unused) */
    float idct_cos[18][18][18]; /* [ji][j][k] for ji=1..17, j=1..ji, k=1..ji */
};

/* Not exported from the shared library; present as ordinary globals in the
 * static archive, hence the mbe_ prefix.
 *
 * Arrays use one-based harmonic/block indices. L and prev_L must be clamped
 * to 1..56; Ji comes from AmbePlusLmprbl and codes contains b5..b8. */
const struct ambe_dct_cache* mbe_ambe2400_get_dct_cache(void);
void mbe_ambe2400_reconstruct_prba(int b3, int b4, float Ri[9]);
void mbe_ambe2400_reconstruct_ri(const float Gm[9], float Ri[9]);
void mbe_ambe2400_reconstruct_cik(const float Ri[9], const int codes[4], const int Ji[5], float Cik[5][18]);
void mbe_ambe2400_inverse_dct_tl(float Cik[5][18], const int Ji[5], float Tl[57]);

/* Mark a voice frame's model, its voicing Vl[1..L] already set, with what
 * its pitch code b0 tells the synthesizer when no band is voiced
 * (MBE_FRAME_MARK_PITCH_ABSENT, MBE_FRAME_MARK_PITCH_CARRIES or none),
 * replacing any mark it held. mbe_decodeAmbe2400Parms() and the encoder's
 * decoder-equivalent model both take their mark from it. */
void mbe_ambe2400_mark_unvoiced_pitch(mbe_parms* cur_mp, int b0);

/*
 * Whether a D-STAR frame holds the frame before: the library's rule for how a
 * b0 124 frame (the null frame among them) joins the frame before it, played
 * on through the frame's first half with the frame's own model coming in over
 * the second. An AMBE-3003's reported waveform after speech, and an
 * AMBE-3000R's frame levels after speech and 16-sample levels from reset,
 * support it there; its other cases are the library's
 * (docs/dvsi-parity.md, "D-STAR b0 124"). The frame is then synthesized with
 * the last synthesized model standing at mid-frame too
 * (MBE_FRAME_MARK_PREVIOUS_HELD, for that synthesis alone: the decoder's mark
 * of the frame stays MBE_FRAME_MARK_PITCH_ABSENT in every state it leaves).
 * It holds when all of these do, and any other b0 124 frame renders as it did
 * before the rule:
 *  - the frame plays its own decoded model, and that model is b0 124's:
 *    `frame_class` 0 (voice) and, in cur_mp as the decode has just left it,
 *    the silence pitch by its bit pattern with its 14 harmonics, which no
 *    other pitch code decodes to. A lost frame has the class
 *    MBE_AMBE2400_FRAME_LOST by the time the path asks, one the decoders did
 *    not trust included (an uncorrectable C0 word, the soft decoder's
 *    rejection: ambe2400_frame_untrusted(), which is never decoded). The
 *    frame's bits are not read here: the
 *    decode has written the state since they were validated, and a caller's
 *    bit buffer that overlaps that state no longer holds them;
 *  - the frame before left no tone: `leaving_tone` is the caller's reading of
 *    the word it stored, counted only with an index D-STAR plays (at any
 *    volume, 0 included, and with tones built out, NOTONES);
 *  - the frame before was heard: not muted by the error level (the bit of the
 *    word in prev_mp's Vl[0]) and not at the repeat limit (prev_mp's repeat
 *    count), where the silent copy the mute left stands in for it (a b0 124
 *    frame does not start from the history there:
 *    mbe_ambe2400_null_frame_after_mute());
 *  - the frame itself is heard: not muted by the error level (the same bit of
 *    the word the path has stored in cur_mp's Vl[0] before it synthesizes);
 *  - the three states are three objects: with one object in two roles there
 *    is no last synthesized frame apart from the others.
 * Every test reads an integer or a stored value as it stands, a float by its
 * bit pattern; none is compared against a threshold. The states are caller
 * state: a word or a count a caller forged decides as the decoder's own would.
 */
int mbe_ambe2400_null_frame_holds(int frame_class, int leaving_tone, const mbe_parms* cur_mp, const mbe_parms* prev_mp,
                                  const mbe_parms* prev_mp_enhanced);

/*
 * Whether a b0 124 frame right after a tone starts from a silent last frame
 * (#218: an AMBE-3003 fades the tone out over the frame's first 80 samples and
 * is silent after, where the last synthesized frame, the speech from before
 * the tone, played on): the synthesis takes the last synthesized frame with
 * its amplitudes and unvoiced overlap cleared (in place: the frame's own model
 * replaces that state right after). All of:
 *  - a decoded b0 124 frame, as for mbe_ambe2400_null_frame_holds(): class 0
 *    and the null model in cur_mp, by bit pattern;
 *  - the frame before left a tone: `leaving_tone`, the caller's validated
 *    reading of the held-tone word (muted or not);
 *  - three distinct state objects; with one object in two roles the frame
 *    keeps the rendering it had before the rule.
 * Any other frame that leaves a tone (voice of another pitch code, a lost
 * frame) plays as before.
 */
int mbe_ambe2400_null_frame_after_tone(int frame_class, int leaving_tone, const mbe_parms* cur_mp,
                                       const mbe_parms* prev_mp, const mbe_parms* prev_mp_enhanced);

/*
 * Whether a b0 124 frame right after the repeat limit's mute plays without
 * the start from the prediction history (#218: an AMBE-3003 plays it almost
 * silent, where the voice after the mute resumed from the history at gain
 * 0.3): the synthesis takes the silent last frame the mute left. All of: a
 * decoded b0 124 frame, as above; the frame before at or past the repeat
 * limit (prev_mp's repeat count); three distinct state objects (with one
 * object in two roles the rendering before the rule stands). The frame still
 * resets the repeat count and commits its decode.
 */
int mbe_ambe2400_null_frame_after_mute(int frame_class, const mbe_parms* cur_mp, const mbe_parms* prev_mp,
                                       const mbe_parms* prev_mp_enhanced);

/* The octave step a voiced frame's pulse train takes into a tone it runs on
 * into (ambe3600x2400.c): `rate` the voice's pitch in 2^-35 cycle per sample
 * (below 2^60), `tone` the tone's fundamental in 2^-19 cycle per sample; 1
 * halves (the ratio rate / tone strictly inside (1.6, 2.4)), -1 doubles
 * (strictly inside (0.4, 0.6)), 0 glides. Declared here so that a test can
 * call it. */
int mbe_ambe2400_tone_octave(uint64_t rate, unsigned tone);

/* The octave step of the first interval after a tone (ambe3600x2400.c,
 * ambe2400_exit_train()): `tone` the tone's fundamental in 2^-35 cycle per
 * sample (below 2^32: D-STAR's highest, single tone 122's, is under 2^31),
 * the mid-frame pitch squared q a / b in that unit (q any 64-bit value, a and
 * b below 2^29; the products are formed in 128 bits); -1 doubles (the tone's fundamental over the
 * mid-frame pitch strictly inside (0.4, 0.6)), 1 halves (strictly inside
 * (1.6, 2.4)), 0 glides, decided in whole numbers. Not in a build without
 * tones (NOTONES). Declared here so that a test can call it. */
int mbe_ambe2400_exit_octave(uint64_t tone, uint64_t q, uint64_t a, uint64_t b);

/* Preserve the decoder's full update loop, including its previous-spectrum
 * fix-ups and Ml scaling. The encoder passes a private copy of prev_mp. */
void mbe_ambe2400_update_spectral_amplitudes(mbe_parms* cur_mp, mbe_parms* prev_mp, const float Tl[57], float unvc);

/* Small arithmetic helpers stay inline to preserve the decoder's evaluation
 * order before fast-math/LTO transforms its surrounding loops. */
static inline float
ambe2400_prediction_position(int prev_L, int L, int l) {
    return mbe_prediction_position(prev_L, L, l);
}

static inline float
ambe2400_interpolate_prediction(float deltal, float lower, float upper) {
    return (((float)1 - deltal) * lower) + (deltal * upper);
}

/* c1 and c2 are separately weighted prediction taps; BigGamma is
 * gamma - 0.5*log2(L) - mean(Tl). */
static inline float
ambe2400_reconstruct_log2Ml(float Tl, float c1, float c2, float Sum43, float BigGamma) {
    return Tl + c1 + c2 - Sum43 + BigGamma;
}

/*
 * The D-STAR prediction history is log2Ml of the state committed to prev_mp,
 * at prev_mp's harmonic count, or at the count these bits of Vl[0] (Vl is
 * indexed from 1) hold. Releases 2.6.3 to 2.6.15 set them after a frame with
 * an uncorrectable C0 word, which played as a lost frame (a repeat of
 * prev_mp's model) but left its own decoded amplitudes to predict the next
 * frame from. The library no longer writes them (such a frame commits
 * nothing, and the next frame predicts from the last good one: #253,
 * docs/dvsi-parity.md, "D-STAR channel errors"); they are read only, for a
 * state such a release saved. The decoder and the encoder predict from a held
 * history alike, and a repeat carries the bits its model has.
 */
#define MBE_AMBE2400_HISTORY_HELD    (1 << 18)
#define MBE_AMBE2400_HISTORY_L_SHIFT 19
#define MBE_AMBE2400_HISTORY_BITS    (MBE_AMBE2400_HISTORY_HELD | (0x3F << MBE_AMBE2400_HISTORY_L_SHIFT))
/* Bit 24, the top bit of the held history's harmonic count: set for a history
 * of 32 or more harmonics (and in every tone word P25 writes). */
#define MBE_AMBE2400_HISTORY_LONG    (32 << MBE_AMBE2400_HISTORY_L_SHIFT)

/*
 * The rest of the D-STAR word in Vl[0] (ambe3600x2400.c, "Tone
 * transitions"): a held tone (MBE_AMBE2400_TONE_HELD, its volume in bits 8-15
 * and its index in bits 0-7), whose phases the state's oscillators carry, and
 * whether the error level muted the frame (MBE_AMBE2400_FRAME_MUTED).
 */
#define MBE_AMBE2400_TONE_HELD       (1 << 16)
#define MBE_AMBE2400_FRAME_MUTED     (1 << 17)

/*
 * The tone a D-STAR word in mp leaves sounding, or 0: the one test of a held
 * tone, for its reader in ambe3600x2400.c (a tone's first frame, a volume
 * ramp, a tail, lost frames after a tone) and for another codec's frame that
 * ends it. It counts only with an index D-STAR plays, the test a tone frame's
 * index passes (ambe2400_special_frame()). A decoder leaves no other; any
 * other a caller's state holds is no held tone.
 */
static inline int
mbe_ambe2400_held_tone(const mbe_parms* mp, int* index, int* volume) {
    const int held = mp->Vl[0];
    float freq1, freq2;
    if ((held & MBE_AMBE2400_TONE_HELD) == 0) {
        return 0;
    }
    *index = held & 0xFF;
    *volume = (held >> 8) & 0xFF;
    return mbe_tone_lookup_dstar_freqs(*index, &freq1, &freq2);
}

/*
 * End the tone a D-STAR word holds, for a frame of another codec that leaves
 * the model in mp as it stands (a rate-33 tone, erasure or silence frame):
 * the held tone's bits (the flag, its volume and its index) go; the error
 * level's mute and a held history stay, the history because it describes
 * mp's log2Ml, which stays too.
 */
static inline void
mbe_ambe2400_end_held_tone(mbe_parms* mp) {
    mp->Vl[0] &= ~(MBE_AMBE2400_TONE_HELD | 0xFFFF);
}

static inline int
mbe_ambe2400_history_held(const mbe_parms* mp) {
    return (mp->Vl[0] & MBE_AMBE2400_HISTORY_HELD) != 0;
}

/* Turn a copy of committed state into the history to predict from. */
static inline void
mbe_ambe2400_resolve_history(mbe_parms* mp) {
    if (mbe_ambe2400_history_held(mp)) {
        mp->L = mbe_clamp_harmonic_count((mp->Vl[0] >> MBE_AMBE2400_HISTORY_L_SHIFT) & 0x3F);
        mp->Vl[0] &= ~MBE_AMBE2400_HISTORY_BITS;
    }
}

#endif /* MBELIB_NEO_INTERNAL_AMBE3600X2400_H */
