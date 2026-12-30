// SPDX-License-Identifier: GPL-2.0-or-later AND ISC
/*
 * Copyright (C) 2025 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 *
 * Copyright (C) 2026 Rhizomatica
 * Author: Rafael Diniz <rafael@rhizomatica.org>
 *
 * Portions from mbelib (https://github.com/szechyjs/mbelib), ISC license:
 * Copyright (C) 2010 mbelib Author
 * GPG Key ID: 0xEA5EFE2C (9E7A 5527 9CDC EBF7 BF1B  D772 4F98 E863 EA5E FE2C)
 * Permission notice and disclaimer: docs/upstream-mbelib-attribution.md
 *
 * Permission to use, copy, modify, and/or distribute this software for any
 * purpose with or without fee is hereby granted, provided that the above
 * copyright notice and this permission notice appear in all copies.
 *
 * THE SOFTWARE IS PROVIDED "AS IS" AND ISC DISCLAIMS ALL WARRANTIES WITH
 * REGARD TO THIS SOFTWARE INCLUDING ALL IMPLIED WARRANTIES OF MERCHANTABILITY
 * AND FITNESS.  IN NO EVENT SHALL ISC BE LIABLE FOR ANY SPECIAL, DIRECT,
 * INDIRECT, OR CONSEQUENTIAL DAMAGES OR ANY DAMAGES WHATSOEVER RESULTING FROM
 * LOSS OF USE, DATA OR PROFITS, WHETHER IN AN ACTION OF CONTRACT, NEGLIGENCE
 * OR OTHER TORTIOUS ACTION, ARISING OUT OF OR IN CONNECTION WITH THE USE OR
 * PERFORMANCE OF THIS SOFTWARE.
 */

/**
 * @file
 * @brief Public API for mbelib-neo vocoder primitives and helpers.
 *
 * This header exposes the installed `mbe_` API used to decode IMBE/AMBE frames
 * and synthesize 8 kHz PCM audio, and a TETRA full-rate speech decoder. The 2.x API uses result-returning processing
 * calls and `mbe_process_result` status reporting; it is ABI-breaking relative
 * to 1.x, while minor releases within a major version are intended to remain
 * ABI compatible.
 *
 * @note The `*f` (float) PCM APIs return samples in mbelib's historical float
 *       scale (roughly int16/7), not normalized `[-1, +1]`. Use
 *       mbe_floattoshort() to convert to `int16_t` PCM as the ProVoice `short`
 *       entry points do (the D-STAR, AMBE 3600x2450 and P25 ones round and
 *       clip otherwise; see the output limits note below), or scale by
 *       `(7.0f / 32768.0f)` for normalized floats (about `[-1, +1)` for the
 *       D-STAR, AMBE 3600x2450 and P25 paths, approximately `[-0.95, +0.95]`
 *       for ProVoice and the public synthesizers).
 *
 * @note Output limits: the D-STAR (AMBE 3600x2400), AMBE 3600x2450 and P25
 *       (IMBE 7200x4400) paths clip where DVSI's decoders clip, at int16
 *       full scale: their float entry points limit their samples to
 *       [-32768 / 7, 32767 / 7] (32767 / 7 is 4681 exactly; the lower bound
 *       is the float nearest -32768 / 7, -4681.14306640625, whose product with
 *       7 rounds to -32768; every mix of theirs, a fade under mute noise or
 *       a crossfade with a tone, is limited again after the sum), and their
 *       `short` entry points scale by 7 in float (the product `7.0f * x`
 *       rounded to binary32), round that to the nearest integer, halves away
 *       from zero, and saturate at -32768 and +32767 (NaN becomes 0). DVSI's D-STAR and AMBE 3600x2450 decoders
 *       round so, and DVSI's decoders of all three saturate at int16's range;
 *       the library rounds P25's output at every level, a choice resting on
 *       DVSI's quiet P25 frames, where rounding is identified, and on louder
 *       ones, where it is favoured (docs/dvsi-parity.md "16-bit output"). A
 *       caller of their float entry points who wants the same 16-bit samples
 *       forms `7.0f * x` in binary32 (not in a wider type: for the input
 *       whose bits are 0x3f249249 the exact product is
 *       4.499999940395355224609375 and the float product 4.5, which round to
 *       4 and 5), rounds that to nearest
 *       (halves away from zero, e.g. with `roundf()`) and saturates at
 *       int16's range, in the default rounding mode. ProVoice (IMBE
 *       7100x4400, and the IMBE 4400 data path with
 *       MBE_PROCESS_FLAG_PROVOICE), mbe_synthesizeSpeechf() and
 *       mbe_synthesizeSpeech(), the public tone synthesizers
 *       mbe_synthesizeTonef() and mbe_synthesizeTonefdstar(),
 *       mbe_synthesizeComfortNoise() and mbe_floattoshort() keep the library's
 *       limit at 95% of full scale, +-(32767 * 0.95) on the 16-bit scale, and
 *       their 16-bit output truncates toward zero (mbe_floattoshort()). So the
 *       `short` output of the D-STAR, AMBE 3600x2450 and P25 paths is not
 *       mbe_floattoshort() of their float twins' output. DVSI's output
 *       separates rounding to nearest from truncation, not one tie rule from
 *       another; halves away from zero is this library's choice. Both AMBE
 *       paths draw their mute noise at most 0.75 / 7 in magnitude. D-STAR
 *       plays it so, under one 16-bit step in the float output, and a caller
 *       who truncates gets silence wherever a muted D-STAR frame plays the
 *       noise alone. AMBE 3600x2450 plays it through its output high-pass,
 *       which can take a sample past one 16-bit step (at most 2.05 / 7 from
 *       rest), so its truncated float output is not always silent.
 *
 * @note Process and decode APIs validate public hard and soft bit arrays
 *       strictly. Hard bits must be exactly 0 or 1, and soft bit `bit` fields
 *       must be exactly 0 or 1. Invalid arguments return
 *       `MBE_STATUS_INVALID_ARGUMENT`; invalid bit values return
 *       `MBE_STATUS_INVALID_BITS`. The parameter-bit entry points (the
 *       `mbe_decode*Parms()` and `mbe_process*Data*()` functions) read
 *       their bits once, on entry, before they write the state, the result
 *       or the samples: bits kept in storage the call writes decode as the
 *       same bits kept apart.
 *
 * @note Threading: processing APIs are reentrant when each stream has its own
 *       state: an `mbe_parms` triplet for IMBE/AMBE, an `mbe_tetra_decoder`
 *       context for TETRA. `mbe_setThreadRngSeed()` affects only the calling
 *       thread's synthesis RNG state.
 */

#ifndef MBELIB_NEO_PUBLIC_MBEBELIB_H
#define MBELIB_NEO_PUBLIC_MBEBELIB_H

#include <stddef.h>
#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#endif

// Expose project version macro. In normal builds this header is
// generated into the build include dir; provide a fallback for linting.
#if defined(__has_include)
#if __has_include("mbelib-neo/version.h")
#include "mbelib-neo/version.h"
#endif
#endif
#ifndef MBELIB_VERSION
#define MBELIB_VERSION "0.0.0-dev"
#endif

#if !defined(MBE_API)
#if defined(_WIN32) || defined(__CYGWIN__)
/*
 * On Windows, exporting from the DLL uses dllexport when building the
 * shared library and dllimport when consuming it. For static libraries,
 * dllimport is incorrect and can cause unresolved externals; in that case
 * consumers should see an empty decoration. We propagate MBE_STATIC from
 * the CMake target for static consumption.
 */
#if defined(MBE_STATIC)
#define MBE_API
#elif defined(MBE_BUILDING)
#define MBE_API __declspec(dllexport)
#else
#define MBE_API __declspec(dllimport)
#endif
#else
#define MBE_API __attribute__((visibility("default")))
#endif
#endif

#if !defined(MBE_DEPRECATED)
#if defined(_MSC_VER)
#define MBE_DEPRECATED(msg) __declspec(deprecated(msg))
#elif defined(__GNUC__) || defined(__clang__)
#define MBE_DEPRECATED(msg) __attribute__((deprecated(msg)))
#else
#define MBE_DEPRECATED(msg)
#endif
#endif

#if !defined(MBE_DEPRECATED_FOR)
#define MBE_DEPRECATED_FOR(newsym) MBE_DEPRECATED("Use " #newsym)
#endif

struct mbe_parameters {
    /** Fundamental radian frequency (w0). */
    float w0;
    /** Number of harmonic bands (L). */
    int L;
    /** Number of voiced bands (K). */
    int K;
    /** Voiced/unvoiced flags per band (1..56). */
    int Vl[57];
    /** Magnitude per band (1..56). */
    float Ml[57];
    /** Base-2 log magnitude per band (1..56). */
    float log2Ml[57];
    /** Absolute phase per band (1..56). */
    float PHIl[57];
    /** Smoothed phase per band (1..56). */
    float PSIl[57];
    /** Spectral amplitude enhancement scale. */
    float gamma;
    /** Tone synthesis phase accumulator. */
    uint32_t tonePhase;
    /** Sine wave increment for tone synthesis. */
    int swn;

    /* === Adaptive smoothing state (Algorithms #111-116) === */
    /** Local energy tracking with IIR smoothing (Algorithm #111). */
    float localEnergy;
    /** Amplitude threshold for scaling (Algorithm #115). */
    int amplitudeThreshold;
    /** Bit error rate for current frame (0.0 to 1.0). */
    float errorRate;
    /** Total bit errors detected/corrected in this frame. */
    int errorCountTotal;
    /** Coset 4 error count (IMBE-specific). */
    int errorCount4;

    /* === Frame repeat/muting state === */
    /** Consecutive repeat count (0 to MAX_FRAME_REPEATS). */
    int repeatCount;
    /** Muting threshold for this codec (IMBE: 0.0875, AMBE: 0.096). */
    float mutingThreshold;

    /* === FFT-based unvoiced synthesis state === */
    /** Previous frame inverse FFT output for WOLA (256 samples). */
    float previousUw[256];
    /** Noise generator state (seed). */
    float noiseSeed;
    /** Noise buffer overlap for continuity (96 samples). The codec process
     *  functions keep the state of their pitch-pulse train here instead, with
     *  their pulsed state and, in D-STAR, P25 and rate 33, the tracker of
     *  DVSI's adaptive low cut. */
    float noiseOverlap[96];
};

typedef struct mbe_parameters mbe_parms;

/**
 * @brief Soft-decision input bit.
 *
 * `bit` carries the caller's hard decision (0 or 1). `reliability` is the
 * confidence in that hard decision, where 0 means unknown/erasure-like and
 * 255 means highly reliable. A soft decoder may change a cell at 0 at no
 * cost. Its hard decision is still read by the verdict of the AMBE soft frame
 * decoders (mbe_decodeAmbe3600x2400SoftFrame()): where both code words have
 * 12 or more cells above 0 it is judged as a weak cell's, adding to the
 * frame's distance from the decoded words, less where the decode kept it than
 * where it changed it; otherwise as any hard decision.
 */
typedef struct mbe_soft_bit {
    uint8_t bit;
    uint8_t reliability;
} mbe_soft_bit;

/** Processing/result flag: frame input used soft decisions. */
#define MBE_PROCESS_FLAG_SOFT_INPUT       0x0001u
/** Processing/result flag: C0 error count is available to the synthesis path. */
#define MBE_PROCESS_FLAG_C0_VALID         0x0002u
/** Processing/result flag: IMBE C4 error count is available. */
#define MBE_PROCESS_FLAG_C4_VALID         0x0004u
/** Processing/result flag: frame was classified as tone. */
#define MBE_PROCESS_FLAG_TONE             0x0010u
/** Processing/result flag: frame was classified as erasure. */
#define MBE_PROCESS_FLAG_ERASURE          0x0020u
/** Processing/result flag: previous parameters were repeated. */
#define MBE_PROCESS_FLAG_REPEAT           0x0040u
/** Processing/result flag: output was muted/comfort-noise substituted. */
#define MBE_PROCESS_FLAG_MUTE             0x0080u
/**
 * Processing/result flag: an AMBE 3600x2450 silence frame (b0 124/125 with V/UV
 * row b1 16..23) was decoded and synthesized. Silence frames do not update the prediction
 * history (TIA-102.BABA-1 4.3). Not rendered by mbe_formatProcessResult().
 */
#define MBE_PROCESS_FLAG_SILENCE          0x0100u
/**
 * Processing/result flag (context): the parameter bits come from an IMBE
 * 7100x4400 (ProVoice) frame decode. Pass that result on to the IMBE 4400
 * data API, as for the C0/C4 context, and it decodes them as the ProVoice
 * frame APIs do: a decoded frame keeps TIA-102.BABA eq 46's nominal pitch
 * (P25's is the pitch DVSI's P25 decoder plays, eq 46's fundamental cut to a
 * grid of 2^-19 cycle per sample, mbe_decodeImbe4400Parms()) and plays no P25
 * tone model, and a muted frame
 * gets library comfort noise instead of the TIA-102.BABA 7.8 level.
 */
#define MBE_PROCESS_FLAG_PROVOICE         0x0200u
/**
 * Processing/result flag (context): the D-STAR (AMBE 3600x2400) hard-decision
 * frame decoder found an uncorrectable C0 word, four bit errors that the
 * extended Golay (24,12) code detects but cannot correct. The soft-decision
 * decoder does not set it (it sets MBE_PROCESS_FLAG_SOFT_REJECTED on its own
 * verdict). Pass that result on to the AMBE 2400 data API, as for the C0
 * context: it plays the frame as a lost frame without decoding its
 * parameters, and the frame commits nothing, so the next frame predicts from
 * the last good one. DVSI's AMBE-3000 plays such a frame as lost too, but
 * predicts the next frame from the damaged frame's decode
 * (docs/dvsi-parity.md, "D-STAR channel errors"); releases 2.6.3 to 2.6.15
 * did so as well. The AMBE 2450, IMBE and ProVoice data APIs accept it and
 * ignore it.
 */
#define MBE_PROCESS_FLAG_C0_UNCORRECTABLE 0x0400u
/**
 * Processing/result flag (context): a soft-decision frame decoder of an AMBE
 * codec (mbe_decodeAmbe3600x2400SoftFrame(), mbe_decodeAmbe3600x2450SoftFrame()
 * and the soft one-call paths) did not trust the frame's code words: they
 * contradict too much of what was received, or C0's word fits what was
 * received no better than the word whose data differ in the top bit alone,
 * which C1's cells fit exactly as well (the rule is at
 * mbe_decodeAmbe3600x2400SoftFrame()). Pass that result on to the codec's
 * data API (mbe_processAmbe2400Dataf(), mbe_processAmbe2450Dataf() and their
 * `short` twins), which plays the frame as a lost frame, with or without
 * MBE_PROCESS_FLAG_SOFT_INPUT and MBE_PROCESS_FLAG_C0_VALID. The IMBE and
 * ProVoice data APIs accept it and ignore it. Not rendered by
 * mbe_formatProcessResult().
 *
 * A caller who passes the whole result on needs nothing more. One who rebuilds
 * a result, masks its flags or stores frames to play later has to carry this
 * flag with the parameter bits, or the frame plays as the words decoded. A
 * library older than the one that defines this flag refuses a result carrying
 * it (MBE_STATUS_INVALID_ARGUMENT), as it refuses any flag it does not know.
 */
#define MBE_PROCESS_FLAG_SOFT_REJECTED    0x0800u

/** Status code: invalid pointer, invalid status counters, or otherwise unusable arguments. */
#define MBE_STATUS_INVALID_ARGUMENT       (-1)
/** Status code: hard or soft input bit arrays contained values other than 0 or 1. */
#define MBE_STATUS_INVALID_BITS           (-2)

/**
 * @brief Frame decode and synthesis status.
 *
 * Decode helpers initialize and populate this structure when a non-NULL
 * pointer is supplied. Synthesis calls consume available decode context,
 * update synthesis status flags, and return `total_errors`.
 */
typedef struct mbe_process_result {
    /** Corrected errors in the C0/protected header field, when `MBE_PROCESS_FLAG_C0_VALID` is set. */
    int c0_errors;
    /** Corrected errors in protected parameter fields, excluding `c0_errors`. */
    int protected_errors;
    /** Corrected IMBE C4/Hamming errors, when `MBE_PROCESS_FLAG_C4_VALID` is set. */
    int c4_errors;
    /** Total error count used for repeat/muting decisions and status formatting. */
    int total_errors;
    /** Bitwise OR of `MBE_PROCESS_FLAG_*` values. */
    unsigned flags;
} mbe_process_result;

/** @brief Reset a process result to all-zero/default values. */
MBE_API void mbe_initProcessResult(mbe_process_result* result);
/**
 * @brief Format a process result as a compact status trace.
 *
 * Writes `'='` repeated `result->total_errors` times, then any set `E`, `T`,
 * `R`, and `M` status flags in that order, followed by NUL. Output is
 * truncated to `size`.
 */
MBE_API void mbe_formatProcessResult(char* str, size_t size, const mbe_process_result* result);
/**
 * @brief Build one soft bit from a hard bit and reliability.
 * @param bit Hard decision; any non-zero value maps to 1.
 * @param reliability Confidence in the hard decision (`0` unknown/erasure-like, `255` highly reliable).
 */
MBE_API mbe_soft_bit mbe_softBitFromHard(int bit, uint8_t reliability);
/**
 * @brief Build one soft bit from a signed LLR.
 * @param llr Signed log-likelihood-like value; positive maps to bit 1, non-positive maps to bit 0.
 * @return Soft bit with reliability equal to `abs(llr)` clamped to `0..255`; an LLR of 0 gives bit 0
 *         at reliability 0, a cell without confidence.
 */
MBE_API mbe_soft_bit mbe_softBitFromLlr(int16_t llr);
/**
 * @brief Convert hard 0/1 bits to soft bits with a fixed reliability.
 * @return 0 on success, or a negative `MBE_STATUS_*` code.
 */
MBE_API int mbe_softBitsFromHard(const char* bits, mbe_soft_bit* soft, size_t count, uint8_t reliability);
/**
 * @brief Convert signed LLRs to soft bits.
 * @return 0 on success, or a negative `MBE_STATUS_*` code.
 */
MBE_API int mbe_softBitsFromLlr(const int16_t* llr, mbe_soft_bit* soft, size_t count);

/**
 * @brief Correct a (23,12) Golay encoded block in-place and extract data.
 * @param block Pointer to packed 23-bit block (upper bits ignored). On return, contains 12-bit data.
 * @return 0 on success, or a negative `MBE_STATUS_*` code.
 */
MBE_API int mbe_checkGolayBlock(long int* block);
/**
 * @brief Decode a (23,12) Golay codeword.
 * @param in  Input bits, LSB at index 0, length 23.
 * @param out Output bits, corrected, LSB at index 0, length 23.
 * @return Number of corrected bit errors in the protected portion.
 */
MBE_API int mbe_golay2312(const char* in, char* out);
/**
 * @brief Soft-decision Golay(23,12) decode.
 * @param in  Input soft bits, LSB at index 0, length 23.
 * @param out Output hard bits, length 23.
 * @return Number of hard-decision data-bit differences between `in` and the selected codeword.
 * @note Matches mbe_golay2312 output semantics: data bits are corrected, parity bits preserve the hard input.
 */
MBE_API int mbe_golay2312Soft(const mbe_soft_bit* in, char* out);
/**
 * @brief Decode a (15,11) Hamming codeword (IMBE/AMBE common use).
 * @param in  Input bits, LSB at index 0, length 15.
 * @param out Output bits, corrected, LSB at index 0, length 15.
 * @return Number of corrected bit errors (0 or 1).
 */
MBE_API int mbe_hamming1511(const char* in, char* out);
/**
 * @brief Soft-decision Hamming(15,11) decode.
 * @param in  Input soft bits, LSB at index 0, length 15.
 * @param out Output corrected hard bits, LSB at index 0, length 15.
 * @return Number of hard-decision bit differences between `in` and the selected codeword.
 */
MBE_API int mbe_hamming1511Soft(const mbe_soft_bit* in, char* out);
/**
 * @brief Decode a (15,11) Hamming codeword with IMBE 7100x4400 mapping.
 * @param in  Input bits, LSB at index 0, length 15.
 * @param out Output bits, corrected, LSB at index 0, length 15.
 * @return Number of corrected bit errors (0 or 1).
 */
MBE_API int mbe_7100x4400hamming1511(const char* in, char* out);
/**
 * @brief Soft-decision Hamming(15,11) decode with IMBE 7100x4400 mapping.
 * @param in  Input soft bits, LSB at index 0, length 15.
 * @param out Output corrected hard bits, LSB at index 0, length 15.
 * @return Number of hard-decision bit differences between `in` and the selected codeword.
 */
MBE_API int mbe_7100x4400hamming1511Soft(const mbe_soft_bit* in, char* out);

/* Prototypes from ambe3600x2400.c */
/** @brief Print AMBE 2400 parameter bits to stderr (debug). */
MBE_API void mbe_dumpAmbe2400Data(const char* ambe_d);
/** @brief Print a raw AMBE 3600x2400 frame to stderr (debug). */
MBE_API void mbe_dumpAmbe3600x2400Frame(const char ambe_fr[4][24]);
/**
 * @brief Apply ECC to AMBE 3600x2400 C0 and update in-place.
 * @param ambe_fr AMBE frame as 4x24 bitplanes.
 * @return Bit errors in C0 as mbe_decodeAmbe3600x2400Frame() counts them
 *         (received bits, parity included, that differ from the corrected
 *         codeword, plus the extended parity bit when it disagrees; 4 is
 *         detected but uncorrectable), or a negative `MBE_STATUS_*` code.
 */
MBE_API int mbe_eccAmbe3600x2400C0(char ambe_fr[4][24]);
/**
 * @brief Apply ECC to AMBE 3600x2400 data and pack parameters.
 * @param ambe_fr AMBE frame as 4x24 bitplanes.
 * @param ambe_d  Output parameter bits (49).
 * @return Bit errors in C1's (23,12) Golay word, its 11 parity bits
 *         included, as mbe_decodeAmbe3600x2400Frame() counts them, or a
 *         negative `MBE_STATUS_*` code. C1's parity cell `ambe_fr[2][10]` is
 *         not counted: with that cell alone wrong this returns 0, where
 *         mbe_decodeAmbe3600x2400SoftFrame(), whose counts are weighted by
 *         reliability in units of a fully reliable bit and rounded, counts
 *         one C1 error at full reliability (0 at a reliability of 127 or
 *         less, 1 from 128).
 */
MBE_API int mbe_eccAmbe3600x2400Data(char ambe_fr[4][24], char* ambe_d);
/**
 * @brief Decode AMBE 2400 parameters from demodulated bits.
 * @param ambe_d  Demodulated AMBE parameter bits (49).
 * @param cur_mp  Output: current frame parameters.
 * @param prev_mp Input: previous frame parameters (for prediction), as the
 *                AMBE 2400 process functions commit them: after a frame with
 *                `MBE_PROCESS_FLAG_C0_UNCORRECTABLE` or
 *                `MBE_PROCESS_FLAG_SOFT_REJECTED` they hold the last good
 *                frame's model, which such a frame repeats (it commits
 *                nothing of its own). A state saved by releases 2.6.3 to
 *                2.6.15 after such a frame may hold that frame's decode as the
 *                prediction history instead; it is predicted from as before.
 * @return 0 for voice, a tone index (5..122, 128..147) for a tone frame, 2 for
 *         a frame that plays as a lost frame (b0 125..127: repeat the previous
 *         frame); only voice decodes cur_mp.
 */
MBE_API int mbe_decodeAmbe2400Parms(const char* ambe_d, mbe_parms* cur_mp, mbe_parms* prev_mp);
/**
 * @brief Demodulate interleaved AMBE 3600x2400 data in-place.
 * @param ambe_fr AMBE frame as 4x24 bitplanes, updated in-place.
 * @return 0 on success, or a negative `MBE_STATUS_*` code.
 */
MBE_API int mbe_demodulateAmbe3600x2400Data(char ambe_fr[4][24]);
/**
 * @brief Decode a hard AMBE 3600x2400 frame to parameter bits without synthesis.
 * @param ambe_fr Input frame as 4x24 bitplanes; not modified.
 * @param ambe_d  Output parameter bits (49).
 * @param result  Optional output status; receives C0/protected/total errors (every corrected bit, parity
 *                bits included) and `MBE_PROCESS_FLAG_C0_VALID`, plus `MBE_PROCESS_FLAG_C0_UNCORRECTABLE` for a
 *                C0 word with four errors.
 * @return Corrected error total (`c0_errors + protected_errors`).
 */
MBE_API int mbe_decodeAmbe3600x2400Frame(const char ambe_fr[4][24], char ambe_d[49], mbe_process_result* result);
/**
 * @brief Decode a soft AMBE 3600x2400 frame to parameter bits without synthesis.
 * @param ambe_fr Input soft frame as 4x24 bitplanes; not modified.
 * @param ambe_d  Output hard parameter bits (49).
 * @param result  Optional output status; also sets `MBE_PROCESS_FLAG_SOFT_INPUT`, and
 *                `MBE_PROCESS_FLAG_SOFT_REJECTED` when the decoded code words contradict too much of
 *                what was received or C0's word is level with its neighbour (the verdict, below; the
 *                frame then plays as a lost frame); never
 *                `MBE_PROCESS_FLAG_C0_UNCORRECTABLE`, which only the hard decoder sets. Its counts
 *                are reliability-weighted: each codeword's soft bits that disagree with the decoded
 *                codeword, parity bits included, weighted by reliability in units of a fully reliable
 *                bit and rounded. Called with a null `result`, the decoder cannot report its verdict:
 *                the parameter bits alone play as the words decoded.
 * @return Corrected error total (`c0_errors + protected_errors`).
 *
 * The verdict, on the cells of C0 (24) and of C1 (24, its parity cell in `ambe_fr[2][10]`): where
 * either word has fewer than 12 cells with a reliability above 0, every cell of both is judged alike,
 * as hard decisions, and the frame is lost when twice C0's changed cells plus C1's exceed 8.
 * Otherwise, with R the 12th largest reliability of the two words' cells, every cell enters its
 * word's distance at r: its reliability capped at R, or R / 8 for a cell at reliability 0, which
 * carries no confidence but still the caller's hard decision. A0 and A1 sum (R - r)^2 over a word's
 * cells the decode kept and (R + r)^2 over those it changed, and the frame is lost when a cell with
 * a reliability above 0 changed and 2 A0 + A1 > 33 R^2.
 *
 * A frame the decode changed is lost too when C0's decoded word fits its received cells no better than
 * its neighbour, the word whose data differ in the top bit alone. The two words differ in eight cells
 * (`ambe_fr[0]` 0, 2, 4, 5, 6, 10, 11 and 23) and seed complementary scrambling sequences: every C1 word
 * under one has its complement under the other, which changes the same received cells, so C1's least cost
 * is the same under both (the word its search takes among equal ones need not be the complement) and C1
 * cannot choose between the two frames, which differ in 13 parameter bits. The frame is lost when the decode changed at least one of the eight, the changed
 * ones' reliabilities sum to what the kept ones' sum to (the cells' own reliabilities, not capped at R),
 * and the kept ones hold no more cells of reliability 0 than the changed ones. With one reliability in
 * every cell that is four changed cells of the eight; the bits decoded may then be the frame sent or its
 * neighbour, and nothing received says which.
 *
 * A frame the decode did not change is never lost. Integer arithmetic only. The flag changes neither
 * the parameter bits nor the counts returned.
 */
MBE_API int mbe_decodeAmbe3600x2400SoftFrame(const mbe_soft_bit ambe_fr[4][24], char ambe_d[49],
                                             mbe_process_result* result);
/**
 * @brief Process AMBE 2400 parameters into 8 kHz float PCM.
 * @param aout_buf Output buffer of 160 float samples.
 * @param result   Optional in/out status context. C0 context is used when `MBE_PROCESS_FLAG_C0_VALID` is set;
 *                 a frame with `MBE_PROCESS_FLAG_C0_UNCORRECTABLE` (the hard decoder's) or
 *                 `MBE_PROCESS_FLAG_SOFT_REJECTED` (the soft decoder's), with or without the other
 *                 context, plays as a lost frame: `MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_REPEAT`,
 *                 plus `MBE_PROCESS_FLAG_TONE` when its b0 is 126 or more. Its parameters are not decoded
 *                 and it commits nothing of its own: the frames after it predict from the last good frame,
 *                 as after a b0 125 frame. Its counts enter the error level as any frame's do. It mutes
 *                 (`MBE_PROCESS_FLAG_MUTE`) on either of two triggers: the repeat limit (the 4th repeat
 *                 in a row), or, without `MBE_PROCESS_FLAG_SOFT_INPUT` only, the error level above 510,
 *                 which can mute the first of a run too.
 * @param ambe_d   Demodulated parameter bits (49).
 * @param cur_mp   In/out: current frame parameters (may be enhanced).
 * @param prev_mp  In/out: previous frame parameters.
 * @param prev_mp_enhanced In/out: enhanced previous parameters for continuity.
 * @return Total error count on success, or a negative `MBE_STATUS_*` code.
 *
 * Under channel errors the adaptive smoothing (TIA-102.BABA eqs 111-116, applied to D-STAR by analogy)
 * tracks the frame energy and scales the amplitudes but voices no band (eqs 112-113 do, DVSI's decoder
 * does not; since 2.6.13, as for AMBE 3600x2450): every model synthesized keeps the voicing it decodes
 * or repeats with.
 */
MBE_API int mbe_processAmbe2400Dataf(float* aout_buf, mbe_process_result* result, const char ambe_d[49],
                                     mbe_parms* cur_mp, mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced);
/**
 * @brief Process AMBE 2400 parameters into 8 kHz 16-bit PCM.
 * The samples round to nearest and saturate at int16's range (see the output limits note at the top of this
 * header).
 * @see mbe_processAmbe2400Dataf for details.
 */
MBE_API int mbe_processAmbe2400Data(short* aout_buf, mbe_process_result* result, const char ambe_d[49],
                                    mbe_parms* cur_mp, mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced);

/* === AMBE 3600x2400 (D-STAR) encoding === */

/**
 * @brief Caller-owned AMBE 2400 analysis state.
 *
 * Use one context per stream. A context is not thread-safe for concurrent use;
 * any number of independent contexts may be used in one thread.
 */
typedef struct mbe_ambe2400_encoder mbe_ambe2400_encoder;

/**
 * @brief Allocate a fresh encoder context, including its FFT plan.
 *
 * The context owns all FFT storage. Encoding never allocates.
 *
 * @return Owned context, or NULL when the context or its FFT plan buffers
 * cannot be allocated.
 * @see mbe_ambe2400EncoderFree
 */
MBE_API mbe_ambe2400_encoder* mbe_ambe2400EncoderAlloc(void);

/**
 * @brief Restore freshly allocated analysis state, retaining the FFT plan.
 * @param enc Context to reset; NULL is accepted.
 * @see mbe_encodeAmbe2400Parms for resetting the caller's prediction state.
 */
MBE_API void mbe_ambe2400EncoderReset(mbe_ambe2400_encoder* enc);

/**
 * @brief Free an encoder context and its FFT plan; NULL is accepted.
 */
MBE_API void mbe_ambe2400EncoderFree(mbe_ambe2400_encoder* enc);

/**
 * @brief Encode 160 samples (20 ms, 8 kHz) of float PCM into AMBE 2400
 *        parameter bits.
 *
 * Bit-compatible with this library's mbe_decodeAmbe2400Parms()/
 * mbe_processAmbe3600x2400*() path and following the D-STAR AMBE bit layout
 * (interleave, scrambler and Golay parity cross-checked against the MMDVM
 * tables). The spectral reconstruction it targets matches DVSI's AMBE-3000
 * D-STAR test vectors; on-air interoperability has not been verified.
 * As from DVSI's encoder, quiet and silent input is coded as low-level voice,
 * and the decoded level follows the input level (there is no AGC). Earlier
 * versions normalized the level and sent the AMBE silence frame (b0 127, tone
 * index 128) for quiet input; this library's decoders play that frame as a
 * lost frame, as DVSI's decoder does (a repeat of the last frame). DTMF, call-progress and single tones are sent as
 * D-STAR tone frames (b0 126, with the tone index and 8-bit volume the decoder
 * plays), where DVSI's encoder sends them. A call-progress tone is sent once
 * it has filled three consecutive 20 ms analysis spans (an 80 ms tone always
 * does; DVSI starts one frame earlier) and for up to two frames after it ends,
 * which a stream that ends with the tone only gets if it encodes them. A DTMF
 * or single tone is sent for the frames whose analysis span it fills at least
 * 45%; where one changes directly to another, the frame whose span holds both
 * carries the newer tone if it is a DTMF tone filling the span's newest half,
 * else the older tone if it fills the oldest half, as DVSI's encoder sends
 * them. KNOX tones, which D-STAR cannot carry, are coded as voice. A voice
 * frame with no voiced band (b1 0) is sent at b0 123 (56 harmonics) rather
 * than at the tracked pitch, its amplitudes measured on that grid. This
 * library's decoder reads that code as "the voicing of the frame before
 * lasts through this frame's first 10 ms in the bands whose 500 Hz column, or
 * the column 250 Hz higher, it covers",
 * where b0 64..119
 * would say it ends at the frame's start and would name a pattern of pulsed
 * 500 Hz channels for each half of the frame, which DVSI's decoder and this
 * library's play as a single pulse in place of noise there; DVSI's decoder is
 * inferred to read b0 123 so from other codes outside that range. A ThumbDV plays b0 120..123 at
 * b1 0 as low-pitch voice (#106), but whether b0 123 lets the voicing of the
 * frame before last through its first 10 ms has not been measured on
 * hardware. The six spectral vector indices (b3..b8) are
 * chosen together: each starts as the codebook row nearest its own target, and
 * two passes then refine them against the error of the amplitudes the decoder
 * will reconstruct, weighted toward the strong harmonics. The bits are
 * ordinary D-STAR bits; any decoder plays them.
 *
 * Initialize with mbe_ambe2400EncoderAlloc() and mbe_initMbeParms(), then
 * advance prediction state with mbe_moveMbeParms(cur_mp, prev_mp) between
 * frames. prev_mp is read-only. To restart a stream, call
 * mbe_ambe2400EncoderReset() and mbe_initMbeParms().
 * For a voice frame, cur_mp equals the cur_mp of a bare
 * mbe_decodeAmbe2400Parms() chain on the emitted bits, and the prev_mp that
 * the mbe_processAmbe2400* path leaves (that path keeps the prediction model
 * in prev_mp and enhances its cur_mp in place), in w0, L, gamma, the frame
 * mark (PHIl[0]), and Vl, log2Ml and Ml over harmonics 1..L. K is not among
 * them: the encoder writes the number of voiced harmonics there, and the
 * decoder leaves K as the caller has it. A tone frame leaves the decoder's
 * prediction history unchanged, so cur_mp is then a copy of prev_mp.
 *
 * The analysis is centred one sample before the frame: parameters lag audio
 * by about 10 ms. The pitch analysis spans the whole frame, while the spectral
 * analysis reaches its first 110 samples and covers the rest with the next
 * call. Feed a final frame of zeros to flush the tail.
 *
 * @param enc     Caller-owned context; NULL returns MBE_STATUS_INVALID_ARGUMENT.
 * @param samples Input PCM floats (160), nominal range [-1, 1]. A frame with a
 *                non-finite sample or one beyond +-2^20 returns
 *                MBE_STATUS_INVALID_ARGUMENT and leaves the context unchanged.
 * @param ambe_d  Output parameter bits (49). ambe_d[24] is the spare bit.
 * @param cur_mp  Output: quantized (decoder-equivalent) parameters.
 * @param prev_mp Input: previous quantized frame state; never modified. A
 *                state with a log2Ml or gamma that is not finite or lies
 *                beyond +-2^20, or one from which the model would approach
 *                overflow (a log2Ml above 120; decoders stay below 50),
 *                returns MBE_STATUS_INVALID_ARGUMENT and leaves the context
 *                and cur_mp unchanged.
 * @return 0, or a negative `MBE_STATUS_*` code.
 */
MBE_API int mbe_encodeAmbe2400Parms(mbe_ambe2400_encoder* enc, const float* samples, char ambe_d[49], mbe_parms* cur_mp,
                                    const mbe_parms* prev_mp);
/**
 * @brief Encode 160 samples (20 ms, 8 kHz) of 16-bit PCM into AMBE 2400
 *        parameter bits.
 * @see mbe_encodeAmbe2400Parms for details.
 */
MBE_API int mbe_encodeAmbe2400ParmsShort(mbe_ambe2400_encoder* enc, const short* samples, char ambe_d[49],
                                         mbe_parms* cur_mp, const mbe_parms* prev_mp);
/**
 * @brief Encode 49 AMBE 2400 parameter bits into a 72-bit D-STAR DV data
 *        frame (FEC + interleave), in the decoder's plane layout.
 *
 * ambe_d[24] is the spare bit; on output it carries the scrambled even
 * parity of the second Golay codeword. All other input bits round-trip
 * exactly through
 * mbe_decodeAmbe3600x2400Frame().
 *
 * @param ambe_d  Input parameter bits (49).
 * @param ambe_fr Output frame as 4x24 bitplanes.
 * @return 0 on success, or a negative `MBE_STATUS_*` code.
 */
MBE_API int mbe_encodeAmbe3600x2400Frame(const char ambe_d[49], char ambe_fr[4][24]);

/* === D-STAR DV framing === */

/**
 * @brief Serialize a 72-bit AMBE 3600x2400 frame into the 9 data bytes
 *        of a D-STAR DV frame (sync word not included).
 *
 * Bytes are packed in air order (LSB first within each byte, matching
 * the GMSK modulator). Inverse of mbe_decodeDStarDVData().
 *
 * @param ambe_fr Input frame as 4x24 bitplanes.
 * @param bytes9  Output 9 bytes (72 bits).
 * @return 0 on success, or a negative `MBE_STATUS_*` code.
 */
MBE_API int mbe_encodeDStarDVData(const char ambe_fr[4][24], unsigned char bytes9[9]);
/**
 * @brief Extract a 72-bit AMBE 3600x2400 frame from the 9 data bytes of
 *        a D-STAR DV frame (sync word not included).
 * @see mbe_encodeDStarDVData for the byte/bit convention.
 *
 * @param bytes9  Input 9 bytes (72 bits).
 * @param ambe_fr Output frame as 4x24 bitplanes.
 * @return 0 on success, or a negative `MBE_STATUS_*` code.
 */
MBE_API int mbe_decodeDStarDVData(const unsigned char bytes9[9], char ambe_fr[4][24]);

/* === AMBE 3600x2400 frame processing === */

/**
 * @brief Process a complete AMBE 3600x2400 frame into 8 kHz float PCM.
 * @param aout_buf Output buffer of 160 float samples.
 * @param result   Optional output status populated by decode and synthesis.
 * @param ambe_fr  Input frame as 4x24 bitplanes.
 * @param ambe_d   Scratch/output parameter bits (49).
 * @param cur_mp,prev_mp,prev_mp_enhanced Parameter state as per Dataf variant.
 * @return Total error count on success, or a negative `MBE_STATUS_*` code.
 */
MBE_API int mbe_processAmbe3600x2400Framef(float* aout_buf, mbe_process_result* result, const char ambe_fr[4][24],
                                           char ambe_d[49], mbe_parms* cur_mp, mbe_parms* prev_mp,
                                           mbe_parms* prev_mp_enhanced);
/**
 * @brief Process a complete AMBE 3600x2400 frame into 8 kHz 16-bit PCM.
 * The samples round to nearest and saturate at int16's range (see the output limits note at the top of this
 * header).
 * @see mbe_processAmbe3600x2400Framef for details.
 */
MBE_API int mbe_processAmbe3600x2400Frame(short* aout_buf, mbe_process_result* result, const char ambe_fr[4][24],
                                          char ambe_d[49], mbe_parms* cur_mp, mbe_parms* prev_mp,
                                          mbe_parms* prev_mp_enhanced);
/**
 * @brief Process a soft AMBE 3600x2400 frame into float PCM.
 * @param result Optional output status populated by decode and synthesis.
 * @return Final total error count used by the wrapper.
 */
MBE_API int mbe_processAmbe3600x2400SoftFramef(float* aout_buf, mbe_process_result* result,
                                               const mbe_soft_bit ambe_fr[4][24], char ambe_d[49], mbe_parms* cur_mp,
                                               mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced);
/**
 * @brief Process a soft AMBE 3600x2400 frame into int16 PCM; see float variant for result semantics.
 * The samples round to nearest and saturate at int16's range (see the output limits note at the top of this
 * header).
 */
MBE_API int mbe_processAmbe3600x2400SoftFrame(short* aout_buf, mbe_process_result* result,
                                              const mbe_soft_bit ambe_fr[4][24], char ambe_d[49], mbe_parms* cur_mp,
                                              mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced);

/* Prototypes from ambe3600x2450.c */
/** @brief Print AMBE 2450 parameter bits to stderr (debug). */
MBE_API void mbe_dumpAmbe2450Data(const char* ambe_d);
/** @brief Print a raw AMBE 3600x2450 frame to stderr (debug). */
MBE_API void mbe_dumpAmbe3600x2450Frame(const char ambe_fr[4][24]);
/**
 * @brief ECC correction for AMBE 3600x2450 C0.
 * @return Bit errors in C0 as TIA-102.BABA-1 5.5 counts them (received bits,
 *         parity included, that differ from the corrected codeword, plus the
 *         extended parity bit when it disagrees; 4 is detected but
 *         uncorrectable), or a negative `MBE_STATUS_*` code.
 */
MBE_API int mbe_eccAmbe3600x2450C0(char ambe_fr[4][24]);
/**
 * @brief ECC and parameter packing for AMBE 3600x2450.
 * @return Bit errors in C1, parity included (TIA-102.BABA-1 5.5), or a
 *         negative `MBE_STATUS_*` code.
 */
MBE_API int mbe_eccAmbe3600x2450Data(char ambe_fr[4][24], char* ambe_d);
/** AMBE 2450 frame type: voice frame; the only type that may be committed as prediction history. */
#define MBE_AMBE2450_FRAME_VOICE   0
/**
 * AMBE 2450 frame type: silence frame (b0 124/125 with V/UV row b1 16..23, as DVSI's
 * decoder plays them); decoded but never committed to prev_mp.
 */
#define MBE_AMBE2450_FRAME_SILENCE 1
/**
 * AMBE 2450 frame type: erasure (b0 120-123, 126 or 127 without the tone identifier,
 * or a tone frame whose tone index is invalid or whose redundant fields disagree,
 * TIA-102.BABA-1 7.3); a frame repeat. Tone ID 255, which Table 9 lists as a
 * zero-amplitude tone, is an erasure too, as DVSI's decoder plays it, and so are
 * b0 124 and 125 with V/UV row b1 0..15, which Table 4 types as silence (4.2
 * sends b1 = 0) and DVSI's decoder plays as lost frames.
 */
#define MBE_AMBE2450_FRAME_ERASURE 2
/** AMBE 2450 frame type: tone frame with a usable tone index (TIA-102.BABA-1 7, 7.3). */
#define MBE_AMBE2450_FRAME_TONE    7
/**
 * @brief Classify AMBE 2450 parameter bits without decoding them.
 *
 * A tone frame is recognised by the first six bits of u0 equal to 63
 * (TIA-102.BABA-1 7), before b0 is read; otherwise b0 gives the type (4.1),
 * but for b0 124 and 125, a silence frame only with V/UV row b1 16..23 and an
 * erasure under it. That boundary is measured for both codes: DVSI's decoder
 * (an AMBE-3003, every b1 after speech) plays b1 0..15 as lost frames and
 * 16..23 as silence, b0 125 as b0 124. Rows 24..31 with those codes are
 * another case: they set the first six bits of u0, the tone identifier, so
 * such a frame is classified as a tone frame first, and plays as a tone or
 * as an erasure by its tone fields.
 *
 * @param ambe_d Demodulated parameter bits (49).
 * @return An `MBE_AMBE2450_FRAME_*` value, or a negative `MBE_STATUS_*` code.
 */
MBE_API int mbe_classifyAmbe2450Frame(const char ambe_d[49]);
/**
 * @brief Decode AMBE 2450 model parameters (no repeat, mute or synthesis handling).
 *
 * Predicts spectral amplitudes from `prev_mp`, which must hold the last valid
 * voice frame (TIA-102.BABA-1 4.4.1 eq 26, 4.4.3 eq 43). Voice and silence
 * frames both decode into `cur_mp` and return `MBE_AMBE2450_FRAME_VOICE`, as
 * in 2.1. A silence frame decodes as DVSI's decoder plays it: w0 = 2*pi/32,
 * every band unvoiced, on 15 bands (where TIA-102.BABA-1 4.1 gives 14) and
 * with its amplitudes `Ml` a further 13.8 dB below the voice-frame law. b0 124
 * and 125 with V/UV row b1 0..15 are not silence frames but erasures: they
 * return `MBE_AMBE2450_FRAME_ERASURE` and decode nothing. The gain decodes as
 * `min(13, Dg[b2] + 0.5 gamma(-1))` from `prev_mp->gamma`, as DVSI's decoder
 * plays it, but for a silence frame from a gain history of at most 13 (any a
 * decode leaves), which keeps the sum (at most 13.3745). A
 * voice frame of V/UV row (b1) 18 to 31, every band unvoiced, decodes as DVSI's
 * decoder plays it, on a band grid of 56 bands whatever its pitch code b0:
 * `L` 56 and `w0` 2.81f / 56.0f radians per sample (the float of bit pattern
 * 0x3D4D880B; the coded pitch itself is not returned), its magnitudes decoded,
 * predicted and stored on those 56 bands and its unvoiced amplitudes scaled by
 * `0.2046 / sqrt(w0)` of that `w0` (before issue #219's third reply it took
 * the L of its pitch code, `w0 = 2.81 / L`); a caller keeping its own history
 * copies all 56. A voice frame of row 17 decodes with no voiced band, as
 * Annex B lists the row, at its coded pitch (since 2.6.13; 2.6.7 to 2.6.12
 * voiced its 500 Hz column 0). DVSI's decoder voices that column in the first
 * half of the frame, and gives rows 13 and 15 first halves of their own
 * (columns 0 and 1; no band); `cur_mp` carries that as a frame mark in
 * `PHIl[0]`, which the AMBE 3600x2450 process functions read and
 * mbe_synthesizeSpeechf() does not. The process functions' adaptive smoothing
 * voices no band (TIA-102.BABA eqs 112-113 do, DVSI's decoder does not), so
 * the model at a frame's end, a row-17 frame's included, keeps the voicing it
 * decodes to; the process functions still apply the row's mid-frame mark (a
 * row-17 frame voices column 0 in its first half). A
 * voice frame of rows 18 to 31 carries in `PHIl[0]` instead a word of its row
 * and pitch code, the float 1024 + 128 (b1 - 18) + b0 (1024 to 2807): the
 * AMBE 3600x2450 process functions play such a frame in a pulsed state fitted
 * to DVSI's decodes of its own encodings, the row naming 500 Hz channels of
 * each half of the frame that sound one pulse each instead of noise, the pitch
 * code the pulse's time; a lost frame that repeats one carries the word with 2048 added
 * (rows 18 to 25) or none (rows 26 to 31). They read the word only on the
 * band-grid model (L 56 and w0 of bit pattern 0x3D4D880B), which every code
 * shares, where a caller's word of any code is the history of such a frame (a
 * lost frame's repeat gives it the held form or clears it whatever the model's
 * voicing, while a model with a voiced band plays no pulse); on any other
 * model it is no word, a grid an earlier release stored with fewer than 56
 * bands (codes 0 to 117) included, and one it stored at codes 118 and 119
 * (56 bands) with the pitch 0x3D4D880C, as an x87 build did.
 * mbe_synthesizeSpeechf() and the other codecs' functions treat the word as no
 * mark. Tone
 * ID 255 returns `MBE_AMBE2450_FRAME_ERASURE`, as any unusable tone index
 * does. A caller managing its own state should copy `cur_mp` into `prev_mp`
 * only when `mbe_classifyAmbe2450Frame()` reports `MBE_AMBE2450_FRAME_VOICE`;
 * silence, erasure, tone and repeated frames must not replace the prediction
 * history. The decode writes the eq 44-45 edge values (index 0 and above
 * `prev_mp->L`) into `prev_mp`, which does not change its history. `cur_mp`
 * and `prev_mp` may be one object: the prediction then reads the history as it
 * came in (its harmonic count and log2 magnitudes), and the model's L, w0,
 * gamma, `PHIl[0]` and its bands 1..L decode as into a separate `cur_mp`,
 * while element 0 of `Ml` and `log2Ml` holds the history's edge values, as
 * `prev_mp` would. The call replaces the history with the decoded model,
 * though: a silence frame decoded in place (which returns
 * `MBE_AMBE2450_FRAME_VOICE`) leaves the next voice frame to predict from the
 * silence model, not from the last voice frame. A caller keeping a prediction
 * history classifies the frame first (mbe_classifyAmbe2450Frame()) and decodes
 * in place only a voice frame, or keeps the history in a separate object.
 *
 * @param ambe_d  Demodulated parameter bits (49).
 * @param cur_mp  Output: current frame parameters (voice and silence frames).
 * @param prev_mp In/out: last valid voice frame (prediction history).
 * @return `MBE_AMBE2450_FRAME_VOICE` (voice or silence), `MBE_AMBE2450_FRAME_ERASURE`
 *         or `MBE_AMBE2450_FRAME_TONE`, or a negative `MBE_STATUS_*` code.
 */
MBE_API int mbe_decodeAmbe2450Parms(const char* ambe_d, mbe_parms* cur_mp, mbe_parms* prev_mp);
/** @brief Demodulate AMBE 3600x2450 interleaved data. */
MBE_API int mbe_demodulateAmbe3600x2450Data(char ambe_fr[4][24]);
/**
 * @brief Decode a hard AMBE 3600x2450 frame to parameter bits without synthesis.
 * @param ambe_fr Input frame as 4x24 bitplanes; not modified.
 * @param ambe_d  Output parameter bits (49).
 * @param result  Optional output status; receives C0/protected/total errors and `MBE_PROCESS_FLAG_C0_VALID`.
 * @return Corrected error total (`c0_errors + protected_errors`).
 */
MBE_API int mbe_decodeAmbe3600x2450Frame(const char ambe_fr[4][24], char ambe_d[49], mbe_process_result* result);
/**
 * @brief Decode a soft AMBE 3600x2450 frame to parameter bits without synthesis.
 * @param ambe_fr Input soft frame as 4x24 bitplanes; not modified.
 * @param ambe_d  Output hard parameter bits (49).
 * @param result  Optional output status; also sets `MBE_PROCESS_FLAG_SOFT_INPUT`, and
 *                `MBE_PROCESS_FLAG_SOFT_REJECTED` when the decoded code words contradict too much of
 *                what was received or C0's word is level with its neighbour (the frame then plays as
 *                a lost frame). Called with a null
 *                `result`, the decoder cannot report its verdict: the parameter bits alone play as
 *                the words decoded.
 * @return Corrected error total (`c0_errors + protected_errors`).
 *
 * The verdict is mbe_decodeAmbe3600x2400SoftFrame()'s, both parts, on C0's 24 cells and C1's 23
 * (`ambe_fr[2][10]` is a parameter bit here, no part of C1).
 */
MBE_API int mbe_decodeAmbe3600x2450SoftFrame(const mbe_soft_bit ambe_fr[4][24], char ambe_d[49],
                                             mbe_process_result* result);
/**
 * @brief Process AMBE 2450 parameters into float PCM.
 * @param aout_buf Output buffer of 160 float samples.
 * @param result   Optional in/out status context. C0 context is used when `MBE_PROCESS_FLAG_C0_VALID` is set.
 *                 A frame with `MBE_PROCESS_FLAG_SOFT_REJECTED` (the soft decoder's verdict), with or
 *                 without the other context, plays as a lost frame before it is classified or its
 *                 counts are tested for a repeat: `MBE_PROCESS_FLAG_REPEAT` and no frame-type flag,
 *                 whatever its bits read as (a tone, a silence frame or an erasure included). Its counts
 *                 enter the error rate as any frame's do, and it mutes (`MBE_PROCESS_FLAG_MUTE`) on either
 *                 of two triggers: the 4th repeat in a row, or the error rate above 0.096, which can
 *                 mute the first of a run too, with soft or hard decisions alike.
 *                 `MBE_PROCESS_FLAG_C0_UNCORRECTABLE` is accepted and ignored.
 * @param ambe_d   Demodulated parameter bits (49).
 * @param cur_mp   In/out: current frame parameters (may be enhanced).
 * @param prev_mp  In/out: last valid voice frame (prediction history) plus per-frame error/repeat state.
 * @param prev_mp_enhanced In/out: last synthesized frame (through a mute or a
 *        tone, the model the decoder kept); also the frame-repeat source.
 * @return Total error count on success, or a negative `MBE_STATUS_*` code.
 *
 * Frame types follow TIA-102.BABA-1: silence frames are synthesized but do not
 * update the prediction history (`MBE_PROCESS_FLAG_SILENCE`); erasures (a tone
 * frame with an unusable index, ID 255 included, also sets
 * `MBE_PROCESS_FLAG_TONE`) and frames meeting the 5.6 repeat criteria repeat
 * the last frame played, a tone included (`MBE_PROCESS_FLAG_REPEAT`); the
 * error rate above 0.096 or a 4th consecutive invalid frame mutes
 * (`MBE_PROCESS_FLAG_MUTE`). As DVSI's decoder plays them, and where
 * TIA-102.BABA-1 differs or is silent: a muted frame plays DVSI's mute noise
 * (drawn uniform in +-0.75 on the 16-bit scale, where 5.7 gives +-5, then
 * played through the output high-pass, which can take a sample past one
 * 16-bit step), the first one after a heard frame with that frame fading out
 * over its first 80 samples;
 * the decoder's model goes on through a mute, and the first frame heard after
 * a mute or a tone rises from silence. The three parameter sets must be
 * distinct objects; aliased sets return `MBE_STATUS_INVALID_ARGUMENT`.
 */
MBE_API int mbe_processAmbe2450Dataf(float* aout_buf, mbe_process_result* result, const char ambe_d[49],
                                     mbe_parms* cur_mp, mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced);
/**
 * @brief Process AMBE 2450 parameters into 16-bit PCM.
 * The samples round to nearest and saturate at int16's range (see the output limits note at the top of this
 * header).
 */
MBE_API int mbe_processAmbe2450Data(short* aout_buf, mbe_process_result* result, const char ambe_d[49],
                                    mbe_parms* cur_mp, mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced);
/**
 * @brief Process AMBE 3600x2450 frame into float PCM.
 * @param aout_buf Output buffer of 160 float samples.
 * @param result   Optional output status populated by decode and synthesis.
 * @param ambe_fr  Input frame as 4x24 bitplanes.
 * @param ambe_d   Scratch/output parameter bits (49).
 * @param cur_mp,prev_mp,prev_mp_enhanced Parameter state as per Dataf variant.
 * @return Total error count on success, or a negative `MBE_STATUS_*` code.
 */
MBE_API int mbe_processAmbe3600x2450Framef(float* aout_buf, mbe_process_result* result, const char ambe_fr[4][24],
                                           char ambe_d[49], mbe_parms* cur_mp, mbe_parms* prev_mp,
                                           mbe_parms* prev_mp_enhanced);
/**
 * @brief Process AMBE 3600x2450 frame into 16-bit PCM.
 * The samples round to nearest and saturate at int16's range (see the output limits note at the top of this
 * header).
 */
MBE_API int mbe_processAmbe3600x2450Frame(short* aout_buf, mbe_process_result* result, const char ambe_fr[4][24],
                                          char ambe_d[49], mbe_parms* cur_mp, mbe_parms* prev_mp,
                                          mbe_parms* prev_mp_enhanced);
/**
 * @brief Process a soft AMBE 3600x2450 frame into float PCM.
 * @param result Optional output status populated by decode and synthesis.
 * @return Final total error count used by the wrapper.
 */
MBE_API int mbe_processAmbe3600x2450SoftFramef(float* aout_buf, mbe_process_result* result,
                                               const mbe_soft_bit ambe_fr[4][24], char ambe_d[49], mbe_parms* cur_mp,
                                               mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced);
/**
 * @brief Process a soft AMBE 3600x2450 frame into int16 PCM; see float variant for result semantics.
 * The samples round to nearest and saturate at int16's range (see the output limits note at the top of this
 * header).
 */
MBE_API int mbe_processAmbe3600x2450SoftFrame(short* aout_buf, mbe_process_result* result,
                                              const mbe_soft_bit ambe_fr[4][24], char ambe_d[49], mbe_parms* cur_mp,
                                              mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced);

/* === AMBE+2 3600x2450 (DMR, NXDN, YSF, P25 Phase 2) encoding === */

/**
 * @brief Caller-owned AMBE+2 2450 analysis state.
 *
 * Use one context per stream. A context is not thread-safe for concurrent use;
 * any number of independent contexts may be used in one thread.
 */
typedef struct mbe_ambe2450_encoder mbe_ambe2450_encoder;

/**
 * @brief Allocate a fresh encoder context, including its FFT plans.
 *
 * The context owns all FFT storage. Encoding never allocates.
 *
 * @return Owned context, or NULL when the context or its plan buffers cannot
 * be allocated.
 * @see mbe_ambe2450EncoderFree
 */
MBE_API mbe_ambe2450_encoder* mbe_ambe2450EncoderAlloc(void);

/**
 * @brief Restore freshly allocated analysis state, retaining the FFT plans.
 * @param enc Context to reset; NULL is accepted.
 * @see mbe_encodeAmbe2450Parms for resetting the caller's prediction state.
 */
MBE_API void mbe_ambe2450EncoderReset(mbe_ambe2450_encoder* enc);

/** @brief Free an encoder context and its FFT plans; NULL is accepted. */
MBE_API void mbe_ambe2450EncoderFree(mbe_ambe2450_encoder* enc);

/**
 * @brief Encode 160 samples (20 ms, 8 kHz) of float PCM into AMBE+2 2450
 *        parameter bits.
 *
 * Quantizes as TIA-102.BABA-1 clause 4 describes, against the tables
 * mbe_decodeAmbe2450Parms() dequantizes with; as in the D-STAR encoder, a
 * frame quieter than the lowest gain step can play is flattened toward that
 * step's level rather than played louder. DTMF, KNOX, call-progress and
 * single tones (TIA-102.BABA-1 Table 9) are sent as tone frames (7.2), timed
 * as in the D-STAR encoder: a call-progress tone once it has filled three
 * consecutive analysis spans and for up to two frames after it ends, and a
 * DTMF, KNOX or single tone for the frames whose span it fills at least 45%.
 * Where one changes directly to another, the frame whose span holds both
 * carries the newer tone if it is a DTMF or KNOX tone filling the span's
 * newest half, else the older tone if it fills the oldest half. Like DVSI's
 * encoder it never sends silence or erasure frames: quiet input is coded as
 * low-level voice. A voice frame with no voiced band (V/UV vector 16) is sent
 * at b0 119 (56 harmonics) rather than at the tracked pitch, its amplitudes
 * measured on that grid, where clause 4.1 codes every voice frame's own
 * fundamental. Clauses 4.3.1 and 4.3.2 choose each of the six spectral vectors
 * (b3..b8) as the row nearest its own target; the encoder starts there and
 * then refines the six together, in two passes, against the error of the
 * amplitudes the decoder will reconstruct, weighted toward the strong
 * harmonics. The bits remain valid for any decoder.
 *
 * The calling sequence is the D-STAR encoder's: initialize with
 * mbe_ambe2450EncoderAlloc() and mbe_initMbeParms(), and after every frame
 * call mbe_moveMbeParms(cur_mp, prev_mp). For a voice frame cur_mp is, in
 * every field (K included), what mbe_decodeAmbe2450Parms() leaves in it
 * decoding ambe_d given prev_mp. A tone frame
 * leaves the decoder's prediction history unchanged (TIA-102.BABA-1 4.3), so
 * cur_mp is then a copy of prev_mp: a snapshot of the history, not a model of
 * the tone. To hear what was sent, run the emitted bits through
 * mbe_processAmbe2450Data() with a separate decoder state. To restart a
 * stream, call mbe_ambe2450EncoderReset() and mbe_initMbeParms().
 *
 * The timing is the D-STAR encoder's: parameters lag audio by about 10 ms,
 * and a final frame of zeros flushes the tail.
 *
 * @param enc     Caller-owned context; NULL returns MBE_STATUS_INVALID_ARGUMENT.
 * @param samples Input PCM floats (160), nominal range [-1, 1]. A frame with a
 *                non-finite sample or one beyond +-2^20 returns
 *                MBE_STATUS_INVALID_ARGUMENT and leaves the context unchanged.
 * @param ambe_d  Output parameter bits (49).
 * @param cur_mp  Output: the decoder's parameters for this frame (see above);
 *                must not be prev_mp.
 * @param prev_mp Input: previous frame state; never modified. A state with a
 *                log2Ml or gamma that is not finite or lies beyond +-2^20, or
 *                one from which the model would approach overflow (a log2Ml
 *                above 120, or a non-finite w0 or amplitude; decoders stay
 *                below 50), returns MBE_STATUS_INVALID_ARGUMENT and leaves the
 *                context and cur_mp unchanged.
 * @return MBE_AMBE2450_FRAME_VOICE or MBE_AMBE2450_FRAME_TONE, or a negative
 *         `MBE_STATUS_*` code.
 */
MBE_API int mbe_encodeAmbe2450Parms(mbe_ambe2450_encoder* enc, const float* samples, char ambe_d[49], mbe_parms* cur_mp,
                                    const mbe_parms* prev_mp);
/**
 * @brief Encode 160 samples (20 ms, 8 kHz) of 16-bit PCM into AMBE+2 2450
 *        parameter bits.
 * @see mbe_encodeAmbe2450Parms for details.
 */
MBE_API int mbe_encodeAmbe2450ParmsShort(mbe_ambe2450_encoder* enc, const short* samples, char ambe_d[49],
                                         mbe_parms* cur_mp, const mbe_parms* prev_mp);
/**
 * @brief Encode 49 AMBE+2 2450 parameter bits into a 72-bit AMBE 3600x2450
 *        frame (TIA-102.BABA-1 5.2-5.3: Golay codes and the modulation of
 *        C1), in the plane layout mbe_decodeAmbe3600x2450Frame() reads.
 *
 * All 49 bits round-trip through mbe_decodeAmbe3600x2450Frame().
 *
 * @param ambe_d  Input parameter bits (49).
 * @param ambe_fr Output frame as 4x24 bitplanes.
 * @return 0 on success, or a negative `MBE_STATUS_*` code.
 */
MBE_API int mbe_encodeAmbe3600x2450Frame(const char ambe_d[49], char ambe_fr[4][24]);

/* Prototypes from imbe7200x4400.c */
/** @brief Print IMBE 4400 parameter bits to stderr (debug). */
MBE_API void mbe_dumpImbe4400Data(const char* imbe_d);
/** @brief Print IMBE 7200x4400 parameter bits to stderr (debug). */
MBE_API void mbe_dumpImbe7200x4400Data(const char* imbe_d);
/** @brief Print a raw IMBE 7200x4400 frame to stderr (debug). */
MBE_API void mbe_dumpImbe7200x4400Frame(const char imbe_fr[8][23]);
/** @brief ECC correction for IMBE 7200x4400 C0. */
MBE_API int mbe_eccImbe7200x4400C0(char imbe_fr[8][23]);
/** @brief ECC and parameter packing for IMBE 7200x4400. */
MBE_API int mbe_eccImbe7200x4400Data(char imbe_fr[8][23], char* imbe_d);
/**
 * @brief Decode IMBE 4400 parameters.
 *
 * `cur_mp->w0` is the pitch DVSI's P25 decoder plays for the pitch code b0:
 * TIA-102.BABA eq 46's fundamental, f0 = 4 / (2 b0 + 79) cycles per sample,
 * cut to a grid of 2^-19 cycle, 2 pi floor(2^21 / (2 b0 + 79)) / 2^19,
 * formed in double and rounded to float once (0 to 2.26e-4 below eq 46's);
 * L and K, TIA-102.BABA's, follow eq 46's 4 pi / (b0 + 39.5) computed in
 * float as this decoder always has. The ProVoice (7100x4400)
 * process paths, and the IMBE 4400 data API given `MBE_PROCESS_FLAG_PROVOICE`,
 * keep the nominal pitch.
 *
 * A P25 tone sent as voice frames (a frame whose pitch code and voicing word
 * are those DVSI's encoder sends for a DTMF, KNOX, single or call-progress
 * tone, a call-progress tone at any code of its row's group of four, and whose
 * tone harmonics dominate the other decoded magnitudes) leaves the decoded
 * model in `cur_mp` as for any frame, and marks it in the otherwise unused
 * `cur_mp->Vl[0]`: a flag (bit 24) with b0 in bits 16-23 and the tone's
 * harmonic numbers in bits 8-15 and 0-7 (b0 the frame's own code).
 * `cur_mp->Vl[0]` is 0 after every
 * other frame it decodes, a special or invalid one (return 1) included. A
 * status error (`MBE_STATUS_INVALID_ARGUMENT`, `MBE_STATUS_INVALID_BITS`) is
 * not a frame: it writes nothing, so `cur_mp` holds whatever it held. The tone
 * word of `prev_mp` is not written (the prediction writes its taps in
 * `prev_mp`, as before). The IMBE process functions read the word to play the
 * tone model.
 */
MBE_API int mbe_decodeImbe4400Parms(const char* imbe_d, mbe_parms* cur_mp, mbe_parms* prev_mp);
/** @brief Demodulate IMBE 7200x4400 interleaved data. */
MBE_API int mbe_demodulateImbe7200x4400Data(char imbe[8][23]);
/**
 * @brief Decode a hard IMBE 7200x4400 frame to parameter bits without synthesis.
 * @param imbe_fr Input frame as 8x23 bitplanes; not modified.
 * @param imbe_d  Output parameter bits (88).
 * @param result  Optional output status; receives C0/protected/C4/total errors and valid-context flags.
 * @return Corrected error total (`c0_errors + protected_errors`).
 */
MBE_API int mbe_decodeImbe7200x4400Frame(const char imbe_fr[8][23], char imbe_d[88], mbe_process_result* result);
/**
 * @brief Decode a soft IMBE 7200x4400 frame to parameter bits without synthesis.
 * @param imbe_fr Input soft frame as 8x23 bitplanes; not modified.
 * @param imbe_d  Output hard parameter bits (88).
 * @param result  Optional output status; also sets `MBE_PROCESS_FLAG_SOFT_INPUT`.
 * @return Corrected error total (`c0_errors + protected_errors`).
 */
MBE_API int mbe_decodeImbe7200x4400SoftFrame(const mbe_soft_bit imbe_fr[8][23], char imbe_d[88],
                                             mbe_process_result* result);
/**
 * @brief Process IMBE 4400 parameters into float PCM.
 * @param aout_buf Output buffer of 160 float samples.
 * @param result   Optional in/out status context. C0/C4 context is used when the matching valid flags are set.
 * @param imbe_d   Demodulated parameter bits (88).
 * @param cur_mp   In/out: current frame parameters (may be enhanced).
 * @param prev_mp  In/out: previous frame parameters.
 * @param prev_mp_enhanced In/out: enhanced previous parameters for continuity.
 * @return Total error count on success, or a negative `MBE_STATUS_*` code.
 *
 * A decoded frame plays at the pitch mbe_decodeImbe4400Parms() gives (P25), or
 * at eq 46's nominal pitch when `result` carries `MBE_PROCESS_FLAG_PROVOICE`
 * from a 7100x4400 decode; a repeated frame plays the repeated model's pitch.
 * A muted frame outputs the TIA-102.BABA 7.8 noise (P25), or library comfort
 * noise when `result` carries `MBE_PROCESS_FLAG_PROVOICE`.
 *
 * A P25 frame that mbe_decodeImbe4400Parms() marks as a tone sent as voice
 * frames (`Vl[0]`) plays as DVSI's decoder plays it: the tone's harmonics at
 * one level (a call-progress tone's two at levels of their own, under P25's
 * quiet-frame gain), at eq 46's fundamental cut to a grid of 2^-19 cycle per
 * sample, every other harmonic unvoiced at 0, and the frame's own model at
 * mid-frame; the frame after a tone model takes its own model at mid-frame too.
 * `prev_mp` keeps the decoded frame (`Vl[0]` included) as the prediction
 * history, so a repeat plays the tone again; `cur_mp` and `prev_mp_enhanced`
 * are left holding the tone model synthesized. A word in caller state counts
 * only if the decoder's own tone test, run again on the model it sits in,
 * gives exactly that word (the model at the pitch, L and K its pitch code
 * decodes to, and the test on its voicing and decoded magnitudes), and a
 * call-progress tone only with its stored magnitudes in a bounded range (its
 * two tone magnitudes in [2^-20, 2^20], every other +0 or positive normal and
 * at most 2^20, `log2Ml` finite, the voicing as the word reads it); any other
 * plays as no tone. No result flag is set for it, and ProVoice frames never
 * play it (their states keep 0 in `Vl[0]`): a state moved between the P25 and
 * the ProVoice entry points in mid-stream is outside the stream contract, and
 * a P25 repeat after a ProVoice frame plays the repeated model as speech. The
 * 7200x4400 frame process functions behave the same way.
 */
MBE_API int mbe_processImbe4400Dataf(float* aout_buf, mbe_process_result* result, const char imbe_d[88],
                                     mbe_parms* cur_mp, mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced);
/**
 * @brief Process IMBE 4400 parameters into 16-bit PCM.
 *
 * The samples of a P25 frame round to nearest and saturate at int16's range (see the output limits note at the top
 * of this header); those of a frame whose result carries MBE_PROCESS_FLAG_PROVOICE are limited at 95% of full
 * scale and truncate toward zero.
 */
MBE_API int mbe_processImbe4400Data(short* aout_buf, mbe_process_result* result, const char imbe_d[88],
                                    mbe_parms* cur_mp, mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced);
/**
 * @brief Process IMBE 7200x4400 frame into float PCM.
 * @param aout_buf Output buffer of 160 float samples.
 * @param result   Optional output status populated by decode and synthesis.
 * @param imbe_fr  Input frame as 8x23 bitplanes.
 * @param imbe_d   Scratch/output parameter bits (88).
 * @param cur_mp,prev_mp,prev_mp_enhanced Parameter state as per Dataf variant.
 * @return Total error count on success, or a negative `MBE_STATUS_*` code.
 */
MBE_API int mbe_processImbe7200x4400Framef(float* aout_buf, mbe_process_result* result, const char imbe_fr[8][23],
                                           char imbe_d[88], mbe_parms* cur_mp, mbe_parms* prev_mp,
                                           mbe_parms* prev_mp_enhanced);
/**
 * @brief Process IMBE 7200x4400 frame into 16-bit PCM.
 *
 * The samples round to nearest and saturate at int16's range (see the output limits note at the top of this
 * header).
 */
MBE_API int mbe_processImbe7200x4400Frame(short* aout_buf, mbe_process_result* result, const char imbe_fr[8][23],
                                          char imbe_d[88], mbe_parms* cur_mp, mbe_parms* prev_mp,
                                          mbe_parms* prev_mp_enhanced);
/**
 * @brief Process a soft IMBE 7200x4400 frame into float PCM.
 * @param result Optional output status populated by decode and synthesis.
 * @return Final total error count used by the wrapper.
 */
MBE_API int mbe_processImbe7200x4400SoftFramef(float* aout_buf, mbe_process_result* result,
                                               const mbe_soft_bit imbe_fr[8][23], char imbe_d[88], mbe_parms* cur_mp,
                                               mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced);
/**
 * @brief Process a soft IMBE 7200x4400 frame into int16 PCM; see float variant for result semantics.
 *
 * The samples round to nearest and saturate at int16's range (see the output limits note at the top of this
 * header).
 */
MBE_API int mbe_processImbe7200x4400SoftFrame(short* aout_buf, mbe_process_result* result,
                                              const mbe_soft_bit imbe_fr[8][23], char imbe_d[88], mbe_parms* cur_mp,
                                              mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced);

/* === IMBE 7200x4400 (P25 Phase 1 full rate) encoding === */

/**
 * @brief Caller-owned IMBE 4400 analysis state.
 *
 * Use one context per stream. A context is not thread-safe for concurrent use;
 * any number of independent contexts may be used in one thread.
 */
typedef struct mbe_imbe4400_encoder mbe_imbe4400_encoder;

/**
 * @brief Allocate a fresh encoder context, including its FFT plans.
 *
 * The context owns all FFT storage. Encoding never allocates.
 *
 * @return Owned context, or NULL when the context or its plan buffers cannot
 * be allocated.
 * @see mbe_imbe4400EncoderFree
 */
MBE_API mbe_imbe4400_encoder* mbe_imbe4400EncoderAlloc(void);

/**
 * @brief Restore freshly allocated analysis state, retaining the FFT plans;
 *        the next frame's synchronization bit is 0 again.
 * @param enc Context to reset; NULL is accepted.
 * @see mbe_encodeImbe4400Parms for resetting the caller's prediction state.
 */
MBE_API void mbe_imbe4400EncoderReset(mbe_imbe4400_encoder* enc);

/** @brief Free an encoder context and its FFT plans; NULL is accepted. */
MBE_API void mbe_imbe4400EncoderFree(mbe_imbe4400_encoder* enc);

/**
 * @brief Encode 160 samples (20 ms, 8 kHz) of float PCM into IMBE 4400
 *        parameter bits.
 *
 * Quantizes as TIA-102.BABA chapter 6 describes, against the tables
 * mbe_decodeImbe4400Parms() dequantizes with and with that decoder's
 * prediction (below the previous frame's first harmonic the first harmonic's
 * amplitude stands, as DVSI's decoder predicts, where eq 56 prints
 * M_0(-1) = 1); as in the D-STAR encoder, a
 * frame quieter than the lowest gain level can play is flattened toward that
 * level rather than played louder. imbe_d[87] is the
 * synchronization bit of 6.5: 0 in the first frame after allocation or reset,
 * then alternating. Every frame is a voice frame. A frame with no voiced
 * band is sent at b0 127 (37 harmonics) rather than at the tracked pitch, its
 * amplitudes measured on that grid. This library's decoder reads that code as
 * "the voicing of the frame before lasts through this frame's first 10 ms in
 * the bands whose 500 Hz column, or the column 250 Hz higher, it covers", where b0 128..183 would say it ends at the frame's
 * start and would name a pattern of pulsed 500 Hz channels for each half of
 * the frame, which DVSI's decoder and this library's play as a single pulse in
 * place of noise there (this library's only while a validity counter allows
 * it, which frames such as this one, at a pitch outside US 7,970,606's table,
 * lower); DVSI's decoder is inferred to read b0 127 as above from its decodes of DVSI's
 * vectors at b0 25, the one code outside that range its encoder sends on such
 * frames. No P25 measurement on hardware exists, and b0 127 is not among the
 * codes measured.
 *
 * The calling sequence is the D-STAR encoder's: initialize with
 * mbe_imbe4400EncoderAlloc() and mbe_initMbeParms(), and after every frame
 * call mbe_moveMbeParms(cur_mp, prev_mp); cur_mp is, in every field (K
 * included), what mbe_decodeImbe4400Parms() leaves in it decoding imbe_d
 * given prev_mp. To restart a
 * stream, call mbe_imbe4400EncoderReset() and mbe_initMbeParms().
 *
 * The timing is the D-STAR encoder's: parameters lag audio by about 10 ms,
 * and a final frame of zeros flushes the tail.
 *
 * @param enc     Caller-owned context; NULL returns MBE_STATUS_INVALID_ARGUMENT.
 * @param samples Input PCM floats (160), nominal range [-1, 1]. A frame with a
 *                non-finite sample or one beyond +-2^20 returns
 *                MBE_STATUS_INVALID_ARGUMENT and leaves the context unchanged.
 * @param imbe_d  Output parameter bits (88).
 * @param cur_mp  Output: the decoder's parameters for this frame; must not be
 *                prev_mp.
 * @param prev_mp Input: previous frame state; never modified. A state with a
 *                log2Ml or gamma that is not finite or lies beyond +-2^20, or
 *                one from which the model would approach overflow (a log2Ml
 *                above 120; decoders stay below 50), returns
 *                MBE_STATUS_INVALID_ARGUMENT and leaves the context and cur_mp
 *                unchanged.
 * @return 0, or a negative `MBE_STATUS_*` code.
 */
MBE_API int mbe_encodeImbe4400Parms(mbe_imbe4400_encoder* enc, const float* samples, char imbe_d[88], mbe_parms* cur_mp,
                                    const mbe_parms* prev_mp);
/**
 * @brief Encode 160 samples (20 ms, 8 kHz) of 16-bit PCM into IMBE 4400
 *        parameter bits.
 * @see mbe_encodeImbe4400Parms for details.
 */
MBE_API int mbe_encodeImbe4400ParmsShort(mbe_imbe4400_encoder* enc, const short* samples, char imbe_d[88],
                                         mbe_parms* cur_mp, const mbe_parms* prev_mp);
/**
 * @brief Encode 88 IMBE 4400 parameter bits into a 144-bit IMBE 7200x4400
 *        frame (TIA-102.BABA chapter 7: four (23,12) Golay and three (15,11)
 *        Hamming codes, seven unprotected bits, and the modulation of
 *        vectors 1-6), in the plane layout mbe_decodeImbe7200x4400Frame()
 *        reads. Cells past each vector's length are 0.
 *
 * All 88 bits round-trip through mbe_decodeImbe7200x4400Frame().
 *
 * @param imbe_d  Input parameter bits (88).
 * @param imbe_fr Output frame as 8x23 bitplanes.
 * @return 0 on success, or a negative `MBE_STATUS_*` code.
 */
MBE_API int mbe_encodeImbe7200x4400Frame(const char imbe_d[88], char imbe_fr[8][23]);

/* Prototypes from imbe7100x4400.c */
/** @brief Print IMBE 7100x4400 parameter bits to stderr (debug). */
MBE_API void mbe_dumpImbe7100x4400Data(const char* imbe_d);
/** @brief Print IMBE 7100x4400 frame to stderr (debug). */
MBE_API void mbe_dumpImbe7100x4400Frame(const char imbe_fr[7][24]);
/** @brief ECC correction for IMBE 7100x4400 C0. */
MBE_API int mbe_eccImbe7100x4400C0(char imbe_fr[7][24]);
/** @brief ECC and parameter packing for IMBE 7100x4400. */
MBE_API int mbe_eccImbe7100x4400Data(char imbe_fr[7][24], char* imbe_d);
/** @brief Demodulate IMBE 7100x4400 interleaved data. */
MBE_API int mbe_demodulateImbe7100x4400Data(char imbe[7][24]);
/** @brief Convert IMBE 7100x4400 parameter set into 7200x4400 layout. */
MBE_API int mbe_convertImbe7100to7200(char* imbe_d);
/**
 * @brief Decode a hard IMBE 7100x4400 frame to converted IMBE 4400 parameter bits without synthesis.
 * @param imbe_fr Input frame as 7x24 bitplanes; not modified.
 * @param imbe_d  Output parameter bits (88), converted to the 7200x4400/IMBE 4400 layout.
 * @param result  Optional output status; receives C0/protected/C4/total errors, valid-context flags and
 *                `MBE_PROCESS_FLAG_PROVOICE`.
 * @return Corrected error total (`c0_errors + protected_errors`).
 */
MBE_API int mbe_decodeImbe7100x4400Frame(const char imbe_fr[7][24], char imbe_d[88], mbe_process_result* result);
/**
 * @brief Decode a soft IMBE 7100x4400 frame to converted IMBE 4400 parameter bits without synthesis.
 * @param imbe_fr Input soft frame as 7x24 bitplanes; not modified.
 * @param imbe_d  Output hard parameter bits (88), converted to the 7200x4400/IMBE 4400 layout.
 * @param result  Optional output status; also sets `MBE_PROCESS_FLAG_SOFT_INPUT`.
 * @return Corrected error total (`c0_errors + protected_errors`).
 */
MBE_API int mbe_decodeImbe7100x4400SoftFrame(const mbe_soft_bit imbe_fr[7][24], char imbe_d[88],
                                             mbe_process_result* result);
/**
 * @brief Process IMBE 7100x4400 frame into float PCM.
 * @param aout_buf Output buffer of 160 float samples.
 * @param result   Optional output status populated by decode and synthesis.
 * @param imbe_fr  Input frame as 7x24 bitplanes.
 * @param imbe_d   Scratch/output parameter bits (88, converted to 7200 layout).
 * @param cur_mp,prev_mp,prev_mp_enhanced Parameter state as per Dataf variant.
 * @return Total error count on success, or a negative `MBE_STATUS_*` code.
 */
MBE_API int mbe_processImbe7100x4400Framef(float* aout_buf, mbe_process_result* result, const char imbe_fr[7][24],
                                           char imbe_d[88], mbe_parms* cur_mp, mbe_parms* prev_mp,
                                           mbe_parms* prev_mp_enhanced);
/** @brief Process IMBE 7100x4400 frame into 16-bit PCM. */
MBE_API int mbe_processImbe7100x4400Frame(short* aout_buf, mbe_process_result* result, const char imbe_fr[7][24],
                                          char imbe_d[88], mbe_parms* cur_mp, mbe_parms* prev_mp,
                                          mbe_parms* prev_mp_enhanced);
/**
 * @brief Process a soft IMBE 7100x4400 frame into float PCM.
 * @param result Optional output status populated by decode and synthesis.
 * @return Final total error count used by the wrapper.
 */
MBE_API int mbe_processImbe7100x4400SoftFramef(float* aout_buf, mbe_process_result* result,
                                               const mbe_soft_bit imbe_fr[7][24], char imbe_d[88], mbe_parms* cur_mp,
                                               mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced);
/** @brief Process a soft IMBE 7100x4400 frame into int16 PCM; see float variant for result semantics. */
MBE_API int mbe_processImbe7100x4400SoftFrame(short* aout_buf, mbe_process_result* result,
                                              const mbe_soft_bit imbe_fr[7][24], char imbe_d[88], mbe_parms* cur_mp,
                                              mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced);

/**
 * @brief Get a pointer to a static NUL-terminated version string.
 *        The returned pointer remains valid for the lifetime of the program.
 */
MBE_API const char* mbe_versionString(void);

/**
 * @brief Set thread-local RNG seeds used by synthesis noise generators.
 *        Applies to comfort noise and to the unvoiced noise of
 *        mbe_synthesizeSpeechf() from a fresh state. The comfort-noise
 *        generator also draws every mute noise of the codec process
 *        functions (P25's, D-STAR's, rate 33's and ProVoice's), so a muted
 *        frame's samples depend on the calling thread's generator state, not
 *        on the stream's state alone. The codec process functions draw their
 *        unvoiced noise from DVSI's generator, which starts every stream from
 *        the same state and takes no seed.
 * @param seed Any 32-bit seed value. A zero seed is accepted and remapped to
 *             an internal non-zero state.
 */
MBE_API void mbe_setThreadRngSeed(uint32_t seed);
/**
 * @brief Copy MBE parameter set from one struct to another.
 * @param source_mp Source parameters.
 * @param destination_mp Destination parameters. If either pointer is NULL, this is a no-op.
 */
MBE_API void mbe_moveMbeParms(const mbe_parms* source_mp, mbe_parms* destination_mp);
/**
 * @brief Replace current parameters with the last known parameters.
 * @param cur_mp Destination parameters to fill.
 * @param prev_mp Source parameters from previous frame. If either pointer is NULL, this is a no-op.
 */
MBE_API void mbe_useLastMbeParms(mbe_parms* cur_mp, const mbe_parms* prev_mp);
/**
 * @brief Initialize parameter state for decoding and synthesis.
 * @param cur_mp Output: current parameter state.
 * @param prev_mp Output: previous parameter state (zeroed/reset).
 * @param prev_mp_enhanced Output: enhanced previous parameter state. If any output pointer is NULL, this is a no-op.
 */
MBE_API void mbe_initMbeParms(mbe_parms* cur_mp, mbe_parms* prev_mp, mbe_parms* prev_mp_enhanced);
/**
 * @brief Apply spectral amplitude enhancement in-place.
 *
 * Invalid parameter state, including an out-of-range harmonic count `L`, is
 * ignored. A magnitude `Ml[1..L]` that is negative (other than -0), a NaN or
 * infinite is taken as none: it is set to +0 before the enhancement reads it,
 * so that the model enhances, in every build, as the same model with that
 * magnitude at 0.
 * @param cur_mp In/out parameter set to enhance.
 */
MBE_API void mbe_spectralAmpEnhance(mbe_parms* cur_mp);
/**
 * @brief Synthesize tone frame (AMBE tone indices) into float PCM.
 *
 * Plays the frequencies DVSI's decoders play for the tone ID, not Table 9's
 * nominal ones (since 2.6.13): a dual tone at harmonics l1 and l2 of
 * TIA-102.BABA-1 Annex J's fundamental on DVSI's grid of 2^-19 cycle per sample
 * (DTMF "1" at 693.909 + 1214.340 Hz, where Table 9's nominal 697 + 1209 Hz is
 * what releases before 2.6.13 played), with two exceptions, IDs 145 and 147,
 * whose fundamentals are DVSI's own; a single tone by its own rule, harmonic
 * ID / 16 + 1 of a fundamental under 500 Hz. It continues the oscillator phases
 * `cur_mp` carries: this call has no frame history, so it never starts a tone
 * afresh. The frame process functions start every tone that follows a frame
 * that is not a tone frame afresh, as a new pulse train; DVSI's decoders start
 * one so only after a frame with no voiced band and continue a voiced frame's
 * pulse train into the tone.
 * @param aout_buf Output buffer of 160 float samples.
 * @param ambe_d   AMBE parameter bits (49).
 * @param cur_mp   Current parameter set (tone synthesis state). NULL or invalid tone inputs synthesize silence.
 */
MBE_API void mbe_synthesizeTonef(float* aout_buf, const char* ambe_d, mbe_parms* cur_mp);
/**
 * @brief Synthesize tone for D-STAR style indices into float PCM.
 *
 * Plays the frequencies DVSI's decoders play for the AMBE+2 tone of the same
 * nominal pair (mbe_synthesizeTonef()), not the nominal ones (since 2.6.13),
 * continuing the oscillator phases `cur_mp` carries.
 * @param aout_buf Output buffer of 160 float samples.
 * @param ambe_d   AMBE parameter bits (49); the tone volume is read from them.
 * @param cur_mp   Current parameter set. NULL, invalid bits or an unknown index synthesize silence.
 * @param ID1      Tone index: single tones 5..122, DTMF 128..143 (128 + 4 * column + row),
 *                 call progress 144..147.
 */
MBE_API void mbe_synthesizeTonefdstar(float* aout_buf, const char* ambe_d, mbe_parms* cur_mp, int ID1);
/** @brief Fill float PCM buffer with 160 samples of silence. */
MBE_API void mbe_synthesizeSilencef(float* aout_buf);
/** @brief Fill 16-bit PCM buffer with 160 samples of silence. */
MBE_API void mbe_synthesizeSilence(short* aout_buf);
/**
 * @brief Synthesize one speech frame into float PCM.
 *
 * If `cur_mp` or `prev_mp` has an out-of-range harmonic count `L`, the output
 * buffer is filled with silence. On a call it accepts (an output buffer, both
 * models and both harmonic counts valid), a magnitude `Ml[1..L]` of either
 * model that is negative (other than -0), a NaN or infinite is taken as none:
 * it is set to +0 before the models are rendered; a rejected call leaves both
 * models as they were, given an output buffer that is no part of either.
 * @param aout_buf Output buffer of 160 float samples.
 * @param cur_mp   Current parameter set.
 * @param prev_mp  Previous parameter set.
 */
MBE_API void mbe_synthesizeSpeechf(float* aout_buf, mbe_parms* cur_mp, mbe_parms* prev_mp);
/**
 * @brief Synthesize one speech frame into 16-bit PCM.
 *
 * If `cur_mp` or `prev_mp` has an out-of-range harmonic count `L`, the output
 * buffer is filled with silence. On a call it accepts (an output buffer, both
 * models and both harmonic counts valid), a magnitude `Ml[1..L]` of either
 * model that is negative (other than -0), a NaN or infinite is taken as none:
 * it is set to +0 before the models are rendered; a rejected call leaves both
 * models as they were, given an output buffer that is no part of either.
 * @param aout_buf Output buffer of 160 16-bit samples.
 * @param cur_mp   Current parameter set.
 * @param prev_mp  Previous parameter set.
 */
MBE_API void mbe_synthesizeSpeech(short* aout_buf, mbe_parms* cur_mp, mbe_parms* prev_mp);
/**
 * @brief Convert 160 float samples to clipped/scaled 16-bit PCM.
 *
 * Applies the scaling of the ProVoice `short` entry points: a fixed gain of
 * `7.0`, a hard limit at +-(32767 * 0.95) (31128.65), then truncation toward
 * zero, so that every value past the limit gives +-31128 (4447.0f and 4681.0f
 * alike). Non-finite input samples are handled before conversion: NaN becomes
 * zero and infinities clip to the corresponding bound. The output equals that
 * of the ProVoice `short` entry points and mbe_synthesizeSpeech() with the
 * same input state. The `short` entry points of the D-STAR, AMBE 3600x2450
 * and P25 paths round to nearest instead (halves away from zero) and saturate
 * at int16's range, so where the limit does not act their output differs
 * from this conversion of their float twins' output by one step wherever the
 * fraction of `7 * x` is at least a half; past the limit the two differ by
 * the distance from 31128 to their own rounded sample (five steps at 4447.5f,
 * whose float product is 31132.5: 31133 against 31128; 1639 at 4681.0f). See
 * the output limits note at the top of this header.
 * @param float_buf Input 160 float samples.
 * @param aout_buf  Output 160 16-bit samples.
 */
MBE_API void mbe_floattoshort(const float* float_buf, short* aout_buf);

/* === Frame repeat and muting functions === */

/** Maximum consecutive frame repeats before muting. */
#define MBE_MAX_FRAME_REPEATS     4

/* The muting thresholds are written as the exact floats they store (0.0875f
 * and 0.096f), so that a caller's comparison with a stored threshold agrees
 * with mbe_requiresMuting() in every evaluation method: where float constants
 * are evaluated wider than float (ISO C's excess precision on x87), 0.096f
 * would read as 0.096 itself, below the float it stores. */

/** IMBE muting threshold (8.75% error rate). */
#define MBE_MUTING_THRESHOLD_IMBE 0.087499998509883880615234375f

/** AMBE muting threshold (9.6% error rate). */
#define MBE_MUTING_THRESHOLD_AMBE 0.09600000083446502685546875f

/**
 * @brief Check if frame should be muted due to excessive errors.
 * @param mp Parameter set to check.
 * @return Non-zero if frame should be muted.
 */
MBE_API int mbe_requiresMuting(const mbe_parms* mp);

/**
 * @brief Check if max repeat threshold has been exceeded.
 * @param mp Parameter set to check.
 * @return Non-zero if repeatCount >= MBE_MAX_FRAME_REPEATS.
 */
MBE_API int mbe_isMaxFrameRepeat(const mbe_parms* mp);

/**
 * @brief Generate comfort noise for muted frames.
 * @param aout_buf Output buffer of 160 float samples.
 */
MBE_API void mbe_synthesizeComfortNoisef(float* aout_buf);

/**
 * @brief Generate comfort noise for muted frames (16-bit).
 * @param aout_buf Output buffer of 160 16-bit samples.
 */
MBE_API void mbe_synthesizeComfortNoise(short* aout_buf);

/* === Adaptive smoothing functions === */

/**
 * @brief Apply adaptive smoothing to parameters based on error rates.
 *        Implements TIA-102.BABA equations 111-116.
 *
 * Invalid parameter state, including an out-of-range harmonic count `L` in
 * either parameter set, is ignored. A magnitude `Ml[1..L]` of `cur_mp` that is
 * negative (other than -0), a NaN or infinite is taken as none: it is set to
 * +0 first.
 * @param cur_mp Current frame parameters (modified in-place).
 * @param prev_mp Previous frame parameters (for local energy).
 */
MBE_API void mbe_applyAdaptiveSmoothing(mbe_parms* cur_mp, const mbe_parms* prev_mp);

/**
 * @brief Check if adaptive smoothing is required based on error rates.
 * @param mp Parameter set to check.
 * @return Non-zero if smoothing should be applied.
 */
MBE_API int mbe_requiresAdaptiveSmoothing(const mbe_parms* mp);

/* === TETRA ACELP decoding === */

/** Coded bits in one TETRA speech frame, B1..B137 (EN 300 395-2 table 3). */
#define MBE_TETRA_FRAME_BITS    137
/** PCM samples in one TETRA speech frame: 30 ms at 8000 Hz. */
#define MBE_TETRA_FRAME_SAMPLES 240

/**
 * @brief Caller-owned state of one TETRA full-rate speech decoder (EN 300 395-2 clause 4).
 *
 * Use one context per stream. A context is not thread-safe for concurrent use; any number of
 * independent contexts may be used in one thread. Unlike the IMBE/AMBE decoders, which keep
 * their state in `mbe_parms` triplets, the TETRA decoder keeps all of its state here.
 */
typedef struct mbe_tetra_decoder mbe_tetra_decoder;

/**
 * @brief Allocate a decoder context in its reset state.
 * @return Owned context, or NULL when it cannot be allocated.
 * @see mbe_tetraDecoderFree
 */
MBE_API mbe_tetra_decoder* mbe_tetraDecoderAlloc(void);

/** @brief Restore the reset state of a decoder context; NULL is accepted. */
MBE_API void mbe_tetraDecoderReset(mbe_tetra_decoder* dec);

/** @brief Free a decoder context; NULL is accepted. */
MBE_API void mbe_tetraDecoderFree(mbe_tetra_decoder* dec);

/**
 * @brief Decode one 30 ms TETRA speech frame into 16-bit PCM.
 *
 * The decoder is integer fixed-point throughout, so its output is identical on every platform
 * and build configuration. Decoding never allocates. The output is bit-exact with ETSI's
 * reference decoder on the EN 300 395-4 decoder test (TE1_46.CHD decodes to TE2_128.PCM), and no
 * difference outside that test is known (docs/tetra-acelp.md). Bad frames before the first good
 * frame after an allocation or reset decode to silence; as in the reference decoder, the output
 * after them can start with a burst.
 *
 * @param dec       Decoder context.
 * @param bits      MBE_TETRA_FRAME_BITS bytes, each 0 or 1: B1..B137 in the speech frame order of
 *                  EN 300 395-2 clause 4.2.2.7, tables 3 and 4. Not read when @p bad_frame is
 *                  nonzero, and may then be NULL.
 * @param bad_frame Nonzero when the channel decoder flagged the frame (class-2 CRC failure or a
 *                  frame stolen for signalling): the frame is concealed as clause 4.2.3.2
 *                  describes.
 * @param pcm       Output: MBE_TETRA_FRAME_SAMPLES samples at 8000 Hz.
 * @return 0; MBE_STATUS_INVALID_ARGUMENT for a NULL @p dec or @p pcm, or NULL @p bits on a good
 *         frame; MBE_STATUS_INVALID_BITS when a byte of @p bits is not 0 or 1. On error the
 *         context and @p pcm are left unchanged, so the frame can be retried as a bad frame.
 */
MBE_API int mbe_tetraDecodeFrame(mbe_tetra_decoder* dec, const uint8_t* bits, int bad_frame, int16_t* pcm);

#ifdef __cplusplus
}
#endif

#endif // MBELIB_NEO_PUBLIC_MBEBELIB_H
