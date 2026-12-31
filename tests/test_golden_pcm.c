// SPDX-License-Identifier: GPL-2.0-or-later
/*
 * Copyright (C) 2025 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 */

/**
 * @file
 * @brief Golden hash tests for deterministic synthesis and conversion.
 */

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
/* __GLIBC__, on a C library that has the header (glibc's own place for it). */
#if defined(__has_include)
#if __has_include(<features.h>)
#include <features.h>
#endif
#endif

#include "golden_sequences.h"
#include "mbe_compiler.h"
#include "mbe_cpu.h"
#include "mbe_unvoiced_fft.h"
#include "mbelib-neo/mbelib.h"

/*
 * Exact float hashes assume each float operation rounds to float, as SSE
 * arithmetic does. 32-bit x86 builds with x87 math evaluate in extended
 * precision (FLT_EVAL_METHOD 2) and cannot reproduce them; they still check
 * the int16 hash, determinism and the sanity bounds.
 */
#if defined(MBELIB_TEST_STRICT_FLOAT) && !defined(_MSC_VER) && defined(FLT_EVAL_METHOD) && FLT_EVAL_METHOD == 0
#define GOLDEN_FLOAT_EXACT 1
#endif

/*
 * Error-free voice-only AMBE sequences (tests/golden_sequences.h). Exact hashes
 * are enforced only for x86-64 Debug builds under glibc (MSVC never): rounding
 * differences accumulate over 24 frames, and the synthesis reads the
 * platform's libm, so other targets check determinism and energy.
 * The float hashes depend on the kernel ISA the library runs (mbe_cpu_isa():
 * scalar, SSE2 or AVX2 vector width), whether the library was compiled for it
 * or picked it at run time; so can the int16 hashes (AMBE+2's differ between
 * SSE2 and AVX2), and on the lanes of the FFT (last paragraph).
 * Regenerate with gen_golden (scalar: dev-debug; SIMD: Debug with
 * -DMBELIB_ENABLE_SIMD=ON, `gen_golden sse2` and `gen_golden avx2`).
 * PFFFT 0ac3d39 uses more accurate twiddle factors. These float hashes were
 * regenerated on Ubuntu 24.04 for scalar, SSE2 and AVX2; int16 hashes held.
 * The scale-free spectral weights (#158) moved every AMBE float hash and
 * AMBE+2's int16 hashes by rounding.
 * The int16 hashes cover what the codecs' own int16 entry points return, which
 * round to nearest (mbe_floattoshort() truncates); with that, two AMBE+2
 * samples that lie within 3e-4 of a half fall on different sides of it in the
 * scalar and SIMD builds, so its scalar int16 hash differs from the SIMD one.
 * The band grid of rate-33 V/UV rows 18-31 (w0 = 2.81 / L), on 9 of the
 * AMBE+2 sequence's 24 frames, moved its float and int16 hashes, and so did
 * its 56 bands for every code (w0 2.81f / 56.0f; frame 1, the first of those 9,
 * is the first frame whose output changed, every later one after it).
 * Voiced phases regenerated from the decoded log2 amplitudes (log2Ml) moved
 * every AMBE hash; D-STAR's scalar int16 hash now differs from the SIMD one
 * too. The public mbe_synthesizeSpeechf() hashes below did not move.
 * The mid-frame voicing of V/UV rows 13, 15 and 17 (row 17's own voicing all
 * unvoiced, column 0 voiced at mid-frame), on the AMBE+2 sequence's one row-17
 * frame (frame 11, of 24; it has no row 13 or 15), moved its float and int16
 * hashes; the D-STAR and public hashes did not move, and P25's onset columns
 * reach no golden sequence.
 * The half-octave wave of rate 33's mid-frame pitch, between two voiced
 * frames of different pitch, moved the AMBE+2 float and int16 hashes (scalar,
 * SSE2 and AVX2; the same under glibc 2.39 and 2.44); the D-STAR and public
 * hashes did not move.
 * The mid-frame voicing of D-STAR and P25 by 500 Hz columns moved the D-STAR
 * float and int16 hashes (scalar, SSE2 and AVX2; the same under glibc 2.39 and
 * 2.44); D-STAR's scalar int16 hash equals the SIMD one again. The AMBE+2 and
 * public hashes did not move, and no golden sequence is P25's.
 * The pulse train carried through a row-17 frame in rate 33's rendering, from
 * the AMBE+2 sequence's row-17 frame (frame 11) into the frame after it, moved
 * the AMBE+2 float and int16 hashes (scalar, SSE2 and AVX2; the same under
 * glibc 2.39 and 2.44); the D-STAR and public hashes did not move.
 * Rate 33's pulsed rows (V/UV rows 18-31 played as rate 33's form of the
 * pulsed state: the row's pulsed channels, a pulse at the time the pitch code
 * gives) moved the AMBE+2 float and int16 hashes (scalar, SSE2 and AVX2): its
 * frames of those rows, 1 (row 27), 2 (20), 3 (22), 4 (28), 6 (26), 8 (27), 10
 * (28), 16 (20) and 20 (22), and the frames after them; the D-STAR and public
 * hashes did not move.
 * DVSI's low band (a third-order high-pass at 75 Hz in place of the
 * second-order one at 100 Hz, and the adaptive low cut, in D-STAR's, P25's and
 * rate 33's renderings and their unvoiced synthesis) moved the AMBE+2 and
 * D-STAR float and int16 hashes (scalar, SSE2 and AVX2): every voiced and
 * unvoiced frame of both sequences renders through the new filter. The scalar
 * int16 hashes equal the SIMD ones again in both. The public hashes did not
 * move: mbe_synthesizeSpeechf() keeps the second-order filter and no cut.
 * P25's quiet frames (every magnitude a frame of a low decoded mean log2
 * magnitude renders times 2^clamp(1.84 (x + 1.73), -2, 0), and P25's 16-bit
 * output rounded to nearest) came with three P25 sequences through the IMBE
 * 4400 data path (golden_sequences.h): a loud one, whose float hashes are those
 * of the build before the change (no frame under the knee) and whose int16
 * hash moved with the rounding; a quiet one, whose float and int16 hashes moved
 * (every frame takes the gain); and the quiet one tagged as ProVoice, whose
 * hashes are the build before's (ProVoice takes no gain and keeps truncating).
 * Their int16 hashes are the same for every kernel ISA and are checked in the
 * 32-bit Debug build too; their float hashes are SSE2's and AVX2's alike.
 * Merged onto the four rules of DVSI's P25 decoder (fix/p25-decoder, 0724a02),
 * the P25 sequences' hashes moved again: the loud one's float hashes are now
 * 0724a02's (the rules move every P25 frame; the gain none of these), its
 * int16 hash the rounding of those; the quiet one's both; the ProVoice one's
 * stayed (neither change reaches ProVoice). No other hash moved. In the 32-bit
 * Debug build (x87) the loud sequence's int16 hash is its own (0xA705BBCB):
 * the merged rendering moves 16-bit samples there; the quiet and ProVoice
 * sequences' are the 64-bit builds'.
 * D-STAR's gain levels at odd indices (each odd entry of AmbePlusDg the even
 * entry before plus 0.068) moved the D-STAR sequence's hashes alone, in every
 * kernel (f32 0x5BE6D192 -> 0xAC56DA08 scalar, 0xECAEA43B -> 0x1D77E471 SSE2
 * and AVX2, s16 0x57511F5A -> 0x5500FFE4): the sequence's voice frames carry
 * random parameter bits (golden_fill_ambe_voice_frame()), so odd gain
 * indices among them. No other hash moved.
 * The IMBE gain step of b6 at 23 harmonics (TIA-102.BABA Annex F's 0.058
 * where the table held 0.068; docs/dvsi-parity.md, "P25: the gain step at 23
 * harmonics") moved the P25 loud and tone sequences' hashes, in every kernel
 * (loud: f32 0x5CCDC192 -> 0xD20ED6C6 scalar, 0x0AEBE54F -> 0xB0DE6C18 SSE2
 * and AVX2, s16 0xA081D020 -> 0x8BD8D187, under x87 0xA705BBCB -> 0xE3AE739C;
 * tone: f32 0x38BFE8B1 -> 0xC8A7EAA9 scalar, 0x441625C9 -> 0x2B1F567D SSE2
 * and AVX2, s16 0x29F78940 -> 0x50C5D400, under x87 too): their voice frames
 * carry random pitch codes under 64, and three of the loud sequence's and two
 * of the tone sequence's (in the quiet voice after its tone) have 23
 * harmonics. The quiet sequence, and so ProVoice's, holds no such frame, nor
 * do the late-pulse sequences (pitch codes 133 and above): no other hash
 * moved.
 * The prediction's upper edge (the top harmonic's upper tap reads the
 * previous top amplitude where the harmonic count does not rise, not the slot
 * above the previous count; docs/dvsi-parity.md, "The prediction's upper
 * edge") moved the float hashes of the P25 quiet sequence and of its ProVoice
 * twin (f32 0x28546228 -> 0x22C6372D and 0xF356E69C -> 0x1DA3411D scalar,
 * 0x0EB8EE64 -> 0x0F3CB5B9 and 0xE8B7AA45 -> 0x3ADC3633 SSE2 and AVX2): its
 * frame 13 has 13 harmonics after a frame of 14, one of the 44 pairs of
 * counts whose top position rounds past the previous count (by 9.5e-7
 * there). Their int16 hashes stayed, and no other sequence holds such a pair.
 * Which sequence is exact where: the AMBE sequences and the public
 * synthesizer's as above; ProVoice's int16 hash wherever the int16 hashes are
 * strict on x86 under glibc and its float hashes in the strict float builds
 * (glibc's: its synthesis reads the libm as P25's does); the P25 loud,
 * quiet and tone sequences only under glibc and with a measured evaluation
 * method of 0 (the standard hashes) or 2 (x87: the loud sequence's int16 hash
 * its own), never with an indeterminate one (-1: GCC's -mfpmath=sse,387,
 * MSVC's /fp:fast), where they check determinism and the sanity bounds. The
 * tone sequence (quiet voice, eight dial-tone frames at code 141 under a
 * quiet-frame gain, voice) renders a P25 tone model and the frames after it.
 * The three D-STAR transition sequences (a tone after unvoiced speech, the
 * null frame after speech, the voice frame after a tone from its sample 80 on)
 * are exact where the AMBE sequences are, their hashes taken from 71dfaeb,
 * before the rules of a b0 124 frame after a tone or the repeat limit, which
 * they do not reach (with tones built out, NOTONES, the tone sequence's own
 * hashes, also 71dfaeb's), but for the two whose voice follows a tone: since
 * 2.6.14 that voice continues the tone's train, and their hashes with tones
 * are the library's with that rule (6664f37's: the tone after unvoiced speech
 * f32 0x03EE0626 scalar, 0xAA2FF7EE SSE2 and AVX2, s16 0x90DE53D3; the voice
 * after the tone f32 0x684AE12D scalar, 0x65ACA9C3 SSE2 and AVX2, s16
 * 0xDD3EF1B4 scalar, 0xD1457B7B SSE2 and AVX2, NOTONES's still); every build
 * also compares each sequence's transition window with a reference level per
 * 20 samples (check_dstar_window()).
 * The late-pulse sequences (#231): the D-STAR one exact where the AMBE
 * sequences are, its hashes the library's with the rules of the late pulses
 * (ae52647's differ: f32 0x03DA382B scalar, 0xE26ED8CF SSE2 and AVX2, s16
 * 0x20D82D67), its scalar int16 hash apart from the SIMD one; the two P25 ones
 * exact where the P25 sequences are, their hashes ae52647's (the rules act in
 * D-STAR's rendering alone), the int16 hashes the same for every kernel ISA,
 * and under x87 (method 2) their own, as the loud sequence's.
 * pffft-neo 65827a8 runs the 256-point real FFT with 8 lanes on Zen 3 CPUs,
 * and with 4 on every other one, whatever kernels this library runs (a scalar
 * build has 1 on all). With 1 and 4 lanes no hash moved. With 8 every codec sequence has float hashes of its own
 * (golden_expect_eight_lanes()), except the D-STAR voice after a tone. Three
 * int16 hashes moved too: the D-STAR tone after unvoiced speech, the D-STAR
 * late pulses, and P25's first late-pulse sequence, the last two to those of
 * the scalar and the x87 build. The test asks the FFT for its lanes. To check
 * the 4-lane hashes on a Zen 3 CPU, build with
 * CMAKE_C_FLAGS=-DPFFFT_DISABLE_WIDE=1.
 */
#if defined(MBE_ARCH_X86_64) && defined(GOLDEN_FLOAT_EXACT) && defined(MBELIB_TEST_STRICT_INT16) && defined(__GLIBC__)
#define GOLDEN_AMBE_STRICT 1
#else
#define GOLDEN_AMBE_STRICT 0
#endif

/* The P25 sequences' int16 hashes are checked wherever the int16 hashes are strict on x86, the 32-bit x87 Debug
 * build included (its float hashes are not: x87 evaluates otherwise). */
#if (defined(MBE_ARCH_X86_64) || defined(MBE_ARCH_X86_32)) && defined(MBELIB_TEST_STRICT_INT16)
#define GOLDEN_IMBE_STRICT_INT16 1
#else
#define GOLDEN_IMBE_STRICT_INT16 0
#endif

/* The P25 sequences this series added (loud, quiet and tone) have exact hashes
 * only under glibc: they render through the platform's single-precision libm
 * (a correctly rounded cosf moves the tone sequence's float hash, another C
 * library's libm its int16 hash on the same frame bits), and their hashes have
 * run under glibc 2.39 and 2.44 only. Elsewhere they check determinism and the
 * sanity bounds. ProVoice's sequence and the AMBE sequences need glibc too,
 * but not a measured evaluation method. */
#if defined(__GLIBC__)
#define GOLDEN_P25_LIBM_KNOWN 1
#else
#define GOLDEN_P25_LIBM_KNOWN 0
#endif

/* The evaluation method, measured: 0 when float arithmetic rounds to float
 * (SSE), 2 when it is carried in x87's 64-bit significand, -1 otherwise (a
 * double evaluation, a mixed one such as GCC's -mfpmath=sse,387, MSVC's
 * /fp:fast, which declares -1): the declared FLT_EVAL_METHOD and two probes on
 * volatile operands must agree. The P25 sequences' exact hashes are selected
 * by it: 0 the standard hashes, 2 the x87 one where it differs, -1 none. */
static int
measured_eval_method(void) {
    volatile float one = 1.0f, half_ulp = 0x1p-24f, tiny = 0x1p-60f;
    const int wider_than_float = ((one + half_ulp) - one) != 0.0f;
    const int wider_than_double = ((one + tiny) - one) != 0.0f;
#if defined(FLT_EVAL_METHOD) && FLT_EVAL_METHOD == 0
    return (!wider_than_float && !wider_than_double) ? 0 : -1;
#elif defined(FLT_EVAL_METHOD) && FLT_EVAL_METHOD == 2
    return (wider_than_float && wider_than_double) ? 2 : -1;
#else
    (void)wider_than_float;
    (void)wider_than_double;
    return -1;
#endif
}

struct golden_ambe_expect {
    uint32_t ambe2450_f32, ambe2450_s16, ambe2400_f32, ambe2400_s16;
    uint32_t imbe_loud_f32, imbe_loud_s16, imbe_quiet_f32, imbe_quiet_s16, provoice_quiet_f32, provoice_quiet_s16;
    uint32_t imbe_tone_f32, imbe_tone_s16;
    uint32_t dstar_f32[GOLDEN_DSTAR_TRANSITIONS], dstar_s16[GOLDEN_DSTAR_TRANSITIONS];
    uint32_t dstar_late_f32, dstar_late_s16, imbe_late_f32[2], imbe_late_s16[2];
};

/* The float hashes, and the int16 hashes that differ, where the 256-point FFT
 * runs with 8 lanes. */
static void
golden_expect_eight_lanes(struct golden_ambe_expect* e) {
    e->ambe2450_f32 = 0x46317D35u;
    e->ambe2400_f32 = 0xE148BBFDu;
    e->imbe_loud_f32 = 0xBBDB0DD0u;
    e->imbe_quiet_f32 = 0xE92CBC36u;
    e->provoice_quiet_f32 = 0x018DC63Fu;
    e->imbe_tone_f32 = 0xD1C5F9D2u;
#ifdef MBELIB_TEST_NOTONES
    e->dstar_f32[GOLDEN_DSTAR_TONE_AFTER_UNVOICED] = 0x94BED882u;
#else
    e->dstar_f32[GOLDEN_DSTAR_TONE_AFTER_UNVOICED] = 0x950C582Eu;
    e->dstar_s16[GOLDEN_DSTAR_TONE_AFTER_UNVOICED] = 0x15DFC14Du;
#endif
    e->dstar_f32[GOLDEN_DSTAR_NULL_AFTER_SPEECH] = 0x77722953u;
    e->dstar_late_f32 = 0x4C99C7C0u;
    e->dstar_late_s16 = 0xA661DCCCu;
    e->imbe_late_f32[0] = 0xDD073930u;
    e->imbe_late_f32[1] = 0xC17B2E5Du;
    e->imbe_late_s16[0] = 0xC1EC7194u;
}

static struct golden_ambe_expect
golden_ambe_expected(int isa, int method, int fft_lanes) {
    struct golden_ambe_expect e;
    memset(&e, 0, sizeof(e));
    /* The codec paths use no kernel that differs between SSE2 and AVX2. */
    if (isa == MBE_CPU_ISA_AVX2 || isa == MBE_CPU_ISA_SSE2) {
        e.ambe2450_f32 = 0x07EEEA77u;
        e.ambe2450_s16 = 0xAF5EA7A8u;
        e.ambe2400_f32 = 0xCE4BA534u;
        e.ambe2400_s16 = 0x9A9030BCu;
        e.imbe_loud_f32 = 0xB0DE6C18u;
        e.imbe_quiet_f32 = 0x0F3CB5B9u;
        e.provoice_quiet_f32 = 0x3ADC3633u;
        e.imbe_tone_f32 = 0x2B1F567Du;
#ifdef MBELIB_TEST_NOTONES
        e.dstar_f32[GOLDEN_DSTAR_TONE_AFTER_UNVOICED] = 0x538CB187u;
        e.dstar_f32[GOLDEN_DSTAR_VOICE_AFTER_TONE] = 0x65ACA9C3u;
        e.dstar_s16[GOLDEN_DSTAR_VOICE_AFTER_TONE] = 0xD1457B7Bu;
#else
        e.dstar_f32[GOLDEN_DSTAR_TONE_AFTER_UNVOICED] = 0x96B690ACu;
        e.dstar_f32[GOLDEN_DSTAR_VOICE_AFTER_TONE] = 0xF3536786u;
        e.dstar_s16[GOLDEN_DSTAR_VOICE_AFTER_TONE] = 0xC5494C43u;
#endif
        e.dstar_f32[GOLDEN_DSTAR_NULL_AFTER_SPEECH] = 0x9297BD44u;
        e.dstar_s16[GOLDEN_DSTAR_NULL_AFTER_SPEECH] = 0xA4A535BEu;
        e.dstar_late_f32 = 0x58F4DC45u;
        e.dstar_late_s16 = 0x2F1ED5C9u;
        e.imbe_late_f32[0] = 0x249A7AA2u;
        e.imbe_late_f32[1] = 0x3535C943u;
    } else {
        e.ambe2450_f32 = 0x9FCD25E2u;
        e.ambe2450_s16 = 0xAF5EA7A8u;
        e.ambe2400_f32 = 0x759D85DFu;
        e.ambe2400_s16 = 0x9A9030BCu;
        e.imbe_loud_f32 = 0xD20ED6C6u;
        e.imbe_quiet_f32 = 0x22C6372Du;
        e.provoice_quiet_f32 = 0x1DA3411Du;
        e.imbe_tone_f32 = 0xC8A7EAA9u;
#ifdef MBELIB_TEST_NOTONES
        e.dstar_f32[GOLDEN_DSTAR_TONE_AFTER_UNVOICED] = 0xADD17F89u;
        e.dstar_f32[GOLDEN_DSTAR_VOICE_AFTER_TONE] = 0x684AE12Du;
        e.dstar_s16[GOLDEN_DSTAR_VOICE_AFTER_TONE] = 0xDD3EF1B4u;
#else
        e.dstar_f32[GOLDEN_DSTAR_TONE_AFTER_UNVOICED] = 0xCC9F426Eu;
        e.dstar_f32[GOLDEN_DSTAR_VOICE_AFTER_TONE] = 0x926C5794u;
        e.dstar_s16[GOLDEN_DSTAR_VOICE_AFTER_TONE] = 0x0F59578Cu;
#endif
        e.dstar_f32[GOLDEN_DSTAR_NULL_AFTER_SPEECH] = 0x49B441FDu;
        e.dstar_s16[GOLDEN_DSTAR_NULL_AFTER_SPEECH] = 0x4A35C87Bu;
        e.dstar_late_f32 = 0xAE510E39u;
        e.dstar_late_s16 = 0xA661DCCCu;
        e.imbe_late_f32[0] = 0x843191CDu;
        e.imbe_late_f32[1] = 0xF22FD7FEu;
    }
#ifdef MBELIB_TEST_NOTONES
    /* Built without tones (NOTONES): the tone frames play silence, the first under the speech fading out. */
    e.dstar_s16[GOLDEN_DSTAR_TONE_AFTER_UNVOICED] = 0x6C403152u;
#else
    e.dstar_s16[GOLDEN_DSTAR_TONE_AFTER_UNVOICED] = 0x2173D140u;
#endif
    e.imbe_loud_s16 = 0x8BD8D187u;
    e.imbe_late_s16[0] = 0x17541C4Fu;
    e.imbe_late_s16[1] = 0x70FE9CACu;
    if (method == 2) {
        /* x87 (the measured method 2: the 32-bit builds without SSE arithmetic): the four rules of DVSI's P25
         * decoder round some of the loud sequence's intermediates otherwise in extended precision, which moves
         * 16-bit samples. The cause is the evaluation method, not the architecture: a 32-bit build with SSE
         * arithmetic (method 0) computes the 64-bit builds' hash. The quiet, ProVoice and tone sequences' int16
         * hashes are the 64-bit builds' under x87 too. */
        e.imbe_loud_s16 = 0xE3AE739Cu;
        /* The late-pulse sequences' amplitudes are quantized under x87 too, which moves their bits. */
        e.imbe_late_s16[0] = 0xC1EC7194u;
        e.imbe_late_s16[1] = 0x4E5EE2F3u;
    }
    e.imbe_quiet_s16 = 0x6D04AF5Du;
    e.provoice_quiet_s16 = 0xDBC888BCu;
    e.imbe_tone_s16 = 0x50C5D400u;
    if (fft_lanes == 8) {
        golden_expect_eight_lanes(&e);
    }
    return e;
}

/** @return The lanes of the 256-point FFT on this CPU, or 0 without memory for its plan. */
static int
measured_fft_lanes(void) {
    mbe_fft_plan* plan = mbe_fft_plan_alloc();
    const int lanes = plan != NULL ? mbe_fft_plan_lanes(plan) : 0;
    mbe_fft_plan_free(plan);
    return lanes;
}

static int
float_bits_equal(float a, float b) {
    uint32_t a_bits;
    uint32_t b_bits;
    memcpy(&a_bits, &a, sizeof(a_bits));
    memcpy(&b_bits, &b, sizeof(b_bits));
    return a_bits == b_bits;
}

/**
 * @brief Check one voice-only AMBE sequence: determinism, energy, and (strict builds) exact hashes.
 * @return 0 on success, 1 on failure.
 */
static int
check_ambe_sequence(const char* name, const struct golden_ambe_codec* codec, uint32_t seed, uint32_t exp_f32,
                    uint32_t exp_s16) {
    struct golden_hashes first;
    struct golden_hashes second;

    if (golden_hash_ambe_voice_sequence(codec, seed, &first) != 0
        || golden_hash_ambe_voice_sequence(codec, seed, &second) != 0) {
        fprintf(stderr, "%s: sequence decode failed\n", name);
        return 1;
    }
    if (first.f32 != second.f32 || first.s16 != second.s16) {
        fprintf(stderr, "%s: determinism failure across runs\n", name);
        return 1;
    }
    double mean_sq = first.sumsq / (double)(GOLDEN_AMBE_FRAMES * 160);
    if (!(mean_sq > 1e-6 && mean_sq < 1e8)) {
        fprintf(stderr, "%s: sanity: mean square out of range: %g\n", name, mean_sq);
        return 1;
    }
    if (GOLDEN_AMBE_STRICT && (first.f32 != exp_f32 || first.s16 != exp_s16)) {
        fprintf(stderr, "%s: hash mismatch: f32 got=0x%08X exp=0x%08X, s16 got=0x%08X exp=0x%08X\n", name,
                (unsigned)first.f32, (unsigned)exp_f32, (unsigned)first.s16, (unsigned)exp_s16);
        return 1;
    }
    return 0;
}

/*
 * Each D-STAR sequence's transition window (golden_dstar_window_rms(): the
 * tone frames after unvoiced speech, the null frame after speech, the voiced
 * frame after the tone from its sample 80), its RMS per 20 samples on 71dfaeb's
 * scalar Debug build, with tones and without (NOTONES); the voiced frame's
 * after the tone, with tones, on the scalar Debug build of the library since
 * its exit continues the tone's train (2.6.14: the pulses move, the blocks'
 * levels by -4.3% to +3.0% against 71dfaeb's, the window's mean square by
 * -2.4%). Every build compares
 * the window with it, the hashes' builds too: within 1e-4 of the block's level
 * plus 0.01 (on the float scale, 0.07 of an int16 step). Over eleven builds of
 * 71dfaeb (Debug, NOTONES, SIMD Debug with each kernel, dev-release and its
 * NOTONES twin, GCC's plain Release configure, the two Clang fast-math LTO
 * builds, 32-bit Release and Debug) the largest difference was 4.2e-6 of a
 * block's level (Clang fast-math LTO). The limit of what these sequences
 * check: exact hashes only in the strict builds (GOLDEN_AMBE_STRICT), which CI
 * compares by bits; elsewhere repeatability, and this block RMS of the float
 * windows against 71dfaeb, which cannot see a polarity flip, a shift within a
 * block, or a fault on the 16-bit path alone (nor a change outside the
 * windows). The behaviour of a b0 124 frame after a tone or the repeat limit
 * itself is covered in every build by test_ambe2400_frame_types, against
 * independent renderings.
 */
static const double golden_dstar_tone_window[2][GOLDEN_DSTAR_BLOCKS_MAX] = {
    {2.890533678e+03, 2.447612457e+03, 1.705222761e+03, 6.340260462e+02, 3.283115233e+02, 3.283115291e+02,
     3.283115279e+02, 3.283115315e+02, 3.283115407e+02, 3.283115226e+02, 3.283115230e+02, 3.283115375e+02,
     3.283115366e+02, 3.283115311e+02, 3.283115456e+02, 3.283115350e+02, 3.283115192e+02, 3.283115353e+02,
     3.283115394e+02, 3.283115347e+02, 3.283115422e+02, 3.283115461e+02, 3.283115324e+02, 3.283115291e+02},
    /* NOTONES */
    {2.891379722e+03, 2.443304343e+03, 1.685870937e+03, 5.678557900e+02},
};
static const double golden_dstar_null_window[8] = {3.101261552e+03, 3.066630611e+03, 3.164270618e+03, 2.978764464e+03,
                                                   2.713354045e+03, 1.911531442e+03, 1.320816255e+03, 5.245265911e+02};
static const double golden_dstar_voice_window[2][4] = {
    {2.964466710e+03, 2.878389635e+03, 3.008868137e+03, 3.119543817e+03},
    /* NOTONES */
    {2.877725736e+03, 3.006608521e+03, 3.108151110e+03, 3.122854103e+03},
};

/** The reference window of a sequence and its block count. */
static const double*
golden_dstar_reference(enum golden_dstar_transition which, int* blocks) {
    switch (which) {
        case GOLDEN_DSTAR_TONE_AFTER_UNVOICED: *blocks = GOLDEN_DSTAR_BLOCKS_MAX;
#ifdef MBELIB_TEST_NOTONES
            return golden_dstar_tone_window[1];
#else
            return golden_dstar_tone_window[0];
#endif
        case GOLDEN_DSTAR_NULL_AFTER_SPEECH: *blocks = 8; return golden_dstar_null_window;
        default: *blocks = 4;
#ifdef MBELIB_TEST_NOTONES
            return golden_dstar_voice_window[1];
#else
            return golden_dstar_voice_window[0];
#endif
    }
}

/** @return 0 if the window matches the reference within the tolerance, 1 otherwise. */
static int
check_dstar_window(enum golden_dstar_transition which, const char* name) {
    double rms[GOLDEN_DSTAR_BLOCKS_MAX];
    int blocks = 0, want_blocks = 0;
    const double* want = golden_dstar_reference(which, &want_blocks);
    if (golden_dstar_window_rms(which, rms, &blocks) != 0 || blocks != want_blocks) {
        fprintf(stderr, "%s: window decode failed\n", name);
        return 1;
    }
    for (int b = 0; b < blocks; ++b) {
        /* NaN fails the comparison too. */
        if (!(fabs(rms[b] - want[b]) <= 1e-4 * want[b] + 0.01)) {
            fprintf(stderr, "%s: window block %d RMS %.9e, reference %.9e\n", name, b, rms[b], want[b]);
            return 1;
        }
    }
    return 0;
}

/**
 * @brief Check one D-STAR transition sequence (golden_sequences.h): determinism,
 *        energy, and (strict builds, as the AMBE sequences) exact hashes, taken
 *        from the library before the rules of a b0 124 frame after a tone or the
 *        repeat limit (71dfaeb), which these paths do not reach.
 * @return 0 on success, 1 on failure.
 */
static int
check_dstar_transition(enum golden_dstar_transition which, const char* name, uint32_t exp_f32, uint32_t exp_s16) {
    struct golden_hashes first;
    struct golden_hashes second;

    if (golden_hash_dstar_transition(which, &first) != 0 || golden_hash_dstar_transition(which, &second) != 0) {
        fprintf(stderr, "%s: sequence decode failed\n", name);
        return 1;
    }
    if (first.f32 != second.f32 || first.s16 != second.s16) {
        fprintf(stderr, "%s: determinism failure across runs\n", name);
        return 1;
    }
    if (!(first.sumsq > 1e-3 && first.sumsq < 1e12)) {
        fprintf(stderr, "%s: sanity: energy out of range: %g\n", name, first.sumsq);
        return 1;
    }
    if (GOLDEN_AMBE_STRICT && (first.f32 != exp_f32 || first.s16 != exp_s16)) {
        fprintf(stderr, "%s: hash mismatch: f32 got=0x%08X exp=0x%08X, s16 got=0x%08X exp=0x%08X\n", name,
                (unsigned)first.f32, (unsigned)exp_f32, (unsigned)first.s16, (unsigned)exp_s16);
        return 1;
    }
    return check_dstar_window(which, name);
}

/** Which P25 hashes a build checks (check_imbe_sequence()). */
struct golden_imbe_strict {
    int f32;            /**< GOLDEN_AMBE_STRICT */
    int s16;            /**< GOLDEN_IMBE_STRICT_INT16 */
    int libm_known;     /**< GOLDEN_P25_LIBM_KNOWN */
    int p25_libm_exact; /**< GOLDEN_P25_LIBM_KNOWN and a measured evaluation method of 0 or 2 */
};

/**
 * @brief Check one P25 voice sequence (golden_hash_imbe_voice_sequence()): determinism, energy, and (strict builds)
 *        exact hashes.
 * @param strict which hashes this build checks, passed in as values: MSVC warns (C4100, C4189) about a parameter or
 *        local whose only use a constant condition removes, and the GOLDEN_* conditions are 0 there.
 * @return 0 on success, 1 on failure.
 */
static int
check_imbe_sequence(const char* name, uint32_t seed, int quiet, int provoice, uint32_t exp_f32, uint32_t exp_s16,
                    const struct golden_imbe_strict* strict) {
    /* Zero-initialised: MSVC (C4701) cannot see that the || short-circuit
     * leaves second unread when the first decode fails. */
    struct golden_hashes first = {0};
    struct golden_hashes second = {0};

    /* quiet < 0: the sequence with a call-progress tone (golden_hash_imbe_tone_sequence()). */
    if ((quiet < 0)
            ? (golden_hash_imbe_tone_sequence(seed, &first) != 0 || golden_hash_imbe_tone_sequence(seed, &second) != 0)
            : (golden_hash_imbe_voice_sequence(seed, quiet, provoice, &first) != 0
               || golden_hash_imbe_voice_sequence(seed, quiet, provoice, &second) != 0)) {
        fprintf(stderr, "%s: sequence decode failed\n", name);
        return 1;
    }
    if (first.f32 != second.f32 || first.s16 != second.s16) {
        fprintf(stderr, "%s: determinism failure across runs\n", name);
        return 1;
    }
    double mean_sq = first.sumsq / (double)(GOLDEN_IMBE_FRAMES * 160);
    if (!(mean_sq > 1e-9 && mean_sq < 1e8)) {
        fprintf(stderr, "%s: sanity: mean square out of range: %g\n", name, mean_sq);
        return 1;
    }
    /* The P25 sequences need glibc and a measured method (0 or 2); ProVoice, which renders through the same
     * libm-dependent synthesis, glibc, and keeps its conditions otherwise. */
    const int p25_exact = provoice ? strict->libm_known : strict->p25_libm_exact;
    if ((strict->f32 && p25_exact && first.f32 != exp_f32) || (strict->s16 && p25_exact && first.s16 != exp_s16)) {
        fprintf(stderr, "%s: hash mismatch: f32 got=0x%08X exp=0x%08X, s16 got=0x%08X exp=0x%08X\n", name,
                (unsigned)first.f32, (unsigned)exp_f32, (unsigned)first.s16, (unsigned)exp_s16);
        return 1;
    }
    return 0;
}

/**
 * @brief Check the late-pulse sequences (golden_sequences.h, #231): determinism, energy, and exact hashes, the D-STAR
 *        one where the AMBE sequences are exact (its hashes the library's with the rules of the late pulses), the
 *        P25 ones where the P25 sequences are (their hashes ae52647's: the rules act in D-STAR's rendering alone).
 * @return 0 on success, 1 on failure.
 */
static int
check_late_pulse_sequences(const struct golden_ambe_expect* e, const struct golden_imbe_strict* strict) {
    for (int k = 0; k < 3; ++k) {
        const char* name = (k == 0) ? "dstar-late-pulse" : ((k == 1) ? "imbe-late-follower" : "imbe-late-lost");
        struct golden_hashes first = {0};
        struct golden_hashes second = {0};
        const int failed =
            (k == 0)
                ? (golden_hash_dstar_late_pulse(&first) != 0 || golden_hash_dstar_late_pulse(&second) != 0)
                : (golden_hash_imbe_late_pulse(k - 1, &first) != 0 || golden_hash_imbe_late_pulse(k - 1, &second) != 0);
        if (failed) {
            fprintf(stderr, "%s: sequence decode failed\n", name);
            return 1;
        }
        if (first.f32 != second.f32 || first.s16 != second.s16) {
            fprintf(stderr, "%s: determinism failure across runs\n", name);
            return 1;
        }
        if (!(first.sumsq > 1e-3 && first.sumsq < 1e12)) {
            fprintf(stderr, "%s: sanity: energy out of range: %g\n", name, first.sumsq);
            return 1;
        }
        const uint32_t exp_f32 = (k == 0) ? e->dstar_late_f32 : e->imbe_late_f32[k - 1];
        const uint32_t exp_s16 = (k == 0) ? e->dstar_late_s16 : e->imbe_late_s16[k - 1];
        const int f32_exact = (k == 0) ? strict->f32 : (strict->f32 && strict->p25_libm_exact);
        const int s16_exact = (k == 0) ? strict->f32 : (strict->s16 && strict->p25_libm_exact);
        if ((f32_exact && first.f32 != exp_f32) || (s16_exact && first.s16 != exp_s16)) {
            fprintf(stderr, "%s: hash mismatch: f32 got=0x%08X exp=0x%08X, s16 got=0x%08X exp=0x%08X\n", name,
                    (unsigned)first.f32, (unsigned)exp_f32, (unsigned)first.s16, (unsigned)exp_s16);
            return 1;
        }
    }
    return 0;
}

/** Exit status of a test whose ISA this build or CPU cannot run (CTest SKIP_RETURN_CODE). */
#define GOLDEN_SKIP 77

/**
 * @brief Select the kernel ISA from argv: [auto|sse2|avx2] [--require].
 * @return 0 when selected, GOLDEN_SKIP when unavailable (1 with --require), 2 on a usage error.
 */
static int
select_isa(int argc, char** argv) {
    int isa = MBE_CPU_ISA_AUTO;
    int require = 0;
    for (int i = 1; i < argc; ++i) {
        if (strcmp(argv[i], "--require") == 0) {
            require = 1;
        } else if (strcmp(argv[i], "sse2") == 0) {
            isa = MBE_CPU_ISA_SSE2;
        } else if (strcmp(argv[i], "avx2") == 0) {
            isa = MBE_CPU_ISA_AVX2;
        } else if (strcmp(argv[i], "auto") != 0) {
            fprintf(stderr, "usage: %s [auto|sse2|avx2] [--require]\n", argv[0]);
            return 2;
        }
    }
    if (mbe_cpu_select_isa(isa) != 0) {
        fprintf(stderr, "requested kernel ISA unavailable (dispatch %s, CPU AVX2 %s, active ISA %d)\n",
                mbe_cpu_dispatch_enabled() ? "on" : "off", mbe_cpu_has_avx2() ? "yes" : "no", mbe_cpu_isa());
        return require ? 1 : GOLDEN_SKIP;
    }
    return 0;
}

/**
 * @brief Test entry: determinism + arch-specific exactness or sanity checks.
 */
int
main(int argc, char** argv) {
    int status = select_isa(argc, argv);
    if (status != 0) {
        return status;
    }
    const int isa = mbe_cpu_isa();
    printf("kernel ISA %d (dispatch %s)\n", isa, mbe_cpu_dispatch_enabled() ? "on" : "off");
    const int method = measured_eval_method();
    printf("evaluation method %d (measured)\n", method);
    const int fft_lanes = measured_fft_lanes();
    printf("FFT lanes %d\n", fft_lanes);
    if (fft_lanes == 0) {
        fprintf(stderr, "no memory for the FFT plan\n");
        return 1;
    }
    const struct golden_ambe_expect ambe = golden_ambe_expected(isa, method, fft_lanes);
    const struct golden_imbe_strict imbe_strict = {GOLDEN_AMBE_STRICT, GOLDEN_IMBE_STRICT_INT16, GOLDEN_P25_LIBM_KNOWN,
                                                   GOLDEN_P25_LIBM_KNOWN && (method == 0 || method == 2)};
    if (check_ambe_sequence("ambe2450", &golden_ambe2450_codec, GOLDEN_AMBE2450_SEED, ambe.ambe2450_f32,
                            ambe.ambe2450_s16)
        || check_ambe_sequence("ambe2400", &golden_ambe2400_codec, GOLDEN_AMBE2400_SEED, ambe.ambe2400_f32,
                               ambe.ambe2400_s16)
        || check_imbe_sequence("imbe-loud", GOLDEN_IMBE_LOUD_SEED, 0, 0, ambe.imbe_loud_f32, ambe.imbe_loud_s16,
                               &imbe_strict)
        || check_imbe_sequence("imbe-quiet", GOLDEN_IMBE_QUIET_SEED, 1, 0, ambe.imbe_quiet_f32, ambe.imbe_quiet_s16,
                               &imbe_strict)
        || check_imbe_sequence("provoice-quiet", GOLDEN_IMBE_QUIET_SEED, 1, 1, ambe.provoice_quiet_f32,
                               ambe.provoice_quiet_s16, &imbe_strict)
        || check_imbe_sequence("imbe-tone", GOLDEN_IMBE_TONE_SEED, -1, 0, ambe.imbe_tone_f32, ambe.imbe_tone_s16,
                               &imbe_strict)
        || check_dstar_transition(GOLDEN_DSTAR_TONE_AFTER_UNVOICED, "dstar-tone-after-unvoiced",
                                  ambe.dstar_f32[GOLDEN_DSTAR_TONE_AFTER_UNVOICED],
                                  ambe.dstar_s16[GOLDEN_DSTAR_TONE_AFTER_UNVOICED])
        || check_dstar_transition(GOLDEN_DSTAR_NULL_AFTER_SPEECH, "dstar-null-after-speech",
                                  ambe.dstar_f32[GOLDEN_DSTAR_NULL_AFTER_SPEECH],
                                  ambe.dstar_s16[GOLDEN_DSTAR_NULL_AFTER_SPEECH])
        || check_dstar_transition(GOLDEN_DSTAR_VOICE_AFTER_TONE, "dstar-voice-after-tone",
                                  ambe.dstar_f32[GOLDEN_DSTAR_VOICE_AFTER_TONE],
                                  ambe.dstar_s16[GOLDEN_DSTAR_VOICE_AFTER_TONE])
        || check_late_pulse_sequences(&ambe, &imbe_strict)) {
        return 1;
    }

    /*
     * On x86/x64, keep exact golden hashes in strict mode. Float-domain
     * synthesis is deterministic per build mode, but SIMD and scalar can differ
     * due to floating-point accumulation order.
     * On other arches (e.g., AArch64/NEON), rounding order can differ; we use
     * determinism and sanity checks so CI remains green.
     */
    /* Regenerated harmonic phase, the shared spec-exact WOLA window, the
     * output high-pass phase and voiced/unvoiced render gains, and an in-band
     * fixture (golden_fill_single_frame: L * w0 < pi). */
#if (defined(MBE_ARCH_X86_64) || defined(MBE_ARCH_X86_32)) && defined(GOLDEN_FLOAT_EXACT)
    uint32_t x86_expected_f32 = 0xDDD283CAu; /* scalar */
    if (isa == MBE_CPU_ISA_AVX2) {
        x86_expected_f32 = 0x7F0B1440u;
    } else if (isa == MBE_CPU_ISA_SSE2) {
        x86_expected_f32 = 0x00280DA8u;
    }
#endif
#if (defined(MBE_ARCH_X86_64) || defined(MBE_ARCH_X86_32)) && defined(MBELIB_TEST_STRICT_INT16)
    const uint32_t X86_S16_FNV1A = 0x3EC7146Du;
#endif

    float out_f[160];
    short out_s[160];
    mbe_parms cur, prev;

    mbe_setThreadRngSeed(0xC0FFEEu);
    golden_fill_single_frame(&cur, &prev);
    /* First run */
    mbe_synthesizeSpeechf(out_f, &cur, &prev);
    uint32_t hf1 = golden_fnv1a32(out_f, sizeof(out_f));
    mbe_floattoshort(out_f, out_s);
    uint32_t hs1 = golden_fnv1a32(out_s, sizeof(out_s));
    (void)hf1; /* Hash computed for potential debug/regression use */
    (void)hs1;

    /* Determinism check: same seed/params produce identical output */
    float out_f2[160];
    short out_s2[160];
    mbe_setThreadRngSeed(0xC0FFEEu);
    golden_fill_single_frame(&cur, &prev);
    mbe_synthesizeSpeechf(out_f2, &cur, &prev);
    for (int i = 0; i < 160; ++i) {
        if (!float_bits_equal(out_f[i], out_f2[i])) {
            fprintf(stderr, "determinism failure: float sample %d differs across runs\n", i);
            return 1;
        }
    }
    mbe_floattoshort(out_f2, out_s2);
    if (memcmp(out_s, out_s2, sizeof(out_s)) != 0) {
        fprintf(stderr, "determinism failure: int16 buffers differ across runs\n");
        return 1;
    }

    /* Arch-specific exactness or sanity checks */
#if defined(MBE_ARCH_X86_64) || defined(MBE_ARCH_X86_32)
    /*
     * On x86, exact float hash can differ under aggressive FP opts. In Debug
     * or when explicitly requested, enforce exact float hash. Otherwise, use
     * sanity bounds for float but always enforce exact int16 hash.
     */
#if defined(GOLDEN_FLOAT_EXACT)
    if (hf1 != x86_expected_f32) {
        fprintf(stderr, "x86 float hash mismatch: got=0x%08X exp=0x%08X\n", (unsigned)hf1, (unsigned)x86_expected_f32);
        return 1;
    }
#else
    /* Float sanity bounds on x86 when strict disabled */
    double sumsq_f = 0.0, maxabs_f = 0.0;
    for (int i = 0; i < 160; ++i) {
        double v = out_f[i];
        double a = v < 0 ? -v : v;
        sumsq_f += v * v;
        if (a > maxabs_f) {
            maxabs_f = a;
        }
    }
    double rms_f = sumsq_f / 160.0;
    if (!(rms_f > 1e-6 && rms_f < 1e+2)) {
        fprintf(stderr, "sanity: float rms out of range: %g\n", rms_f);
        return 1;
    }
    if (!(maxabs_f < 2e4)) {
        fprintf(stderr, "sanity: float maxabs too large: %g\n", maxabs_f);
        return 1;
    }
#endif
    /* int16: strict in Debug or when requested; else sanity */
#ifdef MBELIB_TEST_STRICT_INT16
    if (hs1 != X86_S16_FNV1A) {
        fprintf(stderr, "x86 int16 hash mismatch: got=0x%08X exp=0x%08X\n", (unsigned)hs1, (unsigned)X86_S16_FNV1A);
        return 1;
    }
#else
    int maxabs_s = 0;
    for (int i = 0; i < 160; ++i) {
        int v = out_s[i];
        int a = v < 0 ? -v : v;
        if (a > maxabs_s) {
            maxabs_s = a;
        }
    }
    if (!(maxabs_s < 32000)) {
        fprintf(stderr, "sanity: int16 maxabs too large: %d\n", maxabs_s);
        return 1;
    }
#endif
#else
    /* Sanity bounds for non-x86: ensure energy and dynamic range look right */
    double sumsq_f = 0.0, maxabs_f = 0.0;
    for (int i = 0; i < 160; ++i) {
        double v = out_f[i];
        double a = v < 0 ? -v : v;
        sumsq_f += v * v;
        if (a > maxabs_f) {
            maxabs_f = a;
        }
    }
    double rms_f = sumsq_f / 160.0;
    if (!(rms_f > 1e-6 && rms_f < 1e+2)) { /* absurd values guard */
        fprintf(stderr, "sanity: float rms out of range: %g\n", rms_f);
        return 1;
    }
    if (!(maxabs_f < 2e4)) { /* must be far below clipped 32760/again */
        fprintf(stderr, "sanity: float maxabs too large: %g\n", maxabs_f);
        return 1;
    }
    /* int16 bounds */
    int maxabs_s = 0;
    for (int i = 0; i < 160; ++i) {
        int v = out_s[i];
        int a = v < 0 ? -v : v;
        if (a > maxabs_s) {
            maxabs_s = a;
        }
    }
    if (!(maxabs_s < 32000)) {
        fprintf(stderr, "sanity: int16 maxabs too large: %d\n", maxabs_s);
        return 1;
    }
#endif
    return 0;
}
