// SPDX-License-Identifier: GPL-2.0-or-later
/*
 * Copyright (C) 2025 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 */

/**
 * @file
 * @brief Utility: generate golden FNV-1a hashes for deterministic synthesis.
 *
 * Usage: gen_golden [auto|sse2|avx2]. The argument selects the kernel ISA of a
 * build with run-time AVX2 dispatch (default auto: the CPU probe's choice); a
 * build without dispatch accepts only its own ISA.
 */

#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "golden_sequences.h"
#include "mbe_cpu.h"
#include "mbe_unvoiced_fft.h"
#include "mbelib-neo/mbelib.h"

static const char*
isa_name(int isa) {
    switch (isa) {
        case MBE_CPU_ISA_SCALAR: return "scalar";
        case MBE_CPU_ISA_SSE2: return "sse2";
        case MBE_CPU_ISA_AVX2: return "avx2";
        case MBE_CPU_ISA_NEON: return "neon";
        default: return "unknown";
    }
}

/**
 * @brief Program entry: prints the kernel ISA and the float and int16 golden hashes to stdout.
 */
int
main(int argc, char** argv) {
    int isa = MBE_CPU_ISA_AUTO;
    if (argc > 2
        || (argc == 2 && strcmp(argv[1], "auto") != 0 && strcmp(argv[1], "sse2") != 0
            && strcmp(argv[1], "avx2") != 0)) {
        fprintf(stderr, "usage: %s [auto|sse2|avx2]\n", argv[0]);
        return 2;
    }
    if (argc == 2 && strcmp(argv[1], "sse2") == 0) {
        isa = MBE_CPU_ISA_SSE2;
    } else if (argc == 2 && strcmp(argv[1], "avx2") == 0) {
        isa = MBE_CPU_ISA_AVX2;
    }
    if (mbe_cpu_select_isa(isa) != 0) {
        fprintf(stderr, "%s: this build or CPU cannot run the %s kernels\n", argv[0], argv[1]);
        return 1;
    }
    printf("ISA=%s\n", isa_name(mbe_cpu_isa()));
    mbe_fft_plan* plan = mbe_fft_plan_alloc();
    if (plan == NULL) {
        fprintf(stderr, "no memory for the FFT plan\n");
        return 1;
    }
    printf("FFT_LANES=%d\n", mbe_fft_plan_lanes(plan));
    mbe_fft_plan_free(plan);

    float out_f[160];
    short out_s[160];
    mbe_parms cur, prev;

    mbe_setThreadRngSeed(0xC0FFEEu);
    golden_fill_single_frame(&cur, &prev);
    mbe_synthesizeSpeechf(out_f, &cur, &prev);

    // Hash float bytes and also short bytes after conversion
    uint32_t hf = golden_fnv1a32(out_f, sizeof(out_f));
    mbe_floattoshort(out_f, out_s);
    uint32_t hs = golden_fnv1a32(out_s, sizeof(out_s));

    printf("GOLDEN_F32_FNV1A=0x%08X\n", (unsigned)hf);
    printf("GOLDEN_S16_FNV1A=0x%08X\n", (unsigned)hs);

    // Error-free voice-only AMBE sequences (see tests/golden_sequences.h)
    struct golden_hashes ambe2450;
    struct golden_hashes ambe2400;
    if (golden_hash_ambe_voice_sequence(&golden_ambe2450_codec, GOLDEN_AMBE2450_SEED, &ambe2450) != 0
        || golden_hash_ambe_voice_sequence(&golden_ambe2400_codec, GOLDEN_AMBE2400_SEED, &ambe2400) != 0) {
        fprintf(stderr, "AMBE golden sequence decode failed\n");
        return 1;
    }
    printf("GOLDEN_AMBE2450_F32_FNV1A=0x%08X\n", (unsigned)ambe2450.f32);
    printf("GOLDEN_AMBE2450_S16_FNV1A=0x%08X\n", (unsigned)ambe2450.s16);
    printf("GOLDEN_AMBE2400_F32_FNV1A=0x%08X\n", (unsigned)ambe2400.f32);
    printf("GOLDEN_AMBE2400_S16_FNV1A=0x%08X\n", (unsigned)ambe2400.s16);

    // P25 voice sequences, loud and quiet, and the quiet one tagged as ProVoice
    struct golden_hashes imbe_loud;
    struct golden_hashes imbe_quiet;
    struct golden_hashes provoice_quiet;
    if (golden_hash_imbe_voice_sequence(GOLDEN_IMBE_LOUD_SEED, 0, 0, &imbe_loud) != 0
        || golden_hash_imbe_voice_sequence(GOLDEN_IMBE_QUIET_SEED, 1, 0, &imbe_quiet) != 0
        || golden_hash_imbe_voice_sequence(GOLDEN_IMBE_QUIET_SEED, 1, 1, &provoice_quiet) != 0) {
        fprintf(stderr, "IMBE golden sequence decode failed\n");
        return 1;
    }
    printf("GOLDEN_IMBE_LOUD_F32_FNV1A=0x%08X\n", (unsigned)imbe_loud.f32);
    printf("GOLDEN_IMBE_LOUD_S16_FNV1A=0x%08X\n", (unsigned)imbe_loud.s16);
    printf("GOLDEN_IMBE_QUIET_F32_FNV1A=0x%08X\n", (unsigned)imbe_quiet.f32);
    printf("GOLDEN_IMBE_QUIET_S16_FNV1A=0x%08X\n", (unsigned)imbe_quiet.s16);
    printf("GOLDEN_PROVOICE_QUIET_F32_FNV1A=0x%08X\n", (unsigned)provoice_quiet.f32);
    printf("GOLDEN_PROVOICE_QUIET_S16_FNV1A=0x%08X\n", (unsigned)provoice_quiet.s16);

    // P25 voice with a call-progress tone at a neighbouring code of its group, under the quiet-frame gain
    struct golden_hashes imbe_tone;
    if (golden_hash_imbe_tone_sequence(GOLDEN_IMBE_TONE_SEED, &imbe_tone) != 0) {
        fprintf(stderr, "IMBE tone golden sequence decode failed\n");
        return 1;
    }
    printf("GOLDEN_IMBE_TONE_F32_FNV1A=0x%08X\n", (unsigned)imbe_tone.f32);
    printf("GOLDEN_IMBE_TONE_S16_FNV1A=0x%08X\n", (unsigned)imbe_tone.s16);

    // Streams around the pulsed state's late pulses (see tests/golden_sequences.h)
    struct golden_hashes late;
    if (golden_hash_dstar_late_pulse(&late) != 0) {
        fprintf(stderr, "D-STAR late-pulse golden sequence decode failed\n");
        return 1;
    }
    printf("GOLDEN_DSTAR_LATE_PULSE_F32_FNV1A=0x%08X\n", (unsigned)late.f32);
    printf("GOLDEN_DSTAR_LATE_PULSE_S16_FNV1A=0x%08X\n", (unsigned)late.s16);
    for (int lost = 0; lost < 2; ++lost) {
        if (golden_hash_imbe_late_pulse(lost, &late) != 0) {
            fprintf(stderr, "P25 late-pulse golden sequence decode failed\n");
            return 1;
        }
        printf("GOLDEN_IMBE_LATE_%s_F32_FNV1A=0x%08X\n", lost ? "LOST" : "FOLLOWER", (unsigned)late.f32);
        printf("GOLDEN_IMBE_LATE_%s_S16_FNV1A=0x%08X\n", lost ? "LOST" : "FOLLOWER", (unsigned)late.s16);
    }

    // D-STAR transitions around a b0 124 frame's rules (see tests/golden_sequences.h)
    static const char* const names[GOLDEN_DSTAR_TRANSITIONS] = {"TONE_AFTER_UNVOICED", "NULL_AFTER_SPEECH",
                                                                "VOICE_AFTER_TONE"};
    for (int k = 0; k < GOLDEN_DSTAR_TRANSITIONS; ++k) {
        struct golden_hashes h;
        if (golden_hash_dstar_transition((enum golden_dstar_transition)k, &h) != 0) {
            fprintf(stderr, "D-STAR transition golden sequence decode failed\n");
            return 1;
        }
        printf("GOLDEN_DSTAR_%s_F32_FNV1A=0x%08X\n", names[k], (unsigned)h.f32);
        printf("GOLDEN_DSTAR_%s_S16_FNV1A=0x%08X\n", names[k], (unsigned)h.s16);
        double rms[GOLDEN_DSTAR_BLOCKS_MAX];
        int blocks = 0;
        if (golden_dstar_window_rms((enum golden_dstar_transition)k, rms, &blocks) != 0) {
            fprintf(stderr, "D-STAR transition window decode failed\n");
            return 1;
        }
        printf("GOLDEN_DSTAR_%s_WINDOW_RMS=", names[k]);
        for (int b = 0; b < blocks; ++b) {
            printf("%s%.9e", b ? "," : "", rms[b]);
        }
        printf("\n");
    }
    return 0;
}
