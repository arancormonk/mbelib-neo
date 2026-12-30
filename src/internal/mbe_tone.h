// SPDX-License-Identifier: GPL-2.0-or-later AND ISC
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 *
 * D-STAR tone volume bits from mbelib (https://github.com/szechyjs/mbelib), ISC license:
 * Copyright (C) 2010 mbelib Author
 * GPG Key ID: 0xEA5EFE2C (9E7A 5527 9CDC EBF7 BF1B  D772 4F98 E863 EA5E FE2C)
 * Permission notice and disclaimer: docs/upstream-mbelib-attribution.md
 */

#ifndef MBELIB_NEO_INTERNAL_MBE_TONE_H
#define MBELIB_NEO_INTERNAL_MBE_TONE_H

/*
 * Nominal tone frequencies from TIA-102.BABA-1, clause 7.2, Table 9 ("Half-Rate Vocoder: Supported Tone Signals").
 *
 * Indices 5 to 122 are single frequencies of 31.25 Hz times the index, so they are computed. Indices 128 to 163 are the
 * tones of two frequencies: dual_hz holds one {Frequency 1, Frequency 2} pair in Hz for each, in index order from 128,
 * four to a line. Frequency 1 is the higher of the two in every row of the table.
 *
 * Returns 1 for a tone with a frequency. For any other index, the zero-amplitude index 255 included, both outputs are 0
 * and the return value is 0.
 */
static inline int
mbe_tone_lookup_freqs(int tone_id, float* freq1, float* freq2) {
    static const short dual_hz[36][2] = {
        {1336, 941}, {1209, 697}, {1336, 697}, {1477, 697}, /* 128-131: DTMF 0 1 2 3 */
        {1209, 770}, {1336, 770}, {1477, 770}, {1209, 852}, /* 132-135: DTMF 4 5 6 7 */
        {1336, 852}, {1477, 852}, {1633, 697}, {1633, 770}, /* 136-139: DTMF 8 9 A B */
        {1633, 852}, {1633, 941}, {1209, 941}, {1477, 941}, /* 140-143: DTMF C D * # */
        {1162, 820}, {1052, 606}, {1162, 606}, {1279, 606}, /* 144-147: KNOX 0 1 2 3 */
        {1052, 672}, {1162, 672}, {1279, 672}, {1052, 743}, /* 148-151: KNOX 4 5 6 7 */
        {1162, 743}, {1279, 743}, {1430, 606}, {1430, 672}, /* 152-155: KNOX 8 9 A B */
        {1430, 743}, {1430, 820}, {1052, 820}, {1279, 820}, /* 156-159: KNOX C D * # */
        {440, 350},  {480, 440},  {620, 480},  {490, 350},  /* 160-163: call progress */
    };

    if (tone_id >= 5 && tone_id <= 122) {
        *freq1 = 31.25f * (float)tone_id;
        *freq2 = *freq1;
        return 1;
    }
    if (tone_id >= 128 && tone_id <= 163) {
        *freq1 = (float)dual_hz[tone_id - 128][0];
        *freq2 = (float)dual_hz[tone_id - 128][1];
        return 1;
    }
    *freq1 = 0.0f;
    *freq2 = 0.0f;
    return 0;
}

/*
 * D-STAR tone index to frequencies. Single tones share AMBE+2's indices.
 * DTMF is 128 + 4 * column + row (rows 697..941 Hz, columns 1209..1633 Hz),
 * and 144..147 are AMBE+2's call-progress tones 160..163; DVSI's D-STAR
 * encoder sends KNOX tones as voice. Established from the tones DVSI's
 * AMBE-3000 plays for its D-STAR tone vectors.
 */
static inline int
mbe_tone_lookup_dstar_freqs(int tone_id, float* freq1, float* freq2) {
    static const float rows[4] = {697.0f, 770.0f, 852.0f, 941.0f};
    static const float columns[4] = {1209.0f, 1336.0f, 1477.0f, 1633.0f};
    if ((tone_id >= 128) && (tone_id <= 143)) {
        *freq1 = rows[(tone_id - 128) & 3];
        *freq2 = columns[(tone_id - 128) >> 2];
        return 1;
    }
    if ((tone_id >= 144) && (tone_id <= 147)) {
        return mbe_tone_lookup_freqs(tone_id + 16, freq1, freq2);
    }
    return (tone_id <= 122) && mbe_tone_lookup_freqs(tone_id, freq1, freq2);
}

/*
 * The frequencies DVSI's decoders play for a tone frame, which are not Table
 * 9's nominal ones: DVSI's AMBE-3000 plays a tone through its voiced
 * synthesizer as a model of one or two harmonics of a fundamental, the tone
 * frame parameters of TIA-102.BABA-1 Annex J (f0, l1, l2 per tone index; clause
 * 8 turns a tone frame into such a model). The 36 dual-tone fundamentals were
 * measured on DVSI's rate-33 decodes of its tone vectors, where they lie on a
 * grid of 2^-19 cycle per sample to 0.003 of a step; D-STAR has 20 of them (16
 * DTMF and 4 call-progress indices, no KNOX ones), and its decodes give the
 * same 20 values. Below, a component's frequency is counted in those steps:
 * Annex J's f0 on that grid, round(f0 * 2^19 / 8000), for 34 of the 36 dual
 * tones; IDs 145 and 147 are DVSI's own (9883 = 150.80 Hz and 5667 = 86.47 Hz,
 * where the text prints 150.89 and 86.5). So DTMF "1" (ID 129) plays 693.909 +
 * 1214.340 Hz, where Table 9 has 697 + 1209.
 */
#define MBE_TONE_GRID_BITS 19

struct mbe_tone_harmonics {
    unsigned short f0; /* fundamental, in 2^-19 cycle per sample */
    unsigned char l1;  /* the lower component's harmonic number */
    unsigned char l2;  /* the upper component's */
};

/*
 * The played components of an AMBE+2 tone ID, in 2^-19 cycle per sample,
 * `upper` and `lower` (equal for a single tone); 0 for an ID with no tone.
 * Dual tones (128..163): l2 f0 and l1 f0 of the table. Single tones (5..122)
 * follow a rule of their own, not Annex J's harmonic numbers: harmonic
 * l = ID / 16 + 1 of the fundamental floor(2048 ID / l), so that the
 * fundamental stays under 500 Hz, within 0.1 Hz of the nominal 31.25 ID. DVSI's
 * decodes (nine runs of 17 frames per ID in alert and dtmf, and one short run
 * in alltone) measure ID 30 at 937.4998 Hz, ID 46 at 1437.470 and ID 57 at
 * 1781.2501; this rule plays the grid values 937.500, 1437.469 (three times
 * 31402 steps, two below the nominal 1437.5) and 1781.250 Hz. ID 46 is not an
 * Annex J harmonic here: the rule gives it harmonic 3, where Annex J lists
 * harmonic 4, which would play the nominal 1437.5 exactly;
 * where alert plays the three back to back, the pulse train's phase carries
 * from one to the next only for harmonic numbers in the ratio 2 : 3 : 4, which
 * fixes their ratio, not the numbers themselves. For the other single tones the
 * rule is plausible, not proven. (The P25 tone table's single tones use Annex
 * J's harmonic numbers, imbe7200x4400.c.)
 */
/*
 * Annex J's fundamental (on the grid above) and harmonic numbers of a dual
 * tone, IDs 128..163: 1 with *out filled, 0 for any other ID (out left
 * alone). The one copy of the table, which the played steps below and the
 * P25 decoder's tone-index lookup (mbe_imbe4400_tone_row_of_id()) read.
 */
static inline int
mbe_tone_dual_harmonics(int tone_id, struct mbe_tone_harmonics* out) {
    static const struct mbe_tone_harmonics dual_tones[36] = {
        {5145, 12, 17}, {11369, 4, 7},  {4588, 10, 19}, {5702, 8, 17}, {7206, 7, 11},  {12562, 4, 7},
        {4599, 11, 21}, {4657, 12, 17}, {7968, 7, 11},  {13894, 4, 7}, {7629, 6, 14},  {6301, 8, 17},
        {4653, 12, 23}, {15352, 4, 7},  {8807, 7, 9},   {8805, 7, 11}, {4478, 12, 17}, {9883, 4, 7},
        {4445, 9, 17},  {5667, 7, 15},  {6278, 7, 11},  {10939, 4, 7}, {4437, 10, 19}, {4898, 10, 14},
        {6940, 7, 11},  {6080, 8, 14},  {6655, 6, 14},  {5506, 8, 17}, {4445, 11, 21}, {6704, 8, 14},
        {7668, 7, 9},   {7700, 7, 11},  {5753, 4, 5},   {4642, 6, 7},  {7995, 4, 5},   {4588, 5, 7},
    };
    if ((tone_id < 128) || (tone_id > 163)) {
        return 0;
    }
    *out = dual_tones[tone_id - 128];
    return 1;
}

static inline int
mbe_tone_played_steps(int tone_id, unsigned* upper, unsigned* lower) {
    struct mbe_tone_harmonics tone;

    *upper = 0u;
    *lower = 0u;
    if ((tone_id >= 5) && (tone_id <= 122)) {
        const unsigned l = (unsigned)tone_id / 16u + 1u;
        *upper = l * ((2048u * (unsigned)tone_id) / l);
        *lower = *upper;
        return 1;
    }
    if (mbe_tone_dual_harmonics(tone_id, &tone)) {
        *upper = (unsigned)tone.l2 * tone.f0;
        *lower = (unsigned)tone.l1 * tone.f0;
        return 1;
    }
    return 0;
}

/*
 * The AMBE+2 tone ID a D-STAR tone index plays as: DTMF 128 + 4 * column + row
 * as the ID of the same pair, call progress 144..147 as 160..163, any index up
 * to 122 as itself (an ID with a tone from 5); -1 for the others.
 */
static inline int
mbe_tone_dstar_id(int tone_id) {
    static const unsigned char dtmf[16] = {
        129, 132, 135, 142, 130, 133, 136, 128, 131, 134, 137, 143, 138, 139, 140, 141,
    };
    if ((tone_id >= 128) && (tone_id <= 143)) {
        return dtmf[tone_id - 128];
    }
    if ((tone_id >= 144) && (tone_id <= 147)) {
        return tone_id + 16;
    }
    return (tone_id <= 122) ? tone_id : -1;
}

/*
 * The played components of a D-STAR tone index, in the order
 * mbe_tone_lookup_dstar_freqs() gives the nominal ones (DTMF: the row tone,
 * then the column tone; call progress and single tones as AMBE+2's), through
 * the same index mapping (mbe_tone_dstar_id()). 0 for an index with no tone.
 */
static inline int
mbe_tone_dstar_played_steps(int tone_id, unsigned* first, unsigned* second) {
    unsigned upper, lower;
    *first = 0u;
    *second = 0u;
    if (!mbe_tone_played_steps(mbe_tone_dstar_id(tone_id), &upper, &lower)) {
        return 0;
    }
    const int dtmf = (tone_id >= 128) && (tone_id <= 143);
    *first = dtmf ? lower : upper;
    *second = dtmf ? upper : lower;
    return 1;
}

/*
 * The fundamental of a D-STAR tone index's components (2^-19 cycle per sample)
 * and each component's harmonic number of it, in the order
 * mbe_tone_dstar_played_steps() gives the components (equal for a single
 * tone): a dual tone's fundamental of Annex J's table, a single tone's
 * floor(2048 ID / l) with l = ID / 16 + 1 (mbe_tone_played_steps()). 0, with
 * all three 0, for an index with no tone.
 */
static inline int
mbe_tone_dstar_harmonics(int tone_id, unsigned* f0, unsigned* h_first, unsigned* h_second) {
    unsigned first, second;
    struct mbe_tone_harmonics dual;
    *f0 = 0u;
    *h_first = 0u;
    *h_second = 0u;
    if (!mbe_tone_dstar_played_steps(tone_id, &first, &second)) {
        return 0;
    }
    const int id = mbe_tone_dstar_id(tone_id);
    if (mbe_tone_dual_harmonics(id, &dual)) {
        *f0 = dual.f0;
    } else {
        *f0 = (2048u * (unsigned)id) / ((unsigned)id / 16u + 1u);
    }
    *h_first = first / *f0;
    *h_second = second / *f0;
    return 1;
}

/* D-STAR 8-bit tone volume: bits 12..16, 44, 45, 17 from most to least significant. */
static inline int
mbe_tone_dstar_volume_bit(int i) {
    static const unsigned char order[8] = {12, 13, 14, 15, 16, 44, 45, 17};
    return order[i & 7];
}

static inline int
mbe_tone_dstar_volume(const char* ambe_d) {
    int volume = 0;
    for (int i = 0; i < 8; i++) {
        volume = (volume << 1) | (ambe_d[mbe_tone_dstar_volume_bit(i)] & 1);
    }
    return volume;
}

static inline void
mbe_tone_dstar_set_volume(char* ambe_d, int volume) {
    for (int i = 0; i < 8; i++) {
        ambe_d[mbe_tone_dstar_volume_bit(i)] = (char)((volume >> (7 - i)) & 1);
    }
}

/*
 * Tone component levels, in dB relative to an RMS of 32768 on the int16
 * scale. AMBE+2 follows TIA-102.BABA-1 7.2: +3.17 dBm0 at AD 127 down to
 * -87.13 dBm0 at AD 0, 0.711 dB per step; DVSI's decoder plays +3.17 dBm0 at
 * -2.52 dB per component. D-STAR's 8-bit volume steps by half as much; its law
 * is fitted to DVSI's D-STAR tone vectors (within 0.04 dB from volume 181 to
 * 207). Dual tones carry both components at the level.
 */
#define MBE_TONE_AMBE2450_DB_AT_AD127 (-2.523)
#define MBE_TONE_AMBE2450_DB_PER_STEP ((3.17 + 87.13) / 127.0)
#define MBE_TONE_DSTAR_DB_AT_VOL255   3.540
#define MBE_TONE_DSTAR_DB_PER_STEP    0.35495

static inline double
mbe_tone_ambe2450_level_db(int ad) {
    return MBE_TONE_AMBE2450_DB_AT_AD127 + (MBE_TONE_AMBE2450_DB_PER_STEP * (double)(ad - 127));
}

static inline double
mbe_tone_dstar_level_db(int volume) {
    return MBE_TONE_DSTAR_DB_AT_VOL255 + (MBE_TONE_DSTAR_DB_PER_STEP * (double)(volume - 255));
}

static inline int
mbe_tone_id_is_valid(int tone_id) {
    float freq1, freq2;
    return mbe_tone_lookup_freqs(tone_id, &freq1, &freq2);
}

#endif /* MBELIB_NEO_INTERNAL_MBE_TONE_H */
