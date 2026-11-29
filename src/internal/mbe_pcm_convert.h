// SPDX-License-Identifier: GPL-2.0-or-later
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 */

/**
 * @file
 * @brief 16-bit PCM output of the AMBE decode paths.
 */

#ifndef MBELIB_NEO_INTERNAL_MBE_PCM_CONVERT_H
#define MBELIB_NEO_INTERNAL_MBE_PCM_CONVERT_H

/**
 * @brief Convert 160 float samples to 16-bit PCM, rounding to nearest and
 *        saturating at int16's range.
 *
 * The `short` entry points of the D-STAR (AMBE 3600x2400), AMBE 3600x2450 and
 * P25 (IMBE 7200x4400) paths convert with this. It applies the same 7x scale
 * and the same NaN handling (NaN becomes 0) as mbe_floattoshort(), then rounds
 * to the nearest integer, halves away from zero, where mbe_floattoshort()
 * truncates toward zero, and saturates at -32768 and +32767, int16's own
 * range, where DVSI's decoders of those three modes saturate (their decodes of
 * DVSI's loud test vectors reach exactly +32767 and -32768;
 * docs/dvsi-parity.md "16-bit output"), where mbe_floattoshort() limits to
 * +-(32767 * 0.95). Below 0.95 of full scale the two differ only in the
 * rounding. DVSI's D-STAR and AMBE 3600x2450 decoders round to nearest (the
 * share of samples identical to DVSI's decodes of its test vectors rises with
 * it); the library rounds P25's output at every level too, rounding being
 * identified on DVSI's quiet P25 frames and favoured above them, not
 * established above an rms of about 50 (docs/dvsi-parity.md "16-bit output");
 * ProVoice, with no DVSI material, keeps truncating at 0.95 of full scale.
 * DVSI's vectors separate rounding to nearest from truncation, not one tie
 * rule from another: halves away from zero is this library's choice. Every
 * compiled variant (scalar, SSE2, AVX2, NEON) gives the same output for every
 * input. Does nothing when either pointer is NULL.
 *
 * @param float_buf Input 160 float samples.
 * @param aout_buf  Output 160 16-bit samples.
 */
void mbe_floattoshort_nearest(const float* float_buf, short* aout_buf);

#endif /* MBELIB_NEO_INTERNAL_MBE_PCM_CONVERT_H */
