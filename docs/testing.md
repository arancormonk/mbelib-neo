<!-- SPDX-License-Identifier: GPL-2.0-or-later -->
<!-- Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com> -->
# Testing Policy

mbelib-neo uses automated tests, static analysis, sanitizers, and fuzzing to
reduce regression and security risk.

## Test Suites

The CTest suite includes:

- API/version/result helper checks
- ECC tests for hard and soft Golay/Hamming paths
- the decoders' error state in every build (`test_error_state_in_every_build()` and `test_error_state_at_the_limits()` in `test_params`; [DVSI parity](dvsi-parity.md#december-2026-damaged-frames-with-soft-decisions), "The error state in every build"), against `tests/error_state_reference.h`, a recurrence with each product and each sum rounded to float by itself (a volatile store for the product): for D-STAR, rate 33 and IMBE, 12,000 frames a codec of pseudo-random error counts in blocks of 500 that alternate under and over the codec's mute limit, the stored error rate (and D-STAR's level) equal to the reference by its bits after every frame, in the frame and in the history, and the mutes (and IMBE's repeats) the ones the reference decides; and seeded frames at the limits where a build that fused the product into the sum, or kept x87's wider product, stored another float and took the other decision (D-STAR's level over two frames from 0x4400918a to 0x43FF0001, muted, and from 0x4400d189 to 510.0f itself, played; rate 33's rate at 0.096f itself, not over its limit; IMBE's rate one float over its limit, muted; IMBE's repeat threshold at 14.0f, the frame repeated), found by a search per decision, each comparing the value with every product and sum rounded by itself against the value with either product fused into the sum (`fmaf()`): for the rates, for each error count from 0 up, the 4,096 floats each way of the prior rate that takes the rate to its limit, rate 33's search running through 90 errors and stopping before 91, where that prior rate would turn negative (at 90 it is still positive, about 0.00025), and IMBE's running to 184; for IMBE's repeat threshold the same from 11 errors to 184; for D-STAR's level every float seed in [256, 1024), where no single frame at any count from 0 to 184 falls on the two sides of 510 (below 512 the product and the sum share a binade and adding a whole count is exact) and, over two frames with counts from 0 to 30 each, 58 seeds do
- the soft-decision decoders of D-STAR and AMBE 3600x2450 (`test_ambe_soft_decisions`; [DVSI parity](dvsi-parity.md#december-2026-damaged-frames-with-soft-decisions)), against references of the test's own (the Golay code from its generator polynomial, C1's sequence from its recurrence, the frame layout, the verdict from the header's text with a sort and 64-bit sums): the 24-cell extended Golay search against an exhaustive search over all 4,096 words, cost and then the tie order (random, coarse, equal, zero and sparse confidences, every code word intact, one to three flipped cells, the parity cell deciding, the cost table's last pair), each book's minimum distance and the seed's early return at the edges of its bound in every book (and, with a book that states a distance one too large, where the return is taken), the Hamming hard decoders returning code words; the hard demodulators for all 4,096 C0 data values; the frame decoders with C0's parity cell and D-STAR's C1 parity cell (`fr[2][10]` under `pr[24]`, not `pr[23]`) deciding words, C1 descrambled with the decoded C0, parameter bit 24 as received, counts, equal reliabilities decoding as the hard decoders do, clean encoded frames and the one-call paths; the verdict at numerators of 32, 33 and 34 R^2, 11, 12 and 13 confident cells, the 11th, 12th and 13th largest confidence, confidences scaled by 1/2, 1/4 and 1/8, equal and nearly equal confidences with 3 + 2, 3 + 3 and 4 + 0 changed cells, intact frames never lost, random frames and constructed cases; the cells at reliability 0 judged as cells at R / 8 ([DVSI parity](dvsi-parity.md#december-2026-cells-without-confidence-in-the-soft-verdict)): the scaled sum one unit under, at and over the limit, kept against changed cells at six scales, the rule for fewer than 12 confident cells as it was, the constructed frames whose verdict moves and two that still play, a D-STAR frame with marked cells and a rate-33 frame with 29 bits missing that decode to a wrong C0 word and were accepted before, each beside a right frame that plays, rate 33's `fr[2][10]` outside the verdict at every value, the largest sums a decode reaches with every cell at 255, and four such frames in a row through the staged and the one-call path (three repeats, then the mute); lost frames of every class in streams of both codecs through four soft paths against hard twins with the same counts (statuses, samples and states), the repeat limit, held tones, the flag with every other context flag and a null result, the IMBE and ProVoice paths and `mbe_formatProcessResult()` ignoring it, hard and soft frames in turn, and 400 soft D-STAR frames of 3 + 2 corrections never muting; the tie through C0's top data bit ([DVSI parity](dvsi-parity.md#december-2026-a-c0-word-level-with-its-neighbour)), by a reference that states the rule on the decoded word and its neighbour over all 24 cells: nineteen frames worked by hand, each a frame the distance accepts and fifteen of them telling the rule from one other reading of it (four of the eight cells with and without the parity cell, at one confidence, at a confidence of 1 and with none; three changed cells without confidence; the eight without confidence with six of them changed; equal sums with a cell without confidence among the changed ones only, among the kept ones only and on each side; sums one unit apart, on either side; three changed cells against five kept; sums that are equal only once capped at R, and unequal only then; C1 without confidence; a further weak changed cell in C0 and one in C1; and a decode through another word whose changed cells are four of the eight), the bits and counts of a rejected frame, 6,000 frames a codec built at and beside the tie, and rate 33 at reliabilities of 223, 224 and 255 beside its own C0 count; and the limits pinned: four flipped C0 cells beside one kept cell a step lower (lost), and every pattern of four flipped C0 cells with C1 intact at 255 and 128, both codecs, C0 data 0x000, 0x123, 0x015 and each codec's worst value, 0x175 (D-STAR) and 0x04e (rate 33), against the reference (of the 1,771 patterns that decode the word sent, 1,736 are accepted and 35 are lost by the tie; a wrong word is accepted for none of the patterns at 0x000 and 0x123, for 34 at 0x015, for 68 at 0x175 and for 69 (rate 33) or 35 (D-STAR) at 0x04e, the worst values' three wrong words checked to be the one through the top data bit and two whose sequences differ from the sent word's by a code word of C1's code; rate 33 at 255 repeating every one on its C0 count); over every C0 data value, from the test's own code and recurrence, the wrong C0 words that leave C1 clean (D-STAR one at 3,868 values, two at 220 and three at 8; rate 33 one at 3,614, two at 448 and three at 34; D-STAR's 72 such words that read as a tone or lost-frame class, at 70 values) and the wrong decodes the tie leaves (8,144 in D-STAR and 17,812 at rate 33, by data value none, 34, 35, 68, 69 or 70; of the tone class 277 of 2,520 and 381 of 2,625), and, in every build that optimizes and runs without a sanitizer (the Release, RelWithDebInfo and MinSizeRel configurations, MSVC's among them, and any other optimizing build), the decoders over every value: one pattern for each of the 253 weight-8 code words that hold the extended parity cell, of the code's 759 (the words through which four flipped cells reach a wrong C0 word: four of such a word's seven other cells flipped leave the received word four cells from the word sent and from the wrong one, but three from the wrong one over cells 1 to 23, so the hard decision, which wins the tie, is the wrong word), all 35 patterns of every word that leaves C1 clean, flagged exactly where the four changed cells are four of the eight, and the 35 patterns that decode the word sent and are lost, the test printing one line saying whether this scan ran; a D-STAR frame (C0 data 0x7c0, C0 cells 2, 4, 5 and 6 flipped at 255) that decodes as a tone frame and is lost by the tie, playing sample for sample and state for state as its hard-decision twin, the frames after it included, where it used to play a full-scale tone, and the same frame with a cell without confidence among the kept ones, which still plays the tone (without tones it plays no tone); and a D-STAR frame (C0 data 0x4e7, C0 cells 1, 8, 16 and 17 flipped at 255) that decodes through a further word to a tone frame and plays
- AMBE 2400 encoder round trips, exact `log2Ml` and frame-mark parity (on frames with and without voiced bands), pitch endpoints, independent contexts and reset replay in one thread, plus behaviour on synthetic speech: noise of any colour and level stays unvoiced, steady vowels from 70 to 310 Hz are voiced and on pitch, harmonics below 2 kHz with noise above voice only the lower bits, and 240 Hz, missing-fundamental, strong-second-harmonic, glide and onset cases show no octave errors; the decoded level follows the input down 40 dB and silent or -70 dBFS input is coded as voice frames that decode near silence; the 16 DTMF digits, the call-progress tones and single tones at several phases are sent as tone frames in DVSI's layout with the index the decoder plays at their frequencies, decode within 0.5 dB of the input level and leave the prediction history unchanged, KNOX tones stay voice, voice-tone-voice prediction stays with the decoder's, a malformed history is rejected on a tone frame without touching state, call-progress tones are timed as below, and voicing over noise is checked as for all three encoders, besides that a voice goes on by the bits that were sent, not by a 500 Hz half outweighed in its kilohertz (on the frame after a quiet voice has grown, tracked below 68 Hz, where only a voice that was sent goes on), that the noise limit holds in each 500 Hz column and that it never raises the threshold (`test_ambe2400_encoder`)
- AMBE+2 2450 encoder: frame FEC round trips of all 49 bits and single-error correction; decoded frames requantized to the same model (gain, prediction, block DCTs, PRBA and higher-order quantizers, packing); the TIA-102.BABA-1 eq 4 voicing quantizer against an independent evaluation, its ties at every pitch code (row 16 without a voiced band among those of the pitch's harmonics, else the lowest index), digital silence sent as row 16, and a voice that goes on over one half periodic frame after frames sent as row 16 for one weak voiced band, and over no second one; DTMF, KNOX, call-progress and single tones at several phases sent as tone frames the decoder plays at the input level, the DTMF frequency and twist limits, voice-tone-voice prediction, and a malformed history rejected on a tone frame without touching state; call-progress timing, checked for the D-STAR encoder too: a tone is sent once it has filled three spans and for two frames after, 45 ms bursts at any alignment stay voice, a frame rejected during that confirmation leaves the stream unchanged, a 20 ms dropout is bridged and a DTMF digit that follows is sent at once; tone edges, also checked for the D-STAR encoder: 60 ms DTMF and single tones are sent for three or four frames wherever they start, and a DTMF digit that changes directly to another leaves no voice frame between them wherever the change falls, also at a level just above the detector's floor; plus the checks shared with IMBE below (`test_ambe2450_encoder`)
- IMBE 7200x4400 encoder: the (15,11) Hamming encoder over every data word, frame FEC round trips of all 88 bits and single-error correction, the alternating synchronization bit, decoded frames of every harmonic count requantized to identical bits, and a voice that has to start again after a tone's trailing frame, in a half periodic frame that would go on with one (`test_imbe7200_encoder`)
- Shared by both (`tests/encoder_test_support.h`): `cur_mp` bit-identical to the decoder chain, its frame mark included, with `prev_mp` untouched, rejected samples leaving the stream unchanged, prediction boundary taps, 16-bit/float parity, independent contexts and reset replay, noise staying unvoiced, steady vowels from 70 to 310 Hz voiced and on pitch, no octave errors (240 Hz, missing fundamental, strong 2nd harmonic, glide, and 133, 200 and 390 Hz harmonic series), the decoded level following the input down 40 dB, quiet input coded as voice, and a one-frame flush. Also for the D-STAR encoder: a stale frame mark handed in with `cur_mp` replaced by the decoder's, and frames with no voiced band sent at the codec's fixed pitch code and harmonic count: noise decoding at the input level, vowels alternating with noise, a frame rejected at the fixed code (shown to take the fixed code with a valid history) leaving the stream and `cur_mp` untouched, and noise band-passed to 1-2 kHz and 2.4-3.2 kHz decoding with the harmonics inside the band at least 20 dB above those outside it on the fixed code's grid; and voicing over noise ([DVSI parity](dvsi-parity.md#encoder-voicing-over-background-noise)): of the noise above a 95 to 150 Hz voice that ends below 2 kHz, 20 and 30 dB over it, at most a tenth of the harmonics voiced on average and a fifth in any case, with the voice voiced, and one that reaches 3.8 kHz voiced in every 500 Hz column; a clean voice at the level of the noise that stops before it voiced in every column from its third frame; the same decisions in every frame at 2^10 and 2^20 times the level; clicks not voiced, in the first frame after a reset or after digital silence; a 66 Hz vowel voiced throughout from its second frame on and a 100 Hz one from its first periodic one; at most a fifth of the harmonics above a low voice voiced where the noise comes back after a pause 32 frames before it and, for a voice in syllables, where it lies at -25 dBFS from the start; a loud vowel voiced in at least 95% of its harmonics in every frame as soon as its pitch holds, after jumps between 110 and 80 Hz, swings of 16 Hz about 90 Hz with and without a second of digital silence or of noise at -60 dBFS before them, and a step from 100 to 85 Hz where loud noise has just stopped, a quiet one voiced as soon as it has fallen from 110 to 80 Hz a fifth of a second after such noise, and one that swings on after it from the thirteenth frame on; mains hum voiced in at most one frame in six after a vowel over it, a quiet one too, and in place of noise of 300 to 2500 Hz, over eight phases; steady vowels at 66 and 80 Hz voiced in every frame from the third on, and one at 62.5 Hz in 19 of 20, begun at eight places in their period, after a burst of quiet noise 14 dB louder over a floor 18 dB under them, after loud noise, and held alone for four seconds; a rough voice, a 90 Hz vowel whose pitch swings by 6% up and down from one period to the next, in at least nine in ten of its harmonics over eight phases; syllables of 120 ms without a gap between them, each gliding from 102.5 down to 77.5 Hz, in at least three in four, the first two frames of each aside; a half periodic frame of E(P) 0.5 going on after a strongly periodic voiced one, a second in a row not, every other one throughout, and none starting a voice after a reset, a pause of two frames or a tone; and frames refused after their analysis leaving such a start, such a voice and what is known of loud noise as they were
- AMBE joint vector search, for D-STAR's and AMBE+2's tables: its linear model reproduces the decoders' own mean-removed residual for random rows at every L from 9 to 56, the refinement never raises the amplitude-weighted error measured from the decoders' reconstruction and sends only rows the decoder receives (D-STAR's b8 even, 0 for blocks of at most two harmonics), and a frame the decoder reproduces exactly keeps the nearest-row search's rows (`test_ambe_vector_search`)
- AMBE block lengths (`test_ambe_block_lengths`): the four tables, the D-STAR and rate-33 decoders' and the two encoders' (`mbe_ambe2400_enc_tables()`, `mbe_ambe2450_enc_tables()`), each row of L 9 to 56 summing to L and equal to the test's copy of TIA-102.BABA-1 Annex C but row 20, 4, 5, 5, 6 where the annex prints 4, 4, 6, 6 (rows 0 to 8 zero). The decoders, in each codec, on pairs of frames built from chosen codes at 19, 20 and 21 harmonics (every pair of the three, the second predicted from the first; every code of 20 harmonics, D-STAR b0 54 to 57 and rate 33 b0 51 to 53; four D-STAR voicing fields and twelve rate-33 V/UV rows, the band-grid rows 18, 21, 24, 26, 29 and 31 among them, which decode on 56 bands whatever the code (a frame of 56 harmonics there, and the frame after it predicted from 56 bands) and which the encoder never sends, so only the decoder is tested there), through the public parameter decoder: (1) each frame's `log2Ml` within 2e-4 of a transform formed in double (PRBA rows, 8-point inverse DCT, each block's coefficients and inverse DCT at the expected lengths, the prediction at the position the decoder rounds), and every division that moves one harmonic between two neighbouring blocks (and 5, 5, 5, 5 at 20) more than 0.05 from it (least margin measured 0.405 D-STAR, 0.732 rate 33). The 2e-4 is about 210 single-precision ulps at a value of 10 (more below): the decoder's sums each round in float and the double reference does not; it catches a wrong row by three orders of magnitude and no smaller error. (2) Each frame's `log2Ml` and gamma against an exact result formed in float by the decoder's arithmetic written out (`exact_frame()`: the codebooks from the codecs' headers and D-STAR's three constants, `cosf()` and `log2f()`, every operation in the decoder's order), compared by bit pattern where the library is IEEE, `FLT_EVAL_METHOD` is 0 and contraction is off (dev-debug, asan-ubsan-debug, notones-debug, the SIMD Debug build and the `-march=x86-64-v3` Debug build: measured difference 0) and within 1.6e-5 elsewhere (dev-release 5.25e-6, the two Clang fast-math LTO builds 5.72e-6, 32-bit Release 1.43e-6, 32-bit Debug 0, the largest differences measured). An error of an ulp or a few (the review's 1e-6 at L 20) fails it in the five exact configurations and passes in the five others. The golden PCM sequences hold no frame of 20 harmonics, and rate 33's encoder takes its model from the same public decoder, so neither they nor the parity check pin the arithmetic at L 20: the exact comparison does, where it is exact. The encoders: (3) decoder and encoder state parity by bit pattern (w0, L, gamma, the frame mark, and Vl, log2Ml and Ml over 1..L, the fields the encoders document as the decoder's) over a 1,000-frame signal at about 180 Hz that sends frames of 20 harmonics (147 D-STAR, 120 rate 33; D-STAR's existing parity test reaches 35 such frames too), rate 33's encoder sending V/UV rows 0 to 16 alone, an encoder error ending it before its bits are read and a tone status told from an error. Parity shows that each encoder predicts from the history the decoder will hold, not that either uses the right row: a codec's table header serves its decoder and encoder alike (a wrong row in it leaves no parity mismatch), and rate 33's encoder takes its model from the decoder; only a table copied into one translation unit of D-STAR's breaks it. (4) The joint refinement acting at L 20: on 300 random frames of 20 harmonics the shared quantizer `ambe_enc_quantize_residual()` changes the nearest rows on most (225 D-STAR, 206 rate 33 measured) and lowers the weighted error in all (by 4.6% and 4.9%), and rate 33's codec path (`mbe_ambe2450_quantize_amplitudes()` at b0 52) sends the shared quantizer's rows on every frame; D-STAR's own encode path is static and not reached. (5) Residuals that blocks of 4, 5, 5, 6 represent exactly (random rows decoded by the search's model of the decoder) coded through the quantizer within 1e-4 rms with the encoders' own tables and at least 0.05 rms off in the mean with row 20 put back to the annex's (measured 1.6e-7 and 1e-7 against 0.209 and 0.206). An error that is not finite fails every comparison before it is aggregated. Mutations, each failing it (Debug, the whole suite run for each; other tests failing too named): row 20 back to 4, 4, 6, 6 in D-STAR's table, in rate 33's, in both; 4, 5, 6, 5 and 5, 5, 5, 5 in both; row 19 4, 5, 4, 6 in both and in D-STAR's; row 21 4, 5, 5, 7 in both and in rate 33's (`test_golden_pcm`); a local copy of the table with the annex's row 20 in D-STAR's encoder or decoder (`test_ambe2400_encoder`, `test_ambe2400_frame_types`) or rate 33's (`test_ambe2450_encoder`, `test_ambe_vector_search`); the annex's row restored for rate-33 band-grid frames of 20 harmonics only (a mutation of the earlier grid of the code's own harmonic count: band-grid frames decode on 56 bands now and read no row 20); `log2Ml[1]` off by 1e-6 at L 20 in rate 33's decoder and in D-STAR's (the latter `test_ambe2400_encoder`, `test_ambe2400_frame_types`); the joint refinement skipped at L 20; a NaN out of the search's model of the decoder at L 20 (`test_ambe_vector_search`), and only for the own row (the same); an encoder failing on its 400th call (`test_ambe2400_encoder`, `test_ambe2450_encoder`); and, in the test itself, a NaN for the own-table round trip's error and a NaN in an alternative row's reference. At `30249f6` the restored grid row, rate 33's 1e-6 error, the skipped refinement and the two NaNs in the test passed it (checked).
- MBE speech analysis numerics: Kaiser windows, the window transform, harmonic fits and magnitudes of off-grid harmonics, noise statistics without magnitude ripple, the two noise estimates 2 to 3.5 dB under the noise at three levels, the recent one following noise that grows with the frame at which the last of the fainter noise leaves its newest four sub-windows, 24 to 29 noise-like frames after the change by where in a sub-window that falls; what is remembered of quiet and of loud noise, and every estimate made of it, worked out anew frame by frame over a stream of 400 stretches of noise, voice and silence (which frames are taken by their power, that of the frame before, the loudest sound and, where loud, whether they repeat as a whole, the noise of each harmonic over its own bins, eight sub-windows for the lasting noise and four for the recent one, their factors, the mean as the ceiling, ten frames before the recent noise counts, loud noise in its place up to the ninth frame after the last, 50 frames until either is forgotten); no estimate left by one change of a loud voice's pitch, for four pairs of pitches at 16 places in a frame, nor by a voice over a 50 Hz rumble; mains hum seldom voiced from a stream's first frames on, after a voice and after louder noise; a loud low voice whose harmonics are weak never taken for noise, and two voices at once, whose E(P) lies about 0.4, in every frame that does not repeat in the voice band if it is over 0.4 and only then; a low voice at three levels voiced in every band from the third frame after loud noise; the FFT autocorrelation against the direct sum, the voicing thresholds, the periodicity gate at and on both sides of 0.4, 0.6, an average of 0.4 with the frame before and 68 Hz after frames with any one voiced band or none and with and without a periodic frame before, what counts as such a frame (E and pitch at their limits and the next step beyond, a reset, a tone frame) and the E it hands on, the noise limit at and on both sides of its margin, of 0.3 near the lasting noise and of 0.4 near the recent one, at three scales of the energies, with products that x87 would keep wider than float, and for each band standing over the noise in a column that does not, a low voice after noise that stops, coloured noise alone seldom voiced, and the measures taken again on another grid (`mbe_analysis_measure_at()`: five tones at unequal levels on harmonics of the IMBE fixed grid, which the analysis does not track, up to the top of the harmonics IMBE codes; every harmonic below Nyquist returned, each tone read in its own harmonic within 1 dB, its neighbours at least 10 dB and every other harmonic at least 25 dB below; the noise of every bin counted once, at three pitches) (`test_speech_analysis`)
- Encoder context, FFT and autocorrelation plan allocation failures (each of the nine, for the D-STAR, AMBE+2 and IMBE encoders) clean up fully: without one of the seven that last there is no encoder, and without one of the two tables that the FFT setups free again the encoder sends the same frames; after successful allocation, encoding (tone frames included) and reset allocate nothing (`test_ambe2400_encoder_oom`, `test_ambe2450_encoder_oom`, `test_imbe7200_encoder_oom`, GNU link wrapping when LTO is disabled)
- noise determinism and frame-state determinism checks
- parameter and synthesis behavior checks, including an `L * w0 < pi` bound for every model the decoders emit and rate-33 V/UV rows 18-31 on their band grid of 56 bands whatever the code (`test_ambe2450_grid_56_bands`: L 56 and `w0` 2.81f / 56.0f by bits, the pinned pattern 0x3D4D880B (and the IEEE quotient where float arithmetic is binary32), at b0 0, 20, 60 and 119 and every row, the unvoiced factor from it, the grid model accepted for every code 0..119 and none outside, refused at 55 bands and on an earlier release's grid of fewer than 56 bands (its code's own L) with either saved pitch, and at b0 119, whose earlier grid had 56 bands, accepted with the pitch IEEE builds saved (0x3D4D880B) and refused with the one x87 builds saved (0x3D4D880C), the next frame's log2 magnitudes moved by exactly the prediction the test computes in double from the 56 decoded bands; `test_ambe2450_in_place_decode`: a frame decoded with one object as both models (`cur_mp == prev_mp`) equal by bits to its decode into a separate model, into, out of and within the grid and between ordinary rows of different harmonic counts; `test_ambe2450_unvoiced_row_grid`: every row 18..31 at six codes decoding the same magnitudes bit for bit, rows 0..17 row 16's log2 magnitudes band for band; `test_ambe2450_grid_prediction`: the frame after any of them the same, and other than after row 16), V/UV row 17 decoded by the public parameter decoder with no voiced band and every amplitude at the unvoiced scale, and the marks of rows 13, 15 and 17 on every row's decode, and P25's decoded w0 for all 208 pitch codes against an independent evaluation of DVSI's pitch (eq 46's nominal pitch in float times `1 + g` in double, rounded once: bit for bit where the library is built without fast-math, the 32-bit x87 build included, and within an ulp with it; the law wholly in double, unrounded, within 1.5 ulps), with L and K from the nominal pitch and ProVoice keeping the nominal pitch (`test_params`)
- the codec paths' unvoiced synthesis: DVSI's noise generator (its period, its first samples, a cold start and a skipped frame, and the samples and next state of a frame drawn from each of its 65,536 states against the recurrence), a subframe against the equations it implements, the window's squares summing to one, a level step inside a frame, the public `mbe_synthesizeSpeechf()` keeping the specification's rendering, a state handed from one rendering to the other, invalid arguments and models, and two streams replaying alike (`test_unvoiced_subframes`)
- P25 tones sent as voice frames: frames built with the IMBE quantizer at a tone's pitch code and voicing word pass the decoder's tone test (a DTMF tone, a single tone, the dominant harmonic's row where single tones share a pair, a call-progress pair) and fail it with another voicing word; the test's statistic is the rms of all the other decoded magnitudes (the square root of the mean of their squares) over that of the tone's, and with one other harmonic (the 10th of DTMF 1's frame) raised step by step a frame passes exactly while that statistic stays under 0.375, and a single tone, its other harmonics raised together, exactly while it stays under 0.0235; a tone frame's synthesis model (the 2^-19 pitch, the tone harmonics at one level over the synthesis droop, the others unvoiced at 0, the mark) with the decoded frame kept as the prediction history, its own model at mid-frame, advancing it as rendering it, a repeat playing the history's tone model when the frame the repeat criteria reject is another valid tone frame, and ProVoice untouched; three tone frames rendering two steady components at one model amplitude and the frame after fading the tone out; words that the decode's own test, run again on the model they sit in, does not give playing as no word, sample for sample as the same history without one (a code past the table or without rows, a row of another code, another code's row in this code's model, the real word in a model of another pitch code, a tone magnitude negative, zero, subnormal, infinite or not a number, code 1's word in a real code-2 tone frame's history, of the same L and K, and in a real code-1 frame of the same voicing whose other magnitudes fail the single-tone limit); every one of the 120 rows through a real decode playing the tone model, and three repeats after it; a tone mark with no tone model giving way, through the P25 and ProVoice paths, to the mark a voiced model carries (`MBE_FRAME_MARK_ONSET_COLUMNS`) and to no mark on a model with no voiced band, in all three states, on a frame without channel errors (the decoded mark the caller's state overwrote not recovered; where smoothing voices a harmonic, the model rendered carries the onset mark instead), the decoders' own marks kept; the public decoder clearing the word on a special frame without touching the history's word, and a status error (an invalid bit after a tone frame, a missing state) writing nothing; ProVoice keeping 0 in every `Vl[0]`, and a P25 repeat after a ProVoice frame playing the repeated model as speech; a tone across the repeat limit (three repeats play it, the fourth mutes, the reset clears the word and the mark); and the table pinned (its 120 rows with their kinds and the index, by structure, the rows tested at each of the 208 codes that name one pair of harmonics of one kind, and an FNV-1a hash that every one-unit change of a field or an entry was checked to move); P25's tone path (`test_frame_after_tone_model`: after a real DTMF 1 tone model, a voiced frame, a frame with no voiced band lacking a pitch, one at a reserved code of the pulsed state (read, the validity counter at 1) and a voiced frame the error rate mutes each take their own model at mid-frame in P25's rendering, bit for bit, the ordinary one after the same state with mark and word cleared, nothing changed in D-STAR's, rate 33's and ProVoice's renderings, rendering and advancing and the data path leaving the same train, phases and generator, the frame after them ordinary; another tone frame, three repeats of the tone, the fourth muted, and the repeat limit's reset model after them taking their own; `test_call_progress_rows`: the four call-progress rows by frames built as DVSI's encoder builds them, the row's word and one a band off, the share passing exactly under 0.33 with the other harmonics raised together (passing above 0.31, failing under 0.35), the played model's two levels against the test's own forming of them (the library's enhancement on a copy of the decoded model, across the unvoiced factor where the decoded model holds the harmonic unvoiced, times 0.988 and the droop; bit for bit in the exact builds, within 1e-6 elsewhere) in a ratio that is not the droops', the predicate accepting any two levels there each in [2^-64, 2^30] by its bits (the ratio free, `{2^-64, 2^30}` included, which no playback leaves) and refusing 0, a subnormal, a negative value, an infinity, a NaN, `FLT_MIN`, `FLT_MAX` and the floats just outside the range, a repeat playing it again, and the row's word on a history the decode leaves none in playing as none; `test_call_progress_groups`: each row at every code of its group of four (one harmonic and band count) passing with the frame's code in the word and the tone at that code's pitch, at the codes just outside the group and with a word one band off not, DTMF 1 at its own code only, and the words the decode's own test does not give playing as none (another code of the group, the next group's first code, a DTMF word at a neighbouring code of its group); `test_tone_models_and_the_quiet_gain`: a quiet dial tone (decoded mean under the knee) rendering its two levels times the quiet-frame gain against the replica, a quiet DTMF tone at its one amplitude without the gain, both passing the predicate as rendered and as the next frame's previous model, whose own model then stands at mid-frame) (`test_p25_tones`)
- AMBE+2 and D-STAR tones through the public frame paths: each at the level of the DVSI-calibrated laws and at the frequencies DVSI's decoders play (harmonics of a fundamental on the 2^-19 grid: for the dual tones Annex J's, except IDs 145 and 147, whose fundamentals are DVSI's own, with DTMF "1" at 693.909 + 1214.340 Hz; for the single tones their own rule, harmonic ID / 16 + 1, not Annex J's harmonic numbers, with ID 46 at 1437.469 Hz, harmonic 3 of 31402 units; D-STAR's tones as the AMBE+2 tone of the same nominal pair) (`test_tones`)
- the nominal frequencies of the half-rate tone indices, every index from -300 to 700 against TIA-102.BABA-1 Table 9 turned around, the indices of each frequency (`test_tone_table`)
- the encoders' constant tables (`test_simd_numerics`): the tone detector's Hann window and the cosines of the IMBE encoder's transforms against their formulas (within 1e-15 and 1e-14) and, to the last bit, by a hash; the windowing step by bits against double products rounded to float once; the IMBE transforms' answer to one nonzero residual at a time, for every harmonic of every harmonic count, by bits in every build
- the codec paths' voiced synthesis in subframes: a steady model adding up to its harmonics, an onset starting the pulse train, a late onset (in the rate-33 rendering no band voiced at mid-frame whatever the frame before, and after a voiced frame the train running on through the first subframe at that frame's pitch and through the second at this one's; in the other renderings acting after a frame with no voiced band only), a pitch step keeping the train, the train taken an octave down or up before a subframe step whose period ratio lies within 20% of 2 or of 1/2 (`test_octave_steps`: ratios 1.70 and 0.55 take the step and 1.55, 2.45, 0.62 and 0.39 glide, each case first shown to tell the two apart by 0.05 cycle, the stored pulse phase within 1e-5 and in [0, 1) as stored, read from its bits, and advancing leaving the same pulse state, `PSIl` and `PHIl` as rendering; `test_stored_phase_range`: a phase that reaches 0.9999999917 cycle at a frame's end stored as 0), the mid-frame model against an independent evaluation, phases following `log2Ml` rather than the rendered amplitudes (the mid-frame model's between frames of different pitch too) and untrusted `log2Ml` values, the mid-frame pitch of the subframe renderings (`test_ambe2450_mid_pitch`, `test_ambe2450_mid_pitch_codes`, `test_dstar_mid_pitch`: since the AMBE mid-frame change rate 33's floored parabola and D-STAR's geometric mean times 1 + 5.0e-5, described with the change's other tests below), advancing and rendering leaving the same pulse train in the rate-33 rendering, the waveform test's independent rendering (which regenerates its phases from `log2Ml` on its own, computes rate 33's mid-frame pitch as its own form of the floored parabola and D-STAR's with the excess, reads the mid-frame magnitudes and phase sources where each rendering reads them (by position in D-STAR's and rate 33's, by frequency in P25's and ProVoice's) with its own interpolation, and computes the mid-frame model's harmonic count from its own mid-frame pitch, matching the library's bit for bit where IEEE arithmetic allows, over shaped spectra rendered with a shelf, has its own copy of the octave rule, through steps an octave down and up and a glide, its train running on from a frame marked `MBE_FRAME_MARK_MID_COLUMN_0` in the rate-33 rendering alone (a row-17 frame followed by a row-13 frame), and computes the mid-frame voicing itself from the rules as the parity document states them, `reference_mid_voicing()`, in D-STAR's and P25's renderings the 500 Hz columns' rule, from its own column samples in double, every pitch there played 0.1% above the one listed so that no position the rule rounds falls on a whole number) in all three codec renderings (D-STAR's, P25's and rate 33's), linear crossfades into and out of silence, a muted frame moving the train and the noise generator on in all three renderings, advancing leaving the train, the phases and the noise generator where rendering leaves them through every mark that shapes the mid-frame model (`test_advance_follows_the_marks`, in all three renderings: P25 onsets read in columns before a voiced run and the mark changing nothing inside one, late onsets after unvoiced and voiced frames, rate 33's rows 13 and 17), without a transform plan and with a real one (where a rendered frame leaves its own subframe's second half in `previousUw` and an advanced one none), stored pulse state that is not a frame's own being dropped, invalid models (harmonic counts, pitches and magnitudes of any value) leaving the neighbouring state alone (a harmonic count outside 1..56 in either frame, in all three renderings, leaving the current state byte for byte as it was, rendered and advanced: P25's rendering marks the model it renders only on a frame it takes), untrusted unvoiced overlaps (`test_untrusted_unvoiced_overlap`: not a number of either sign, plus and minus infinity, plus and minus `FLT_MAX` and 2^127 in the subframe rendering's `previousUw`, directly and through the P25 data path, and in `mbe_synthesizeSpeechf()`'s `previousUw` and noise overlap: the frame finite, and playing as with 0 there where a `previousUw` sample is not a finite number or a noise-overlap sample lies outside the 0 to 53124 its generator writes, 53124 itself playing as stored, and a huge finite `previousUw` sample playing as stored: its own value from the subframe rendering alone, the output limit of its sign through the P25 data path and `mbe_synthesizeSpeechf()`; a guard against a defect inherited from main, found in review), the noise-overlap helper itself (`test_noise_overlap_guard`: in-range values, 0.5 and a subnormal among them, copied bit for bit, every value outside the range read as +0, and a buffer that overlaps the overlap filled as `memmove()` fills it), and the frame marks: each stored as its value in float and read only from that exact value, 6 and 7 included (`test_frame_marks`), every P25 and D-STAR pitch code of an unvoiced frame, the previous voicing lasting to mid-frame through the P25 data path (`test_p25_voicing_persists`), held there in the bands whose column, or the column 250 Hz higher, the frame before covers, D-STAR's 500 k Hz and P25's from 505 Hz (`test_voicing_held_by_columns_without_a_pitch`), the 500 Hz columns a P25 onset starts with (`test_p25_onset_columns`: a frame voiced in its first band only late at pitch code 56 and early at 55, harmonics 1 and 2 sounding at mid-frame and the third not; the word `1000001100` early at 86, harmonics 19 to 23 sounding, and late at 92; `1011` then unvoiced bands early at 79, harmonics 7 to 11, and late at 92, 99 and 102; a frame voiced throughout at code 0 silent at mid-frame at its 9th harmonic, 3.65 kHz; through the P25 data path the pulse train starting with the frame or at mid-frame, ProVoice alike), the onset-columns mark changing nothing after a voiced frame and a frame played as a P25 tone model keeping its own model (`test_p25_onset_columns_only_at_onsets`), the mid-frame voicing of D-STAR and P25 by 500 Hz columns against the rule stated in the test on the decoders' own inputs (`test_dstar_mid_columns_by_words`: all 256 pairs of D-STAR voicing words at twelve pairs of pitch codes, the same code, b0 0 (418 Hz, two or three harmonics a band) among them, and steps between codes, from the words' band bits, onsets of all fifteen voiced words and each followed by a frame lacking a pitch included, and in the rate-33 rendering this frame's voicing, or the hold through a frame lacking a pitch that rendering keeps; `test_dstar_mid_columns_table`: 1101 -> 1111 and 1111 -> 1101 starting late and letting go column 5 under column 6 voiced in both, 1000 -> 0100 voicing column 1, an onset starting the top column late, a frame lacking a pitch letting the top column go, a frame at an unvoiced code holding nothing; `test_p25_mid_columns_by_words`, from the voicing words: covered and uncovered columns and the 250 Hz reach at onsets, the isolated last band of a frame of 9 harmonics (word `001`) covering column 5, the exception at 37 harmonics and not at 36 nor with band 11 voiced, frames lacking a pitch after one voiced from 1005 Hz (held) and after ones voiced in isolated bands only (nothing held), in-run changes both ways and pitch steps, and the rate-33 rendering as for D-STAR; `test_p25_mid_columns_cases`: the exception's harmonics, a frame after a speech model marked as a tone model, which the decoder's own test refuses, taking the rule as after the same model unmarked; `test_p25_nearest_harmonic_across_a_step`: b0 134, word `000000000010`, then b0 161, word `111111111101`, the mid-frame harmonic 36 at 33.4999986 of the first frame's harmonics read at 33 (voiced) and kept voiced; `test_p25_mid_columns_across_steps`: 3,797 pairs of different pitch codes (steps of up to 205 codes up and 206 down), the pair 134 and 161 both ways among them, four voicing words each, 60,752 frame pairs, against the rule stated on the words, each frame's nearest harmonic in double with ties upward; `test_dstar_exact_column_edge`: a 250 Hz model whose harmonic 2 lies exactly on the 500 Hz edge, in the upper column; `test_rate33_hold_past_l`: rate 33's kept 505 Hz hold against a reference in the library's float arithmetic, a harmonic past L read at L, at 100 Hz with L 1, at the pitch whose bits are 0x3e0761b7 (the float quotient exactly 3, where a double one reads harmonic 4; not compared in builds that evaluate float wider than float, where 32-bit x87 Release reads harmonic 4 too) and at `FLT_MIN`; `test_p25_forged_tone_in_state`: `MBE_FRAME_MARK_TONE` forged in any of the three states of a stream leaving the samples and all three states exactly as without it, P25 and ProVoice through `mbe_processImbe4400Dataf()` and ProVoice through its own entry point, `mbe_processImbe7100x4400Framef()`, on frames packed for it; the columns' rule reads no mark of the previous model, while `mid_pitch()` and the train's loading still read its `PITCH_CARRIES`, `PITCH_ABSENT` and `PREVIOUS_HELD`); D-STAR's column positions at the ordinary pitch codes 0 to 123, read at the stored (played) pitch, the decoder's own columns at its nominal f0 (and the column 250 Hz above too but at b0 23, harmonic 11, whose two readings both lie in band 3), at least 1.1e-4 of a column from a whole number and 1.5e-5 from a half (1.22e-4 at b0 80, and 2.00e-5 in IEEE builds, 1.81e-5 with fast-math and x87 as at the base, at b0 122, a code that plays the law; `test_dstar_column_edges`; code 124's silence model, at 250 Hz, lies exactly on positions 0.5 and 1.0, a margin of zero, and decodes with no voiced band); the pulse train through a frame lacking a pitch after a frame voiced above its first band running on when a column holds and starting afresh when none does, rendered and advanced alike, D-STAR and P25 (`test_train_through_held_columns`); a band with no state in either frame playing nothing at mid-frame where the columns decide, and pitches and harmonic counts no decoder gives leaving no voiced band (`test_mid_columns_bands_with_no_state`); every mark value and a stored value that is none, in the frame before, this frame or both, in each subframe rendering, the mid-frame voicing the reference's and rendering and advancing alike (`test_marks_with_columns`); every mark value in each of a stream's three states through each codec's data path playing finite samples, exactly as the stream with no mark there in every slot (`test_marks_in_codec_states`), `MBE_FRAME_MARK_MID_COLUMN_0` set in each of a stream's three states after voiced frames and a frame with no voiced band through whose first half the train ran on (rate 33 V/UV row 17, D-STAR b0 34 and P25 and ProVoice b0 25, which lack a pitch), before a voiced frame, directly or after a lost frame, through D-STAR's, P25's and rate 33's data paths and ProVoice's own entry point (`mbe_processImbe7100x4400Framef()`, frames packed for it), against the same state with no mark in that slot: on the last frame played in the rate-33 path, before the voiced frame, the train that frame stored loaded, the samples and the three returned states those of the stream with `MBE_FRAME_MARK_PITCH_ABSENT` there; everywhere else the samples bit for bit those with no mark, the returned states after the voiced frame exactly those, and after a lost frame alike in everything but the mark word, the forged 6 in `prev_mp` carried into all three returned states by D-STAR's, P25's and ProVoice's repeat and kept in rate 33's history, every other mark word the stream's; and in D-STAR's, P25's and ProVoice's paths the train the last frame played stored shown to change the samples when it runs on, so that 6 put over its own `MBE_FRAME_MARK_PITCH_ABSENT` plays as no mark does (`test_row17_mark_in_codec_states`; placed after `test_p25_forged_tone_in_state`), every column edge and every edge 250 Hz lower at least 5.97e-5 of a harmonic from a whole number at each of the 208 pitch codes at the pitch P25 plays (b0 152 at 2005 Hz), and 1.55e-4 at ProVoice's nominal one (b0 36 at 2755 Hz) (`test_p25_onset_edges`), an onset frame muted by the error rate leaving the pulse train and the noise generator where the same frame heard leaves them but no unvoiced overlap, which on the test's input (an onset with unvoiced bands, and the same error history after it in both streams) makes the frame after differ in its first 80 samples only (`test_p25_muted_onset_advances`), a frame that decodes with no voiced band after frames with none, whose adaptive smoothing voices harmonics, rendered as an onset read in the columns, decoded, repeated and muted alike (`test_p25_smoothed_onset`: one harmonic voiced covers no column and starts the train at mid-frame, harmonics 5 to 12 cover one and start it with the frame; the history keeps the decoded model and mark, the model rendered carries `MBE_FRAME_MARK_ONSET_COLUMNS`), each mark of the mid-frame voicing (5, 6, 7 and the late onset) acting in its own codec's rendering only, while the other marks act as marks in every rendering (`test_marks_act_in_their_own_rendering`: in D-STAR's rendering 5, 6 and 7 play as no mark and a late onset acts after a frame with no voiced band only; in the rate-33 rendering 5 plays as none; on the previous model, a frame with no voiced band through whose first half the train ran on, 6 renders the next frame as `MBE_FRAME_MARK_PITCH_ABSENT` and `MBE_FRAME_MARK_PREVIOUS_HELD` do in the rate-33 rendering and as no mark in D-STAR's and P25's, the two told apart in each), P25's rendering marking the model it renders (`test_p25_rendering_marks_the_model_it_renders`: on a voiced model every mark but a tone model's `MBE_FRAME_MARK_TONE`, the late onset and the held previous model included, rendering as the onset mark and replaced by it; a model with no voiced band keeping any other mark and losing the onset mark), rate 33's marks in a caller's P25 history or last frame played playing as none before a rejected frame and the frame after it (`test_p25_foreign_marks_in_state`), and the marks that shape the mid-frame voicing on a caller's state, with any pitch bit pattern in either frame (none, subnormal, the largest float, just under and past Nyquist), harmonic counts 1 and 56 and voicing values no decoder gives, rendering finite samples and state, rendered or advanced, from silence or not, under the sanitizer build too (`test_untrusted_mid_voicing_marks`), and the previous model held to mid-frame by a rate-33 silence frame; a frame that starts from silence: the independent rendering of the waveform test through such frames, a steady voiced pair rising as n / 80 of the ordinary rendering from an empty train, stale pulses, phases and overlap neither sounding nor moving the new train, a silence frame rising to its own model, and advancing leaving the pulse train and the noise generator where rendering leaves them (`test_subframe_synthesis`)
- the pulsed state of D-STAR and P25 (`test_subframe_synthesis`): the waveform test's independent
  rendering has the rule from its statement: the 56 patterns typed from the published table, each
  code found from the pitch the codec's public decoder gives it, compared by bit pattern; the bands
  by their 500 Hz channel and that of 250 Hz more, the frequency l w0 4000 / pi in double as the rule
  states it (no channel edge avoided); the alternation of the pulses; the pulse 24 samples after its
  model's point through the two models' pulsed bands within one interval; the voiced response with
  the unvoiced factor taken out, its window and the low-band roll-off's gain and phase in this test's
  own double arithmetic, a harmonic rendered only below Nyquist as the library compares it (the
  product l w0 in float); clause 5's mid-frame pitch; and P25's validity counter and read flag
  (`reference_read_codes()`, `reference_next_count()`). Its pieces from the library: in the waveform
  tests the three models as `mbe_subframe_own_model()` and `mbe_subframe_mid_model()` build them,
  the two own models whole (pitch, harmonic count, voicing and magnitudes) and the mid-frame model's
  magnitudes, the mid-frame model's pitch and harmonic count checked against the test's own and
  replaced by them, and its voicing too but on a frame marked `MBE_FRAME_MARK_PREVIOUS_HELD` (where
  the library's copy of the frame before's own model stands), the phases the test's own
  (`reference_own_phases()`, `reference_mid_phases()`); in the data-path tests the models' pitch,
  harmonic count, magnitudes and regenerated phases as the library builds them (the mid-frame
  model's pitch and harmonic count checked against the test's), the unvoiced synthesis of the bands
  left unpulsed (`mbe_synthesizeUnvoicedSubframes()`, DVSI's generator), and, where a test says so,
  the spectral enhancement, the repeat synthesis and the tone renderer. It plays a stream through the state
  (`test_waveform_through_pulsed_codes`: frames with no voiced band without a code and with codes
  whose own, mid-frame or both patterns pulse, in every order of two and three (a de Bruijn
  sequence), default-code frames, voiced frames before and after each kind, tone models before and
  after frames with codes and a caller's tone mark on a frame with a code, frames from silence, and
  P25's counter walked to its floor and its ceiling), sample for sample in D-STAR's, P25's, rate
  33's and ProVoice's renderings, the last two playing no pulse at the same pitches, every frame's
  stored state compared with the test's own constants (slots 34, 35 and 36, `1.0f` by its bits);
  D-STAR's pulsed bands at a channel's edge (the 3rd harmonic at 749.999964 Hz, which a float
  product would put on the edge) and, in IEEE builds, at Nyquist (`test_pulsed_channel_edges`);
  every one of the 56 codes of each codec through its data path
  (`test_pulsed_codes_through_data_paths`: a stream of the default code, the reserved code three
  times, the default code, the code and the default code, every frame checked (D-STAR's stream first
  plays one unchecked frame, after which its first call's replacement of the initial state is
  behind it), amplitude fields random, P25's built with the IMBE quantizer, each frame against the
  rule's pulses plus the library's unvoiced synthesis (DVSI's generator) of the bands the reference
  leaves unpulsed and the state each frame stores; ProVoice, through its own entry point, fed the
  bits the P25 stream played, frame for frame, and playing them with no pulsed band); P25's counter
  through its data path (`test_p25_validity_counter_walk`: a fresh stream reading its first code,
  frames at b0 127, the code this library's P25 encoder sends such frames, taking it to -10 and
  holding it there, the next ten code frames not read and the eleventh read, the ceiling of 3,
  ten frames at the default code b0 25 bringing it from -10 to 0, a voiced frame leaving it, and
  D-STAR reading every code after twelve frames outside its table); the counter through P25's
  repeats, its repeat limit's mute and the error rate's (`test_p25_counter_through_a_mute`: every
  one of fifteen lost frames checked for its repeat count, mute flag, model, counter and read flag,
  losses 1 to 4 replaying the decoded model, the 4th muted, loss 5 installing the reset model with a
  repeat count of 0 and the mute flag clear, mutes again at losses 9 and 14; after three code-48
  frames the counter stands at 3 through the run and the next code frame is read, after twelve
  frames at b0 127 it stands at -10 and the next code frame is not read and raises it to -9; three
  frames muted by the error rate at b0 127, advanced unvoiced, lowering it from 1 to -2 and the
  next two code frames not read); the counter's steps from every value it holds for a voiced model,
  a tone model, the default code, a reserved code, b0 127's pitch, a pitch an ulp off a reserved
  code, the two floats beside the default code's pitch and the reset model's pitch, rendered and
  advanced alike (`test_pulsed_count_steps`); the frame
  before's read flag deciding its own model's pulse and clause 5 (`test_pulsed_read_flag`); the
  three slots read by their bits (`test_untrusted_pulsed_state`: 59 bit patterns, not a number,
  infinities, subnormals, the zeros, the largest floats, 0.5, 1.0 and its neighbours, every whole
  number the counter holds and both its neighbours (the test checks that the list holds them) and
  whole numbers past its range, in each slot, a
  frame after each playing and storing what it does after the value the slot reads as; in D-STAR's
  rendering the read flag and the counter not read; a state without the subframe mark read as a
  fresh stream's); no pulsed state in rate 33's, ProVoice's or the TIA rendering's subframes
  (`test_pulsed_renderings`); every pitch code, P25 0..207 and D-STAR 0..123, decoded by the public
  decoders with no voiced band (the test requires all 208 and all 124 to decode so), each ordinary
  one playing no pattern and each reserved one its own, and P25's counter stepped by each as the
  rule says, -1 for an ordinary code and +1 for b0 25 and the 56, D-STAR's left at 0
  (`test_ordinary_codes_carry_no_pattern`); what has a code
  (`test_pulsed_state_is_the_models`: pitches one ulp from each code's having none, a voiced band
  taking it away, a band with no state left unpulsed, every mark of either frame leaving the pulses
  alone but the two that put another model at mid-frame, `MBE_FRAME_MARK_PREVIOUS_HELD` and
  `MBE_FRAME_MARK_TONE`); a caller's `MBE_FRAME_MARK_PITCH_ABSENT` holding voiced bands at
  mid-frame on a frame with a code, whose mid-frame model then takes no pattern
  (`test_pulsed_held_by_a_forged_mark`); a muted frame storing the emission as rendering it does
  (`test_pulsed_advance_stores_the_emission`); adaptive smoothing that voices a band taking the code,
  the frame storing no emission, no read code and the counter it found, rendered and, muted by the
  error rate, advanced (`test_pulsed_smoothing_takes_the_code`); D-STAR's lost frames, its repeat limit's mute and the
  voice after it (the resume from the prediction history at 0.3 of its amplitudes rebuilt by the
  test, with the library's spectral enhancement and its unvoiced overlap from the library's repeat
  synthesis, and compared wholly; the two frames after wholly), its tone's first frame (the repeat of the last frame fading out under the tone over the
  first 80 samples) and the voice frame after the tone (fading in under the tone's tail), the tone
  and its tail from the library's tone renderer, and P25's repeats, each frame against the rule
  within one stream (`test_pulsed_repeats_mutes_and_tones`); and ProVoice after a caller's model at
  a P25 reserved pitch, with each of the 59 bit patterns in each of the three slots and each of 13
  mark values (`test_provoice_has_no_pulsed_state`). Mutations checked to fail them, each pulsed-state test run alone (in the whole suite
  every one fails `test_subframe_synthesis`), named by the tests that fail (the waveform stream, the
  channel edges, the data paths, the counter's walk, the counter's steps, the mute test, the read
  flag, the slots, the renderings, the ordinary codes, the smoothing test, the repeat and tone test,
  and the rest by their names): the pulse at 23 or 25 samples (waveform D-STAR and P25, edges, data
  paths, walk, repeats); the alternation dropped (waveform, data paths, walk, slots, steps,
  repeats) or inverted (all but the waveform's rate-33 and ProVoice runs, the mute test, D-STAR's
  slots, the smoothing, the forged-mark and the ProVoice tests); a voiced model counting as having
  emitted (waveform, all four renderings); the pulse ringing on past the next model's point
  (waveform, data paths, repeats); the voiced train through pulsed bands, or the pulse through voiced
  bands (waveform D-STAR and P25); pulsed bands also playing noise (data paths, walk, repeats); the
  reach of 0 or 500 Hz (waveform, edges, data paths, repeats); the two patterns swapped (waveform,
  edges, data paths, read flag, `test_pulsed_state_is_the_models`, repeats); the table shifted by
  one code (waveform, edges, data paths, walk, repeats); D-STAR taking P25's mid-frame pitch (its
  waveform, edges, data paths, read flag, repeats) or P25 D-STAR's (its waveform, data paths, walk,
  read flag, repeats); `mbe_advance_subframes()` not storing the emission (steps,
  `test_pulsed_advance_stores_the_emission`); ProVoice taking P25's pulsed state (its waveform,
  renderings, the ProVoice test); the counter ignored, or read at -1 (P25's waveform, walk, the mute
  test, slots, steps, read flag); its ceiling 2 or 4 (P25's waveform, data paths, walk, the mute
  test, slots, steps, repeats); its floor -9 or -11 (walk, the mute test, slots, steps); b0 25 not
  counted (P25's waveform, data paths, walk, steps, ordinary codes,
  `test_pulsed_advance_stores_the_emission`, repeats); a voiced frame lowering it (P25's waveform,
  walk, steps, smoothing) or raising it (walk, steps, smoothing); a model at no code's pitch
  lowering it (P25's waveform, the mute test, steps); the counter applied to D-STAR (D-STAR's
  waveform, edges, data paths, walk, slots, steps, read flag, ordinary codes,
  `test_pulsed_advance_stores_the_emission`, repeats); the read flag of the frame before ignored
  (P25's waveform, walk, slots, read flag); an ordinary code (b0 12) leaving the counter (ordinary
  codes); the float just above b0 25's pitch counting as b0 25 (steps); a forged counter word
  (`0xC0E00001`) read as -7 (slots); a reserved frame the smoothing voices still read and raising the
  counter (smoothing); the first 80 samples of D-STAR's voice after the repeat limit's mute erased
  after a b0 69 frame (repeats); the outgoing repeated speech erased when a tone follows a b0 69 frame
  (repeats); a harmonic's frequency formed in float (edges); P25 b0 1 or b0 12 taking pattern 48
  (ordinary codes); "emitted" stored as `3.0f` (waveform, edges, data paths, walk, slots, advance,
  repeats); the TIA rendering falling through to D-STAR's codes (renderings); the Nyquist comparison
  in double (edges, IEEE builds); the low-band roll-off's corner at 101 Hz (waveform, all four
  renderings, edges, data paths, walk, repeats, and six other test programs). Five of them (b0 12 leaving the
  counter, the float above b0 25's pitch, the forged word, the smoothed frame, the erased resume)
  passed the tests as they stood at `6a97d51`. A scratch harness outside the
  repository, built against the baseline's and the head's libraries in each of the ten local
  configurations, compares rate 33's and ProVoice's data paths, `mbe_synthesizeSpeechf()` and the
  three encoders byte for byte over streams whose caller states hold reserved pitches, every mark
  and values in the slots ([DVSI parity](dvsi-parity.md#november-2026-the-pulsed-state)).
- rate 33's pulsed rows (`test_subframe_synthesis`; [DVSI parity](dvsi-parity.md#rate-33-the-pulsed-rows)):
  the waveform test's independent rendering has the rule from its statement: the fourteen masks of
  V/UV rows 18 to 31 typed as the document prints them, the word a frame carries in `PHIl[0]` and
  the one it stores in slot 37 formed in the test (`test_row_word()`), the frame's model checked
  against the band-grid model of the word's code by bit pattern, the bands by their 500 Hz channel
  and that of 250 Hz more in double, the pulse times computed in thousandths of a sample and rounded
  to float once (`reference_row_time()`), and each pulse rendered through its own model's pulsed
  bands only, under that model's crossfade weight, rising in the interval that ends at its point and
  falling in the one that starts there, from its time or the interval's start
  (`reference_row_render()`), with the voiced response of the pulsed state's reference (its window,
  the unvoiced factor taken out in the library's arithmetic, `reference_pulsed_magnitude()`: the
  factor in float rounded to float, the quotient in double rounded to float and capped at `1e30f`,
  which a fast-math build of the library may evaluate otherwise; the low-band roll-off in the test's
  own arithmetic). What it takes
  from the library for the rows: the band-grid model of each code (its w0 and L) as the public
  decoder, `mbe_decodeAmbe2450Parms()`, gives it, and the three models as the pulsed state's
  reference takes them (`mbe_subframe_own_model()` and `mbe_subframe_mid_model()`, the mid-frame
  model's pitch, harmonic count and voicing checked against the test's own). It plays every row at
  every code 0..119 (all 1,680 pairs, so that each pair's playback, not only its word, is checked;
  rows 24 and 25 at every pair of grid indices that occurs) between frames with no voiced band, so
  that pulses fall before their model's window, in its rising half, on either side of its point (b0
  79 puts a single-row pulse 0.626 sample before it, b0 80 0.390 after it; no legal code puts a pulse
  exactly on a model's point), in its falling half and (own models) in the next frame, L 9 and 56
  among them; plain, own-pulsed, mid-pulsed and
  both-pulsed frames in every order of two and three (a de Bruijn sequence); voiced frames before and
  after each kind; silence frames after pulsed ones; repeats (held words) of each kind, twice for
  own-only and both-pulsed rows, and the frame after; frames from silence of each kind and after
  pulsed frames; and words on models with a voiced band
  (`test_waveform_through_pulsed_rows`), sample for sample in rate 33's rendering and in D-STAR's,
  P25's and ProVoice's, which play no pulsed row at the same frames, every frame's stored slot
  37 compared with the test's own word. Through the data path and the decoder: every row 0..31 at
  every code 0..119 decoded by the public decoder and through `mbe_processAmbe2450Dataf()` from a
  fresh state, a word in all three returned states exactly for rows 18..31, none for silence
  frames, erasures, a tone frame or a rejected repeat from a fresh state, and a rejected repeat
  after a word frame holding the repeated frame's held word (`test_r33_rows_decoder_word`); the
  repeat of rows 19, 24 and 27, twice, and the frame after, against the same stream with the word
  cleared (`test_r33_rows_repeat`); the repeat under a tone's first frame, rows 20 and 27, its
  first 80 samples differing from the stream without the word by 1 - n / 80 of the difference
  between the two repeats (each rendered with the library's repeat loader and its repeated-speech
  synthesis, unlimited) (`test_r33_rows_under_tone`); a frame advanced unrendered storing what rendering stores
  (`test_r33_rows_advance`); rate 33's adaptive smoothing voicing no band of a grid frame that
  TIA-102.BABA's (P25's rendering) voices, D-STAR's rendering voicing none either, the frame playing and storing, rendered and, muted by the
  error rate, advanced, as without the error count, the returned `PHIl[0]` holding the frame's word by its bits, and a band the caller voiced making the frame no
  pulsed-row frame (`test_r33_rows_smoothing`); fully pulsed
  frames playing no noise (`test_r33_pulsed_bands_play_no_noise`, with and without the unvoiced
  synthesis); the 2,640 values that are words (the decoder's 1,680, rows 18..31 not held, and the
  repeat's 960, rows 18..25 held; a held form of rows 26..31 is none) and both float neighbours of
  each, 78 bit patterns of every class (`k_slot_values` and `k_row_values`, 77 distinct, three of
  them words; 4088.0f, held row 25 with the code 120, and 4096.0f, held row 26 code 0, among the
  others), words of every row, code and held form in `PHIl[0]` on a grid model and in slot 37 of
  the last frame's state, a word on a model with a voiced band (harmonic 1 only, its mid-frame model
  unvoiced), on a pitch an ulp off the grid, on the grid pitch with another harmonic count, of a
  code of another L, a held word of row 28, the stored word with the last model an ulp off its grid
  pitch, and a state without the subframe mark, each playing and storing as the state with no word,
  or, taken, playing otherwise than it and storing in slot 37 its word for rows 18..25 and 0 for
  rows 26..31, whose own mask is empty (`test_untrusted_row_words`); the
  repeat loader leaving a caller's word on a model that is not its code's grid model (a word of row
  20, one of row 28, a held word of row 20, and row 20's word of code 40 on code 0's grid model)
  through `mbe_processAmbe2450Dataf()`: an erasure returning the branch point's `PHIl[0]` in all
  three states (the value in `cur_mp` and `prev_mp_enhanced`, 0 in `prev_mp`), and the samples and
  the states but for that word of the same stream without the value
  (`test_r33_repeat_leaves_foreign_words`); the scope of that guarantee: on the grid model of code 40
  with harmonic 1 voiced, a word of row 20 or of row 28, then three repeats and the repeat limit's
  mute, the loader, which tests the grid and not voicing, returning the held form 3368.0f in
  `cur_mp` and `prev_mp_enhanced` (row 20) or clearing the word (row 28) where the branch point
  returned the value, while the samples, slot 37 and every other field of the three states are
  those of the stream without the word, its mute noise seeded alike
  (`test_r33_repeat_on_a_voiced_grid_model`); what is not
  promised, as the limit of the representation: a caller's word on the grid model of its code plays
  as the history of a frame of that row, in `PHIl[0]` before an erasure and in slot 37 before a frame
  of row 16 (`test_r33_forged_history_plays`); a pulsed band at the cap, every `Ml` at 1e30, against
  the independent rendering at the capped magnitude (`test_r33_pulsed_magnitude_cap`); and every
  pair's pulse times by their bits, a float replica of the library's pulse rendering fed the times
  in double rounded once reproducing the library's frame and the frame after it sample for sample
  (`test_r33_pulse_times_by_bits`): the times in float differ at 132 of rows 24 and 25's 480
  evaluations (and the single law's at 212 of 360). It compares bit for bit where the test can
  reproduce the library's arithmetic (`PULSE_REPLICA_EXACT`: the library built without fast-math,
  float expressions in float or, unoptimized, stored at each statement as the library stores them,
  and no contracted multiply-adds where the target fuses them, which CMake states for the private
  tests with `MBELIB_TEST_FP_CONTRACT_OFF` in GCC's and Clang's Debug builds), and elsewhere within
  a thousandth of the two frames' peak, a tolerance that cannot tell the times formed in float from
  those formed in double. Of the ten local configurations, dev-debug, asan-ubsan-debug,
  notones-debug, the Debug build with SIMD, the Debug `-march=x86-64-v3` build and the 32-bit Debug
  build compare bit for bit, and the float-times mutation fails in each; dev-release, the two Clang
  fast-math LTO builds and the 32-bit Release build take the tolerance, and the mutation passes in
  each: it is caught only in the former six. P25's slots 34 to 36 not read as a row by rate 33's
  rendering, and slot 37 not read by D-STAR's, P25's or ProVoice's rendering, each writing 0 there
  (`test_row_slot_between_renderings`); and words in each of the three states' `PHIl[0]` and in slot
  37 of D-STAR's, P25's and ProVoice's streams through their own entry points, then a lost frame and
  a voiced frame, playing as the same state with no mark there, the returned states alike but for
  the mark word (`test_row_words_in_codec_states`). A word of any code is taken on the grid model of
  56 bands, with that code's times (a row of 18..23 at a code above 78 sounding its own pulse only in
  the next frame), and plays as no word on an earlier release's grid of fewer than 56 bands (its code's own L), in `PHIl[0]`
  and in slot 37 (`test_untrusted_row_words`); the repeat loader gives a word of row 20 at codes 0, 40
  and 119 its held form and clears one of row 28 (`test_r33_repeat_word_of_any_code`) and leaves a word
  on an earlier release's grid of fewer than 56 bands as it stands, the word of that grid's own code (code 0,
  nine bands) included (`test_r33_repeat_leaves_foreign_words`). Mutations checked to
  fail them, in throwaway builds outside the repository (`test_subframe_synthesis`, and
  `test_golden_pcm` where marked G; the test named is the one that fails first in the suite's
  order): the slope 1.0 and 1.03, every single-row pulse one sample early and late, rows 24 and 25
  with `mod` and `div` swapped, with a grid step of 11 and of 12 samples and a grid of 12 positions,
  on the single law, row 23 on the grid law, the own and mid-frame masks swapped (G), the table
  shifted by one row (G), one channel of row 21 flipped, alternation (G), a pulse played through
  the neighbouring model too, a pulse cut at its model's point (G), a pulse ringing past its model's
  window, the carried pulse dropped at the frame boundary (G), the voiced train through pulsed bands
  (G), the reach 0 and 500 Hz (G), the word honoured in D-STAR's, P25's and ProVoice's renderings,
  the repeat literal, the repeat's mid-frame pulse missing, the last frame's pulse played from
  silence, a smoothed-voiced frame still pulsed (the waveform stream: its stored word, with words on
  voiced models) (`test_waveform_through_pulsed_rows`); `mbe_advance_subframes()` not storing the
  slot (`test_r33_rows_advance`); pulsed bands also playing noise (G;
  `test_r33_pulsed_bands_play_no_noise` when the rows' tests run first, the pulsed state's data
  paths in the suite's order); a word accepted on a model of another L, on an off-grid pitch, on a
  model with a voiced band, and a neighbour of the stored word accepted (`test_untrusted_row_words`);
  the repeat dropping the state (`test_r33_rows_decoder_word`); a repeat of rows 26..31 pulsed
  (`test_r33_rows_repeat`); and, found surviving by the review and caught since, the harmonic-count
  test dropped (`test_untrusted_row_words`, the grid pitch with another L), row 21 at code 41
  ignored (`test_waveform_through_pulsed_rows`, every pair), the last model's pitch test dropped
  (`test_untrusted_row_words`, the stored word an ulp off), the grid times computed in float
  (`test_r33_pulse_times_by_bits`) and the pulsed magnitude's cap removed
  (`test_r33_pulsed_magnitude_cap`); and the fix round's own two, the repeat loader acting on a word
  on any model (`test_r33_repeat_leaves_foreign_words`) and the reader taking a held form of rows
  26..31 (`test_untrusted_row_words`), the latter as the reader was before the fix (the range
  bound back at 4855, the last value of the old form, and the row test of a held word removed): the
  bound at 4087 and the row test each reject those values alone, so restoring the old bound alone,
  or removing the row test alone, leaves the reader as it is and survives, an equivalent mutation
  (removing the bound altogether was not run: it would accept 5120.0f as row 18 code 0 with a held
  field of 2 and give out-of-range floats to the integer conversion); and the second fix round's
  own, the loader testing voicing too (`test_r33_repeat_on_a_voiced_grid_model`), which the loader
  acting on any model leaves passing (on the grid model it acts as the library does) and the
  foreign-word test catches. The word accepted on a model with a voiced band passed the tests until
  the case of a model voiced at harmonic 1 alone was added (`pulse_bands()` refuses a model with a
  voiced band itself, so only a mid-frame model left unvoiced shows it). The shared pulsed state's
  mutations (the voiced train through pulsed bands, the reach, pulsed bands playing noise) fail the
  D-STAR and P25 tests first in the suite's order and the rows' tests when those run first. A scratch
  harness outside the repository, built against the baseline's and the head's libraries in each of
  the ten local configurations, compares D-STAR's, P25's, rate 33's and ProVoice's paths,
  `mbe_synthesizeSpeechf()` and the three encoders byte for byte over streams whose caller states
  hold reserved pitches, every mark, pulsed-row words and values in the slots, rate 33's as well as
  the other paths' (rate 33's own stream holding no frame of rows 18..31; its first form gave rate
  33's states no word and did not say so, which hid the repeat loader's defect) ([DVSI
  parity](dvsi-parity.md#november-2026-rate-33s-pulsed-rows)).
- DVSI's low band (`test_subframe_synthesis`, `test_unvoiced_subframes`, `test_params`, `test_p25_tones`;
  [DVSI parity](dvsi-parity.md#dvsis-low-band)): the fixed third-order high-pass at 75 Hz against its
  factored form in double, gain and phase within 2e-7 at every bin of the unvoiced transform and on a
  sweep of harmonic frequencies, 1/sqrt(2) and 3 pi / 4 at 75 Hz, and every class of float by its bits
  (`test_low_band_dvsi`): 0 for both at +0, -0, subnormals, negative values, -infinity and NaNs of
  either sign, 1 and 0 at +infinity, a gain of 0 and the phase's limit 3 pi / 2 (to 1e-6) at FLT_MIN,
  and far above the corner, from 75 kHz to FLT_MAX across the switch to the uncancelled form at 76.8
  kHz, the phase against its series in 75 / f to 2e-7 of its value and the gain exactly 1; the
  second-order filter's own tests unchanged; the unvoiced subframes under DVSI's filter with each
  subframe's corner (160 and 190 Hz) against the equations, the bins under the corner zero after the
  band's scale is taken from its whole power, a corner exactly at a bin's centre (62.5 and 187.5 Hz)
  keeping that bin, which the float above it removes (each by more than four times the comparison's
  tolerance), and bands above both corners playing the same bits cut and uncut
  (`test_dvsi_subframes_match_equations`); the tracker's rule (`test_low_cut_tracker`, in D-STAR's,
  P25's and rate 33's renderings, none in ProVoice's): 110 Hz on a fresh state and as the first
  frame's corner, then fifteen kinds of model (fully voiced; a top, bottom or middle band unvoiced; a
  band with no state; no voiced band; a tone mark; a silence mark on a fully voiced model; the AMBE
  silence model fully voiced; the silence pitch with the other codec's harmonic count; a reserved
  code with and without every band voiced; every band voiced at a subnormal and at an infinite pitch,
  no pitch by the library's class), each moving it or not as the rule says in that rendering
  and each advanced (`mbe_advance_subframes()`) storing what rendering stores, the stored corner the
  tracker before capped at 200 Hz, the ceiling while a 252 Hz stream takes the tracker past 240 Hz and
  the plateau coming down to 180 Hz, a caller's pitch keeping the tracker at 500 and 50 Hz; the range
  and the silence models (`test_low_cut_range`: every pitch code of the three codecs, the pulsed rows'
  grid and every D-STAR voicing included, decoding to 50 to 500 Hz; D-STAR's b0 124 at the silence
  pitch with 14 harmonics, rate 33's b0 124 and 125 with 15 and the silence mark, and no voice code of
  either at the silence pitch whatever its harmonic count); the knee (`test_low_cut_knee`); the cut's level (`test_low_cut_level`); the unvoiced
  cut through the rendering (`test_low_cut_unvoiced_frame`); the slots as caller state
  (`test_untrusted_low_cut`: 24 bit patterns in each slot, each playing and storing as the value it
  reads as, and every value read, the bounds 50 and 500 (tracker), 50 and 200 (corner) among them,
  playing otherwise than the value a rejected one falls back to; a state without the subframe mark and
  one the TIA rendering wrote reading as a fresh one; ProVoice reading neither and storing 0 in both)
  and moved between renderings (`test_low_cut_between_renderings`); through the public data paths,
  one test per row of the table of frame kinds in [DVSI parity](dvsi-parity.md#dvsis-low-band), each
  frame's stored tracker against the rule computed in the test on the model the frame renders (or the
  tracker before, by bits, for one that holds it): D-STAR's voice, lost and repeat-limit frames, its
  error-level mute, the resume, tone entry after an audible and an inaudible frame, tone tails
  (`test_low_cut_dstar_path`), b0 124 and a reserved code that TIA-102.BABA's smoothing voices
  throughout (shown first) left unvoiced by D-STAR's and holding the tracker, a fully voiced frame
  under errors moving it, and a caller's silence mark on the history (`test_low_cut_dstar_smoothed`); P25's voice, mute, repeats,
  reset model at five error rates, a reserved code voiced throughout and a caller's silence mark
  (`test_low_cut_p25_path`) and its tone model (`test_tone_model`); rate 33's voice, silence, repeat,
  mute and tone frames (`test_low_cut_r33_path`), one to three valid frames the error rate mutes, a
  muted invalid frame after them and after a heard frame, tone entry at an ordinary and at a muting
  error rate (`test_low_cut_r33_mutes`), a silence frame voiced throughout heard and muted, its repeat
  and the fade after it, a pulsed row voiced throughout and a caller's silence mark
  (`test_low_cut_r33_smoothed`, the review's reproductions among them); the table's conditional rows
  on the histories that hold the tracker (`test_low_cut_conditional_rows`: D-STAR's tone entry and
  single-tone tails after a frame with no voiced band, a caller's silence mark through D-STAR's fade
  and muted repeat, rate 33's muted row-16 frames, a fade that drops a caller's mark, the lost frame
  after a muted tone with the error rate still high, the repeat limit under a held tone); and caller
  states of every float class of pitch at harmonic counts 1 and 56 playing finite samples
  (`test_low_cut_caller_pitches`). The independent rendering of the waveform tests (`run_waveform()`)
  renders the low band in its own arithmetic in all four subframe renderings (the filters from their
  factors at the one float frequency the library forms, the cut at each model's corner, the knee at
  that frequency) and carries the tracker as the library does, a float rounded once a frame; each
  frame's stored tracker is checked as one step of the rule from the tracker the frame before left,
  and its stored corner by bits. The tracker comparisons (`track_is()`) are bit for bit in the builds
  where the test forms the step as the library does (`MID_PITCH_INEXACT` 0: dev-debug,
  asan-ubsan-debug, notones-debug and the Debug build with SIMD), and elsewhere (dev-release and both
  Clang LTO builds with fast-math, the Debug `-march=x86-64-v3` build, which fuses multiply-adds, and
  both 32-bit builds, whose evaluation method is 2) the stored value must be the exact step rounded to
  nearest, within half its spacing and 1e-7 of it, which a value one ulp off fails unless the
  exact step lies within 1e-7 of a spacing from a tie (`TRACK_TIE_BAND`), where either float passes:
  every compared step is checked for that, and none of the file's 741 steps lies there
  (`test_low_cut_ties`, which also takes a case inside the band: T 110 Hz, pitch bits 0x3d8504c0, 3.9e-8
  of a spacing from the tie); what that bound cannot catch is a step formed
  otherwise that rounds to the same float on every frame of the streams (none found: the step formed
  in float rather than double and the tracker an ulp off fail both in the Debug build and in the Debug
  `-march=x86-64-v3` build, where the bound applies, and so does the pitch's class weakened to
  "greater than zero"). Mutations, each failing a test (`test_subframe_synthesis` unless named; the table, run
  in the Debug build, is in the change's report): the power 1 and 3; a Butterworth magnitude for the
  knee; the ceiling removed or on the tracker; a first value of 100 and of 120; the rate halved and
  doubled; the tracker moved by a frame with one band unvoiced, by one with no voiced band, by a tone
  model, by a silence mark, by the AMBE silence model; the silence model told by its pitch alone, or
  given to P25's rendering too; not moved by `mbe_advance_subframes()`; stepped twice; the corner read
  after the frame's own step; the cut on the mid-frame model only, applied to ProVoice, to the TIA
  rendering (`test_params`) or to the stored model; the third-order filter in ProVoice; the old filter
  in rate 33's, P25's or D-STAR's rendering, or in P25's unvoiced bins alone; the last frame's own model
  at this frame's corner and the mid-frame model at the last frame's; the stored tracker read without
  its range or without the subframe mark; stored corners of exactly 50 and of exactly 200 Hz
  rejected; the pulsed bands not cut; the tracker not kept in range, an ulp off or its step formed in float;
  the pitch's class weakened to "greater than zero"; the unvoiced bins
  scaled instead of zeroed, zeroed under 0.9 of the corner, the bin at the corner removed, the old
  table in DVSI's bins, the new one in ProVoice's (`test_unvoiced_subframes`); the unvoiced cut on the
  mid-frame subframe only; the filter's gain at +infinity, subnormals and NaNs taken as frequencies,
  the phase formed directly far above the corner (`test_params`); the tones' start phase on the old
  filter (`test_ambe2400_frame_types`, `test_ambe2450_frame_types`, `test_frame_paths`). No encoder
  synthesizes a model, so a cut applied to the stored model changes no encoder's bits; it is caught by
  the state the rendering returns.
- Four rules of DVSI's P25 decoder, and the two of its pulse train (`test_params`,
  `test_subframe_synthesis`, `test_frame_paths`, `test_p25_tones`, `test_p25_rendering_copies`; [DVSI
  parity](dvsi-parity.md#november-2026-four-rules-of-dvsis-p25-decoder)): the pitch of every P25
  code, all 208, by bit pattern against `2 pi floor(2^21 / (2 b0 + 79)) / 2^19` formed in the test in
  double and rounded once, at or below eq 46 by less than a grid step, L pinned against a table of
  the 208 harmonic counts and K from it, through the public decoder and the data path, ProVoice's
  nominal pitch unchanged (`test_imbe_pitch_law`); the pulsed state's code tests on the grid
  (`test_p25_code_tests_on_the_grid`); the onset columns' edges (`test_p25_onset_edges`: at least
  5.97e-5 of a harmonic from a whole number at the grid pitch, 1.55e-4 at ProVoice's nominal one).
  P25's mid-frame pitch (`test_p25_mid_pitch_pairs`) against the floored quadratic with the fitted
  excess formed in the test from its statement (the mantissa by halving and doubling, not
  `frexp()`) over every ordered pair of the 208 codes, each code against itself included, bit for bit
  in every build, on the grid; on every pair D-STAR's and ProVoice's renderings the geometric mean
  in float and rate 33's its own (the wave against the test's reference rounded once, by its bits
  where the build's double arithmetic is the test's, within an ulp elsewhere; the geometric mean at
  equal codes); its range: pitches that are no positive normal float (zero, negative zero, the
  smallest and largest subnormals, both infinities, both NaNs, negative pitches) in either model
  giving no pitch and no voiced band, the largest pair of equal floats whose fundamentals' product is
  at most 2^64 giving the quadratic's pitch and the next none, two models at w0 2^70 none (the
  review's pair, which the first form gave a pitch), pairs at `FLT_MAX` none, 2^70 with its inverse
  the quadratic's pitch, a product of 2^-37 a pitch and one of 2^-40 none. The pulse train
  (`test_p25_train_by_steps`, run first): from a stored phase of exactly 0, the phase after 12
  frames at each of the 37 codes DVSI's pulse-train vectors hold long enough to read, in whole steps
  of 2^-19 cycle, equal to `12 x 160 floor((n + M) / 2)` modulo a cycle and `floor((n + M) / 2) - n`
  equal to DVSI's (pinned), rendered and advanced unrendered alike, any code that misses named on
  stderr; codes 80 and 81, 53 and 54, 21 and 22 alternating, odd and even sums both met; an interval
  off the grid (code 21's pitch an ulp up) and one across an octave (code 21 then 81, the second
  marked as a tone model so that its own model stands at mid-frame) against the test's linear sweep
  (`reference_advance()`) within 1e-7 cycle (the stored phase is a float) and not the floored
  count; D-STAR's, rate 33's and ProVoice's renderings at 80 then 81 and at 80 then 81 marked as a
  tone model (every end on the grid, the first sum odd: a floor would move the phase by 7.6e-5)
  keeping their linear sweep. The phase source (`test_p25_phase_source`): a P25 own model's phases
  against the library's kernel run in the test on `log2Ml` plus `-log2(MBE_UNVOICED_MAGNITUDE_FACTOR /
  sqrt(w0))` on the bands held as unvoiced, a voiced band and a band with no state as decoded;
  compared by bits where the library is built without fast-math (dev-debug, asan-ubsan-debug,
  notones-debug, the SIMD and `x86-64-v3` Debug builds and both 32-bit builds) and within 1e-6 rad
  where it is built with it (dev-release and the two Clang LTO builds), where the tolerance would not
  catch a step formed in float instead of double; the order of the step and the floor: an unvoiced
  band at -20.1 (b0 140) that the step lifts across the floor, against the same band floored first
  (it differs), one at -40 that stays under, and a NaN, a negative NaN and both infinities, in an
  unvoiced and in a voiced band, entering at the floor exactly; the tail following an unvoiced band
  L; the other renderings' own models the plain kernel's; the step's response at each distance from
  the voicing boundary; the mid-frame envelope; a tone model as the decoder plays one (DTMF 1, b0 53,
  harmonics 4 and 7) read as decoded, and the same structure on b0 140 with code 53's word and with
  the review's word `0x01ff0704`, the mark without the word, other harmonics, another flag and
  another band sounding read as speech. The tone model's test through the public paths
  (`test_p25_tone_model_forgeries`): a stream plays a real DTMF 1 frame, quantized by the IMBE
  encoder's quantizer (the played levels about 201.638 and 201.304), and then a voiced b0 80 frame; each of 23 forgeries of its last frame (the review's, a code with no rows,
  a row of another code, harmonics no row has, the pitch an ulp off, another code's L, another code's
  K, L one less with K kept (21 -> 20), another magnitude at 1e-3, another at -0, a tone harmonic
  unvoiced, voiced at 0 and at a NaN, both tone harmonics at 0 and at -0 (in the droops' ratio, so
  that only the levels' positivity refuses them), the two levels 1 and 100, their ratio off the
  player's by 1e-3 and by 2e-6 (outside the 2^-20 allowed), a `log2Ml` a NaN, +infinity and
  -infinity, the mark alone, the word alone, the mark alone on a speech model, a harmonic the word does
  not name voiced) plays exactly as the same history without mark and word, the next frame's mid-frame
  model in P25's rendering the one after that history, not its own,
  samples and all three returned states, through the P25 data path, ProVoice's frame entry point and
  the P25 data path with ProVoice's flag, and D-STAR's and rate 33's data paths (their own words
  kept); the real state, the ratio off by 2e-7 (inside 2^-20) and a `log2Ml` at the smallest
  subnormal (finite) act in P25's alone, and differ from the history without them. The tone's levels
  decided where it is taken (`test_tone_levels_decided_once`, `test_p25_tones`): a repeat of a played
  DTMF 1 history whose tone magnitudes a caller set to `FLT_MIN`, the others 0, would be played at
  subnormal levels; it plays as the same history with the word cleared, samples and all three states
  alike but for the word, unmarked. A call-progress tone taken on its stored values
  (`test_untrusted_call_progress_states`): the review's inputs through the repeat path, each playing as
  the same history without its word, sample for sample (a ring history at code 186 with harmonic 6 at
  bits `0x0186f74d`, under 2^-20; FLT_MAX at harmonic 6; a dial history at 2^34 and 2^-120, levels 10
  and 20 with `log2Ml[1]` a NaN, harmonic 5's own voicing cleared in a band the word reads voiced,
  harmonic 4's voicing 2, harmonic 9 at -0 (the take test's +0 is by bit pattern), other magnitudes
  of -0.2, the tone at 2^20 with harmonic 9 at 2^20 and an ulp; the same at 2^20 itself and the plain
  levels 10 and 20 playing the tone), and a genuine dial model with its levels replaced by `FLT_MIN`
  and `FLT_MAX` no tone model, the next frame as after the same state unmarked. A decode's own
  call-progress word past the stored range (`test_decoded_progress_word_past_the_range`): three clean
  frames from an initialised state decode on the third to the word `0x015c0504` (code 92's row,
  harmonics 4 and 5) with tone magnitudes over 2^20; the frame is unmarked, no tone model, and a
  repeat of its history plays sample for sample as the same history with the word cleared. Production
  calls the checks need run outside `assert()` (`require()`). The levels across the stored range (`test_progress_levels_ladder`): each
  call-progress row with two different magnitudes from a ladder 2^-21, 2^-20, 2^-19, 2^-5, 1, 2^7, 2^19,
  2^20, 2^21 (each against the rung three on), every other magnitude 0, `log2Ml` 0, -2 and -4 (no
  quiet-frame gain, an intermediate one, its floor): taken exactly when both lie in [2^-20, 2^20]
  (60 taken, 48 refused), every model left marked accepted by the predicate as the frame played and
  as the next frame's previous model, whose own model then stands at mid-frame. The one-amplitude rows
  (`test_one_amplitude_rows_keep_the_mark`): every one at tone magnitudes 2^-126, 2^-100, 1, 2^60 and
  2^126, `log2Ml` -4 and 0, every model left marked accepted (928 taken, 232 refused: 2^-126 in every
  row, whose level is subnormal). The current model's marks after a tone model
  (`test_current_marks_after_tone_model`): `MBE_FRAME_MARK_PREVIOUS_HELD`, `PITCH_ABSENT`,
  `PITCH_CARRIES` and `TONE` on a b0 25 frame after a DTMF 1 tone model, in P25's rendering its own
  model at mid-frame and the samples, pulse state and generator those with no mark; in D-STAR's, rate
  33's and ProVoice's renderings the mid-frame model as before (the hold holding the tone model, `TONE`
  the frame's own, the others the ordinary model, as after the same model unmarked) and their samples
  and generator those after the same model with its mark and word cleared; the frame after (a voiced
  code-80 frame): the frame with no voiced band stores an empty train after a tone model, so after
  `PREVIOUS_HELD`, `PITCH_ABSENT` and `TONE` it plays as after the unmarked frame and after
  `PITCH_CARRIES`, which carries the pitch, it differs. The frame after a tone model rendered and
  advanced (`assert_advance_as_render()`): from the state the data path hands the synthesis (the
  frame's model as rendered, everything the synthesis writes cleared, the generator where the frame
  before left it), rendering and advancing leave the same train, slots, phases and generator, and
  those the data path left. The waveform reference (`test_waveform_through_changes`) takes the frame
  after a tone model's mid-frame model from its own rendered model, voicing by its own 500 Hz columns
  and magnitudes, in its own arithmetic (halving the library's post-tone mid-frame magnitudes fails
  it), with a dial-tone model at code 141 of its row's group followed by voice and by a frame at code
  80's pitch voiced in its first six harmonics. The own models by columns
  (`test_p25_own_columns`): at every code, with the voicing ending after, starting at and lying only
  at each harmonic, against the reading formed in the test, its own models built in the test
  (`reference_own_model()`, not the library's) and its magnitudes moved across the factor rounded to
  float, as the library forms it, compared by bits without fast-math and within 4e-7 with it (up to
  2.05e-7 seen in dev-release; there a factor formed in double would pass); the forged structure on b0 60 read by the columns. P25's
  copies of the shared code (`test_p25_rendering_copies`, which compiles `src/core/mbe_subframe.c`'s
  static functions into the test): over every ordered pair of the 208 codes, each with one of 64
  pairs of eight voicing classes, the copies give what the shared code gives where P25's rules do not
  apply, band states exactly and floats by their bits (in the 32-bit Release build, where the two
  bodies round apart under x87 excess precision, within 1e-5 with both values finite by their bits,
  1.34e-6 the largest seen) (43,264 pairs, about 1.36 million mid-frame bands by the columns, 676
  fills under the rule); the test compiles the file into its own translation unit with the test's
  flags, so in a library built with fast-math it compares the two bodies as those flags compile them,
  not the library's object, and the static analyzers see it whole (the models' harmonic counts
  bounded before the copies are called). Fast-math applied to the tests themselves through
  `CMAKE_C_FLAGS` on x87 (`-m32 -mfpmath=387 -ffast-math`) is not a supported test configuration (the
  project's builds put fast-math on the library alone); there this test's phases differ by up to
  7.89e-5 of the larger of 1 and their value, against its 1e-5 limit, because the mid-frame phase is
  formed from differences of log2 amplitudes, which carry a last-place difference between the two
  bodies into the phase, while pitch, band count and voicing agree. `test_ambe2400_tone_train` and
  `test_ambe2400_tone_exit` pass there since their oracle rounds the pitch law to float where it
  stores it. The same test runs the floored train's grid test
  (`p25_grid_steps()`) on every point of the grid, 1 to 2^18 steps with the Nyquist point, each with
  its canonical float giving its count, and on both floats beside each, which fail; and the phase a
  floored interval stores at a whole cycle, tested as stored (6553 steps from 48 2^-19 - 2^-56 reach
  1 - 2^-56 cycle, which leaves exactly 0, and the octave step to 3276 after it launches its pulse at
  sample 80; with the phase tested unrounded the 32-bit Release build stores 1.0 and fails). Its
  comparator fails an infinity or a NaN in either mode, its own bits included, and +0 against -0 in
  the exact mode (`check_comparator()`). The independent rendering of the waveform tests (`run_waveform()`) takes P25's
  mid-frame pitch with the excess, the train's floored means, its phase inputs and its own models'
  voicing from its own arithmetic (`reference_p25_mid_pitch()`, `reference_advance()`,
  `reference_phase_input()`, `reference_own_model()`, `reference_own_voicing()`), over a stream that
  now holds runs of frames at code pitches (80, 81, 53, 54; at the level of the frames before them:
  the tolerance is absolute, and at amplitude 16 a fully voiced frame of 27 harmonics differs by up
  to 0.055 of a sample's 100 or more with or without the floors). The train's ownership of its
  pulses (`test_p25_train_ownership`): the review's stream (codes 172, 65 and 203, every band voiced,
  through `mbe_processImbe4400Dataf()` from a fresh state: the third frame's stored times hold no
  duplicate) and its second reproduction (code 7, the stored phase `0x1.afp-5f`, then code 52);
  chains of floored frames over neighbouring codes from nine stored phases (0; 0.25 and 2^-18, on the
  grid; 2^-19 + 2^-30, 2^-11 of a step past a grid point; the smallest subnormal; 2^-100; 1 - 2^-24,
  31/32 of a step past one; two floats 0.516 and 0.047 of a step past one), the test's reference
  restarting each frame from the phase the library stored, so that it checks each interval's
  ownership for the phase presented to it, not a chain's exact count, each frame's stored pulses equal to the test's own count of the whole numbers crossed
  (`count_crossings()`, one by one in integers), no two stored times nearer than half the shortest
  period, and rendering and `mbe_advance_subframes()` ending alike (count, times and phase by bits);
  the grid's last point (262143 then 262144 steps from phase 0 leaves 524208 steps); the octave
  brackets on the whole numbers: 8736 then 5460 (exactly 8/5) from phase 0.25 floored, the nearest
  pairs on both sides of all four edges, and each edge exactly at 40 pairs, among them pairs whose
  floats' ratio a float test would put inside the bracket.
  Mutations (the third fix round's list, 61, each applied to the head in a copy, the six tests
  `test_params`, `test_subframe_synthesis`, `test_frame_paths`, `test_p25_tones`, `test_golden_pcm`
  and `test_p25_rendering_copies` built in Debug and run, but the phase stored unrounded, built as
  the 32-bit Release build, the only kind that shows it; on `e42a5a1`, the last commit that changes
  the library or a test, all 61 fail a test, the first-failing assertion of each in
  `build/mut/mutations4-final.log` outside the repository; the second round's 59 failed on
  `ecb78d0` and `5369c52` too): the tone taken on its decoded magnitudes alone, without the levels'
  normality (`test_p25_tones`); the phase stored unrounded (`test_p25_rendering_copies`); the grid 2^-18 and rounding in place of the floor; the mid-frame value rounded,
  unfloored, in float, with no excess (fails at b0 51, 53, 75, 80, 94, 95, 164), with its constant
  only (53, 75, 94), with twice the excess, with nodes 1, 1.4 and 2, only where the pitches differ, in
  ProVoice's, D-STAR's (also `test_golden_pcm`) or rate 33's rendering (also `test_params`), with no
  range check and with a range of 2^128; the train's mean unfloored, rounded up, floored only at equal
  codes, left out, in ProVoice's, D-STAR's or rate 33's rendering, across an octave and for pitches off
  the grid; the pulses owned by the rounded time (the first form); the grid's bound tested before n
  (refusing 262144) and after it; the octave decided on the two floats' ratio, and each bracket's edge
  taken inside (down and up); the phase step with its sign reversed, on voiced bands, on bands whose
  log2Ml is not finite, left out of the mid-frame envelope, and leaking into ProVoice's, D-STAR's
  (also `test_golden_pcm`) or rate 33's own phases with the column dispatcher untouched (phase only);
  the last frame's own model read by the bands; the reach 0 and 500 Hz; the first edge 500 Hz; a
  turned band keeping its magnitude; the unvoiced factor formed in double; P25's copy of the column
  test with a reach a hertz longer and of the filler with one magnitude moved
  (`test_p25_rendering_copies`); the tone model's test by structure alone, without the row, without
  the pitch, without L, without K, without the zero magnitudes, without the positive tone magnitudes,
  without the levels' ratio, with a ratio tolerance of 1e-5, with the ratio taken without the droops,
  without the finite `log2Ml`, with a finite test that lets infinities through, without the mark and
  without the flag. In the first fix round's list (46), five survived the tests as first written (the
  train in ProVoice's, D-STAR's and rate 33's renderings, across an octave, and the tone magnitudes'
  positivity; `build/mut/mutations2-first.log`); in this round's first run two more did (an octave
  bracket's upper edge taken inside, which an exact 3/5 with an even sum cannot show, and the tone
  magnitudes' positivity again, which the levels' ratio had come to cover) and one edit no longer
  applied to the code (the unfloored mean, then re-aimed; `build/mut/mutations3-edb277f.log`), and the
  tests were strengthened before the run above.
  The differential harness (outside the repository, `build/harness/pd_diff2.c`, built against the
  baseline's library and the head's in the ten local configurations) enumerates rather than draws:
  the pitch every D-STAR code (0 to 127) and every rate-33 code at every V/UV row (0 to 31) decodes
  to; caller states forged on every pitch of a list of 1,004 (D-STAR's 124 decoded pitches, P25's 208
  in three forms, the old law's, the grid's and eq 46's nominal, rate 33's 120 at row 16 and 120 on
  the band grid at row 18, and 16 extreme float classes: zeros, subnormals, `FLT_MIN`, `FLT_MAX`,
  infinities, NaNs, a negative, pi, 2^31, 2^70, 2^-32, 1) crossed with each of 12 voicing classes
  (none, all, a low region, alternate bands, a lone harmonic, the top only, the isolated last band,
  states 2, -1 and 7 among voiced and unvoiced bands, a tone structure, the ends); on each such state
  one of 24 mark-or-word cases (every mark, values that are none, pulsed-row words, tone words real
  and forged with the tone structure, the review's word, other words in `Vl[0]`), one of 12
  log-magnitude classes in `log2Ml` (NaN, infinities, -20.1, -40, 1e30, `FLT_MAX`, subnormal, zeros),
  one of 7 magnitude classes in one `Ml` (none, NaN, +infinity, 1e30, `FLT_MAX`, subnormal, -0), one
  of 9 slot cases in slots 34, 35, 37 to 39 and 95 and one validity count in slot 36 (-11 to 3), each
  in its own field; a forged state on every frame of every stream, put into one of the three slots
  before one frame of each of 23 paths (the D-STAR, P25 and rate-33 data paths, float and short;
  D-STAR's, rate 33's and P25's frame paths, hard and soft, float and short; ProVoice's four frame
  paths and the P25 data path with its flag), the frames enumerating each path's codes (rate 33's
  every b0 at every row, ordinary voice frames of rows 18 to 31 included) with their other bits from
  a fixed sequence and the error counts and flags enumerated; the decode-only frame entry points,
  D-STAR DV packing, `mbe_classifyAmbe2450Frame()`, the tone, silence and comfort-noise synthesizers,
  `mbe_spectralAmpEnhance()`, `mbe_applyAdaptiveSmoothing()`, `mbe_useLastMbeParms()`,
  `mbe_synthesizeSpeechf()` and `mbe_synthesizeSpeech()`, the three encoders through their float,
  short and frame entry points over forged histories, and TETRA (`mbe_tetraDecodeFrame()` over 6,000
  frames with bad-frame patterns and a reset); every byte of all three returned states hashed after
  every frame, no slot zeroed. It prints its own coverage, by factor assignment: `COVERAGE forged
  states 12048 (every frame of every stream), pitches 1004, pairs reached: vm 288/288 vl 144/144 vs
  108/108 ml 288/288 ms 216/216 ls 108/108 mmc 168/168; pitch x voicing 12048/12048; 1504 states take
  a tone structure over their voicing class` (v voicing, m mark, l log class, s slot case, mc
  magnitude class); and as the forged states hold them, after mark cases 19 to 21 write the tone
  structure (class 10's bands, harmonics 4 and 7 at 120) over the voicing class: `COVERAGE as held
  (after the tone structure's overwrite): avm 255/288 avl 144/144 avs 108/108; distinct (pitch
  index, Vl[1..56]) 10176 of 12048 states; the 23 decoder streams forge every index on every frame;
  the TIA rendering (mbe_synthesizeSpeechf()) forges every second index, the encoders' histories
  every seventh of their 2,000 frames, the public helpers one index a frame`. So 33 mark-by-voicing
  pairs are not reached (the three tone-structure marks with the other 11 voicing classes), and
  10,176 distinct pairs of pitch and voicing are, not 12,048 (classes coincide at some harmonic
  counts). ProVoice entered from the states the D-STAR and rate-33 streams leave, with the low cut's
  slots changed in all three, plays the same samples for 200 frames, and every byte of the returned
  states is compared after every frame: `prev_mp.noiseOverlap[38]` and `[39]` differ after the first
  frame (they keep the values they entered with), and from the second frame on the states are
  equal; the baseline (`f725a66`) and the branch below (`1e531f8`) do the same, so
  it is the branch point's behaviour, not this change set's. Built against the branch below's head
  `1e531f8` and the merged head `ecb78d0`, again against `5369c52` (the tone predicate's structure
  loop moved into a helper), each time with every PROTECTED line (4,252, the two coverage lines and
  the ProVoice lines among them) the same in each of the ten local configurations; and, in its
  present form (three coverage lines), against `c18d306`, the last commit that changes the library
  or a test (the third review's fixes in), in the ten configurations: every PROTECTED line (4,253)
  the same in each, and only P25's lines change (215: the 208 decoded pitches, its six streams and
  the IMBE encoder's `cur_mp`), P25's lines in the dev-debug build those of the head before the
  merge. In the second fix round each library edit was first run against the commit before it, every
  line the same: the pulses' ownership (`e249b64` against `f24ed64`, the first form of the harness)
  in the 32-bit Release and GCC fast-math LTO builds, the analyzers' zeroed arrays (`edb277f`
  against `e249b64`) in those and the Clang LTO build. What it leaves out: MSVC
  and macOS builds, concurrent threads, caller states outside these classes, and combinations beyond
  the pairs crossed (no triple of factors is enumerated in full).
  Valgrind (memcheck, full leak check, the merged head's dev-debug build) on `test_params`,
  `test_p25_tones`, `test_frame_paths`, `test_subframe_synthesis`, `test_p25_rendering_copies`,
  `test_golden_pcm` and `test_ambe_block_lengths`: no invalid access, no uninitialised read, nothing
  definitely or indirectly lost; the five tests that synthesize through the library report two
  blocks "possibly lost" (1,095 and 4,167 bytes) and two still reachable (144 and 2,752 bytes), all
  the thread-local transform plan's (`mbe_fft_plan_alloc()`, which a thread keeps until it exits),
  which valgrind counts as two errors; a Debug build of the branch below (`1e531f8`) shows the same
  four blocks in `test_params` and `test_subframe_synthesis`. On `c18d306` (`test_p25_tones` again on
  `e42a5a1`) the tests this round
  changed (`test_p25_tones`, `test_p25_rendering_copies`, `test_subframe_synthesis`) show the same:
  no invalid access or uninitialised read, the same two possibly-lost blocks in the two that
  synthesize through the library, none in the copies test.
  Preflights: `tools/preflight_ci.sh` and `tools/quality_preflight.sh`, both with `--base 1e531f8`
  (the branch below as merged), pass on `5369c52` (their first run, on `0e08319`, failed Lizard's
  complexity limit on the tone predicate, 16, and IWYU on the copies test's include of `mbe_math.h`;
  `5369c52` fixes both); and again on `e42a5a1`, after the third review's fixes (their first run
  there, on `c18d306`, failed clang-tidy and scan-build on the tone test's floating-point loop
  counter, which `e42a5a1` replaces with an integer rung). The quality preflight's Gitleaks scan again covered no commit (`0 commits
  scanned`, `scanned ~0 bytes`: the container cannot resolve a linked worktree's Git directory, and
  the job reports success). Instead the pinned image (`tools/ci-dependency-pins.env`) with the
  repository's `.gitleaks.toml` scanned `f725a66..HEAD` in a clone of the branch outside the
  worktree (`build/scripts/secretscan.sh`, its log `build/secretscan.log`, both outside the
  repository): at `0e08319` the range held 45 commits by `git rev-list --count`, two of them merges
  (`ecb78d0`, and `b88c102` of the branch below), and the scanner reported `43 commits scanned`, no
  leaks; the commits after it are scanned the same way before the branch is handed over.
- P25's quiet frames (`test_p25_quiet_frames`, `test_frame_paths`, `test_golden_pcm`,
  `test_imbe7200_encoder`; [DVSI parity](dvsi-parity.md#p25-quiet-frames)): the gain function
  against the test's own arithmetic (`QUIET_K`, `QUIET_X0`, `QUIET_FLOOR`, the documented constants,
  each step a stored binary64 operation as the library's, the same bound on `|log2Ml|`), by its bits in
  every build: exactly 1 at and above the knee and for +FLT_MAX, the floats on either side of -1.73,
  the slope at -2.0 and -2.4, the floor (1/4 exactly) from two floats under the lower knee down (-2.9,
  -2.842205, -10, -2^20), no gain beyond 2^20 in every band (the float beyond -2^20, -1e30, -FLT_MAX)
  and the bound's two sides in one band (2^20 and the float under it take the gain, the float over it
  none, with either sign), no gain for L 0, -1 and 57 and a gain for 1 and 56, no gain (1 exactly) for a
  NaN of either sign or an infinity in any of the 56 harmonics (336 states) and the test's gain for
  zeros of either sign, subnormals, FLT_MIN, +-FLT_MAX and +-1e30 in any harmonic (504; the last four
  beyond the bound), the slots past L (NaN) not read, monotone and continuous across both knees over
  4,000 float neighbours each; the arithmetic's edge cases with expected values written as bit patterns
  computed outside the test (Python's binary64, glibc's `exp2()`; the four gains that are `exp2()` results
  between the knees by their bits with glibc and `FLT_EVAL_METHOD` 0, within one last place elsewhere,
  their margins from the rounding midpoint 0.051, 0.313, 0.462 and 0.353 of a place): the mean exactly on the knee (L 4,
  and L 51 where the reordered form K S / L - K X0 is -2^-51), the doubles beside it (no gain;
  0x1.ffffffffffffdp-1), L 55 at -99/55, two cancelling histories beyond the bound (2^58, -23, -2^58,
  and the second review's 2^58, 32 + 2^-12, -2^58, -23, which x87 summed to another value than binary64)
  giving exactly 1 at the helper and through a public repeat (the rendered magnitudes equal those of
  the flat 0 history by their bits, and differ from those of the flat -3.2 one), a history within the
  bound whose binary64 sum loses a term an extended register keeps (2^20, -2^-40, -2^20 and seven
  -3.2: 0x1.0b2ad7ecc9836p-1, against ...9614p-1 from an extended sum), DVSI's `dtmf` frame
  3185 as decoded (0x1.32d283f8e55f5p-2; the 32-bit x87 builds give ...f6p-2), the product (Ml 0x1.4affa2p+0
  times 0x1.2e561292a499p-1: 0x1.86e8dcp-1, where one rounding of the exact product gives
  0x1.86e8dap-1), and a mean of -2^20 raising no underflow, overflow or invalid exception (FE_INEXACT is
  not checked: the mean's and the exponent's roundings may raise it); P25's data path against a replica that
  renders the model the data path committed with the library's enhancement, smoothing and synthesizer
  and the test's gain in between: quiet frames at the lowest gain index and across the curve, with and
  without voiced bands, and loud ones (the rendered magnitudes and samples by their bits where
  `QUIET_EXACT`, which holds in the builds without fast-math and with `FLT_EVAL_METHOD` 0; elsewhere each
  magnitude finite and within two float steps of the same sign (where a forged history repeated holds a
  non-finite magnitude, a non-finite rendered magnitude must be the same bit pattern in both), and each
  sample finite and within 1e-5 of the larger of the two frames' peaks; loud frames and frames of no gain by their bits in every
  build), every band g times its unscaled magnitude, the history the public decoder's model, unscaled;
  lost frames (repeats 1 to 3 rendering the stored model's magnitudes bit for bit as the frame they
  repeat did, the 4th muted, the reset model after it unscaled); a frame the error rate mutes leaving
  the rendered case's state, every field by its bits but `previousUw` (advancing leaves none) and the
  muting threshold (the replica raises it to render), where `QUIET_EXACT`, and elsewhere its magnitudes
  (within the tolerance) and its voicing only; smoothing that voices a harmonic of a quiet frame; the
  returned `cur_mp` equal to the rendered model in `prev_mp_enhanced`; a scaled frame the error rate
  mutes playing the P25 mute noise (the thread's generator seeded alike); a tone model at its own level;
  forged tone states through a repeat (the real word, no word, another code's word, the flag alone, the
  TONE mark alone, impossible levels, non-finite, subnormal and negative-zero magnitudes and log2
  magnitudes): no gain exactly when the frame plays a tone model, otherwise the gain of its mean;
  ProVoice with its flag and through its own frame entry points (float and 16-bit) on quiet, lost and
  muted frames, as without the gain, the samples and every state field compared, muted frames included
  (the comfort-noise generator seeded alike); caller states with non-finite, subnormal and huge
  `log2Ml`, -2^20, NaN past L and L 0 and 57 (finite samples; no gain beyond 2^20, the floor at -2^20);
  and `mbe_synthesizeSpeechf()` playing a quiet model as the same model with `log2Ml` 0.
  `test_frame_paths` checks each P25 16-bit entry point against the rounding to nearest of its float
  twin and each ProVoice one against the truncation of its float twin, sample for sample, and P25's
  data, hard-frame and soft-frame paths, with and without a result pointer, on a stream of four voice
  frames and four lost ones (three repeats, the 4th muted), each 16-bit sample the rounding of its float
  twin's, the repeats and the muted frame each holding samples that rounding and truncation tell apart.
  `test_golden_pcm` holds three P25 sequences: loud at the base's float hashes (`0724a02`'s since the
  merge onto the P25 decoder; its int16 hash the rounding of those), quiet at hashes of its own,
  quiet-as-ProVoice at the base's, and since P25's tone path a fourth, `imbe-tone` (quiet voice, eight
  dial-tone frames at code 141 of the dial row's group under a quiet-frame gain of about 0.53, then
  voice). Since the gain step at 23 harmonics the loud and the tone sequence, which hold three and
  two frames of 23 harmonics, have hashes of their own, and since the prediction's upper edge the
  quiet sequence and its ProVoice twin new float hashes (the 16-bit ones stay). The P25 loud, quiet
  and tone sequences are exact only under glibc (they render through the
  platform's single-precision libm) and with a measured evaluation method (the declared
  `FLT_EVAL_METHOD` and two probes on volatile operands agreeing): 0 the standard hashes, 2 (x87, the
  32-bit Debug build) the loud sequence's own 16-bit hash, anything else (-1: GCC's `-mfpmath=sse,387`,
  MSVC's `/fp:fast`) no exact hash, the sanity bounds only; ProVoice's sequence keeps its conditions. The IMBE encoder's quiet-tone test checks, each with
  a finite result, the level of the models it sent (read from their decoded parameters, calibrated on a
  loud voice) within 3 dB of the input, and the decoded level within 2 dB of the input less the loss the
  test's own copy of the rule predicts from the decoded means; at -33.468, -53.468 and -73.468 dBFS it
  measures the decode 7.793, 11.383 and 11.165 dB under the input, where the rule predicts 8.693,
  12.041 and 12.041 dB. Mutations, each failing a named test (a scratch list outside the repository,
  each applied to a copy of the tree, built Debug and the whole suite run), 34 of 34 on the merged code: the gain applied
  to `log2Ml`; to the history (`prev_mp`); in ProVoice; in the public synthesizer; to voiced bands only;
  to unvoiced bands only; read from the enhanced magnitudes; from the rms instead of the mean; applied
  twice on a repeat; applied to a tone model; no floor; the floor at -1.90; K at 1.74; X0 at -1.70; the
  clamp at 0 removed; a non-finite mean passed to `exp2()`; the gain after the mute decision; before
  adaptive smoothing; the product formed in float; the harmonic-count check removed; the bound and
  finiteness test removed; the scaled path taken at the knee itself; the clamp after `exp2()`; the
  caller's `cur_mp` magnitudes restored after the scaled model is copied to `prev_mp_enhanced`; a scaled
  frame's mute silenced; the sum in an extended register (`long double`); the knee decided on the
  reordered product; the product rounded once from an extended product; no bound (only non-finite
  values refused): all failing `test_p25_quiet_frames`; P25 keeping truncation and ProVoice rounding:
  both failing `test_frame_paths` and `test_golden_pcm`; P25 truncating only on muted frames, and only
  on repeated ones: both failing `test_frame_paths`; a tone `imbe4400_take_tone()` refuses exempted from
  the gain as a tone model would be (since the merge onto the P25 decoder, whose predicate decides a tone
  model): failing `test_p25_quiet_frames`.
- D-STAR's gain table (`test_dstar_gain_table`, `test_ambe2400_encoder`, `test_params`, `test_golden_pcm`;
  [DVSI parity](dvsi-parity.md#d-star-gain)): the 32 even entries of `AmbePlusDg` pinned by bit pattern
  to the test's copy of the values the library has always had, each a multiple of 1/4096 to six
  decimals; the 32 odd entries pinned by bit pattern to the six-decimal literals and each within the
  float rounding of both literals (half a float step of each) of the even entry before plus 0.068; the
  64 entries strictly increasing (entry 63 above 62). gamma for all 64 values of the field through
  `mbe_decodeAmbe2400Parms()` on a constructed voice frame (pitch code 30) after two histories (gamma(-1)
  -2 and 10.6), by bit pattern against `2 Dg[b2] - 0.09` formed from the test's own copy of the table
  (one float product, exact, and one float sum, stored), equal in all ten local configurations. The encoder: its table (`mbe_ambe2400_enc_tables()`)
  equal to the test's entry by entry; the shared gain quantizer (`ambe_enc_quantize_gain()`) at each of the
  64 new levels and each of the 64 old ones (128 targets, a frame of 20 harmonics), sending the index
  nearest by the test's copy of the new levels and playing that level by bit pattern; at the new levels of
  entries 3, 5, 61 and 63 the old levels would send 2, 4, 60 and 62 (found by enumeration: entry 61's new
  level, 5.139777, lies 0.068 from entry 60 and 0.086426 from the old entry 61), and the two tables'
  levels differ at all 32 odd indices; and the public encoder over a 400-frame sweep of a 15-harmonic
  voice at 150 Hz rising 60 dB, its bits decoded by the public decoder: gamma equal by bit pattern on
  every frame and to `2 Dg[b2] - 0.09` of the index sent, and every odd index from 1 to 53 sent, each
  required (27, alike in the ten local configurations; 55 to 63 lie above the sweep's top level). D-STAR's
  own gain step, `mbe_ambe2400_enc_quantize_gain()` (the encoder's call, reached directly with a frame of
  L harmonics at one log2 amplitude): its 0.5 log2 L table (`mbe_ambe2400_enc_half_log2()`) equal by bit
  pattern to `0.5f * log2f(L)` and to the correctly rounded value for L 1 to 56; the review's private
  input (L 21, gamma(-1) 0, `mean_a` `0x4107cc6c`) at 62 with its gamma by bit pattern; the four float
  targets beside the 62/63 midpoint (two below, two above, found by stepping `mean_a` at L 21) on their
  own sides; a target above the top level (`mean_a` 9) at 63, below the first (-5) at 0, `mean_a` 1e8 at
  63 and a NaN at 0, each with its gamma by bit pattern, in all ten configurations; and, beside each of
  the 63 midpoints at every L from 1 to 56 (65 `mean_a` floats each, 229,320 targets), the shared
  quantizer's index equal to the pinned one where the build evaluates float arithmetic as written
  (`FLT_EVAL_METHOD` 0, no `MBELIB_TEST_LIBRARY_FAST_MATH`: dev-debug, asan-ubsan-debug, notones-debug,
  the SIMD and `-march=x86-64-v3` Debug builds) and only at the L where the platform's `0.5f * log2f(L)`,
  which the shared quantizer reads, equals the table by bits (under glibc every L), counted and printed
  elsewhere (0 of the 229,320 in eight of the ten local configurations; 3,450 in dev-release and 5,427 in
  the 32-bit Release build, where the shared float loop rounds otherwise). Exact where: the table against the double `log2()` rounded to float by bits in every
  build; against the platform's `log2f()` by bits under glibc (`__GLIBC__`), within one float step
  elsewhere with the L that differ counted (MSVC's and macOS's libm are not run here); the pinned
  decision's checks by bits in every build. The public encoder
  on +-0.1 random-sign PCM (the review's generator, a 56-harmonic frame whose target lies 0.167 table units
  above the 62/63 midpoint, by its `mean_a` read under gdb in dev-debug: well clear of any build's last-place
  differences) sends 63 on frames 4 to 8 with gamma `2 Dg[63] - 0.09` by bit pattern, in all ten; the
  review's public input (+-`0x3da26c50`, four frames), whose target lies within the builds' analysis
  differences of the midpoint, is printed, not required (frame four 63 in eight of the ten local
  configurations, 62 in dev-release and the 32-bit Release build). `test_ambe2400_encoder`'s quantizer check now finds every level distinct (index 63 is sent,
  a gain above the top level clamps there) and its state parity (gamma by bit pattern among the fields)
  holds with the new table; `test_params` checks the law through the public decoder from the table.
  `test_golden_pcm`: the D-STAR sequence's hashes moved (f32 `0x5BE6D192` → `0xAC56DA08` scalar,
  `0xECAEA43B` → `0x1D77E471` SSE2 and AVX2, s16 `0x57511F5A` → `0x5500FFE4`), checked under glibc 2.39
  (an `ubuntu:24.04` container) for the three kernels; no other hash moved. Mutations, each failing a
  named test (a scratch list outside the repository, each applied to a clean archive of the head, built
  Debug and the whole suite run), 9 of 9, each failing `test_dstar_gain_table` and the others named:
  index 63 never sent (replaced by 62 after the gain step, `gamma_q` from 62: the beside-midpoint, above-top,
  1e8, agreement and public index-63 checks); the pinned decision removed (in Debug through the 1e8 rule
  alone, the shared IEEE loop sending 21; in the 32-bit Release build through the review's input and a
  target beside the midpoint; in Clang LTO through the 1e8 and NaN rules: the boundary checks themselves
  can fail without the pin only where the shared loop rounds otherwise, x87 here); the
  constant 0.060 and 0.075 (`test_golden_pcm`); the odd entries left as they were
  (`test_ambe2400_encoder`, `test_golden_pcm`); only entry 63 changed (`test_golden_pcm`); the even
  entries shifted by 1/4096 (`test_ambe2400_encoder`, `test_golden_pcm`); the gain offset -0.072
  (`test_ambe2400_encoder`, `test_params`, `test_golden_pcm`); the encoder on a copy of the old table
  with the decoder on the new (`test_ambe2400_encoder`, `test_ambe_block_lengths`).
- The IMBE gain steps (`test_imbe_gain_steps`, `test_golden_pcm`; [DVSI
  parity](dvsi-parity.md#p25-the-gain-step-at-23-harmonics)): the uniform quantizers of the gain
  vector, `ba[]`, which the P25 and ProVoice decoder and the IMBE encoder both read, in parts that
  fail apart. The table: all 240 entries against the test's own copy of TIA-102.BABA Annex F, by
  bit pattern (the bit counts, which the table holds as floats and the decoder raises 2 to, against
  the whole numbers; the steps against the same literals) and, so that a slip copied into both does
  not pass, the annex's regularity in whole millionths (each step a factor of its element times a unit
  step of its bit count). The layout the test packs frames by (its own scan of clause 7.1 with its
  copies of Annex F and of Annex G's and Annex J's rows at 22, 23 and 24 harmonics) against the
  library's tables at those counts, so that a failure there names the packer and not the quantizers.
  The decoder alone: every value of each of b3 to b7 at all twelve pitch codes of 22, 23 and 24
  harmonics (b0 56 to 67), the other four fields at fixed values and all five read back on every
  frame, through `mbe_decodeImbe4400Parms()` after the initial model and after a level model of the
  frame's own count, the gain vector formed in double from the decoded log2 amplitudes (Annex J's
  block means and eq 61) within 2e-5 of the step times the value's distance from centre (the largest
  difference 1.96e-7 in scalar, SSE2 and AVX2 Debug, 2.05e-7 in dev-release and 2.21e-7 in the
  32-bit Debug build; the entry's error was 0.010 a quantizer step), and once through the
  data path with `MBE_PROCESS_FLAG_PROVOICE`: 2,736 checks. The encoder alone:
  `mbe_imbe4400_quantize_amplitudes()` on log2 amplitudes formed from a chosen gain vector by the
  inverse of eq 61, each cell of each field sending its own value at its centre and 0.4 of a step
  either side of it, and a gain beyond the range the end value: 942 checks. On the library before
  the change it fails with the entry named: 2 table checks, 864 decoder checks and 276 encoder
  checks. Mutations (a scratch list outside the repository; dev-debug), 9 of 9 failing the parts
  named and no other: the entry back at 0.068 (table, decoder, encoder); the decoder alone reading
  0.068 there (decoder); the encoder alone (encoder); 0.058 written over b5's step at L 22, and over
  b7's at L 24 (all three each); b7's bit count 4 → 3 at L 23 with its step left (all three, one
  table check); two of b6's bit positions swapped in the decoder at L 23 (decoder); b3's step at L
  22 one millionth off (table); b3's bit count at L 9 not whole, 10.5 (table: it changes the decode
  and passed while the counts were compared after a cast to int). `test_golden_pcm`: `imbe-loud` and `imbe-tone`, which hold three and
  two frames of 23 harmonics, take new hashes in every configuration that checks them (scalar, SSE2
  and AVX2 Debug, and the 32-bit Debug build's 16-bit hash); every other sequence keeps its own.
- The prediction's upper edge (`test_prediction_edge`, `test_golden_pcm`, `test_ambe_block_lengths`;
  [DVSI parity](dvsi-parity.md#the-predictions-upper-edge)): above the previous frame's harmonic
  count the previous top amplitude stands (TIA-102.BABA eqs 57 and 79, TIA-102.BABA-1 eqs 15 and
  45), whatever the state holds there. For every pair of a previous count and a frame's count from 9
  to 56 (2,304 pairs), a previous model that holds its top amplitude in every slot above its count
  is compared, by bit pattern, with the same model holding large positive values, large negative
  values and a NaN there: the frame each of the three parameter decoders decodes (P25, which
  ProVoice shares, at a pitch code of each count among 0..207, D-STAR among 0..123, rate 33 among
  0..119, through `mbe_decodeImbe4400Parms()`, `mbe_decodeAmbe2400Parms()` and
  `mbe_decodeAmbe2450Parms()`), the IMBE encoder's 88 bits (`mbe_imbe4400_quantize_amplitudes()`,
  with the finite values: a NaN there is no input an encoder takes) and the AMBE encoders'
  prediction (`ambe_enc_prediction()` with D-STAR's and rate 33's tables: the interpolated history
  and the residual). On the library before the change 1,103 pairs differ in each decoder and in
  each AMBE prediction (the count not rising and the top harmonic's upper tap reading the slot above
  the previous count: 1,059 with a weight of 0, where only the NaN shows, and 44 with a weight of up
  to 3.8e-6), and the 44 in the IMBE encoder. That comparison runs the library's prediction on both
  sides, so each path is also held to a value the test forms from the equations, on the same 2,304
  pairs: the AMBE encoders' interpolated history against the test's own interpolation of a shaped
  model extended as the equations say (its first amplitude below it, its top amplitude above),
  every harmonic; the three decoders, after a previous model that is zero but for a top amplitude
  of 2^17 with large values above it, against the same frame after zeros plus `rho (w - mean w)
  2^17`, w the weight of the previous top amplitude in each harmonic's interpolation (rho: eq 55,
  0.65 for rate 33, D-STAR's 0.8); and the IMBE encoder's residuals
  (`mbe_imbe4400_prediction_residual()`, its prediction before any quantizer, exposed for this)
  against the same two models. By configuration: the AMBE comparison is by bit pattern where the
  test and the library evaluate float arithmetic as written, which the build states for GCC's and
  Clang's Debug configurations alone (contraction off there, no fast-math in the library,
  `FLT_EVAL_METHOD` 0: locally dev-debug, asan-ubsan-debug, notones-debug, SIMD and x86-64-v3
  Debug), and within 4 float steps, counted by bit patterns, in every other build without
  fast-math (the 32-bit builds, the Release builds, and MSVC's builds, Debug among them, for which
  the build does not state that contraction is off; the largest difference measured is 0 in the
  32-bit builds and 1 in the consumers' Release); the decoders' and the IMBE encoder's are within
  three float steps of `rho 2^17` in all of those (the largest difference measured 1.67 in Debug
  and in the consumers' Release, 0.97 in the 32-bit Debug build, 0.91 in the 32-bit Release
  build), where a tap that took zero would be 3.2 to 3.9 times the bound off at the one pair of
  the smallest weight (13 harmonics after 14) and 5.3 to 17 times at the other 43; in a build with
  fast-math (dev-release, the Clang LTO builds) the comparisons with the equations are left out, because they read the
  last place of a position `(L(-1) / L) l`, which such a build does not fix (GCC's dev-release
  forms rate 33's a float step from the other paths'), and only the comparison of each path with
  itself runs. Mutations (a scratch list outside the repository; dev-debug, and again in the 32-bit
  Debug build and in the consumers' Release, where the comparisons are within bounds), 19 of 19
  failing their own path in all three:
  the limit taken out of the mean's pass, and out of the amplitudes' pass, of the P25 decoder, of
  the D-STAR decoder and of the rate-33 decoder, and out of the IMBE encoder and the AMBE encoders
  (eight; both kinds of comparison fail: that path's 1,103 pairs, or 44 for the IMBE encoder,
  against itself, and 44 against the equations); and, failing the comparison with the equations
  alone: the tap at the limit reading slot 0 in the P25 decoder's amplitudes' pass (50 pairs) and
  in its mean's pass (2 pairs: a wrong tap there moves every harmonic by a share 1 / L of it), the
  slot below in the D-STAR decoder (50), the limit one slot lower in the rate-33 decoder (27), the
  limit taken as the frame's count where the count does not rise (27, P25 decoder), the tap taking
  the value 0 in the IMBE encoder (50) and in the AMBE encoders (50 each), the tap reading slot 0 in
  the IMBE encoder (50) and in the AMBE encoders (44 each by bit pattern, 40 each within 4 float
  steps), and the copy's extension written as zero where the count rises (59 in each encoder). In
  a build with fast-math those eleven pass.
  `test_golden_pcm`: `imbe-quiet` and `provoice-quiet` hold one frame of 13 harmonics after one of
  14, a pair that read the slot above with a weight of 9.5e-7, and take new float hashes (scalar and
  SIMD); their 16-bit hashes and every other sequence stay. `test_ambe_block_lengths`: the replica
  of the AMBE decoders extends its copy of the history in every slot above the previous count, so
  that it reads what the decoders read now; its results are unchanged, by bit pattern where it
  compares so (GCC's and Clang's Debug builds without excess precision, the same condition as
  above) and within its bound of 1.6e-5 elsewhere, MSVC's Debug build included, where an error of a
  few float steps would pass.
- untrusted magnitudes (`test_untrusted_magnitudes`, and in `test_p25_tones`
  `test_tone_tests_see_untrusted_magnitudes`; [DVSI parity](dvsi-parity.md#untrusted-magnitudes)):
  nine classes (a negative value, a quiet and a signalling NaN of either sign, both infinities, -0,
  a negative subnormal), every value written and read with `memcpy` (a float copy in an x87 build
  quiets a signalling NaN), at one harmonic, on every third, on all of them and in the review's dial
  shape (`Ml[4]` 327680, `Ml[5]` 655360, every third other harmonic the class, the rest 0, `log2Ml`
  -4). The pass itself, `mbe_clear_untrusted_magnitudes()`, by the stored bits right after it: every
  class in `Ml[1..L]` at +0, +0, the least and the largest subnormal, FLT_MIN, 100, FLT_MAX, -0 and
  every slot above L as written, a model of L 0, 57 or -1 untouched, a second pass a no-op. Each
  codec's public data path (D-STAR, rate 33, P25, ProVoice) after three frames of random bits, every
  class in all three states, replayed by a lost frame and the two frames after it: status, the whole
  result and the samples by their bits as the zeroed twin's (no tolerance: both sides run the same
  library in one build), the returned states by their bits but for slots of Ml that hold the caller's
  value (a NaN class by its class alone) where the twin holds +0, which slots of each state hold it
  pinned per codec, kind of class, extent and frame (144 replays), and the forgery changing the
  stream's samples. A decoded infinity (a history `log2Ml[4]` of 65536, an all-zero P25 frame): finite
  samples, the history keeping it, the model played +0. The enhancement on every class with
  sentinels of the class above L (kept), a model of nothing but such values (all zero, -0 kept), and
  a clean model through `mbe_spectralAmpEnhanceWithRm0()` bit for bit as through
  `mbe_spectral_enhance()`, the energy too. The public synthesizer, float and 16-bit, every class in
  the current model, the previous one, both and one model passed as both: finite samples and both
  returned models as the zeroed twin's (-0 kept on both sides), 72 cases; 30 rejected calls (both
  entry points, with and without an output buffer, a harmonic count of 0 or 57 in either model, either
  model or both null, a valid pair without an output buffer) leave both models' bits as they were. The public adaptive smoothing on every class
  and extent: the model as its twin's. A dial history with a negative or -0 off-tone magnitude plays
  as speech, its zeroed twin the tone. Mutations, each built in Debug with `test_untrusted_magnitudes`,
  `test_golden_pcm`, `test_frame_paths`, `test_p25_tones` and `test_adaptive_equations` run (the
  function whose assertion fails in brackets): the pass removed from the enhancement and the pass after
  the enhancement (`test_codec_paths`); negative values only, NaNs only, infinities kept, the absolute
  value instead of 0, -0 written as +0, huge positive values written, all 56 slots scanned, signalling
  NaNs let through, 100 written as 101 and positive subnormals erased (`test_the_pass`); the public
  synthesizer's previous model not cleared and the smoothing's guard removed (`synth_case`), and the
  synthesizer clearing before the core accepts the call and writing the current model on a call
  without an output buffer (`test_public_synthesizer`); the comparison as
  a float comparison (`!(m >= 0) || m > FLT_MAX`) survives in Debug, where the IEEE comparisons decide
  alike, and fails in dev-release's configuration (`test_the_pass`); surviving by construction: the
  pass after the cosines (the cosines read no magnitude) and an aliased model cleared a second time
  (the pass is idempotent). No golden hash moved.
- rate 33's gain cap (`test_ambe2450_gain_cap`, `test_ambe2450_encoder`; [DVSI
  parity](dvsi-parity.md#rate-33-the-gain-cap)): through the public decoder, repeated frames at the top
  gain index rise to 13.0 exactly (by bits) from the fifth frame and stay, the frames before it the
  uncapped recursion `Dg[31] + 0.5 gamma(-1)` computed in the test in float, bit for bit; the frame
  after a capped one decodes `Dg[k] + 6.5` (capped) for k 0, 5, 16 and 31, the test's own copy of the
  levels; the boundary (a history of 30.0 with `Dg[0] = -2` gives exactly 13.0, kept; one float step
  more gives 13 + 2^-20, capped to 13; one less 13 - 2^-20, kept); an untrusted history (+infinity,
  1e30 and `FLT_MAX` capped to 13; a NaN staying a NaN; -infinity, -1e30 and -3 the uncapped sum); a
  band-grid row (18) capped alike, and a silence frame (b0 124, V/UV row 16) from a history no decode
  leaves (30); the played value pinned with the
  test's own reference (`test_played_ceiling`: a frame whose sum lies between 13.0 and 13.125, from a
  history of 12.4, plays its log2 magnitudes 13.0 less an uncapped frame's sum above that frame's, and
  its magnitudes by 2 to that power, each error within 1e-4 by a comparison a NaN fails, in every
  build, 6.2e-8 seen in the Debug build);
  through the two data paths and the four frame paths (float and 16-bit, hard and soft), a stream of 16
  frames at the top index holds 13.0 in its history and its next frame plays sample for sample as from
  the same state with the history set by hand to the uncapped recursion's fixed point (13.748992),
  both storing 13.0, and otherwise than from a history of 12.0. The encoder: its gain step equals the
  shared quantizer's on 10,005 targets from histories at or under the edge (12.251009 printed, its two
  float neighbours among them) and picks the nearest played level on 10,005 beyond it, against every
  level the decoder plays; the review's frame of `lvl.pcm` (frame 24: history 13, target 12.819135)
  sends 31 where the shared quantizer sends 30; a steady 100 Hz square wave of amplitude 2.18 holds
  index 31 at 13.0 on every one of the 75 frames after it first reaches 13; the gain step's
  `gamma_q` is the level the decoder plays for the index sent, by bits, on 3,222 gains from nine
  histories (6 to 40, 12.0 under the edge, 20 among them); from a history of 40, where every index
  plays 13, a frame of L 16 and gain 14 keeps its envelope and sends 0, and the public encoder's first
  frame of a square wave of amplitude 8 sends the same b3 and b4 from histories of 30 and 40; mean_a of
  +-2^60 at L 9 sends 31 and 0; at the last history whose top sum is exactly 13 (12.251008987426758,
  L 16, mean_a 3.9394750595092773) the step is the shared one, index 2, and one history float above
  it, at mean_a 3.9394755363464355, the exact tie between levels 1 and 2 sends 1 (ties low, not
  continuity at a tie); an input at twice full scale drives index 31 (32 of 60 frames), the model
  reaches 13.0 and then alternates between 13.0 and 12.277581, on 27 frames 13.0 and never more, every
  frame is a voice frame, and encoder and decoder predict alike frame by frame (gamma, w0, L, log2Ml, Ml and
  voicing by their bits). The encoders' reachable-history test asks rate 33's peak frame for a log2
  magnitude of 29 (29.6 under the cap, 30.3 before), D-STAR's and IMBE's for 30 as before, and the low
  cut's smoothed silence frame (`test_low_cut_r33_smoothed`) takes vector indices whose weakest band
  still passes the voicing threshold at a gain of 13. No rate-33 golden sequence reaches a gain of 13
  (its gain peaks at 10.14, the review's reading): no golden hash moved. Mutations, each built in Debug with
  `test_ambe2450_gain_cap`, `test_ambe2450_encoder`, `test_ambe2450_frame_types`,
  `test_dstar_gain_table` and `test_golden_pcm` run (the function whose assertion fails in brackets):
  the cap removed and the cap on the played gain with the history uncapped (`test_recursion`; the
  encoder test), the history capped but the played gain not and a played ceiling of 13.125 with 13.0
  stored (`test_played_ceiling`), a cap of 12.5 (`test_recursion`; the encoder test;
  `test_limit_mute_over_speech`) and of 13.5 (`test_recursion`; the encoder test), a NaN in harmonic
  1 whenever the sum lies between 13 and 13.125 (`test_played_ceiling`; the encoder test, a frame
  that is not a voice frame), and in the encoder's gain step (each caught by `test_gain_cap_step`,
  some by `test_gain_cap_decision` too): the shared quantizer called where the cap is in reach, the
  encoder's cap at 13.5, ties to the upper index, `gamma_q` left at the shared step's uncapped level
  when the two choose one index, the floor fit against the uncapped lowest level (b3, b4 322, 95 from
  a history of 30 and 87, 78 from 40), the cap's guard removed (index 1 at the edge, where the shared
  step sends 2) and the ends not decided first (mean_a of 2^60 sends 0);
  surviving, by construction: the comparison on the unrounded sum (in the Debug and the 32-bit Release
  builds: a sum that rounds to 13.0f, exactly representable, gives 13.0f on either branch, so the two
  forms store the same value), and a cap added to D-STAR's gain (absolute, at most 10.752, so no input
  reaches it). A silence frame's gain (`test_silence_gain`, `test_silence_gain_aliased`,
  `test_silence_gain_paths`): the sum, uncapped, from a history of 13.0 at b2 31 (13.374496) and from
  12.4 (13.0745, a legal history whose sum passes 13), where a voice frame stores 13.0; from 0 and at
  b2 16 the sum as before; one float above 13, 2 Dg[31], +infinity, 1e30 and `FLT_MAX` capped to 13; a
  NaN staying a NaN; -3, -1e30 and -infinity the sum; its magnitudes from 13.0 above those from 11.0 by
  the sums' difference, 1.0 (0.6255 capped), within 1e-4; the sum over 13 at both silence codes and
  every silence row (16 to 23), and the cap from one float above 13; `mbe_decodeAmbe2450Parms()` with
  one object for both models storing the gain two objects store (the gain alone: the aliased model's
  spectral prediction differed then, and since the in-place fix equals the separate one, which
  `test_ambe2450_in_place_decode` checks), for silence and voice frames from 12.4, 13.0
  and 3.0; from a signalling-NaN history, an erasure (b0 121, b0 124 under row 16) and a tone frame
  returning its kind and leaving the history's bytes, with two objects and with one object as both
  models (the NaN in element 0 of `Ml` and `log2Ml` too, which an in-place decode copies back: the
  copy's first form, a structure assignment, raised the flag under x87 at -O3), and raising no
  `FE_INVALID` where the flag is read (`test_snan_history_not_loaded`: `MBELIB_TEST_FENV_INVALID`, Debug builds without fast-math or
  MSVC, as the encoder's overflow check; the decode's first form raised it in the 32-bit Debug build); and through the six process paths, after 16 frames at the top index, a silence frame storing
  the sum in the current and the last synthesized model while the history keeps 13.0, playing
  otherwise than from a history of 2 Dg[31] (capped), a lost frame after it repeating the sum, and a
  voice frame after it decoding as with no silence frame before it (gain and log2 magnitudes by bits).
  Mutations, in Debug and in Release with fast-math and LTO: the history's range removed or inverted
  (`test_other_rows`), made exclusive of 13 (`test_silence_gain`), the silence branch removed
  (`test_silence_gain`) or swapped with the voice branch (`test_recursion`), applied at b0 124 and row
  16 alone (`test_silence_gain`), and the history's bytes read again after a capped gain is written
  (`test_silence_gain_aliased`); a signed comparison that also admits
  negative histories survives, by construction (a negative history sums under 13, where the cap returns
  the same rounded sum).
- the clip level (`test_output_clip`, `test_pcm_rounding`, `test_ambe2400_frame_types`,
  `test_ambe2450_frame_types`, `test_frame_paths`, `test_subframe_synthesis`; [DVSI
  parity](dvsi-parity.md#the-clip-level)): the D-STAR, P25 and rate-33 paths at int16 full scale and
  ProVoice, the public synthesizers and `mbe_floattoshort()` at 0.95 of it, as described under the
  conversion tests above; the D-STAR and rate-33 tone references are the library's renderer unlimited
  under the test's own full-scale limit (`dstar_path_tone()`, `r33_tone()`), the public
  `mbe_synthesizeTonef()` checked at the headroom beside them (`test_unlimited_tone_rendering`), and
  rate 33's mixes limited once, after the sum, at full scale (`limited_once_at()` at each sign's
  bound); D-STAR's mixes past full scale (`test_dstar_mixes`: the repeat limit's fade under the mute
  noise on the 4th lost frame, a tone's first frame over the repeat and the voice under a loud tone's
  tail, each driven by a caller's overlap of +1e7 and -1e7 over 64 seeds, the float and the 16-bit
  streams with histories of their own: every sample within the bounds and its 16-bit twin its conversion,
  the fade and the tone over speech past the old limit, the tail's first sample, where the voice has no
  weight, the tail the test renders at full scale, for tones whose tails start past the upper and the
  lower rail), and D-STAR's tone transitions at a volume past full scale (`tone_transitions_at(255)`,
  each crossfade against the blend the test limits after the sum); whether AMBE tones play is taken from
  the build option (`MBELIB_TEST_NOTONES`), and a build without them checks the tone streams silent at 16
  bits. The mutations, each applied to a `git archive` of `ba5814c` and built in Debug (one also in a
  Debug build with SIMD, one in a fast-math LTO Release build with SIMD, each beside an unmutated control
  in that build), with the six tests above and `test_golden_pcm` run; each fails a named test unless
  said: the old limit left on D-STAR (every call, the voice path only, its tone renderer only, the repeat
  limit's fade only, the outgoing tone tail only: `test_output_clip`, all but the fade
  `test_ambe2400_frame_types` too), on P25 (`test_output_clip`, `test_subframe_synthesis`), on rate 33
  (every call: `test_output_clip`, `test_ambe2450_frame_types`; its held tone only, its mixes' limits
  only: `test_ambe2450_frame_types`), on the tone renderers after their loop (`test_output_clip`,
  `test_ambe2400_frame_types`, `test_ambe2450_frame_types`, in Debug and in the fast-math LTO build);
  D-STAR's mixes left unlimited after the sum (the mute's sum, on every call and on the first only; both
  blends; the outgoing blend only: `test_output_clip`); the AMBE tone renderers silenced in a build with
  tones (`test_output_clip`, `test_ambe2400_frame_types`); full scale given to ProVoice
  (`test_output_clip`), to `mbe_synthesizeSpeechf()` (`test_output_clip`, `test_subframe_synthesis`), to
  the public tone synthesizers (`test_output_clip`, `test_ambe2450_frame_types`), to `mbe_floattoshort()`
  (`test_output_clip`, `test_pcm_rounding`); the 16-bit lower bound at -32767 (`test_output_clip`,
  `test_pcm_rounding`), and with the float lower bound at -32767 / 7 too (+-32767 on both sides: the four
  tests of the paths), the float lower bound alone at -32767 / 7, the float upper bound past 32767 / 7
  (4681.5: `test_output_clip`, `test_ambe2400_frame_types`, `test_ambe2450_frame_types`), the nearest
  conversion bounded at the old limit (`test_output_clip`, `test_pcm_rounding`); the conversion's bounds
  at the half-integers 32767.5 and -32768.5 before it rounds (a saturation before the rounding that is
  not the saturated rounding): fails `test_pcm_rounding` in the scalar build, where 32767.5 rounds to
  32768 and wraps, and survives in the SIMD build, whose pack instruction saturates the integers, so
  that its output there is the saturated rounding on every input; the unmutated controls pass every
  test. Clamping the scaled value at the integer bounds before rounding is no mutation: it is the
  saturated rounding (the implementation). 25 mutations, two of them run twice: all 25 fail a named test
  in Debug, the tone renderers' also in the fast-math LTO build, and the half-integer bounds survive in
  the SIMD build. Two of them, the repeat limit's fade and the outgoing tail left at the old limit,
  survived the suite of `e7f5548` and were found in review; the mix tests were added for them.
- the IMBE encoder's tone frames (`test_imbe7200_encoder`; [DVSI
  parity](dvsi-parity.md#the-imbe-encoders-tone-frames)): every tone index's row
  (`mbe_imbe4400_tone_row_of_id()`) is a row of the decoder's table with its code, word, harmonics and
  kind, a row for single tones 5 to 119 and dual tones 128 to 163 and none for 120 to 122 or any other
  index, every row of the table some index's, and the integer code equal to `floor(4 pi / w0 - 39)`
  computed in the test in double (Annex J's harmonic numbers the test's own copy); a single tone (1000
  Hz), DTMF "1", DTMF "2" (code 189, 52 harmonics), KNOX 144 (code 195, 53 harmonics) and the dial tone
  at -13, -33 and -53 dBFS through the encoder and the process path: every frame from the third of the
  tone on at the row's code with the decoder's tone word, the played level within 3 dB of the input's
  (0.36 to 1.51 dB over it), the decoded tone level within 1 dB of the encoder's target, the kind's
  level times the tone's peak (the test's own copy of the levels), a pair's components within 3 dB of
  each other, every component within 1.5% of the nominal frequency, the other harmonics' decoded share
  (the median over the frames played as tone models) under 0.006 for the single tone, 0.035 for DTMF
  "1" (DVSI's pair median 0.0212), 0.06 for DTMF "2" and KNOX 144 (their codes reach the share's
  ceiling) and 0.15 for the dial tone, the dial tone played at least 0.4 dB over DTMF "1" at each level
  (0.49 to 0.79 dB; 0.09 to 0.26 with a call-progress level equal to the others'), and the encoder's
  returned model the public decoder's on its bits, by bytes, on every frame; at -73 dBFS, under the
  tracker's limit, no frame, the first three included, decoded with any tone word and every tone, coded
  as speech, played within 2 dB of the input less the loss the test's own copy of the quiet-frame law
  predicts; the share ladder's nearest trial on three cases, every tone frame from the third on within a
  bound of the test's target (DTMF "0" at -29 dBFS within 1.3 dB, the review's overshoot case; DTMF "2"
  at -13 dBFS within 2 dB, whose frame 2 takes its best trial from an earlier share; the dial tone at
  -33 dBFS within 2.5 dB, where full corrections oscillate 3.3 dB over on frame 33); every
  call-progress tone (160 to 163) from -45 dBFS down to the tracker's limit (-61 dBFS), from the
  initial state, sent with its decoded mean at least 0.5 over the quiet-frame law's knee (2.46 the
  least), the invariant that leaves the call-progress frames unraised on the encoder's own histories;
  the single tones with no row (IDs 120, 121 and 122, 3,750 to 3,812.5 Hz, each taken by the tracker)
  coded as speech, every frame encoded and none with a tone word; tone frames on a history whose
  prediction overflows them (log2 magnitudes +-1000) refused with the stream after them unchanged, in
  the sanitizer configuration too, and a DTMF "1" frame on a history of log2 magnitudes 0 but harmonic
  4's, -400, refused with `cur_mp` kept, in an ordinary build; the trailing frame (DTMF "1" then
  silence: the frame after the last tone frame keeps the row's code and voicing word at a decoded mean
  under -2.7, the gain table's floor, and the next leaves the code; a single tone has none; the last
  tone frame's place checked before the frames around it are read); a DTMF and a dial-tone burst inside
  a voice (the row's code on every frame from 22, from 24 for the dial tone, to 38 and on none before
  20 or after 44, by the input's construction and the tracker's timing, and twelve rejected calls, the
  bad-history test's six classes inside the tone and a history whose model overflows before the two
  frames ahead of the tone's first, its first, second and last and the trailing frame, change no frame
  of the stream); the quiet tones from -53 to -71 dBFS printed, not checked (the tracker's limits). No
  golden hash moved (no golden sequence holds an encoder). Mutations, each applied to a clean archive of
  `606f13c`, built in Debug with `test_imbe7200_encoder`, `test_ambe2450_encoder`,
  `test_ambe2400_encoder`, `test_p25_quiet_frames`, `test_p25_tones` and `test_golden_pcm` run, all 21
  failing `test_imbe7200_encoder` alone (the check in brackets): the tone path off (the tone kinds; the
  call-progress invariant), a single tone's or a dual tone's code one higher (the tone rows; the tones
  with no row), no trailing frame, a trailing frame after a single tone, the trailing frame raised 5 in
  log2 over the floor and its voicing word zero (the trailing frame), IDs 121 and 122 routed to the
  tone path (the tones with no row), the tracker not rolled back (the dial-tone burst: 38 frames
  changed), the pair's share starting at the ceiling (DTMF "1"'s decoded share), the share never raised
  and a tolerance of 6 dB (DTMF "2"'s decoded level against the target), the stopping rule that takes
  any trial over the target as reached (the nearest trial, DTMF "0": 1.50 dB), the best trial forgotten
  when the share rises (the nearest trial, DTMF "2": 2.85 dB on frame 2), the correction never halved
  (the nearest trial, the dial tone: 3.33 dB on frame 33), the trials' validation removed (the unusable
  harmonic: the frame encoded with `Ml[4]` 0 and no tone word), the call-progress share at DVSI's 0.0133
  (the invariant: a mean 0.13 under the knee), the call-progress level equal to the others' (the dial
  tone over DTMF "1"), one pass (6.0 dB under), a single tone at a pair's share (no tone word) and the
  levels 6 dB higher (the levels, the invariant). On `9e65361`, before the trials' validation, the
  float-cast-overflow sanitizer (which GCC's `-fsanitize=undefined`, and so the sanitizer configuration,
  leaves out) stops the tone-inside-speech test at the quantizer's not-a-number conversion; on
  `606f13c` the suite passes under `-fsanitize=float-cast-overflow,undefined`. An earlier form of the
  tone-inside-speech test, whose rejected calls were all refused before any state moved, let the
  tracker's rollback go untested (`4438ee2`); the trailing state's rollback, which no input could reach
  (the index is written only after a frame succeeds), was removed.
- the AMBE mid-frame model and played fundamentals (`test_subframe_synthesis`, `test_params`,
  `test_ambe2400_encoder`, `test_golden_pcm`; [DVSI parity](dvsi-parity.md#synthesis-in-subframes),
  [Rate 33: pitch](dvsi-parity.md#rate-33-pitch), [D-STAR pitch](dvsi-parity.md#d-star-pitch),
  [Rate 33: mid-frame pitch](dvsi-parity.md#rate-33-mid-frame-pitch), [D-STAR: mid-frame
  pitch](dvsi-parity.md#d-star-mid-frame-pitch)). The reading by position
  (`test_mid_model_reads_by_position`): over twelve pairs of frames (harmonic counts equal, one apart
  and several apart; the mid-frame count equal to either frame's and between them; bands the frames
  voice differently; positions under 1 and at or past a frame's last harmonic; shaped spectra whose
  rendered and decoded amplitudes differ) each rendering's magnitudes and phases against the reading
  formed in the test in the library's arithmetic (D-STAR's and rate 33's at the position decided in
  integers, the quotient of l L_frame by L_mid the harmonic below and the remainder over L_mid the
  weight; P25's and ProVoice's at the frequency, the position a float and the harmonic below on its
  bit pattern; the phases through the library's kernel, named), bit for bit where the build lets
  the test form them as the library does and within 1e-6 (magnitudes) and 1e-5 rad (phases)
  elsewhere (the weight at a fractional position is not formed alike in every build: the 32-bit
  Release build carries its extended-precision quotient into the blend; the index and the whole
  positions are exact everywhere), every value finite by its bits first; where both frames' positions are whole numbers
  the reading by frequency also lands on, D-STAR's magnitude equals that reading's. Whole positions
  exactly in every build (`test_mid_whole_positions`): the review's pairs D-STAR 81 -> 123 and rate
  33 77 -> 118 at mid-frame harmonic 41 (position 30 in the frame before, every magnitude 1 but its
  harmonic 29 at 0: the mid-frame magnitude exactly 1.0); every ordered pair of codes of different
  pitch of both codecs, each frame in turn shaped as 2^(2 (l mod 5)), at every mid-frame harmonic
  whose position is a whole number, the mid-frame magnitude 2^(p mod 5) by its bits; `clean`'s
  frames 2089 -> 2090 (D-STAR 102 -> 103, rate 33 98 -> 99) reached at position 2. The floor on the
  mid-frame log mean before an unvoiced band's factor (`test_mid_floor_before_factor`: both pitches
  `FLT_MIN`, 2 and 3 harmonics, the review's magnitudes, mid-frame harmonic 2 at +0). The
  independent rendering of `test_waveform_through_changes` reads by position in integers too, and
  takes the mid-frame harmonic count from its own pitch, a count other than the one at that pitch
  (or, in builds that may round the pitch an ulp otherwise, at either neighbouring float) failing;
  the samples of a rate-33 stream that holds one code for four frames and then alternates between
  two for 40 (`test_r33_alternating_waveform`, the pairs of `test_r33_train_counts_steps`) against
  it. The tables (`test_ambe2450_played_pitches`, `test_dstar_played_pitches`): every voice code's
  stored pitch, by bit pattern in every build, against 2 pi N / 2^19 formed in the test from its own
  copies of the two tables; D-STAR's class D codes by bits, in every build, as the library's own
  nominal f0 times 2 pi, and that nominal f0 the law's by bits in the 64-bit Debug builds (dev-debug,
  asan-ubsan-debug, notones-debug, simd-debug, v3-debug) and within 8 ulps in the others (the
  fast-math builds evaluate the law's `exp2f` otherwise, GCC's dev-release by up to 5 ulps; the
  32-bit builds' excess precision), where a change of the law's value by under 8 ulps would pass, but
  for the x87 builds (32-bit Debug and Release, and x87 with fast-math, `-m32 -mfpmath=387`), where
  every code's nominal f0 is by bits the test's `exp2f` of the exponent rounded to float; rate 33's
  nominal f0 for all 120 codes, as the library's own code forms it (`mbe_ambe2450_code_pitch()`), in
  the same way; the silence pitch stored by its bits (`MBE_AMBE_SILENCE_W0_BITS`) by the AMBE default
  model, a D-STAR b0 124 frame and a rate-33 silence frame under each rounding mode `fesetround()`
  sets (`test_silence_pitch_in_any_rounding`); rate 33's rows 18 to 31 on the band grid; the series law stated in the test giving every entry but 78
  and 116, 118 codes counted; every code's harmonic count (rate 33 Annex A's but at b0 17, D-STAR the
  base's, pinned) and the decoded voicing of every harmonic of every code at every V/UV row (rate 33)
  and every b1 (D-STAR), pinned by a hash taken at the base; the pulsed state's lookup finding every
  reserved D-STAR code at its stored pitch and none at any other code's pitch or either neighbouring
  float of a reserved one; in `test_ambe2400_encoder` a check of the D-STAR decoder's stored pitch at
  six codes (the encoder's own stored model is compared with the decoder's by bit pattern, `w0`
  included, in its state parity test); the two AMBE encoders' bits on a fixed synthetic input of
  11,000 frames pinned where the build gives an x86-64 IEEE build's arithmetic (every call asserted, in
  every build, to succeed and to write only 0s and 1s before its bits are read)
  (`test_encoder_bits_pinned`; the branch below, `7c6a506`, gives the same hashes, which its block
  lengths at 20 harmonics moved from the base's; its last 8,000 frames mix voiced
  harmonics and high-passed noise so that rate 33's encoder with its unvoiced offset read 4e-5 above
  the nominal pitch, and the D-STAR encoder measuring 4e-5 above it, change its bits). Rate 33's
  floored parabola (`test_ambe2450_mid_pitch_codes`): every ordered pair of the 120 codes, by bit
  pattern in every build, against the parabola formed in the test (Lagrange's form, the mantissa by
  halving and doubling), the floor's margin asserted (9.0e-5 to 9.5e-5 of a step, at b0 90 -> 98),
  the harmonic count from that pitch, ProVoice's sqrtf of the product and P25's floored parabola with
  its excess (the branch below's reference, by its bits); `test_ambe2450_mid_pitch`: equal
  pitches the pitch itself, at a code and off the grid; caller pitches off the grid either way and a
  step of one ulp, each a whole number of steps; one or no voiced frame, a pitch-carrying frame
  before a voiced one (sqrtf) and the mark on a voiced frame (the rule, 0.14 and 0.08 rad a sample),
  a silence frame, ProVoice's rendering the geometric mean and P25's its own parabola; +0, -0, positive and negative subnormals, -1, both infinities and quiet and
  signalling NaNs of either sign in either frame giving no pitch and no voiced band; the product's
  bound at 2^64 (past it in either order no pitch, just under the rule's pitch), the largest pair of
  neighbouring floats accepted (0x50C90FDA and 0x50C90FDB, in either order: the rule's pitch, a
  positive normal float between 1e6 and 8.6e7 steps from the floored count, as the narrowing to
  float leaves it there, though within half a step of some point of the grid, about 0.47 there) and
  the pair above it (no pitch), and a mean under one step giving none; the ends of the float range
  rendering finite samples; all of it run in every configuration (IEEE Debug builds, the fast-math
  release builds, the 32-bit Release build); `test_r33_train_counts_steps`: a pulse train through 40
  frames alternating between two codes (six pairs, every band voiced, no octave step) advancing by
  exactly the integer sum of 40 Na + 80 Nm + 40 Nb steps a frame (the subframes' means unfloored),
  compared as a fraction of a cycle (that sum modulo 2^19 steps, in 64-bit integers) with the stored
  pulse phase within 2e-5 cycle, where one step off in one frame's mid-frame value moves it by
  1.5e-4; the pairs are checked in the test to tell the rule from the unfloored, rounded and 2^-20
  parabolas and from floored means. D-STAR's excess (`test_dstar_mid_pitch`): the constant pinned by
  its bits to the test's own 5.0e-5; every ordered pair of the 124 codes against the geometric mean
  times 1 + 5.0e-5 in double rounded once (bits where the build allows, an ulp elsewhere) and the
  harmonic count from it (`count_is()`: that count, or in builds that may round the pitch an ulp
  otherwise the count at either neighbouring float); equal codes the code's pitch; a pitch-carrying
  onset and two unvoiced frames the geometric mean in float, ProVoice's rendering too and P25's its
  floored parabola, the mark on a voiced
  frame the rule (0.14 and 0.08 rad a sample); the same float classes in either frame (no pitch); the
  largest pair of neighbouring floats whose mean with the excess stays at or under `FLT_MAX`
  (0x7F7FFCB7 and 0x7F7FFCB8, in either order: the rule's pitch), the pair above it and the two
  largest floats, in either order (no pitch, finite samples); `test_pitch_step_keeps_the_train`,
  `test_octave_steps` and `test_mid_model` with the excess named; since the merge onto the branch
  below, `test_p25_mid_pitch_pairs` (from below) checks D-STAR's and rate 33's renderings on every
  pair of P25 codes against `reference_voiced_mid_pitch()` and ProVoice's against the geometric mean,
  `test_mid_model_reads_by_position` takes each rendering's phase sources as the rendering forms them
  (`reference_phase_input()`: in P25's an unvoiced band's with the unvoiced factor taken out), and
  `test_p25_rendering_copies` (from below) compares P25's copy of the filler with the shared one run
  with its phases. Mutations (a scratch runner, not committed; each mutation built
  into a Debug build of the merged head and run through ten tests, `test_p25_rendering_copies` and
  `test_ambe_block_lengths` added; the counts from its logs): 65 runs of 64 distinct mutations (the
  floor lowered to -1001 ran twice), 57 failing a test: the reading by position on the amplitudes only (the phases by frequency), on the
  phase envelope only (the magnitudes by frequency), in P25's rendering, in ProVoice's, in every
  rendering, with L_frame / L_mid inverted, on this frame's count, the same index for both frames,
  with the position formed in float as before the fix round, a position at or past L read at the
  first harmonic, the unvoiced factor on every band and on none, the magnitude limit removed, the
  floor on the log mean raised to 0 and lowered to -1001 (`test_mid_floor_before_factor`); the
  first pass's phases flag inverted; one entry a step off (classes A, C and D of each codec); the law
  in place of the table at one code of each codec; D-STAR's class D test never or always taken; the
  D-STAR encoder storing the law's pitch, measuring an unvoiced frame at the played pitch and
  measuring it 4e-5 above the nominal pitch (`test_encoder_bits_pinned`); rate 33's encoder with its
  columns and unvoiced offset 4e-5 above the nominal pitch (`test_encoder_bits_pinned`, on the
  extended input); the pulsed lookup at the law's pitch; the parabola unfloored, floored to 2^-20,
  rounded, applied at equal pitches, the wave left in, the subframes' means floored; the product's
  bound removed, at 2^66 and at 2^62; D-STAR's excess left out, doubled, applied at equal pitches, in
  rate 33's rendering, in P25's; D-STAR's bound at `FLT_MAX` removed and halved; rate 33's floor in
  D-STAR's rendering; the mid-frame rule without its condition on the frame before's voicing,
  without its rendering condition, and with its condition on this frame's voicing rewritten to
  exclude a voiced frame marked `MBE_FRAME_MARK_PITCH_CARRIES`; P25's parabola in ProVoice's
  rendering; since the merge, P25's rendering through the shared filler, ProVoice's through P25's
  copy, ProVoice's shared filler without its phases, P25's rendering given the geometric mean, and
  D-STAR's 54 at the fix round's 12129 (`test_params`). Not caught, 7,
  each equivalent by construction: the table read for the harmonic count or for the decoded voicing,
  in either codec (no code's L and no harmonic's decoded column moves at any code: enumerated), the
  D-STAR encoder's column and voicing pitch (the first assignment of `q->f0q` after quantization) at
  the played pitch (no harmonic's own column moves at any code), the mid-frame rule's condition on
  this frame's voicing dropped (the case it excludes returns earlier), and a whole position blended
  with its neighbour at weight 0 (both readers' values are finite and bounded, so the blend adds a
  signed zero). The float-position mutation in the fast-math release builds: it fails
  `test_mid_whole_positions` in Clang's fast-math LTO build (the review's pair at harmonic 41) and
  passes in GCC's, where on the code as it stands the compiler forms the quotient exactly at every
  whole position the test enumerates.
- AMBE 3600x2450 frame-type handling per TIA-102.BABA-1 and as DVSI's decoder plays it: frame classification, b0 124 and 125 by V/UV row (`test_silence_codes_by_row`: every one of the 64 pairs through the classifier, the parameter decode, the staged hard and soft decodes and the six process paths; rows 0 to 15 erasures that decode nothing and play, flags, samples and states, exactly as lost frames do through the repeat limit's mute and the voice frame after, each stream seeding the comfort-noise generator once; rows 16 to 23 the silence model, playing as row 16, its first frame's samples other than a lost frame's; rows 24 to 31 tone frames whose b0 and b1 read as the pair, a consistent one playing the tone with its held word, its first frame's samples other than a lost frame's and its second frame the library's tone renderer from a fresh start (float paths and 16-bit paths through their rounding, ordinary and NOTONES builds), an inconsistent one playing exactly as lost frames with the tone flag added; the staged decodes writing over a sentinel, their result flags compared exactly (C0 valid; C0 valid and soft input); a frame that decodes no model leaving a current model distinct from the history as it was; and `test_silence_rows_after_tone_and_mute`: rows 0, 7 and 15 at both codes while a tone is held and while the error rate already mutes, playing with the voice frame after exactly as b0 121 does, flags, samples and three states), silence history freeze, silence frames on 15 bands at their level with the previous model held to mid-frame, repeats, erasures (tone ID 255 among them, on the hard, soft and parameter-bit paths, and the all-ones frame of DVSI's DTX vectors, a tone frame with the unusable index 180), tones (including unverified tone frames; the components a tone ID plays, in 2^-19 cycle per sample, against values written out for DTMF, KNOX, call-progress and single tones, within 0.1 Hz of the nominal single tones and 20 Hz of the nominal dual ones, Table 9's nominal lookup unchanged; a tone after a voice frame starting as a fresh pulse train against an independent rendering in double, its second frame and a tone changed to another going on from the phases), muting (the mute noise level, the last frame fading out against an independent rendering, the model kept, without a row's mark after erasures, and the noise generator's single frame through every kind of mute), V/UV rows 13, 15 and 17 (each row's own voicing and its mid-frame voicing after a voiced and after an unvoiced frame, row 10 as the control; row 15 after a voiced frame leaving the pulse phase at the phase before plus 80 samples at each frame's pitch, row 17 then row 15 starting the train at mid-frame, and row 17 then row 16 launching no pulse; the pulse train running on through a row-17 frame (`test_train_through_row17`, every mid-frame voicing and pitch stated by the test itself, not read from the library's mid-frame model: after a voiced frame the row-17 frame leaving the phase before plus 160 samples at that frame's pitch; row 13, row 5 at another pitch and another row-17 frame after it launching their first pulse (1 - p) / g samples in, p the phase the row-17 frame stored and g the mid-frame pitch, and leaving p + 80 g + 40 (g + f') cycles (80 g for the row-17 frame's unvoiced end in place of the last term), each case first shown to differ from a fresh start by more than 0.01 cycle, and the pulses the row-17 frame left sounding in them, the same stream with those pulses dropped and their phase kept playing other samples before its first new pulse; row 15 after it starting a new train at mid-frame, its first pulse at sample 80, the dropped pulses changing nothing; after a tone the row-17 frame from silence launching a new train at its first sample, which the frame after it takes on; under an error-rate mute, at one pitch code, the unheard row-17 frame storing the phase before plus 160 samples at that pitch whatever its end voicing, and the frame that ends the mute starting from silence, its first pulse at its first sample (row 15: at sample 80); advancing, started from fields no frame leaves, leaving the same pulse state, `PSIl`, `PHIl` and mark as rendering, compared as the file's fast-math rule asks); a lost frame after each of them repeating the model with its own voicing through and leaving no mark, and a tone frame right after each playing as after the same frame without its mark, the speech it fades out repeating the model's own voicing; each as the first frame after a mute and after a tone through `mbe_processAmbe2450Dataf()`, its first pulse at the frame's start for rows 13 and 17 and at sample 80 for row 15, which pins what the library does; P25's onset mark in a caller's state playing as none before an erasure or a tone), the frame after a mute or a tone rendered from silence from the kept model (plus a tone's tail), and lost frames repeating a tone bit for bit until the repeat limit fades it out; a held-tone word in the caller's state that names an ID with no tone playing, frame after frame and state after state, as the word without the held tone; and the played tone table pinned (every AMBE+2 ID's and D-STAR index's components, by an FNV-1a hash that every one-unit change of a dual-tone row's fundamental or harmonics was checked to move) (`test_ambe2450_frame_types`)
- Rate 33's high-pass over time ([DVSI parity](dvsi-parity.md#rate-33-the-high-pass-over-time); `test_r33_highpass`): the ratio the rendering gives a band against the quotient of the analog and the bilinear responses, each from its factors (1 Hz to just under Nyquist, the low-frequency limit toward 0 Hz, 0 for zero, subnormal, negative and NaN frequencies, the analog response at and above 4000 Hz), and the ratio times the bilinear response equal to the analog one; the filter across a frame boundary, its state written to and read back from a parameter set, against an oracle of its own (the analog polynomial through the bilinear transform, direct form I in double, uninterrupted) within two units in the last place of the oracle's sample rounded to float plus 1e-9 of the input's peak; the delays written and read back under each rounding mode the configuration can set (all four where <fenv.h> defines them), for speech-like input, two blocks of -FLT_MAX and of +FLT_MAX and the input that maximizes z1, and kept across eight frames decoded under each; two streams that differ only in their stored delays differing by the oracle's free response to the difference, into the tail after a silence frame and after the repeat limit's fade; streams interleaved in one thread and a stream split across a copy of its state playing as each alone, through the float and 16-bit entry points; the reader on forged states (NaN, infinities, a hi past its bound, a lo past one ulp of its hi, a lo beside a zero hi read as zero delays; each bound read as stored and one ulp past it, or FLT_MAX, as zero delays; -0 and subnormals normalized one float at a time; the bounds themselves accepted; no mark, no state), and a forged tuple through the processor playing as zero delays; the one input bound (a NaN as 0, a sample past 2^100, FLT_MAX and the infinities, as the bound of its sign, bit for bit), the largest accepted tuple ringing within the oracle's free response (its peak 19.10 times the bound at sample 20), and, through the float entry point under rounding upward, a caller's overlap of FLT_MAX playing a finite frame with delays that read back and the largest accepted tuple under a continuing tone raising no overflow; one limiter after the filter on an overloading frame (the output against limit(filter(rendering)), apart from the rendering limited first), a continuing tone past full scale over the filter's ringing, its samples there at the rail (silent under NOTONES); a rejected call leaving the triplet as it was and the D-STAR call after it as without it; reset, tone, tone keeping the delays; a caller's overlap in a state with no mark (previousUw and the pulse count, phase and tracker in noiseOverlap) cleared when the writer marks it and never playing; and a stream that changes codec (rate-33 voice, the repeat limit, a D-STAR tone that stores no frame, rate-33 voice again) playing as with its delays cleared, a marked tuple the reader rejects left as it was by a D-STAR tone; the copy paths (a rate-33 frame copied into a distinct cur_mp, the last frame's L set to 0, an all-zero D-STAR, P25 or ProVoice frame) leaving no delays, a rejected call leaving all three states as they were; and every P25 and ProVoice entry point (data, 7200x4400 and 7100x4400 frames; hard and soft; float and short) through voice, tones, erasures, repeats, the repeat limit's and the error level's mutes, a sentinel tuple placed before each call, leaving no delays the reader takes, a rejected call leaving the state as it was. Rate 33's unvoiced bins against the ratio (`test_unvoiced_subframes`), its rendered bands' reference band the ratio (`test_subframe_synthesis`), and its frame handling against the processor's filtered output (`test_ambe2450_frame_types`, `test_frame_paths`).
- D-STAR voicing: every b1 value at four pitches, each voiced band reaching 250 Hz into the band below (`test_ambe2400_frame_types`)
- D-STAR frame classes outside plain voice: b0 125, tone frames without a tone and b0 127 frames repeating like error repeats through the hard, soft and parameter-bit APIs and sharing the repeat limit, the null frame and b0 120..124 as voice (b0 124 with the AMBE+2 silence model, all 16 b1 values playing alike on every API and committed to the prediction history), zero-volume tones, C0 words with four errors (every pattern of weight 4 and none lighter by hard decisions; by soft decisions the decoder flags none of them uncorrectable, and its verdict loses exactly those whose decode changes C1 too, 8,820 of the 10,626 at full confidence) playing as lost frames that are not decoded and commit nothing: frames flagged by either decoder playing, and leaving all three states, sample for sample and field for field as b0 125 frames with the same counts, with no history bits, the frames after them predicting from the last good frame (`test_untrusted_frames_commit_nothing`, `test_untrusted_frame_predicts_from_last_good`: harmonic counts from 9 to 56, b0 126 and 127, a tone after, the repeat limit's mute, the null frame, float and 16-bit, three states and one); a prediction history held as releases 2.6.3 to 2.6.15 left it after such a frame (`tests/ambe2400_held_history.h` seeds it) still read: the next good frame predicting from it (`test_seeded_history_predicts_the_next_frame`, short and long histories), through a lost frame or a tone after it, runs of lost frames after it playing sample for sample as lost frames (the repeated model rendered with its own `log2Ml`: the last synthesized frame holding the repeated model's `log2Ml` and the prediction history the held one's, and the frame's phases those of the first, not the held history's nor those of the `Ml` it renders), a lost frame or a tone right after such a history playing sample for sample as after a lost frame in its place (the speech under the tone's first frame included), the same with one state as `cur_mp` and `prev_mp_enhanced` as with three (`test_one_state_held_history`: sequences of voice, lost and uncorrectable-C0 frames, single and dual tones and the repeat-limit mute, none with channel errors, each with the held history seeded playing sample for sample as its copy with lost frames in place of the uncorrectable ones up to the first voice frame after an uncorrectable one, and as the library plays them, unseeded, equal to that copy at every frame, every repeat after a repeat-limit frame up to the next voice or tone frame at the mute noise's level, and the prediction history, `log2Ml`, L, w0 and the voicing, the same after every frame in both arrangements; `test_repeat_limit_mute_holds`: the repeats after the repeat limit's mute at the mute noise with one state as with three), corrections repeating no frame (a reported count of corrections alone, hard or soft, without the soft verdict's flag) and tones with corrections playing, lost frames after a single tone (the tail fading out, then silence) and after a dual tone (the tone going on until the repeat limit), tones muted with the error level, the repeat-limit mute (fade-out, DVSI-level noise, prediction kept), the voice after it starting from the prediction history (against a reference that takes the history's `log2Ml`, the stream's silent last frame given other `log2Ml` first; that frame alone changing; a held history or the initial state fading in from silence, and voice after a run of uncorrectable C0 words, which leaves no history, starting from the prediction history as after lost frames; a b0 124 or still-muted frame after it) and the error-level mute and its noise level, and the all-ones DV frame as a lost frame for runs of 1, 3 and 20, the 80-sample crossfades into and out of a tone against a stream with a lost frame in its place, a tone's volume step ramping over 80 samples before the clip while a new index starts at once, and D-STAR tones at the frequencies of the AMBE+2 tone of the same nominal pair (the DTMF row tone first, call progress 144..147 as 160..163, single tones as AMBE+2's), started as a fresh pulse train after unvoiced speech and on the voiced frame's train after a heard voiced frame (`test_tone_played_frequencies`, the crossfade and loss tests, each voiced lead's start from `tests/dstar_tone_train_oracle.h`, each fresh-start control after b1 0 speech), a held-tone word in the caller's state that names an index with no tone playing as no held tone (the next tone frame, voice frame or lost frame and the frame after it bit for bit as without it; before the tone frame both histories carry a repeat count of 1, since a word in Vl[0] withholds the train's continuation by itself and the repeat count withholds it in both, so the two compare like with like), and the other codecs' frame marks in a caller's history or last frame played (P25's onset columns, rate 33's rows 13 and 17) playing as none in the rendering before a lost frame and a tone's first frame and in the voice frame after (before the tone frame, as above, both histories with a repeat count of 1: a mark word withholds the continuation, `test_ambe2400_tone_train`), the late onset acting only after a frame with no voiced band, as before those marks (`test_foreign_marks_in_history`) (`test_ambe2400_frame_types`)
- Rate 33's adaptive smoothing voicing no band (`test_smoothing_voices_no_band` in `test_ambe2450_frame_types`; docs/dvsi-parity.md, "Rate 33 and D-STAR: adaptive smoothing voices no band"): voice frames of V/UV rows 16, 8 and 18 and a silence frame, each entered with a loud prediction history and the smoothing's energy low at an error rate of 0.08, where TIA-102.BABA's smoothing (`mbe_applyAdaptiveSmoothingWithRm0Limit()` on the decoded, enhanced model at the error rate the path computes) is first shown to voice bands the decode left unvoiced; the stream plays that frame and the next exactly as the same stream at an error rate of 0 (samples by bits, the three states alike but for the error rate and the amplitude threshold), its synthesized model keeping the decoded voicing band for band while it carries the smoothed energy, the amplitude threshold and the magnitudes of TIA-102.BABA's smoothing by bits, and at 0.2, muted, the model synthesized unheard keeps it too. `test_keeping_voicing_smoothing`: `mbe_applyAdaptiveSmoothingKeepingVoicing()` against the ordinary smoothing on one model (20 bands, sentinels in `Vl[0]` and in `Vl[56]`, above L): the energy, the amplitude threshold and every magnitude equal by bits, `Vl[0..56]` as they were, without scaling, under eq 116's scaling and under the rate-33 limit's guard. The rate-33 low cut's smoothed cases (`test_low_cut_r33_smoothed`) show the same conditions voicing nothing in the path.
- D-STAR's adaptive smoothing voices no band (`test_dstar_smoothing_voices_no_band` in `test_ambe2400_frame_types`; docs/dvsi-parity.md, "Rate 33 and D-STAR: adaptive smoothing voices no band", issue #240): nine frames, each after eight frames at b0 40 (b1 15, or b1 8 for a lost frame and the tone) or at b0 76 with no voiced band (the other lost frame) entered at an error rate of 0.08 with the smoothing's energy at its floor, where TIA-102.BABA's smoothing (`mbe_applyAdaptiveSmoothingWithRm0Limit()`, D-STAR's amplitude limit, on the model the synthesis is handed: the committed decode of a voice frame, enhanced; the repeated model with the call's error state for a repeat and for the speech under a tone) is first shown to voice bands the model did not have: voice frames at b0 34 and b0 76 with no voiced band, at b0 40 with b1 8 and at b0 124, a loud frame at b0 34 that eq 116 scales (its magnitudes shown to move), a frame muted by the error level (its stored level forged over the threshold; synthesized unheard), lost frames repeating a frame voiced in its lower bands and one with no voiced band at b0 76 (whose repeat count the pulsed state's repeat reads) and a tone's first frame (the repeated model's speech under it), each with its result flags and repeat count asserted. The model each call leaves as the last synthesized frame keeps the voicing it was handed (`Vl[1..56]`), carries the energy of eq 111 computed in the test step by step in float (clear of the floor and of the incoming energy, and of the energy of twice the frame's Rm0; by bits: as written, each product and the sum stored through a volatile float so that no build of the test fuses them, or, where the library's scalar target has fused multiply-add (natively tuned: dev-release, the Clang fast-math LTO build and the consumers' plain Release configure; or by the shared flags: the `-march=x86-64-v3` builds, AArch64), also with one of its two products fused into the sum by `fmaf()`, the other rounded first: three exact values, never a tolerance; such a build whose compiler does not contract, Debug's `-ffp-contract=off` on an FMA target among them, still accepts the fused two, which the test cannot tell), and the amplitude threshold and the magnitudes of `mbe_applyAdaptiveSmoothingKeepingVoicing()` and of TIA-102.BABA's smoothing, whose eqs 115-116 do not read the voicing, by bits (the magnitudes within 8 float epsilons under fast-math). A voice frame's word (`Vl[0]`) is the decode's, with the error level's mute mark on the muted frame alone. The lost frame's samples are the repeated model as that smoothing leaves it, synthesized by the test with no further smoothing against the last synthesized frame before the call (its noise drawn from the current model's generator), bit for bit where the library evaluates its floats as written and within 8 float epsilons of the peak under fast-math; the tone frame's first 80 samples fade that speech out as the tone (from the phases `oracle_tone_start()` gives) fades in, within `assert_close_sample()`'s tolerance (under fast-math also within the fading speech's share of 8 float epsilons of its peak, the bound its samples have against the library's); and the same repeat with TIA-102.BABA's voicing plays over a tenth of that speech's level away from it over those samples. On the four quiet voice frames (their magnitude sums under both streams' amplitude thresholds) the frame and a voiced frame after it play bit for bit as the same stream entering at an error rate of 0. Mutations, each failing the test: the D-STAR rendering taken out of the core's condition (and the rewritten tests below with it), the issue's rule (the voicing kept only on models with no voiced band), the energy update skipped in the smoother, twice the Rm0 at the voice frames' synthesis call, `MBE_AMPLITUDE_LIMIT_NONE` there, the speech under a tone not synthesized, the speech under a tone synthesized with TIA-102.BABA's voicing and the voicing put back before the model is kept, the mute mark cleared on the model synthesized unheard, a further scale of the magnitudes in the kept-voicing smoother alone, and the lost frame's repeat count left out of the expectation (the b0 76 lead). The tone-train check runs through the last harmonic and compares words, not counts (`test_ambe2400_tone_train`: on a lead voiced in its lower bands, the synthesized model's last harmonic alone voiced, and its first voiced harmonic moved to its first unvoiced one, each start fresh; a check stopped one harmonic short, and one comparing the counts of voiced harmonics, fail it). `test_r33_rows_smoothing` (`test_subframe_synthesis`) shows D-STAR's rendering voicing no band of the grid frame, P25's as the one that still voices.
- The D-STAR null frame's hold (`test_ambe2400_frame_types`; docs/dvsi-parity.md, "D-STAR b0 124", "How the frame joins the one before"), eight tests. Two kinds of comparison: a b0 124 frame's twin is the same stream with the frame before forged as muted (one stored bit of the history's word, which a voice frame that leaves no tone reads for the hold alone), so a twin is the frame with the hold off from otherwise equal states, compared bit for bit in every build, the library running both the same way; a reference is rendered by the test through the library's own enhancement and synthesis from the model the frame committed, with `MBE_FRAME_MARK_PREVIOUS_HELD` on it for that call or without it, compared bit for bit where the library evaluates its floats as written (dev-debug, asan-ubsan-debug, notones-debug, the SIMD Debug build, the `-march=x86-64-v3` Debug build, 32-bit Release and 32-bit Debug) and within 8 float epsilons of the reference's peak where it is built with fast-math (dev-release and the two Clang fast-math LTO builds), where link-time inlining may compile the library's call of its synthesis and the test's call otherwise. (1) `test_null_frame_hold_conditions`: the rule's one decision, `mbe_ambe2400_null_frame_holds()`, as a truth table, exact in every build, on the states the path hands it (the current model as `mbe_decodeAmbe2400Parms()` leaves it for the frame, with the word of a frame that is not muted): 1 for the null frame after eight voiced frames; of the 128 pitch codes decoded at two settings of b1 and b2, each with the class the decoder returns, 1 for b0 124 alone; 0 for a lost frame's class and a tone's whatever the model, for the null model's pitch with another harmonic count and for its count with the next float of its pitch, for a tone left by the frame before (the caller's validated reading of its word), for the frame before's mute bit, for a repeat count at the limit and past it (1 at one under it), for the frame's own mute bit, and for one state object in two roles in each of the three pairings and in all three; 1 with every other bit of the two words set and the last synthesized frame's word and repeat count forged, which decide nothing. (2) `test_null_frame_holds_the_frame_before`: after eight frames of one loud voiced model the null frame's first 80 samples lie within 1 dB of the level of the last 80 samples before it (+0.4 dB; 3.6 dB under it before the rule, measured on the twin), and its last 40 at least 6 dB under its first 80. (3) `test_null_frame_is_the_held_synthesis`: after a voiced model, a model with no voiced band, eight frames of the pulsed state at a code whose own model emits the pulse (b0 96: every channel pulsed in the frame's own subframe, none at mid-frame), a model voiced in its low bands alone and from the initial state, the null frame and a loud b0 124 frame each equal the held reference, their twins the unheld one, and the two differ; the frame leaves the decoder's mark (`MBE_FRAME_MARK_PITCH_ABSENT`) in all three states, and every returned state is the twin's field for field (the committed history, the error state, the unvoiced generator's seed and overlap, the low cut's tracker and corner, the pulsed-state slots, the pulse train), as are three voiced frames after it, samples and states. After the pulsed frames, the pulse their own model emits sounds in the b0 124 frame's first interval, held or not: with it suppressed (the stored word of a mid-frame emission forged, which no frame of that code stores) the first 80 samples are others, in the frame and in its twin. (4) `test_null_frame_keeps_the_train_it_played`: the case where a held frame's pulse train is not its twin's, not measured on a unit: after a last synthesized model voiced at harmonic 3 alone (a band that covers no 500 Hz column; a caller's state), where the twin leaves no pulse and the held frame a train. There the frame is the held reference, the last synthesized state holds that reference's pulse count, pulse times, pulse phase and harmonic phases and not the twin's, everything else in the three states is the twin's bit for bit (the model, the mark, the words, the error state, the unvoiced generator's seed and overlap, and the stored words after the train: the pulsed state's, the low cut's tracker and corner), and the voiced frame after differs from the twin's. Until #240 adaptive smoothing voiced the b0 124 model under a forged error rate of 0.08 and local energy, and the train then differed too; D-STAR's smoothing voices no band now (docs/dvsi-parity.md, "Rate 33 and D-STAR: adaptive smoothing voices no band"), and those streams are pinned as such: after a voiced frame of another pitch, after a model with no voiced band and on a quiet frame (the lowest gain index), the held model has no voiced band and 14 harmonics (asserted), the frame is the held reference and leaves its twin's train and states, as (3); after a lost frame that followed a single-frequency tone it plays its twin's samples (the first 80 zero), carries the decoder's mark and leaves the twin's states, and three frames after it play alike. (5) `test_null_frame_unheld_cases`: the frame plays as its twin, with the twin's flags and states, right after a tone at volume 180 and at volume 0 (from sample 80 on: the first 80 hold the tone's tail, which the forged bit silences) and after the same tone word forged on a history that played none, right after the repeat limit's mute (five lost frames), and with a result that reports an uncorrectable C0 word by hard and by soft decisions; a lost frame that repeats a b0 124 model, with a last synthesized model that tells a held rendering from an unheld one (voiced at harmonic 3 alone, as a caller's state can hold it), plays as its twin too: it is a repeat, by its class; after a stored tone word whose index D-STAR does not play (255) the frame holds, as (3). Right after frames the error level muted, the library's own mute and no forged word (hard-decision voice frames whose results report three corrections in each of the two Golay words, the most a frame that still plays can report, the counts given with the result as a frame decoder gives them, until the level mutes and for thirty frames more; then clean frames while it decays, at least one of them muted (asserted), up to the last muted one), the null frame, the first the level lets through, equals the unheld reference rendered from the same states, which lies over a tenth of the held reference's level away from it. One state object in two roles: every arrangement plays as its twin and leaves the twin's states, but what tells a held frame from an unheld one differs: with the history as the last synthesized frame, the twin; with the current model as the history, where the frame's own word replaces the forged bit before the rule reads it and the twin says nothing, the frame's level, its first 80 samples 3.6 dB under the last 80 before it (asserted: 2 dB at least) where a held frame stays within 1 dB; with the current model as the last synthesized frame, and with all three one object, nothing, since the model a hold would keep is the frame's own and the two renderings are one: those two pairings rest on (1). (6) `test_null_frame_held_cases`, the rule where no measurement of a unit stands behind it, pinned as the library's behaviour: held after an audible repeat of voice and as the second frame of a run of b0 124 frames, each as (3); after a lost frame that followed a single-frequency tone the predicate is 1 and the frame plays as its twin, its first 80 samples zero (the model before is silent either way); after a lost frame that kept a dual-frequency tone it is not held (as its twin from sample 80); from the initial state the first 80 samples are the same at b2 12, 34 and 59 and the last 80 differ; and five lost frames and three voiced frames after a held null frame play as after its twin, samples and states, the comfort-noise generator seeded before each. (7) `test_null_frame_hold_by_decision`: the held frame through the parameter-bit path in 16-bit, the hard-frame path and the soft-frame path at reliabilities 255, 1 and 0, each in float and 16-bit, gives one frame (the 16-bit ones the float frame rounded) and leaves one set of states; and a null frame at a stored error level over the mute's, after a model voiced at harmonic 3 alone (after which a held and an unheld frame leave different trains), mutes by hard decisions and plays as its twin, leaving no train, where from the same states with a soft result's flags it does not mute, differs from its twin and leaves a train. (8) `test_null_frame_bits_in_the_state`: the rule does not read the frame's bits after the decode. With the null frame's 49 bytes kept in the storage of the current model's `Ml[1..14]`, the frame plays sample for sample, and leaves the three states, as with the bits in storage of their own (the rule's first form decoded b0 from the buffer a second time and did not hold this frame: 1942 against 3078 in the level of its first half). The path as a whole now takes the caller's bits once, on entry (`test_bit_buffer_overlap`, below), so the rule could read the caller's buffer again only if the path handed it down. Mutations of `src/ambe/ambe3600x2400.c`, 21, each failing the file in Debug and in dev-release (fast-math and LTO, where the references compare within the tolerance), with the truth table run first as committed and again with it run last, so that the other tests speak first: the predicate always 0 ((1); then (2)); `MBE_FRAME_MARK_NONE` or `MBE_FRAME_MARK_TONE` set in place of the held mark (2); the mark not put back after the synthesis, and the mark set before the commit (both (3), at the mark the frame leaves); the tone condition removed from the predicate ((1); then (5), right after a tone), and the caller passing no tone to it (5); the frame before's mute bit ignored ((1); then (3), whose twin is then no longer the unheld reference); the repeat limit ignored ((1); then (5)); the frame's own mute bit ignored ((1); then (7)); the frame class ignored ((1); then (5), the lost frame that repeats a b0 124 model); the null model told by its harmonic count alone, and by its pitch alone ((1) alone, each: no stream of the file holds a voice frame of 14 harmonics whose rendering is compared, and no pitch code decodes to the silence pitch with another count); every voice frame holding (an older test of the file, the voice after a tone's crossfade, before any of these runs); any aliasing allowed, and the one-state arrangement alone excluded ((1); then (5), by the twin where the history is the last synthesized frame); the current model allowed as the history ((1); then (5), by the level); the current model allowed as the last synthesized frame, and all three states allowed to be one object ((1) alone, each: the two renderings are one there); the pulse train's count cleared after a held synthesis ((3)); the hold made to depend on b0 read from the caller's bit buffer again, the path handing that buffer down to it ((8)). The fast-math builds' tolerance cannot tell a change under about 1e-6 of a frame's peak from none: the mutations above that change a frame's samples by way of a reference move them by percents of it, the others are caught by a twin compared bit for bit, a returned mark, a stored count, a level or the truth table, which that tolerance does not touch, and each is caught in dev-release as in Debug. Not run: the mutations in the two Clang fast-math LTO builds and in the 32-bit builds, where the suite itself passes.
- A D-STAR b0 124 frame right after a tone and right after the repeat limit's mute (`test_ambe2400_frame_types`; docs/dvsi-parity.md, "D-STAR b0 124", "After a tone and after the repeat limit's mute"), four tests, comparing as the hold's tests above do (a twin bit for bit in every build; a reference rendered through the library's own enhancement and synthesis, bit for bit where the library evaluates its floats as written and within 8 float epsilons of the reference's peak under fast-math; the crossfaded first 80 samples within `assert_close_sample()`'s tolerance, 1e-5 of the expected sample's magnitude and never less than 1e-4 (an absolute floor: below a magnitude of 10 the tolerance stays 1e-4), as the tone transitions' tests). (1) `test_null_frame_after_tone_and_mute_conditions`: `mbe_ambe2400_null_frame_after_tone()` and `mbe_ambe2400_null_frame_after_mute()` as truth tables, exact in every build, on the states the path hands them: 1 for the null frame after voice with a held tone, or with the frame before at the repeat limit; of the 128 pitch codes at two settings of b1 and b2, 1 for b0 124 alone; 0 for a lost frame's, a tone's and a rejected call's class, for the null model's harmonic count with either neighbouring float of its pitch and for its pitch with another count, for no held tone (the first) and for a repeat count one under the limit and 0 (the second; 1 at the limit and five past it), and for one state object in two roles in each pairing and in all three; 1 with every bit of the three words and the other two states' counts forged, which decide nothing, and each with the other's condition absent. (2) `test_null_frame_after_tone`: after eight loud voiced frames and three tone frames (index 32 at volumes 180 and 0, the DTMF index 128, the call-progress index 145), and after eight unvoiced frames (b0 34, b1 0) and three tone frames of index 32 (the unvoiced overlap the speech left standing in the last synthesized frame, asserted, which the rule clears), the null frame (b2 4) and a b0 124 frame at b2 46 commit the model `mbe_decodeAmbe2400Parms()` decodes for their bits from the same history (pitch, count, voicing, gain, log2 amplitudes, the decoder's mark), and play the reference rendered from that model against a copy the test makes of the last synthesized frame with its amplitudes and unvoiced overlap cleared (the library clears them in place), the tone's tail from the phases the tone left fading out over the first 80 samples (its second half far from the rendering against the last frame as it stood: their difference over a tenth of its level), the last synthesized state the reference's model field for field in the IEEE builds; a lost frame after it repeats the b0 124 model at count 1, its result flags exactly `C0_VALID | ERASURE | REPEAT` (the context flag its clean input came with, and the two the path sets for a loss: no `TONE`, no `MUTE`, nothing else), and plays the reference of that repeat. The committed model's linear amplitudes `Ml[1..L]` are compared with the independent decode's by their bits as well as its log2 amplitudes, so a rule that silenced the frame's own model, and not only the last one, fails. (3) `test_null_frame_after_repeat_limit`: after eight loud voiced frames and four or five lost frames, the two b0 124 frames play, with the flags and the states, as their twin, which takes neither the rule nor the start from the history (`off_rules_twin()`: the frame before one repeat under the limit and marked muted by the error level, which suppresses the hold; the frame then renders against the mute's silent copy as it stands), and as the reference from the silent last frame the mute left, which the start from the history (rendered here as `test_resume_after_repeat_limit()` renders it) lies far from; the repeat count is reset, a lost frame after it repeats it at count 1 as after the twin; the lost frame after it with result flags exactly `C0_VALID | ERASURE | REPEAT`; and a b0 124 frame the error level mutes there (the history's level forged over the threshold) plays the mute noise (against the generator's own output from the same seed, bit for bit in the IEEE builds and within the references' tolerance under fast-math), commits its decode with the repeat count reset, and plays and leaves what its twin does, the comfort-noise generator seeded before each. (4) `test_null_frame_after_repeat_limit_successors`: a constructed stream with channel errors (eight frames at b0 3, b1 0 and b2 52, four lost frames and the null frame, each reporting one corrected C0 error and two others), where until #240 adaptive smoothing left voiced bands in the silent last frame and none in the history (the frame after the null frame was one the rule moved then: 16-bit RMS 16925.5 against 17173.5 on `71dfaeb`); now neither has a voiced band (asserted): the null frame and three clean voiced frames after it play, and leave, what the same stream's twin (`off_rules_twin()`, neither the rule nor the start from the history) plays and leaves, call after call, each from its own stream's state; and so does a copy of the stream whose silent last frame the test voices in every band (a caller's state, as the smoothing left it before), against its own twin. `assert_close_sample()`, which the crossfades' comparisons use, now rejects a sample that is not finite by its bit pattern before the tolerance (a NaN failed no comparison). The paths around the rules are pinned by three D-STAR transition sequences in `test_golden_pcm` (`tests/golden_sequences.h`, printed by `gen_golden`), whose hashes were taken from builds of `71dfaeb`, before the rules: each of 14 frames: a tone after unvoiced speech (frames 0-7 at b0 34 with no voiced band, 8-10 tone frames of index 32 at volume 180, 11-13 voiced; all hashed), the null frame after speech (0-7 voiced, 8 the null frame as the hold plays it, 9-13 voiced; all hashed), and the voiced frame after a tone from its sample 80 on (0-7 voiced and 8-10 tone frames unhashed, then frame 11's last 80 samples and frames 12-13); each through the float and the 16-bit parameter-bit paths, compared by hash where the AMBE sequences are (`GOLDEN_AMBE_STRICT`: x86-64 Debug under glibc; scalar, SSE2 and AVX2 kernels each with its own float hashes; with tones built out, `NOTONES`, the tone sequence's own hashes, also measured on `71dfaeb`, the other two unchanged), and checked for determinism everywhere. Every build, the strict ones too, also compares each sequence's transition window (the three tone frames, the null frame, the voiced frame's last 80 samples) with `71dfaeb`'s RMS per 20 samples, with and without tones, within 1e-4 of the block's level plus 0.01 on the float scale: over eleven builds of `71dfaeb` (Debug, `NOTONES` Debug, SIMD Debug with each kernel, dev-release and its `NOTONES` twin, GCC's plain Release configure, the two Clang fast-math LTO builds, 32-bit Release and Debug) the largest difference was 4.2e-6 of a block's level, in the Clang fast-math LTO builds. Zeroing any one window fails it in dev-release, where the hashes are not compared (checked). What that leaves: exact hashes only in the strict builds (`GOLDEN_AMBE_STRICT`), which CI compares by bits; elsewhere repeatability, and the block RMS of the float windows against `71dfaeb`, which cannot see a polarity flip, a shift within a block, or a fault on the 16-bit path alone (nor a change outside the windows). The behaviour of the two rules themselves is covered in every build by the frame-path tests above, against independent renderings. On `71dfaeb`, (2) fails at sample 1 of the first frame and (3) at sample 0 (the frame resumed from the history plays -4681.14 where the twin plays 0). Mutations of `src/ambe/ambe3600x2400.c`, each failing the file in Debug and in dev-release: listed with the record of the change (docs/dvsi-parity.md, "November 2026: the D-STAR null frame after a tone and after the repeat limit").
- A D-STAR tone after a heard voiced frame (`test_ambe2400_tone_train`; docs/dvsi-parity.md, "D-STAR tone transitions"). The two phase words a tone frame returns are compared, modulo 2^32, with a computation of the rule apart from the decoder's (`tests/dstar_tone_train_oracle.h`: the voice code found by trying every code, its stored pitch within 32 ulps of a centre computed here (a table code's grid float 2 pi n / 2^19, n read back from the library's decode; a class D code's law in binary64), the train's pitch n or that law's f0, every word the rule reads in both models as a heard, unrepeated voice decode stores it, the tone's fundamental and harmonic numbers from Annex J's table in D-STAR's order, which the library's lookup is checked against, the octave class by floating-point comparison with every pair at least 1e-4 from a bracket, the phase rounded to a whole 2^-32 cycle before the whole-number glide is added), for each of the 124 voice codes before each of the 138 tone indices, exactly in every build. One saved state of fixed bits (code 10, off the table, its pitch as two builds store it, as exact arithmetic rounds it and at the window's edges) is checked to continue, or not, alike in every build, at a constant offset; every code's window is checked at +-32 ulps (continues) and +-33 (fresh) around the oracle's centre; code 13's state decoded under one rounding mode and replayed under the other (to nearest, upward; where the rounding control is checked, `MBELIB_TEST_FENV_FLAGS`) continues alike. The octave brackets are checked at their strict endpoints on synthetic whole numbers, since no code and tone pair lies on one; phases under 2^-9 and a half-word tie with its neighbours check the rounding. The first and second tone frames' samples are checked against the crossfade rendered from a lost-frame twin and the library's tone renderer from the computed phases (within rounding, relative to the parts blended, the sources checked finite first), one case per octave class and a dual tone. A lost frame's repeat, a b0 124 frame, speech with no voiced band (decoded so under a raised error rate too), a frame muted by the error level, the repeat limit's mute, a single tone's tail, forged train phases, pulse counts, pitches and counts, and in either model alone a mark word that is not +0's pattern (a NaN, -0, 1024.0f, rate 33's and P25's marks), a Vl[0] word, a repeat count, a voicing word other than 0 or 1 or a harmonic count off by one, the synthesized model of the stream's own lost-frame repeat or error-muted frame after a heard history, a fractional pulse count (1.5), a decoded voicing no b1 gives the code (code 42 with harmonic 3 cleared), a fully voiced history with a b1 8 frame's synthesized model, a b1 8 history with one more harmonic voiced in its synthesized model (the check reads one voicing word for word in both models; it accepted more voiced harmonics while the smoothing could add them), a pitch that is no normal float (under denormals-are-zero, with the division-by-zero flag checked in the unoptimized IEEE builds), a rate-33 state, P25's code-81 model (D-STAR code 76's pitch) and every aliased arrangement start the tone fresh; every code after every b1 of 1..15 and a b1 8 frame under a raised error rate (its voicing kept band for band in the synthesized model) continue, a tone after a tone keeps its phases, a muted tone frame starts on the train and advances them, a copied state plays as the original, and a build without tones (as configured, `MBELIB_TEST_NOTONES`) leaves the words as decoded. The tone tests of `test_ambe2400_frame_types` take a voiced lead's tone start from the same computation and keep a fresh-start control after unvoiced speech.
- The first D-STAR voice frame after a tone (`test_ambe2400_tone_exit` and `test_ambe2400_frame_types`; docs/dvsi-parity.md, "D-STAR tone transitions", "The voice after a tone"). Twelve exits the rule serves, one per rule of the octave step and the 250 Hz limit (a glide, a halving, a halving the limit stops, a doubling over 250 Hz, the mid-frame pitch of two codes in both orders, a dual tone, volume 255, the excess of the mid-frame mean, a frame with no voiced band carrying its pitch before the tone): the phase X read back from the oscillators equals the entry's start computed apart (`tests/dstar_tone_train_oracle.h`), the octave the oracle's, and the frame's samples the staged voice from the oracle's start under the tone's tail within 1e-5 of the frame's peak (`samples_apart()`, the peak taken at least 10) in every build (fast-math builds render it a few ulps apart), its stored train phase in [0, 1) by its bits and the oracle's end phase within 1e-6 cycle, and different from the frame as before; the octave decision's whole-number edges on synthetic values, the exact 3/5 bracket end to end (tone 134 after code 34 with no voiced band, then code 48: the frame glides, as the start the test specifies, and differs from the doubled start), and tone 139 between codes 12 and 17 in both orders with the last speech model's stored pitch 32 ulps down and up from the code's centre (where the window is measured from): the frame plays the doubled start, not the gliding one, each rendered on the moved model, where at 32 ulps up the ratio of the stored pitches falls under 0.4. The refusals compared bit for bit with the same state where X cannot be read (the tone's second oscillator moved by one; the reference first shown to differ where the exit is served): a lost frame, a b0 124 frame, no voiced band, the last model's pitch one and 100 ulps off, its harmonic count off by one, a muted held tone, and the error level's mute under a seeded generator, its mute noise, the train it leaves unheard (pulses, phase and harmonic phases) and the next frame with the level clear. The refusals compared with a staged rendering of the voice as any under the tail, within 1e-5 of the frame's peak (`samples_apart()`): a dual tone outlasting a lost frame, a dual tone's components moved by one (four cases), and tones 60, 20 and 140, whose harmonic numbers are all even. Served exits after the decoder's reset model (tone 70 straight after the reset) and after a b0 124 frame's model, whose mid-frame pitch is the voice's own, by the oracle (which recognises both by bits written out apart); both served with the voice frame, and with the whole stream, decoded under FE_DOWNWARD and under FE_UPWARD, each where the C library defines it and fesetround() sets it, the frame playing otherwise than with the refusal made certain under the same mode. Every waveform comparison, within a tolerance or by bits, first checks that both frames' samples are finite, by their bits (a sample that is not fails); stored state words are compared by their bits whatever they hold. Every aliased arrangement plays as with X unreadable; two streams interleaved, a state moved to new storage, a reset and the public tone renderer between keep each stream's exit; a P25 frame processed between ends the held tone; two committed staged P25 decodes of a tone row leave P25's tone word, which D-STAR reads as a held tone whose exit bit 24 refuses, the voice playing as with the refusal made certain (the documented limit). The driver takes a start handed over only into a voiced frame that continues. The start words of every tone index are pinned by a hash and spot values under round-to-nearest and under each directed rounding mode the C library defines and `fesetround()` sets, and equal the float start of earlier releases under round-to-nearest where the build evaluates floats as their type, contracts nothing and is not fast-math (glibc); elsewhere that comparison is skipped and says so. A rate-33 tone, erasure or silence frame ends a held D-STAR tone in prev_mp and leaves every other word there as it was (a held prediction history, after which the next D-STAR frame predicts as from the states before the rate-33 frame; the error level's mute; a tone over a held history of 21 harmonics and a muted tone, whose history and mute stay; a tone over a history of 40 harmonics, which stays, the documented limit, after which the next two D-STAR voice frames play as with the refusal made certain, samples and stored train, with and without the rate-33 frame between; P25's tone word of a committed staged model, also with the rate-33 frame processed under FE_UPWARD where it can be set, the next P25 lost frame then playing as with P25's word; the held bit with an index D-STAR does not play, rate 33's word after its tone ID 160 and index 255), and a rejected aliased call leaves the states as they were; the D-STAR and rate-33 staged decodes and both AMBE encoders return a model with no held tone, so the next D-STAR voice frame plays, committed, as with prev_mp's word cleared and, not committed, fades the held tone out over its first 80 samples alone. `test_ambe2400_frame_types`'s tone crossfades check the exit's end phase (in [0, 1) by its bits) and states against the same oracle, and continue the lost-frame twin from the train the staged exit leaves (its model as synthesized), not from the stream under test. A build without tones (`MBELIB_TEST_NOTONES`) plays every exit as before.
- Parameter bits in storage the call writes (`test_bit_buffer_overlap`; docs/dvsi-parity.md, "November 2026: the D-STAR null frame's hold", "The parameter bits, read once"). The ten parameter-bit entry points (`mbe_decodeAmbe2400Parms()`, `mbe_decodeAmbe2450Parms()` and `mbe_decodeImbe4400Parms()`; `mbe_processAmbe2400Dataf()`, `mbe_processAmbe2450Dataf()` and `mbe_processImbe4400Dataf()`, their 16-bit variants, and the last with `MBE_PROCESS_FLAG_PROVOICE`) copy the caller's bits on entry, before they write anything of the caller's, validate the copy and read the copy alone (`mbe_take_bits()`): one copy and one validation per call. (The frame decoders already decoded from a copy of their frame, which they take after clearing the result.) The test moves a bit buffer through a block that holds the three states, the sample buffer and the result with 96 bytes of room around each: from where the buffer's last byte lies on the states' first byte to where its first lies on their last and, for the six data paths and ProVoice, on through the samples the same way. At each place the entry point is called twice from equal blocks, with a pointer into the block and with the same bits in storage of their own, and the status and the two blocks whole (states, samples and result, by their bytes) must be equal. Five bit patterns: all zeros, all ones, a pseudo-random one, a tone frame that plays (D-STAR's and rate 33's, each pinned as playing a tone; P25 has none, and takes a second pseudo-random one) and that frame with four corrected errors reported in the caller's result, where rate 33 decides between the tone and a repeat on the tone's fields. The states are those three frames of pseudo-random bits leave, the comfort-noise generator seeded before every call. The parameter decoders at every third offset and the float data paths at every fourth (a byte of the buffer lies on a four-byte field, or on a sample, at four consecutive offsets, so neither step leaves a pairing of a bit and a field out), the 16-bit variants, which convert the float frame, and ProVoice, which runs P25's path with another pitch table, at every sixteenth. The bits on the result, for the six data paths: a result that reports one corrected error and nothing else is itself bits (zeros and a one), so a pseudo-random frame is laid on it at every offset where the two touch, its bits there the result's own bytes; a data path prepares the result before it writes the states, which sets the result's count of protected errors to 1 (asserted), so a path that took its bits after that would decode a frame with one more bit set, another bit at each offset. 82,916 cases in all, 486 of them on the result. On the library before the change the sweep's second case already differs (D-STAR's decoder, the buffer 45 bytes before the states). Each codec's decode is a static function on bits an entry point has taken, so it cannot reach a caller's buffer; what can go wrong is an entry point handing the caller's pointer on after the copy is made. Mutations, 14, each failing the test in Debug and in dev-release: every such place that reads handing on the caller's pointer in place of the copy (each of the three public decoders to its decode; each of the three data paths to its decode; D-STAR's data path to the reader of a lost frame's pitch code and to the reader of the tone's fields; rate 33's data path to its repeat decision and to the playing of the frame); each of the three data paths preparing the result before it takes the bits; and the taking itself validating the caller's bits and filling the copy with zeros. The repeat decision reads the tone's fields at every error count (when no C0 count comes with the result); it takes four or five reported errors for what it reads to decide, a verified tone playing and anything else repeating, which is why the tone frame is also sent with four. Rate 33's playing of a frame its repeat criteria reject is handed the bits and does not read them: it is not among the fourteen. Not in this test: the frame paths, which already decoded from a copy of their frame and hand the bits they decode to the data paths; the public tone synthesizers; and buffers the same call writes that overlap one another (the sample buffer on a state, say), where no input is read late and the result is whatever the writes leave (the sweep in the record covers all three, under the sanitizers).
- float-to-int16 conversion parity checks, and the D-STAR, rate-33 and P25 paths' round-to-nearest
  conversion, saturating at int16's range, in every compiled variant against a reference of the test's
  own in integer arithmetic (exact halves and the floats beside them up to full scale, the old limit,
  32766.5, the floats under 32767.5, 32767.5, 32768, -32767.5, the floats above -32768.5, -32768.5 and
  beyond, floats past 2^31, infinities, NaN, subnormals and a sweep over float bit patterns, in every
  lane and at unaligned addresses), with `mbe_floattoshort()` still limiting at 0.95 of full scale and
  truncating (`test_pcm_rounding`); where each path clips (`test_output_clip`: loud speech and a loud tone
  of D-STAR, rate 33 and P25 through every entry point of theirs, data, hard frame and soft frame, float
  and 16-bit, alike, every float sample within [-32768 / 7, 32767 / 7] and both bounds reached, every
  16-bit sample the float one scaled by 7, rounded and saturated by the test, +32767 and -32768 reached;
  ProVoice on the P25 loud speech's bits, `mbe_synthesizeTonef()` and `mbe_synthesizeTonefdstar()` on the
  loud tones' bits, `mbe_synthesizeSpeechf()` and `mbe_synthesizeSpeech()` driven past the limit by a
  caller's unvoiced overlap and `mbe_floattoshort()` on the loud streams' floats at 0.95 of full scale,
  reaching it); the AMBE and P25 `short`
  entry points rounding their float twins' output, the ProVoice ones truncating, and both AMBE paths' muted
  16-bit noise; the pitch the P25 frame wrappers store, hard and soft (within an ulp of DVSI's
  pitch and no further from eq 46's than the law's largest offset, ProVoice's within an ulp of
  eq 46's), and a repeat playing the repeated model's pitch, ProVoice's nominal one and P25's
  DVSI's (`test_imbe_repeat_keeps_its_pitch`); and D-STAR tone streams against the fresh
  start computed in double from its formula (`cos(2 pi F (t - 16) + p)`) past the first frame's
  crossfade, within 3e-4 of the tone's amplitude, and against the public
  `mbe_synthesizeTonefdstar()` continuing the phases the first frame set, bit for bit in an IEEE
  build and within 1e-5 * (1 + peak) under fast-math, peak the largest magnitude of the reference
  frame; in a build without tones, silence past the first frame's crossfade, by the samples' bits
  (`test_frame_paths`)
- golden PCM hash regression checks, by kernel ISA: `test_golden_pcm` runs the CPU probe's choice,
  `test_golden_pcm_sse2` and `test_golden_pcm_avx2` force either copy of a run-time AVX2 dispatch build
  and skip (exit 77) where the build or CPU cannot run it; `MBELIB_TEST_REQUIRE_AVX2=ON` makes the AVX2
  skip a failure
- the public muting thresholds as the floats they store (`test_public_thresholds`): a caller built
  apart from the library, with GCC in ISO C's excess-precision mode (`-fexcess-precision=standard`,
  which the project's own targets never use), stores `MBE_MUTING_THRESHOLD_IMBE` and
  `MBE_MUTING_THRESHOLD_AMBE` in a model and finds each neither above nor below its macro, as
  `mbe_requiresMuting()` does, and the next float above it muting. It tells the two spellings apart
  only where float constants are evaluated wider than float (the 32-bit x87 builds); with the
  decimals 0.0875f or 0.096f it fails there
- SIMD architecture detection checks, including where the AVX2 dispatch applies
- run-time AVX2 dispatch (`test_cpu_dispatch`): the CPU probe against the compiler's CPU-feature
  runtime, the ISA selection rules, voiced oscillators that differ between SSE2 and AVX2 only within
  tolerance, tone fits within 1e-9, and soft ECC decoders and the TETRA adaptive codebook bit-identical
  across ISAs; `test_simd_numerics`, `test_tetra_simd` and `test_tetra_decoder` repeat their oracles and
  stream hashes under every ISA the build and CPU can select
- the AVX2 translation units define only `*_avx2` externals, so no AVX2 code can be linked into a
  baseline caller (`test_avx2_symbols`, Linux, non-LTO configurations)
- the host-tuning rules in CMake script mode, then configure-only checks of per-configuration
  settings (`test_build_configuration`; the configure checks need Ninja and skip when the forwarded
  compiler command selects a target ISA): every skip rule of `cmake/MbeNativeArch.cmake` (including
  a target ISA in the compiler command, quoted or tab-separated flags and MSVC's `CL`/`_CL_`) and the
  MinGW/Cygwin assembler requirement; Ninja Multi-Config, with or without `CMAKE_BUILD_TYPE` and
  from a source path with spaces, gets SIMD in both configurations (64-bit targets) and LTO only in
  Release; Release gets the native flag (when the host allows it) and Debug never does; a user
  `-march` or `MBELIB_ENABLE_NATIVE=OFF` turns it off; and a portable Release keeps its AVX2 copies
  when only Debug targets AVX2; one build directory reconfigured for `-m32` or (Clang) AArch64 probes
  the architecture again; a universal `CMAKE_OSX_ARCHITECTURES` off Apple keeps the dispatch; and the
  parent's `CMAKE_OSX_ARCHITECTURES` is forwarded; with `CMAKE_C_EXTENSIONS=OFF` and `-std=c99` (and,
  with GCC, `-fexcess-precision=standard`) in `CMAKE_C_FLAGS`, the library, a test, a tool and an
  example still compile as GNU C99 and, with GCC, with `-fexcess-precision=fast` last, the installed
  targets' files (found wherever the CMake version stages them) carry neither, a parent project's
  own targets, declared before and after this one and linking either library, compile with the
  dialect and excess-precision mode of a control target of the parent's that links nothing
  (with GCC the parent's `CMAKE_C_FLAGS` ask for `-fexcess-precision=standard`, which the control
  and every consumer must have last), and,
  with GCC, `test_public_thresholds` has `-fexcess-precision=standard` last; with GCC, a
  RelWithDebInfo (`-O2`) build of the static library with warnings as errors (GCC's `-O2` analysis
  warns where `-O0` and `-O3` do not, and no other local configuration builds at `-O2`; skipped, with a note,
  when the compiler command has flags of its own, which can turn those warnings off); and, with
  GNU-style Clang only, a build with `-ffp-eval-method=double` in `CMAKE_C_FLAGS` builds and runs
  `test_output_clip` (a bound spelled as an expression of float constants lies one float off the
  library's limit there). It is skipped, with a note, when the compiler command has flags of its
  own (an argument in `CMAKE_C_COMPILER_ARG1` that begins with `-`; a launcher and its compiler,
  `ccache clang`, are forwarded) or, with `-std=gnu99` and `-ffp-eval-method=double`, cannot
  compile a unit that requires `FLT_EVAL_METHOD` 1; once that unit compiles, a failure of the
  configure, the build or the test fails the scenario.
  That one build has warnings as errors off: it checks run-time behaviour, and Clang's
  `-Wabsolute-value` under `-ffp-eval-method=double` fires on `fabsf()` of float expressions
  on main, so warnings as errors stay on in every other build.
  Exported build settings (`CFLAGS`, `CL`, `CMAKE_GENERATOR`, ...)
  are removed from the nested configures' environment
- quality-tool filesystem helper checks (`test_quality_fs`, built with `MBELIB_BUILD_TOOLS=ON`)
- quality-tool CLI alignment, accepted/rejected frame widths, and private output
  permissions (`test_quality_tools`, with tools enabled and Python 3 available)
- DVSI test-vector import: deinterleave bijection, TIA-102.BABA 7.5 code spacing,
  fixture round trips and preserved channel bits (`test_quality_dvsi`)
- TETRA decoder: bit unpacking (tables 3 and 4), every pitch index, pulse positions and absent
  pulses, sharpening, the 16-bit wrap of an overflowing codevector, LSP lookup, boundary widening
  and the rejection of crossed vectors,
  interpolation, LSP to A(z) against a double-precision expansion and against coefficients read
  back from ETSI's reference decoder, the synthesis filter, the
  adaptive codebook, log2/pow2, the gains against values ETSI's reference decoder produced on the
  test's own streams (each ruling out another plausible computation) and at the extremes
  (including a code gain past 16 bits), the floor of the code-vector energy, the 27/25 energy
  limits, concealment state (energy decay and floor, held LSPs, lag and indices, silence and the
  reference decoder's LSP state before the first good frame, ended by any good frame), the
  API contract (NULL arguments, rejected frames leaving state and output untouched, ignored
  bad-frame payloads, reset, interleaved contexts), and stream hashes asserted on every build
  (`test_tetra_decoder`); the saturating fixed-point operators at their edges
  (`test_fixed_point`); independent ordered arithmetic oracles for SIMD and scalar
  synthesis, fractional pitch, pulse shaping, excitation, energy and LSP interpolation
  (`test_tetra_simd`), including saturation, wraps, short-lag dependencies, unaligned
  buffers and tails; the TETRA entry points through the shared library
  (`test_tetra_shared_api`); TETRA argument and bit validation (`test_input_validation`); the
  table generators and the committed tables' shape and provenance (`test_tetra_tables`); the
  TETRA comparison tool, and with tools enabled `mbe_tetra_decode` (`test_tetra_conformance_tools`,
  `test_tetra_decode_tool`). `fuzz_tetra_decode` fuzzes the decoder through the public API.
- the public header, the version and the result helpers (`test_api`); noise and frame state repeating from the same
  seed and state (`test_noise_determinism`); `mbe_floattoshort()` sample by sample against its rule
  (`test_floattoshort_parity`)
- with Python 3.7 or newer and no cross-compilation, the D-STAR example programs through pipes: malformed WAV files,
  silence that decodes to near silence, and the final frame of zeros (`test_dstar_examples`)

PCM conversion is always compiled with IEEE semantics, including fast-math builds, so NaN/Inf handling is preserved.

Test assertions remain enabled in every configuration. MSVC force-includes
`tests/enable_assertions.h` to undefine `NDEBUG` before reading test sources,
avoiding the D9025 warning from combining `/DNDEBUG` and `/UNDEBUG`.
`test_assertions` checks that the assertion expression actually executes.

Run the default test suite with:

```sh
cmake --preset dev-debug
cmake --build --preset dev-debug -j
ctest --preset dev-debug --output-on-failure
```

## Continuous Integration

GitHub Actions runs tests and quality checks on pull requests and pushes to the
primary branch. Required checks include cross-platform builds, sanitizer tests,
static analysis, CodeQL (C/C++, workflows and Python), PR fuzzing, repository
security guardrails, workflow linting, dependency review, secret scanning, OSV
scanning, and install/consume checks.

Fast-math changes what the optimizer may assume, so the shipped configuration
gets jobs of its own. On Linux the whole suite, quality tools included, also
runs in `dev-release` builds (fast-math, LTO, SIMD) with x86-64-v3 code
generation, once with GCC and once with a current Clang from the Arch
toolchain. Clang folds bit tests on floats it computed (an exponent-mask
NaN/Inf test once passed overflowed encoder models on macOS this way) without
a diagnostic, so only a test that feeds the guard a NaN or infinity catches
that. With `-Werror`, its `-Wnan-infinity-disabled` does turn `isnan()`,
`isinf()` and NaN or infinity constants in fast-math code into a build error;
the job first probes that the compiler still enforces it. A third job builds and links everything for x86-64-v4 with
GCC and LTO and warnings as errors, since GCC reports some diagnostics only for
AVX-512 targets at LTO link time; the runner may lack AVX-512, so that build is
never run. To test for NaN or infinity in fast-math code, compare the
magnitude of the bit pattern against a bound, or compile the translation unit
with IEEE semantics as `mbe_pcm_convert.c` is.

Consumers do not build a preset. dsd-neo's CI, distribution packages and the
vcpkg port configure a plain `CMAKE_BUILD_TYPE=Release`, whose defaults are
SIMD on, fast-math off, warnings as errors and host tuning
(`MBELIB_ENABLE_NATIVE`) on; packagers that ship binaries pass
`-DMBELIB_ENABLE_NATIVE=OFF`. The IEEE-only SIMD batches
(`!defined(__FAST_MATH__)`, such as the AMBE codebook search) compile only
there, so a fourth Linux job builds and tests exactly that configuration with
the runner's GCC and fails if those defaults change. v2.5.0's codebook search
failed to build under it (GCC 13 `-Waggressive-loop-optimizations` on an `int`
row offset) while every preset job passed. The same job also builds and tests
the portable variant (`-DMBELIB_ENABLE_NATIVE=OFF`), which keeps baseline x86-64
code generation and dispatches the AVX2 kernels at run time.

It then configures Ninja Multi-Config without a build type, with LTO, and runs
the suite for Release and Debug, so a multi-config Release keeps SIMD, LTO and
the host tuning.

Release assets and the install-and-consume jobs build `dev-release` with
`-DMBELIB_ENABLE_NATIVE=OFF`, so the shipped libraries need only x86-64 v1
(SSE2) or the ARM64 baseline and use AVX2 through the run-time dispatch; the
install-and-consume jobs also run that build's suite (on Linux and Windows
with `MBELIB_TEST_REQUIRE_AVX2=ON`). The `dev-release` legs of the build matrix
keep the native default and also require the AVX2 golden test on Linux and
Windows. A Debug job builds a portable SIMD tree and checks the strict golden
hashes for both dispatch paths (`test_golden_pcm_sse2`, `test_golden_pcm_avx2`
with `MBELIB_TEST_REQUIRE_AVX2=ON`), then builds a Debug `-march=x86-64-v3`
tree and requires its `gen_golden` output to equal the dispatched
`gen_golden avx2`.

Every required check runs on every pull request. A required check that a path
filter keeps from starting never reports, so the pull request waits on it
forever. A job that only matters for some paths therefore runs on every pull
request and skips its work when `tools/ci_changed_files.sh` finds nothing for
it, as PR fuzzing does. A job that `if:` skips still reports success under its
name, so a required job that only makes sense on a pull request, such as
dependency review, lives in `guardrails-pr`, a workflow that only pull requests
start, with no event condition.

## Regression Test Requirement

At least 50% of bugs fixed in the last six months should include regression
tests. A pull request that fixes a bug should add a regression test unless:

- the behavior cannot be reproduced reliably in automation
- the fix is entirely documentation or packaging metadata
- a better guardrail exists, such as a static-analysis rule or workflow check

When no regression test is added for a bug fix, the pull request must explain
why.

## Major Functionality Test Requirement

Major new functionality must add or update automated tests. Major functionality
includes:

- public API changes
- codec or DSP behavior changes
- external input handling changes
- dependency changes that affect compiled code
- security-sensitive workflow or release changes
- installation and packaging behavior changes

## Coverage Target

The project target is at least 80% statement coverage for project-owned source
files when measured with a FLOSS C coverage tool. Vendored code under
`src/external/` is excluded from project-owned coverage accounting.

Coverage evidence should be generated from an instrumented Debug build and
recorded in a pull request, issue, or CI artifact before claiming coverage-based
badge criteria.

## Dynamic Analysis

For memory-safety-sensitive C changes, run sanitizer tests:

```sh
cmake --preset asan-ubsan-debug
cmake --build --preset asan-ubsan-debug -j
ctest --preset asan-ubsan-debug --output-on-failure
```

Frame-processing paths are also covered by ClusterFuzzLite PR fuzzing with
AddressSanitizer and UndefinedBehaviorSanitizer, including fixed-size hard/soft
frame decode paths and parameter synthesis paths. The fuzzers run on pull
requests that change the library, its headers, the fuzz harnesses or the fuzz
build (`fuzz_targets` in `tools/ci_changed_files.sh`).

## SIMD and replay benchmarks

Build the opt-in benchmarks with the library configuration being measured:

```sh
cmake --preset dev-release -DMBELIB_BUILD_BENCHMARKS=ON
cmake --build --preset dev-release -j
build/dev-release/bench_encode
build/dev-release/bench_convert
build/dev-release/bench_unvoiced
build/dev-release/bench_synth
build/dev-release/bench_synth steady mixed
build/dev-release/bench_synth gradual voiced
build/dev-release/bench_synth jump voiced
build/dev-release/bench_replay encode ambe2400 3 7 < speech.raw
build/dev-release/bench_replay hard ambe2450 3 7 < ambe2450.frames
build/dev-release/bench_replay soft imbe7200 3 7 mixed < imbe7200.frames
build/dev-release/bench_tetra 3 7 < /path/to/TE1_46.CHD
```

`bench_synth [legacy|steady|gradual|jump] [mixed|voiced]` defaults to legacy
mixed, the original workload, unchanged: w0 jumps between 0.09 and 0.11 at a
fixed L = 40 (harmonics above Nyquist are skipped by the synthesizer), with no
warm-up and state carried across runs. The quality A/B runner times
`bench_synth` without arguments against older builds, so that default must stay
the same work. In the other workloads every model keeps its harmonics below
Nyquist: steady and gradual pitch exercise interpolated low harmonics, jumps
exercise windowed synthesis, and each of ten measured runs starts with the same
state after one untimed warm-up. Every workload prints the `avg:` line the A/B
runner reads.

`bench_replay encode|hard|soft ambe2400|ambe2450|imbe7200|imbe7100
[repeats=1] [runs=7] [uniform|mixed]` loads standard input into memory, then
allocates the encoder and warms up before timing. Encoding takes mono 8 kHz s16le PCM, zero pads
a partial last frame and rejects partial samples; ProVoice has no encoder.
Decoding takes one rectangular, row-major bit row per line: 96 bits for AMBE,
184 for P25 or 168 for ProVoice, as written by `mbe_quality_reframe` (parameter
rows are not accepted). Soft replay uses confidence 255 or a reproducible mix
of all 256 confidence values, including zero. Use channel-error fixtures to
measure noisy decoding. Inputs are capped at 65,536 frames.

The replay benchmark reports median CPU microseconds per 20 ms frame, excludes
loading, allocation and stream resets, and checks a checksum against its warm-up
on every run. Repeats concatenate the input within a run; each run resets the
encoder, parameter triplet and RNG. Checksumming is included in the timing.
Pin runs to one CPU when possible and alternate matched baseline/candidate
builds. Compare identical compiler, fast-math, LTO and `MBELIB_ENABLE_NATIVE`
settings: a default Release build is tuned for the build host, so pass
`-DMBELIB_ENABLE_NATIVE=OFF` to measure the portable build. `-march=x86-64-v3`
is a separate compile target; portable SIMD builds still require only SSE2 on
x86 (running the dispatched kernels as AVX2 on AVX2 CPUs) and use NEON only
when enabled by the existing target selection. Native ARM
measurements are required before claiming NEON performance improvements.

`bench_tetra [repeats=10] [runs=7]` applies the same in-memory replay method to
TETRA's 30 ms frames. Standard input is CHD format: 138 little-endian 16-bit
words per frame (bad-frame indicator followed by 137 bits). It rejects empty,
truncated or invalid good-frame input, caps input at 65,536 frames, and ignores
bad-frame payloads as the public decoder does. The reported median excludes
loading, allocation, resets and one warm-up run. Repeats concatenate the input
without resetting; every measured run starts from reset and must reproduce the
warm-up checksum. One PCM sample per frame contributes to the timed checksum;
use `mbe_tetra_decode` and byte comparisons to check complete PCM identity.
Include speech, losses and overloaded synthetic streams in comparisons. See
[TETRA SIMD measurements](tetra-acelp.md#simd-optimization) for the measured
speed and bit-exactness checks.

The soft ECC codebooks are immutable 32-bit codewords (four books, 48 KiB in
all) in the original enumeration order, with the codeword bit of each data bit.
The fourth book is the extended Golay (24,12) code of the AMBE frames' C0, the
(23,12) word under its overall parity bit, which the internal
`mbe_golay2412_soft()` searches with the parity cell weighed like any other.
Regenerate them with Python 3.10+ using `python3 tools/gen_ecc_codebooks.py >
src/internal/mbe_ecc_codebooks.h`. A decode starts from the codeword carrying
the hard decision's data bits. A received word that is that codeword is
returned at once: it costs nothing, and of the codewords that cost nothing it
ranks first. So is that codeword when it differs from the received word in s
cells, fewer than the code's minimum distance d (7 for Golay (23,12), 8 for
extended Golay (24,12), 3 for the Hamming (15,11) books), and costs no more
than the d - s least weights of the cells it keeps: every other codeword
differs from the received word in at least d - s of those cells and so costs at
least as much, and it wins ties as the one codeword with the hard decision's
data bits. Any other word is searched: the search builds small cost tables on
the stack (data bits by enumeration index, parity bits by value), starts from
that codeword's cost and skips only codewords that cost more, so the result is
exactly that of a full scan, ties included. SIMD builds screen candidates in
groups of four (SSE2) or eight (AVX2), then resolve surviving candidates in
enumeration order with the same exact integer scores and tie rules. AVX2
gathers pairs of 16-bit parity costs without reading beyond the cost table.
Other targets use the scalar search. The search has no lazy initialization or
shared mutable state; a portable x86-64 build only reads the run-time
dispatch's cached ISA choice, which every thread computes identically.
`test_ecc` checks every clean codeword, at full confidence and under six
confidence patterns (zero confidence among them, where other codewords can
cost as little), then compares 1024 pseudo-random inputs per code against an
independent oracle that scores every codeword, with zero, full, binary,
single-bit, small tied, mostly confident and random confidences. It compares
codewords with one to three different bits flipped at zero confidence, which
are no codewords, against the same oracle, and checks a case in which the soft
decision must override the hard decision although the received data bits
agree with it.

`test_simd_numerics` compares tone fits to direct trigonometric projection and
an independent solver (relative tolerance 1e-9), and, where the target has
vector voiced kernels, voiced output to the scalar formulas (absolute
tolerances 3e-5 for unit-scale windowed components and 2e-4 for
interpolation). It exercises unaligned inputs and scalar tails. Targets
without vector kernels compile the historical voiced loops in `mbelib.c`
unchanged, so their PCM stays bit-identical, under x87 excess precision and
fast-math too; SIMD recurrence batching permits bounded PCM rounding
differences and has separate Debug goldens. Each SIMD interpolation lane
seeds from the phase's own cosine and sine, rotated by its offset in double,
so caller-supplied phases far beyond the decoder's range, up to near the
largest float, follow the exact phase. `mbe_voiced.c` is compiled with IEEE
semantics even in fast-math builds, as `mbe_pcm_convert.c` is, since a
fast-math math library need not reduce huge cos/sin arguments exactly. Phase and RNG updates stay outside
these kernels. Tone refinement
trials remain sequential and double precision; ARM32 uses scalar tone fitting.
Without fast-math, the pitch low-pass filter assigns independent output samples
to SIMD lanes; its 21 taps still accumulate in order. Fast-math builds retain
the compiler-vectorized filter/energy loop. IEEE AMBE codebook searches assign
complete candidate distances to lanes and resolve equal minima by original row
index; fast-math builds retain the compiler-vectorized codebook loop.
Neither kernel reduces partial floating-point sums across lanes. Remaining
analysis reductions retain their existing evaluation order.

`mbe_floattoshort` classifies NaNs in integer SIMD lanes before arithmetic,
converts them to zero, and clips infinities to the signed limit. This avoids a
separate scalar scan and keeps exceptional frames vectorized. Its tests include
arbitrary IEEE bit patterns, signaling NaNs, unaligned inputs/outputs and frame
boundary canaries. Hard/soft bit validation uses compiler-vectorized integer OR
reductions in SIMD builds, with tests for every invalid byte value and tail
length. All three frame encoders use the same hard-bit validator. Reliability
bytes are excluded from validation.

Unvoiced noise generation advances four independent integer LCG lanes (eight
on AVX2), preserving the original sample order and stream state exactly.
`test_simd_numerics` compares every one of the 53,125 states with a scalar
recurrence across three consecutive frames, including the overlap and next
seed. This oracle also runs on ARM32 and AArch64 under QEMU.

These kernels now serve the public `mbe_synthesizeSpeechf()`. The codec paths
render in subframes ([DVSI parity](dvsi-parity.md#synthesis-in-subframes)) with
scalar loops: each pitch pulse's harmonics by rotation, and DVSI's 16-bit noise
generator, whose states a frame draws in eight lanes that each step eight
states at once in 16-bit arithmetic (the same states in the same order:
`test_unvoiced_subframes` compares a frame drawn from every state with the
recurrence). They share the transform, the phase regeneration and the PCM
conversion with the specification's rendering.

On AVX2 compile targets, float kernels process eight lanes, including voiced
oscillators, unvoiced windowing/overlap and PCM conversion. Portable x86-64
builds still require only SSE2; their voiced oscillators, tone fits, soft ECC
search and TETRA adaptive codebook also have an AVX2/FMA copy that runs on
CPUs with the x86-64-v3 set (see
[run-time dispatch](build-installation.md#run-time-avx2fma-dispatch)); the
other kernels keep SSE2 widths. Debug AVX2 has its own float and AMBE sequence
PCM goldens because wider oscillator recurrences change rounding, and the
dispatched AVX2 copy reproduces a Debug `-march=x86-64-v3` build exactly.
Regenerate them in a Debug SIMD build with `gen_golden sse2` and
`gen_golden avx2` (`auto`, the default, prints the probe's choice), and check
`gen_golden avx2` against `gen_golden` from a Debug build with
`-DCMAKE_C_FLAGS=-march=x86-64-v3`.

`tools/bench_compare.sh` runs the encoder, PCM conversion, unvoiced synthesis
and all six steady/gradual/jump mixed/voiced workloads in matching Release
builds with explicit SIMD disabled, enabled (both portable, so the SIMD build
dispatches AVX2 on AVX2 CPUs) and enabled with host tuning. Compilers can still automatically
vectorize C loops when explicit SIMD is disabled. Use `bench_replay` in those
same trees for real speech, all four decoders, tone frames and channel errors;
synthetic synthesis timings alone do not establish end-to-end gains. It also
builds `bench_tetra`; supply local CHD inputs to compare TETRA in the same trees.

The October 2026 SIMD audit compared against `a962d3d` on a Ryzen 7 5800HS,
with GCC 16.2.1, Release, fast-math and LTO enabled on both sides. These are
medians of three alternating comparisons pinned to one CPU; lower is better.
Replay uses the DVSI `dam` speech input. SSE2 and AVX2 are separate compile
targets, each compared with the same target before the changes.

| Workload | Target | Before | After | Time reduction |
| --- | --- | ---: | ---: | ---: |
| PCM conversion, 10 million frames | SSE2 | 0.6210 s | 0.2845 s | 54% |
| PCM conversion, 10 million frames | AVX2 | 0.2800 s | 0.2033 s | 27% |
| Mixed synthesis, steady pitch, 2,000 frames | AVX2 | 9.751 ms | 8.531 ms | 13% |
| Mixed synthesis, pitch jumps, 2,000 frames | AVX2 | 9.612 ms | 7.761 ms | 19% |
| D-STAR hard-frame replay | AVX2 | 3.726 us/frame | 3.466 us/frame | 7% |
| AMBE+2 hard-frame replay | AVX2 | 4.025 us/frame | 3.768 us/frame | 6% |
| IMBE hard-frame replay | AVX2 | 4.101 us/frame | 3.889 us/frame | 5% |

Explicit codebook batching reduced the complete AMBE residual quantizer's time
by 9–17% with GCC and IEEE math. Its fast-math version measured slower than the
compiler-vectorized loop, so explicit batching is enabled only with IEEE math.
Fast-math encoder timings stayed near their previous values. With Clang 23.1.1,
SSE2 and neither fast-math nor LTO, the pitch-filter changes reduced whole-frame
encoding time by about 7% for the AMBE codecs and 10% for IMBE. FFTs, tone
fitting and analysis reductions already had SIMD or effective compiler
vectorization; changes there require their own measurements. ARM numerical
checks run under QEMU establish correctness, not native ARM speedups.

For the same audit, all three encoders produced identical parameter-bit rows
on all 79 cached DVSI inputs (27 speech and 52 tone vectors): 256,707 frames
per build pair. This held for GCC SSE2/AVX2 with fast-math and LTO, GCC SSE2
with IEEE math, Clang AVX2/IEEE SSE2 configurations, and Android NDK Clang 19
IEEE builds for ARM32 and AArch64 under QEMU. Compare each compiler and build
configuration against its own baseline; cross-compiler identity is not the
acceptance criterion.

Decoder comparisons used every cached DVSI frame stream, a fixed seed and the
baseline's alignment against both the original speech and DVSI's decoded PCM.
SSE2 output was byte-identical. Across GCC and Clang AVX2 builds, each changed
int16 sample differed by at most one unit, with no added clipping or nonfinite
samples. The largest absolute change in log-spectral distance was below
0.00018 dB against the input and 0.00007 dB against DVSI; envelope correlation
changed by less than 0.000008. Preserve these per-codec comparisons when
changing SIMD kernels: passing synthetic numerical tests alone does not
establish speech quality. Keep DVSI vectors and generated audio local.

The subsequent noise-generation and frame-validation changes were also
compared directly with the earlier PR head, `c204ce4`. Across GCC SSE2/AVX2
with fast-math and LTO, and Clang 23.1.1 SSE2 with IEEE math, all 79 DVSI inputs
produced identical encoder parameter bits, packed frames and decoded PCM:
770,121 compared frames and 123,105,600 PCM samples, with no nonfinite output.
The established DVSI quality scores therefore remain unchanged by these two
optimizations. Native ARM performance remains a separate measurement.

For this follow-up, five alternating comparisons pinned to one CPU on the
same Ryzen/GCC setup measured the following additional reductions relative
to `c204ce4`. The first three codecs replay the DVSI `dam` stream through
`bench_replay hard <codec> 10 7`; ProVoice uses a converted frame fixture.

| Hard-frame replay | Target | Before | After | Time reduction |
| --- | --- | ---: | ---: | ---: |
| D-STAR | SSE2 | 3.954 us/frame | 3.791 us/frame | 4.1% |
| AMBE+2 | SSE2 | 4.305 us/frame | 4.145 us/frame | 3.7% |
| IMBE | SSE2 | 4.394 us/frame | 4.238 us/frame | 3.6% |
| ProVoice | SSE2 | 4.721 us/frame | 4.568 us/frame | 3.2% |
| D-STAR | AVX2 | 3.493 us/frame | 3.140 us/frame | 10.1% |
| AMBE+2 | AVX2 | 3.802 us/frame | 3.456 us/frame | 9.1% |
| IMBE | AVX2 | 3.911 us/frame | 3.576 us/frame | 8.6% |
| ProVoice | AVX2 | 4.109 us/frame | 3.778 us/frame | 8.1% |

`bench_unvoiced 36 20000 7` took 7.2% less time on SSE2 and 20.8% less on
AVX2. A separate frame-packing microbenchmark cycled 256 deterministic input
bit arrays through two million calls to each `mbe_encode*Frame` API: AMBE
packing took 17–19% less time (about 14–15 ns/frame), and IMBE took 5–9% less
(about 12–25 ns/frame). These packing figures exclude PCM analysis and
parameter quantization; whole-frame decoding above establishes the gain
from batching the noise generator. With Clang 23.1.1 SSE2 and IEEE math,
the same replay comparisons took 6.6–7.9% less time.

### PR #130 synthesis and ECC optimization

The follow-up to the DVSI parity changes compares with PR #130 at `d2293ba`.
It batches the spectral-envelope phase filter across independent harmonics
using SSE2, AVX2 or NEON, keeping each harmonic's ten taps in order. Synthesis
computes the high-pass phase only for voiced oscillators, including harmonics
fading between different model lengths. On SIMD targets the gain loop is
separate from the phase calls, allowing compiler vectorization. The scalar
path retains its combined expression, including x87 rounding. The required
phases still use the double-precision `atan2` law.

AMBE+2's counted C1 path re-encodes the data from its first Golay decode to
count parity errors, removing the second decode and, for soft input, the
second codebook search. It saves the received word before packing output,
preserving callers that put the 49 output bits at the start of the input
frame. Encoder analysis, quantization, FFTs and oscillator kernels retain
the implementations from the earlier SIMD work.

These measurements use a Ryzen 9 5950X, GCC 16.2.1, Release with fast-math
and LTO on both sides. Each figure is the median of five alternating
baseline/candidate comparisons pinned to CPU 6. Each decode invocation uses
`bench_replay hard|soft <codec> 10 5` on DVSI's `dam` stream; ProVoice uses
the same speech encoded to IMBE parameter rows and reframed as ProVoice.
Input loading, allocation and warm-up are outside the timer. Lower is better.

| Complete frame decode | Target | Before | After | Time reduction |
| --- | --- | ---: | ---: | ---: |
| D-STAR, hard | SSE2 | 4.541 us | 3.739 us | 17.7% |
| AMBE+2, hard | SSE2 | 4.991 us | 4.130 us | 17.3% |
| IMBE, hard | SSE2 | 4.957 us | 4.155 us | 16.2% |
| ProVoice, hard | SSE2 | 5.314 us | 4.532 us | 14.7% |
| AMBE+2, soft | SSE2 | 7.502 us | 5.819 us | 22.4% |
| D-STAR, hard | AVX2 | 3.191 us | 2.964 us | 7.1% |
| AMBE+2, hard | AVX2 | 3.519 us | 3.283 us | 6.7% |
| IMBE, hard | AVX2 | 3.574 us | 3.349 us | 6.3% |
| ProVoice, hard | AVX2 | 3.761 us | 3.555 us | 5.5% |
| AMBE+2, soft | AVX2 | 5.948 us | 4.947 us | 16.8% |

The other soft decoders take 8.5–12.8% less time on SSE2 and 2.5–4.7% less
on AVX2. Scalar Release with IEEE math takes 8.1–9.3% less time for hard
decoding. Encoder medians on SSE2 and AVX2 stay within 0.2% of baseline.
With Clang 23.1.1, hard decoding takes 14.5–18.0% less time on SSE2/IEEE
and 17.3–21.5% less on AVX2 with fast-math and LTO. Longer Clang AVX2
encoder runs put AMBE medians within 0.5% of baseline, inside the observed
timing spread, and IMBE 1.8% faster.
Speedups depend on the compiler, target and speech; QEMU correctness checks
do not establish native ARM performance.

For each of six host build pairs, all three encoders produce identical
parameter-bit rows on all 97 cached DVSI inputs: 296,772 encoded frames.
The configurations are GCC scalar/IEEE, GCC SSE2/IEEE, GCC SSE2 and AVX2
with fast-math and LTO, Clang SSE2/IEEE, and Clang AVX2 with fast-math and
LTO. All 321 cached frame streams, including tones, synthetic inputs and
hard/soft channel-error vectors, contribute 55,073,120 compared PCM samples
per pair. Five configurations produce identical PCM. GCC SSE2 with
fast-math changes 298 samples, each by one int16 unit, as the compiler
vectorizes the gain calculation. There are no nonfinite samples, additional
clips, or changed tone, erasure, repeat, silence, mute or error counts.

For the changed SSE2 streams, scoring both outputs at the baseline's lag
changes log-spectral distance by at most 0.000004 dB against the input and
0.000002 dB against DVSI; envelope correlation changes by less than
0.0000004. Tone detector agreement, wrong-tone fraction and steady-tone
window counts are unchanged. The parity PR's existing tone-gate result
remains as recorded in [DVSI parity](dvsi-parity.md#gates). The converted
ProVoice fixture also produces identical PCM in all six host configurations.

ARM32 and AArch64 NEON each compare the same 321 streams under QEMU.
ARM32 PCM is identical. AArch64 changes 6,045 of the 55,073,120 samples,
each by one int16 unit. Its fixed-lag log-spectral distance changes by less
than 0.00004 dB against both the input and DVSI, and envelope correlation
by less than 0.000003. Tone detector agreement, wrong-tone fraction and
steady-tone window counts are unchanged; there are no additional PCM rail hits.

The phase oracle covers every supported model length (1–56), mirrored and
extrapolated envelope edges, zero magnitudes and both voicing classes. ECC
checks cover 512 arbitrary received words with hard and soft decisions,
including zero-reliability ties, and 32 in-place layouts. Scalar, SSE2 and
AVX2 Debug golden hashes are unchanged. Checks include the full Debug and
Release suites, scalar and AVX2 ASan/UBSan, NOTONES, x87 Debug, the six
Release configurations above, ARM32 and AArch64 NEON numerical/API tests
under QEMU with Android NDK Clang 18, and `tools/quality_preflight.sh`.
ARM32 NDK builds disable hardening because that compiler accepts the
stack-clash flag in CMake's probe but rejects it when compiling for ARM32.
ARM32 QEMU runs use a PID namespace to stay within Bionic's 16-bit PID limit.
Gitleaks history and worktree-diff scans are also clean; the history scan
mounts the worktree's common Git directory as well as the worktree.
DVSI inputs, audio, comparison reports and benchmark logs stay local.

### Subframe synthesis

The codec paths' synthesis in 10 ms subframes ([DVSI parity](dvsi-parity.md#synthesis-in-subframes))
renders each pitch pulse's harmonics by rotation in scalar code, where the rendering it replaces
there used the vector oscillator kernels. Measured as above (Ryzen 9
5950X, GCC 16.2.1, Release with fast-math and LTO on both sides, `bench_replay hard <codec> 10 5`
on DVSI's `dam` stream, the median of five alternating comparisons pinned to CPU 6), against main
at `8875729`. Portable is `MBELIB_ENABLE_NATIVE=OFF`, whose AVX2 kernel copies run on this CPU.

| Complete frame decode | Build | Before | After | Time added |
| --- | --- | ---: | ---: | ---: |
| D-STAR, hard | portable | 4.807 us | 5.814 us | 20.9% |
| AMBE+2, hard | portable | 5.174 us | 6.388 us | 23.5% |
| IMBE, hard | portable | 5.117 us | 6.140 us | 20.0% |
| D-STAR, hard | host-tuned | 4.363 us | 5.108 us | 17.1% |
| AMBE+2, hard | host-tuned | 4.662 us | 5.599 us | 20.1% |
| IMBE, hard | host-tuned | 4.623 us | 5.463 us | 18.2% |

### Clean soft blocks and noise generator lanes

Two changes that compute what main computes, against main at `361e0c1`:

- The soft ECC search returns a received word that is already the codeword of
  the hard decision's data bits before it builds its cost tables. On a clean
  stream that is every block.
- A frame draws DVSI's noise in eight lanes of 16-bit states instead of one
  chain of 240 dependent steps (`mbe_dvsi_noise_frame()`).

Measured on a Ryzen 7 5800HS with GCC 16.2.1, Release with fast-math and LTO on
both sides: `bench_replay hard|soft <codec> 10 5` on DVSI's `dam` (ProVoice: the
same speech encoded to IMBE parameter rows and reframed), the median of seven
alternating baseline/candidate invocations pinned to one CPU. Soft replay uses
confidence 255. Portable is `MBELIB_ENABLE_NATIVE=OFF`.

| Complete frame | Build | Before | After | Time reduction |
| --- | --- | ---: | ---: | ---: |
| D-STAR, hard decode | portable | 6.475 us | 6.194 us | 4.3% |
| AMBE+2, hard decode | portable | 7.163 us | 6.919 us | 3.4% |
| IMBE, hard decode | portable | 6.882 us | 6.641 us | 3.5% |
| ProVoice, hard decode | portable | 7.444 us | 7.205 us | 3.2% |
| D-STAR, soft decode | portable | 7.212 us | 6.444 us | 10.6% |
| AMBE+2, soft decode | portable | 7.882 us | 7.135 us | 9.5% |
| IMBE, soft decode | portable | 8.695 us | 6.977 us | 19.8% |
| ProVoice, soft decode | portable | 9.070 us | 7.521 us | 17.1% |

The host-tuned build takes 2.8-5.2% less for a hard decode and 11.1-22.5% less
for a soft decode; Clang 23.1.5 with fast-math and LTO at `-march=x86-64-v3`
takes 5.0-6.0% and 10.8-19.5% less. With errors in the stream fewer blocks
arrive clean: on `dam_e5_hd` with mixed confidences a soft P25 decode takes
6.0% less and a D-STAR one 4.3%. Encoding and TETRA decoding, which neither
change touches, are the controls: within 0.5% with GCC, and within 1.5% with
Clang, whose encode timings scatter more.

Both changes are integer arithmetic and return what main returns for every
input: the search returns the word its scan would have returned, and the lanes
hold the generator's own states, which a frame converts to the same samples
(`test_ecc`, `test_unvoiced_subframes`). What an edit can still move is how a
compiler treats the float code around it, so main and the change were built
alike in eight configurations (GCC portable and host-tuned with fast-math and
LTO, GCC with IEEE math and LTO, Clang with fast-math and LTO at
`-march=x86-64-v3`, and x87 arithmetic in a 32-bit build and in a 64-bit build
with `-mfpmath=387`, each at `-O3` and at `-O2`) and compared in each:

- The code of the shared library (the four builds with LTO) or of the
  library's objects (the others), function by function, with alignment
  padding, addresses and pc-relative displacements set aside, so not the
  constants an instruction loads: the soft search differs, and so do the
  functions that draw or skip a frame's noise and the one that holds the
  unvoiced subframe synthesis, the last in no float arithmetic, only in the
  integer conversions of the noise samples and the noise state. No other
  function does, except that the host-tuned build keeps two spilled vector
  registers of the D-STAR encoder in exchanged stack slots.
- All 321 DVSI frame streams and four ProVoice streams: 313 decoded with hard
  and with soft decisions (confidences running through every value, zero
  included) and DVSI's 12 soft-decision vectors with their own. These 638
  decodes, 695,558 frames and 111,289,280 samples give the same float samples,
  parameter bits, return values and `mbe_process_result` bit for bit, and the
  same 64-bit hash of the three parameter sets after every frame.
- The three encoders give the same parameter rows for all 97 DVSI inputs
  (296,772 frames).

A program that links the static library with LTO is optimized as a whole, and
there an edit can move the compiler's choices in code far from it: the
host-tuned `test_golden_pcm` specializes the FFT's twiddle setup on one side
only, where a division by the transform size, a power of two, becomes a
multiplication. The decode comparison was therefore repeated with the harness
linked that way in the four LTO builds, with the same result, and `gen_golden`
prints the same hashes on both sides in each. Output identity is thus what
these comparisons observed, not a property every toolchain is bound to keep.
The scalar, SSE2 and AVX2 Debug golden hashes, which the suite checks, are
unchanged.

Left out, each measured on the same setup:

- An encoder that sends a frame with no voiced band on its fixed grid taking
  again only the magnitude estimate it reads there, where
  `mbe_analysis_measure_at()` takes every per-harmonic measure (on `dam` 61%
  of rate-33 frames are such frames): 2.7-3.9% less to encode, and the same
  rows on all 296,772 DVSI frames in all eight configurations. But x87
  rounding follows the compiler's inlining and register allocation, which the
  change moves: in the 64-bit `-O2 -mfpmath=387` build the D-STAR encoder
  sends other bits near decisions, on a voiced frame that is never measured
  again among them.
- The TETRA synthesis filter with its history in registers: 13% less for a
  TETRA decode with GCC and 1% more with Clang, whose loop is the faster to
  begin with (4.0 us a frame against 4.8).
- An unvoiced subframe with no noise band skipping its forward transform and
  shaping: 1.3-1.9% less for a hard decode, and the same samples on all the
  streams above with portable GCC, host-tuned GCC and Clang. It does not raise
  the inexact flag main raises there, and a model built by hand with a NaN
  amplitude, which no codec path builds, renders differently.
- The encoder's front-end filters with their state in locals: 3-5% less to
  encode, and identical rows on all 296,772 DVSI frames, yet with portable GCC
  five frames of a quiet 130 Hz tone in noise changed 3 D-STAR, 7 AMBE+2 and 47
  IMBE bits: the vectorized loop on main rounds otherwise, and a decision of
  the noise estimator turns on it.
- One codebook row per SIMD lane in the joint AMBE vector search (7% less to
  encode) and a band fit for pitch refinement without the outputs it discards
  (3-5% less): identical on the DVSI inputs, different rows near decisions.
- A memo of the previous frame's model per thread (6% less for a hard decode):
  it depends on the rounding mode staying the same between calls, and two
  streams decoded alternately on one thread lose it and pay 2.5%.
- The response window of a pitch pulse by rotation instead of a cosine a
  sample, and the low-band response as a rational function without `atan2`:
  3-6% and 7-8% less for a hard decode, with PCM differing by up to 1.3e-5 and
  1.2e-6 of full scale.

Identical rows on a corpus do not show that a change to float code is exact
where the compiler may round one expression differently in two places
(fast-math, x87): a corpus seldom lands within a rounding error of a decision.
The encoder candidates were therefore also compared at such decisions. For
random pairs of three-frame inputs (noise, harmonic series, resonant noise,
voiced onsets) the blend between the two is bisected to where main's bits
change, and both builds encode every blend visited. In the x87 `-O2` build
above, where the corpus rows are identical, that probe finds the fixed-grid
estimates out within its first pair; in the five configurations it was run in
before, it passed them (about 145,000 inputs per encoder in each 64-bit one).
It does not aim at a decision that acts through encoder state some frames
later, and it passed the front-end filters, which an input built for one
decision then broke. So passing it in one configuration says nothing of
another, and passing it in all would not show exactness.

### Phase regeneration and pitch

The codec paths regenerate voiced phases from each frame's decoded `log2Ml`
([DVSI parity](dvsi-parity.md#phase-regeneration)) in a scalar loop of their
own (`mbe_regenerate_phases_log2()`), where they used the vector-batched kernel
that `mbe_synthesizeSpeechf()` keeps; P25 also computes its pitch offset in
double for each frame ([DVSI parity](dvsi-parity.md#p25-pitch)). Measured on a
Ryzen 7 5800HS with GCC 16.2.1, Release with fast-math and LTO on both sides,
portable (`MBELIB_ENABLE_NATIVE=OFF`): `bench_replay hard <codec> 10 5` on
DVSI's `dam`, the median of seven alternating invocations pinned to CPU 6, the
branch's code at `3e0c6ce` (with the review fixes: the D-STAR path's explicit
amplitudes, the overlap guards) against main at `7fb5ca6`. An earlier
measurement of `37f899a`, before those fixes, gave 3.0%, 3.3% and 4.0%.

| Complete frame decode | Build | Before | After | Time added |
| --- | --- | ---: | ---: | ---: |
| D-STAR, hard | portable | 6.066 us | 6.263 us | 3.2% |
| AMBE+2, hard | portable | 6.733 us | 6.964 us | 3.4% |
| IMBE, hard | portable | 6.449 us | 6.667 us | 3.4% |

The seven invocations ran from 6.047 to 6.418, 6.713 to 6.745 and 6.431 to
6.489 us on main and from 6.239 to 6.292, 6.939 to 7.008 and 6.662 to 6.705 us
now. The ranges do not overlap for AMBE+2 and IMBE. For D-STAR they do, by one
invocation of main at 6.418 us, above every invocation of the branch; main's
other six ran from 6.047 to 6.070 us, below all of the branch's.

### Tones and the octave step

The tone model change adds three things to a decode ([DVSI
parity](dvsi-parity.md#november-2026-tones-and-the-octave-step)): the octave
step of the pulse train, a test of every P25 voice frame against the P25 tone
table (`imbe_tone_word()`), and the tone model of the frames that pass. The
tone test first looks the frame's pitch code up in an index of the table's
rows (`imbe_tone_first_row`): a code with no row returns at once, and the scan
covers only the rows of the frame's code. Measured as for the phase
regeneration above, `bench_replay hard <codec> 60 5` on `dam` (which holds no
tone), seven alternating invocations pinned to CPU 6, medians, Release with
SIMD, fast-math and LTO, portable: the head of PR #196 (`fac0111`) against the
change set before the index (`b58d91d`) and with it (`3d84280`).

| Complete frame decode | `fac0111` | `b58d91d` | `3d84280` | Change set |
| --- | ---: | ---: | ---: | ---: |
| D-STAR, hard | 6.389 us | 6.351 us | 6.354 us | -0.5% |
| AMBE+2, hard | 7.053 us | 7.086 us | 7.074 us | +0.3% |
| IMBE, hard | 6.768 us | 6.863 us | 6.777 us | +0.1% |

The seven invocations ran from 6.269 to 6.424, 6.986 to 7.161 and 6.696 to
6.801 us on `fac0111`, from 6.299 to 6.388, 6.997 to 7.198 and 6.776 to 6.914
us on `b58d91d`, and from 6.309 to 6.472, 6.998 to 7.187 and 6.709 to 6.807 us
with the index. With the index every codec's median is within 0.6% of
`fac0111`'s (D-STAR -0.55%, shown rounded in the table) and the ranges
overlap. Before the index IMBE's median was 1.4%
higher, with ranges that also overlapped (6.696 to 6.801 against 6.776 to
6.914 us), so this measurement does not isolate the cost of the table scan.
The index leaves every decode unchanged: the scoreboard's hashes
of all 255 decodes of DVSI's bits on the development, validation, tone and
channel-error partitions, and of the 75 encodings of the speech vectors, are
those of `b58d91d`.

### Mid-frame voicing

The mid-frame voicing change ([DVSI
parity](dvsi-parity.md#november-2026-mid-frame-voicing)) adds the P25 onset
columns to the mid-frame model of a P25 or ProVoice frame after a frame with no
voiced band, and a row lookup to that of rate 33's V/UV rows 13 and 17.
Measured with `bench_replay hard <codec> 60 5` on the `dam` stream of each
codec, seven alternating invocations pinned to CPU 6, a portable Release build
with SIMD, fast-math and LTO, `cc272ef` (the tone model change before its
review's fixes) against the change set on it, before the change set was moved
onto `c2ba220`, on a machine busy with other work (load 1.5 to 2.5). Medians,
with the range of the seven invocations:

| Complete frame decode | `cc272ef` | Mid-frame voicing | Change |
| --- | ---: | ---: | ---: |
| D-STAR, hard | 6.612 us (6.533 to 6.657) | 6.633 us (6.587 to 6.869) | +0.3% |
| AMBE+2, hard | 7.373 us (6.979 to 7.832) | 7.279 us (6.994 to 7.380) | -1.3% |
| IMBE, hard | 6.748 us (6.715 to 7.201) | 6.725 us (6.706 to 6.753) | -0.3% |

The ranges overlap in every codec: no cost is measurable this way.

### Rate 33's mid-frame pitch wave

Rate 33's mid-frame pitch wave ([DVSI
parity](dvsi-parity.md#november-2026-rate-33s-mid-frame-pitch-wave)) adds, to
the mid-frame model between two voiced rate-33 frames of different pitch, one
`log2`, `cos` and `sin` in double for each of the two frames. Measured with
`bench_replay hard <codec> 60 5` on the `dam` stream of each codec, seven
alternating invocations pinned to CPU 6, a portable Release build with SIMD,
fast-math and LTO (GCC 16.2.1, Ryzen 7 5800HS), `dac6d14` against `d08ea39`,
on a machine busy with other work (load 1.7 to 2.0). D-STAR and IMBE, which
the change does not reach, are controls. Medians, with the range of the seven
invocations:

| Complete frame decode | `dac6d14` | Mid-frame pitch wave | Change |
| --- | ---: | ---: | ---: |
| AMBE+2, hard | 7.174 us (7.045 to 7.384) | 7.238 us (7.061 to 7.529) | +0.9% |
| D-STAR, hard | 6.438 us (6.375 to 6.817) | 6.411 us (6.356 to 6.554) | -0.4% |
| IMBE, hard | 6.884 us (6.809 to 7.248) | 6.911 us (6.841 to 7.410) | +0.4% |

The ranges overlap in every codec: no cost is measurable this way. The D-STAR
and IMBE checksums are the same in both builds, the AMBE+2 ones differ.

### Mid-frame voicing by columns

The mid-frame columns change ([DVSI
parity](dvsi-parity.md#november-2026-mid-frame-voicing-by-columns)) samples each
of the two frames' voicing at eight 500 Hz columns and reads each changing band's
two columns, in D-STAR's and P25's renderings. Measured with `bench_replay hard
<codec> 60 5` on the `dam` stream of each codec, seven alternating invocations
pinned to CPU 6, a portable Release build with SIMD, fast-math and LTO (GCC
16.2.1, Ryzen 7 5800HS), `c3c6d42` against `e9cf77c`, on a machine busy with
other work (one-minute load 1.7 to 2.1). AMBE+2, which the change does not
reach, is a control. Medians, with the range of the seven invocations:

| Complete frame decode | `c3c6d42` | Mid-frame columns | Change |
| --- | ---: | ---: | ---: |
| D-STAR, hard | 6.410 us (6.368 to 7.118) | 6.537 us (6.481 to 7.016) | +2.0% |
| IMBE, hard | 7.236 us (7.006 to 7.331) | 7.298 us (7.186 to 7.455) | +0.9% |
| AMBE+2, hard | 7.443 us (7.196 to 7.655) | 7.321 us (7.171 to 7.552) | -1.6% |

The ranges overlap in every codec; the control moves by 1.6%, so a cost of the
D-STAR and IMBE changes is not resolved this way. The AMBE+2 checksums are the
same in both builds, the D-STAR and IMBE ones differ.

### The pulsed state

The pulsed state ([DVSI
parity](dvsi-parity.md#november-2026-the-pulsed-state)) tests each model with no voiced band of a
D-STAR or P25 frame for a reserved code (a range check on the pitch, and the decoder's own pitch
function only when the pitch lies in the codes' range: most such models have no code), in P25 also
for the pitch code that steps the validity counter (the decoder's pitch function for every pitch in
the range of the 208 codes), and renders the pulses and the pulsed bands'
setup where a model has them. Measured with `bench_replay hard <codec> 60 5` on the `dam` stream of each
codec, seven alternating invocations pinned to CPU 6, a portable Release build with SIMD, fast-math
and LTO (GCC 16.2.1, Ryzen 7 5800HS). AMBE+2's output is the same in every build (its checksums
agree), but its timed path runs the changed code too (`prepare_frame()`, `pulsed_frame()`, three
more `prepare_render()` calls and the state store): it is not an untouched control. Medians, with
the range of the seven invocations. First, `74126a3` against `d3fb70f` (one-minute load 1.5 falling
to 1.1):

| Complete frame decode | `74126a3` | Pulsed state | Change |
| --- | ---: | ---: | ---: |
| D-STAR, hard | 6.454 us (6.445 to 6.482) | 6.816 us (6.791 to 6.880) | +5.6% |
| IMBE, hard | 6.864 us (6.850 to 6.959) | 7.246 us (7.211 to 7.307) | +5.6% |
| AMBE+2, hard | 7.032 us (7.013 to 7.056) | 7.092 us (7.088 to 7.241) | +0.9% |

The ranges do not overlap in any of the three; AMBE+2's +0.9% has no examined cause. Under
callgrind, the P25 `dam` stream run once in the same builds executes 265.4 million instructions
before and 272.1 million (+2.5%) after: most of the difference is the rendering of the emitted
pulses and the setup of the pulsed bands' oscillators, and the code tests; why the time rises more
than the instructions was not examined.

After the review, twice, the three builds alternating, `74126a3`, `d3fb70f` and the final code with
P25's validity counter (one-minute load about 1.0); each cell the two runs' medians:

| Complete frame decode | `74126a3` | `d3fb70f` | Final | Change, final |
| --- | ---: | ---: | ---: | ---: |
| D-STAR, hard | 6.442, 6.454 us | 6.695, 6.697 us | 6.682, 6.692 us | +3.7%, +3.7% |
| IMBE, hard | 6.851, 6.849 us | 7.121, 7.146 us | 7.227, 7.180 us | +5.5%, +4.8% |
| AMBE+2, hard | 7.022, 7.014 us | 7.032, 7.014 us | 7.020, 7.016 us | 0.0%, 0.0% |

Against `74126a3` the ranges do not overlap in D-STAR or IMBE and do in AMBE+2, whose +0.9% of the
first run does not recur. Against `d3fb70f` the final code's ranges overlap in D-STAR and AMBE+2;
in IMBE the first run has it 1.5% above with the ranges apart (7.100 to 7.146 against 7.175 to
7.252 us) and the second 0.5% above with them overlapping (7.109 to 7.190 against 7.162 to 7.318
us): these give no bound on the counter's own cost. The checksums of `d3fb70f` and the final code are the
same in all three codecs.

### Rate 33's pulsed rows

Rate 33's pulsed rows ([DVSI parity](dvsi-parity.md#november-2026-rate-33s-pulsed-rows)) read a
frame's word and the last frame's slot, test the band-grid model, and render up to three pulses
where a frame of V/UV rows 18 to 31 has them; every subframe rendering runs `pulsed_rows()` and the
slot's store. Measured with `bench_replay hard <codec> 60 5` on DVSI's `dam` stream of each codec
(`mbe_quality_reframe --from-dvsi`), seven alternating invocations pinned to CPU 6, a portable
Release build with SIMD, fast-math and LTO (GCC 16.2.1), `2b6b6c2` against `1bc657f`, twice, with a
browser open (one-minute load 1.2 to 1.5). Medians, with the range of the seven invocations' medians:

| Complete frame decode | `2b6b6c2` | Pulsed rows | Change |
| --- | ---: | ---: | ---: |
| AMBE+2, hard | 7.308 us (7.162 to 7.592); 7.153 us (7.126 to 7.544) | 7.420 us (7.369 to 7.533); 7.411 us (7.358 to 7.792) | +1.5%; +3.6% |
| D-STAR, hard | 6.847 us (6.801 to 6.890); 6.893 us (6.815 to 7.102) | 6.906 us (6.826 to 7.094); 6.882 us (6.808 to 7.084) | +0.9%; -0.2% |
| IMBE, hard | 7.479 us (7.337 to 7.785); 7.392 us (7.353 to 7.571) | 7.390 us (7.305 to 7.823); 7.366 us (7.308 to 7.493) | -1.2%; -0.4% |

The ranges overlap in every row; D-STAR's and IMBE's checksums are the same in both builds (their
outputs equal), AMBE+2's differ (its decode changes). The runs give no bound tighter than that
spread on the change's cost.

### DVSI's low band

DVSI's low band ([DVSI parity](dvsi-parity.md#november-2026-dvsis-low-band)) gives every voiced and
pulsed harmonic of D-STAR's, P25's and rate 33's renderings the third-order filter's gain and phase
(three double-precision functions per harmonic of each model, against one before) and the cut's
comparison, and every frame the tracker's step. Measured with `bench_replay hard <codec> 60 5` on
DVSI's `dam` stream of each codec, seven alternating invocations pinned to CPU 6, a portable Release
build with SIMD, fast-math and LTO (GCC 16.2.1), `9a101f8` against `0e3463e` (one-minute load 1.6 to
4.2 during the run):

| Complete frame decode | `9a101f8` | Low band | Change |
| --- | ---: | ---: | ---: |
| AMBE+2, hard | 7.345 us (7.327 to 7.682) | 7.650 us (7.582 to 7.970) | +4.2% |
| D-STAR, hard | 6.809 us (6.791 to 7.078) | 7.100 us (7.037 to 7.192) | +4.3% |
| IMBE, hard | 7.279 us (7.231 to 7.574) | 7.528 us (7.492 to 7.560) | +3.4% |

The ranges overlap a little in each row; every checksum differs (every decode changes). Timed again
after the review's fixes (`c449a2d`, the same checksums as `0e3463e`), with the machine loaded by
other work (one-minute load 8 to 13), medians of the seven invocations' medians: AMBE+2 10.804 →
10.516 us (-2.7%), D-STAR 8.734 → 9.266 (+6.1%), IMBE 8.818 → 9.299 (+5.5%), the ranges overlapping
widely; under that load these say nothing finer than the first run.

### AMBE block lengths at 20 harmonics

The block lengths at 20 harmonics ([DVSI parity](dvsi-parity.md#november-2026-the-ambe-block-lengths-at-20-harmonics))
change one row of a table. Measured with `bench_replay hard <codec> 60 5` on DVSI's `dam`
stream of each codec and with `bench_encode`, seven alternating invocations pinned to CPU 6, a portable
Release build with SIMD, fast-math and LTO (GCC 16.2.1), `f725a66` against `59dddb3` (one-minute load 5.4
to 8.8 during the run, other builds running):

| Median per frame | `f725a66` | Block lengths | Change |
| --- | ---: | ---: | ---: |
| AMBE+2 decode, hard | 8.167 us (8.067 to 8.478) | 8.157 us (8.096 to 8.269) | -0.1% |
| D-STAR decode, hard | 7.723 us (7.520 to 9.698) | 7.701 us (7.558 to 9.414) | -0.3% |
| IMBE decode, hard | 8.094 us (7.987 to 12.848) | 8.057 us (7.998 to 11.348) | -0.5% |
| D-STAR encode | 30.32 us (29.61 to 31.71) | 30.16 us (29.66 to 30.44) | -0.5% |
| AMBE+2 encode | 31.55 us (30.67 to 31.92) | 31.42 us (30.48 to 31.79) | -0.4% |
| IMBE encode | 15.18 us (14.77 to 15.25) | 15.16 us (14.75 to 15.19) | -0.1% |

Timed before the merge of the branch below's final head (`e345239`, whose decodes equal `f725a66`'s on every permitted vector). The ranges overlap in every row: no resolvable cost under that load, not a bound (the D-STAR encoder's -0.53% is the largest change); the D-STAR and AMBE+2 checksums differ (the `dam` streams hold frames of
20 harmonics), the IMBE ones are equal. An earlier run under heavier load (10 to 20) scattered by -6.7% to
+1.9%, the unchanged IMBE decode by -5.3%.

### Four rules of DVSI's P25 decoder

The four rules of DVSI's P25 decoder ([DVSI
parity](dvsi-parity.md#november-2026-four-rules-of-dvsis-p25-decoder)) replace the old law's three
double-precision functions per code with an integer quotient, add a few double-precision functions
per mid-frame model of two voiced P25 models, one double-precision logarithm per model for the phase
step, and the column reading of P25's two own models. Measured with `bench_replay hard <codec> 60 5`
on DVSI's `dam` stream of each codec, seven alternating invocations pinned to CPU 6, a portable
Release build with SIMD, fast-math and LTO (GCC 16.2.1), `f725a66` against each rule's commit (rules
2 to 4 measured on their first forms, which differ from the commits only in how `mid_pitch()` nests
its branches), taken under load (the one-minute load averages read during the four runs 10.88,
9.64, 7.71 and 9.67; other builds and tests running):

| Complete frame decode | `f725a66` | Grid | Parabola | Phase step | Own columns |
| --- | ---: | ---: | ---: | ---: | ---: |
| IMBE, hard | 8.558 us | 8.358 (-2.3%) | 9.191 (+7.4%) | 8.213 (-4.0%) | 8.698 (+1.6%) |
| D-STAR, hard (control) | 8.171 us | 8.093 (-1.0%) | 7.774 (-4.9%) | 7.854 (-3.9%) | 8.664 (+6.0%) |
| AMBE+2, hard (control) | 8.478 us | 8.506 (+0.3%) | 8.420 (-0.7%) | 8.601 (+1.5%) | 8.448 (-0.4%) |

The controls' checksums are the same in every build (their outputs equal), IMBE's differ (its decode
changes). The controls, whose decodes do not change, moved by as much as IMBE (D-STAR -4.9% to
+6.0%), and an intermediate IMBE build by +7.4%: under that load the runs do not bound the change's
cost, which is unresolved. A source of extra work worth measuring under controlled load:
`p25_column_band_state()` asks both frames whether they are read by the columns for every harmonic
(a scan of each model's voicing and the tone model's test), though the answers are constant over the
frame; computing them once per frame moved P25's samples in the 32-bit Release build (x87), so it
was reverted. The fix round's additions (the tone model's test through the decoder, the pulse
train's grid test for each interval between two voiced models) were not timed.

### P25's quiet frames

P25's quiet frames ([DVSI parity](dvsi-parity.md#november-2026-p25s-quiet-frames)) add, per P25 frame,
one pass over its log2 magnitudes and, on a frame under the knee, one `exp2()` and one product per
magnitude. The figures below were measured on the change set's first form (`dea6b39`, truncating output);
the final form's stored binary64 steps and P25's rounding conversion were not timed apart. Measured with `bench_replay hard imbe7200 60 5` on DVSI's `dam` stream and on its `dam80`
stream (nearly every frame under the knee), seven alternating invocations pinned to CPU 6, a portable
Release build with SIMD, fast-math and LTO (GCC 16.2.1), `e345239` against `c521634` (library
`dea6b39`; one-minute load 0.6 to 1.6 during the run):

| Complete frame decode | `e345239` | Quiet frames | Change |
| --- | ---: | ---: | ---: |
| IMBE, hard, `dam` | 7.836 us (7.698 to 7.918) | 7.859 us (7.813 to 7.927) | +0.3% |
| IMBE, hard, `dam80` | 7.358 us (7.290 to 7.424) | 7.381 us (7.255 to 7.430) | +0.3% |

The ranges overlap in both rows: no cost is resolved. Every checksum differs (both streams hold quiet
frames).

### P25's tone path

P25's tone path ([DVSI parity](dvsi-parity.md#november-2026-p25s-tone-path)) scans, per P25 voice
frame, the tone rows of its code's group of four instead of its own code's; a frame whose group holds
no row returns after one lookup. Measured with `bench_replay hard imbe7200 60 5` on DVSI's `dam`
stream (no frame passes a row) and on its `dtmf` stream, seven alternating invocations pinned to CPU
6, a portable Release build with SIMD, fast-math and LTO, `7c6a506` against `edc36e0` (one-minute load
4.9 to 6.4 during the run, another job on the machine):

| Complete frame decode | `7c6a506` | Tone path | Change |
| --- | ---: | ---: | ---: |
| IMBE, hard, `dam` | 9.054 us (8.728 to 13.977) | 8.905 us (8.727 to 14.255) | -1.6% |
| IMBE, hard, `dtmf` | 5.582 us (5.543 to 5.878) | 5.507 us (5.387 to 5.745) | -1.3% |

The ranges overlap in both rows: no cost is resolved. `dam`'s checksum is the same in both builds.
The fix round's take test runs only on a frame whose word names a call-progress row (one pass over
its L magnitudes before the enhancement); it was not timed apart. Mutations of the change set:
The list as run: on `f536c29`, 32 mutations and an unmutated control, each built in Debug (one also
in a fast-math LTO Release build) with `test_p25_tones`, `test_subframe_synthesis` and
`test_golden_pcm` run; on `3873a62`, two more (`-0` allowed, the post-tone mid-frame magnitudes
halved), the post-render check's removal again and the control. Each fails a named test unless said
(the test function, or the helper whose assertion fails, in brackets):

- the frame-after rule on the mark alone (`test_untrusted_call_progress_states`; `run_waveform`), in
  every rendering and in D-STAR's (`test_current_marks_after_tone_model`;
  `test_p25_tone_model_forgeries`), in rate 33's (`test_current_marks_after_tone_model`), not in
  `mbe_advance_subframes()` (`assert_advance_as_render`), not on a frame with no voiced band
  (`test_current_marks_after_tone_model`; `run_waveform`), not after a repeat
  (`test_progress_levels_ladder`); the previous-tone test after the current `PREVIOUS_HELD`
  (`test_current_marks_after_tone_model`); the post-tone mid-frame magnitudes halved (`require`;
  `run_waveform`; `test_golden_pcm`);
- a call-progress row at one amplitude (`assert_repeat_is_speech`; `test_golden_pcm`), its limit at the
  dual tones' (`test_call_progress_rows`), the group for a DTMF row, one code wider below or above, the
  word holding the row's code, the pitch played the row's code's (`test_call_progress_groups`, the last
  two `test_golden_pcm` too); the call-progress model exempt from the quiet gain and the one-amplitude
  models taking it, the enhancement of the two harmonics alone (`test_tone_models_and_the_quiet_gain`,
  the first and last `test_golden_pcm` too), the unvoiced factor left out (`test_call_progress_rows`);
- the take test: the log2 check removed, the other magnitudes' upper bound removed, any class of
  other magnitude, `-0` allowed, the voicing's value check or band check removed, the band voicing
  read at the harmonic (`assert_repeat_is_speech`); the tone magnitudes' lower or upper bound removed
  (`test_progress_levels_ladder`); the predicate's call-progress range removed
  (`test_untrusted_call_progress_states`);
- negative other magnitudes allowed: survives in Debug, where the enhancement's NaN refuses the tone
  through the IEEE comparison, and fails in the fast-math LTO build (`assert_repeat_is_speech`);
- surviving: the binary64 check of a level removed (the stored bounds keep every level 2^8 inside it:
  unreachable), and the post-render check removed (no input is known that the take test passes and
  the predicate then refuses; its removal with the tone upper bound's fails
  `test_progress_levels_ladder`, which the upper bound's removal alone already does, so that is no
  evidence about the check); the unmutated controls pass every test.

34 mutations: 32 failing a named test (one only in the fast-math build), 2 surviving, the two
unreachable checks.

### Damaged soft frames

The damaged-frame change ([DVSI
parity](dvsi-parity.md#december-2026-damaged-frames-with-soft-decisions)) decodes C0, and D-STAR's C1,
over 24 cells, judges every soft frame its decode changed, and returns the search's seed without
building the cost tables when no other code word can cost less (the bound in the soft ECC paragraph
above: the seed is the answer when it costs no more than the d - s least weights of the cells it
keeps). That test is decided first by a quick accept (d - s times the least kept weight); failing
that, the d - s least kept weights are selected by value, bit by bit from the top, the same work for
any order of the weights. Measured as user-space instructions per frame (`perf stat -e
instructions:u`, the program's start-up subtracted) of a program outside the repository that calls the
public API on 1,275 frames with each class's damage added to clean frames, portable Release builds
(`-DCMAKE_BUILD_TYPE=Release -DMBELIB_ENABLE_NATIVE=OFF`) of the library before the change (`2c67e24`)
and with it: the channel decode (`mbe_decodeAmbe3600x2400Frame()` and
`mbe_decodeAmbe3600x2450Frame()` or their soft twins) and the whole frame
(`mbe_processAmbe3600x2400Framef()` and `mbe_processAmbe3600x2450Framef()` or their soft twins, decode
and synthesis), before → after, the whole frame's change in brackets. "Weak" cells carry a confidence
under 64, "varied" ones 96 to 255.

| Frames | D-STAR, decode | D-STAR, whole frame | AMBE 3600x2450, decode | AMBE 3600x2450, whole frame |
|---|---:|---:|---:|---:|
| intact, full confidence | 4,401 → 3,561 | 131,640 → 130,809 (-0.6%) | 3,663 → 3,977 | 154,432 → 154,744 (+0.2%) |
| intact, varied confidence | 4,401 → 3,561 | 131,640 → 130,810 (-0.6%) | 3,663 → 3,977 | 154,433 → 154,744 (+0.2%) |
| C0: one weak data cell flipped | 7,714 → 6,143 | 134,952 → 133,392 (-1.2%) | 6,975 → 6,546 | 157,745 → 157,306 (-0.3%) |
| C1: one weak cell flipped | 7,662 → 6,126 | 134,900 → 133,375 (-1.1%) | 6,923 → 6,520 | 157,686 → 157,279 (-0.3%) |
| C0 and C1: one weak cell each | 10,973 → 6,442 | 138,211 → 133,690 (-3.3%) | 10,234 → 6,835 | 161,004 → 157,602 (-2.1%) |
| C0 parity cell flipped, weak | 4,405 → 6,111 | 131,644 → 133,360 (+1.3%) | 3,665 → 6,514 | 154,434 → 157,274 (+1.8%) |
| fr[2][10] flipped, weak (D-STAR: C1's parity cell) | 4,401 → 6,111 | 131,640 → 133,360 (+1.3%) | 3,663 → 3,977 | 154,433 → 154,738 (+0.2%) |
| C0: four cells flipped, all confidences equal | 26,138 → 6,481 | not compared | 25,436 → 6,874 | not compared |
| 3 + 2 cells flipped, varied confidence | 11,660 → 6,438 | 138,919 → 133,708 (-3.8%) | 10,921 → 6,832 | 161,706 → 157,622 (-2.5%) |
| 5% random errors, channel-like confidences | 9,667 → 6,541 | 143,761 → 140,386 (-2.3%) | 8,951 → 6,959 | 160,428 → 158,396 (-1.3%) |
| 10% random errors, channel-like confidences | 13,201 → 10,321 | 152,605 → 150,051 (-1.7%) | 12,507 → 10,413 | 164,805 → 162,124 (-1.6%) |
| hard input, intact | 1,899 → 1,868 | 129,144 → 129,124 (0.0%) | 1,956 → 1,925 | 152,725 → 152,685 (0.0%) |
| hard input, one error in each word | 1,899 → 1,917 | 129,167 → 129,196 (0.0%) | 1,956 → 1,974 | 152,744 → 152,759 (0.0%) |
| hard input, 5% random errors | 1,899 → 1,901 | 135,604 → 135,468 (-0.1%) | 1,956 → 1,959 | 153,295 → 153,295 (0.0%) |

Hard-decision input stays within a few tens of instructions of about 1,900 in the channel decode. An
intact D-STAR soft frame costs less than before (the check of C0's hard decisions is gone), an intact
rate-33 one 314 instructions more. A frame whose only damage is a parity cell costs about 1,700
(D-STAR) and 2,850 (rate 33) instructions more than before, 1.3% and 1.8% of a whole frame: most of it
is the lost-frame verdict, about 2,300 instructions, and the bound on one word costs about 260 when
the quick accept decides it and about 480 with the AVX2 kernel or about 800 with SSE2 or in the scalar
build when the selection is needed, whatever the order of its weights; a word that goes on to the full
search pays at most that for the bound. Every other damaged class costs less than before (rate 33's
flipped `fr[2][10]` is a parameter bit there, outside the code words, and costs as an intact frame).
For four C0 cells flipped at equal confidences only the decodes are compared: the series changed which
of those frames play (D-STAR now plays those whose word is right, three errors and the parity cell,
which it used to lose; rate 33 at full confidence still repeats every one on its C0 count), so the
whole frames are not like for like.

The tie through C0's top data bit ([DVSI
parity](dvsi-parity.md#december-2026-a-c0-word-level-with-its-neighbour)) adds one test to a frame the
decode changed: nothing when none of the eight cells of the top data bit's word changed, and otherwise
a pass over those eight. Measured the same way with a program of the same kind (1,275 clean frames of
the recording `clean`, each class's damage added; the library before the change, `cfb8d64`, and with
it; the counts repeat exactly from run to run in the channel decode and within some 15 instructions
in the whole frame), the channel decode, before → after:

| Frames | D-STAR, decode | AMBE 3600x2450, decode |
|---|---:|---:|
| intact, full or varied confidence | 3,564 → 3,564 | 3,978 → 3,976 |
| C0: one weak data cell flipped (cell 23, one of the eight, in a twelfth of the frames) | 6,171 → 6,179 | 6,571 → 6,577 |
| C1: one weak cell flipped | 6,155 → 6,157 | 6,546 → 6,546 |
| C0 parity cell flipped, weak (one of the eight) | 6,137 → 6,213 | 6,537 → 6,611 |
| C0: four cells flipped, all confidences equal, two of the eight among them | 6,169 → 6,246 | 6,569 → 6,644 |
| C0: four of the eight flipped, all confidences equal (the tie) | 6,152 → 6,231 | 6,552 → 6,629 |
| 3 + 2 cells flipped outside the eight, varied confidence | 10,072 → 10,074 | 10,483 → 10,483 |
| 5% random errors, channel-like confidences | 6,648 → 6,673 | 6,993 → 7,017 |
| 10% random errors, channel-like confidences | 10,381 → 10,422 | 10,405 → 10,444 |
| hard input, intact or with 5% random errors | 1,867 and 1,900, unchanged | 1,920 and 1,954, unchanged |

An intact frame and hard-decision input cost what they did. In the classes of the table whose
frames reach the test (the distance accepts them, and the decode changed one of the eight cells) the
decode costs 74 to 79 instructions more, about 0.07% of a frame that is decoded and synthesized
(112,000 instructions for D-STAR and 136,000 for rate 33 in this program) and 0.4% of one rate 33
repeats or mutes on its own C0 count (20,300, the class of four flipped cells at full confidence); a
frame the distance already rejects is not tested,
and at 5% and 10% random errors the mean is 24 to 41 more, 0.02% to 0.03% of the whole frame. Whole
frames were not compared for the tie: a frame the rule loses is repeated or muted where it was
decoded and synthesized, and the program damages every frame of a run, so that all but the first
three of its 1,275 are muted.

The verdict's cells without confidence ([DVSI
parity](dvsi-parity.md#december-2026-cells-without-confidence-in-the-soft-verdict)) add arithmetic to
the lost-frame verdict alone, which only a soft frame its decode changed reaches. Measured the same
way with a program written anew for it (outside the repository; 1,275 frames a class from made-up
voice parameter bits through the public encoders, eight passes over them, the same run with no pass
subtracted), portable Release builds (GCC 16.2.1) of the library before that change (`0279393`, which
holds the tie through C0's top data bit above) and with it. Its frames are not the table's above, so
its counts stand near that table's "after" column without equalling it. Each figure is the mean over
its class's 1,275 frames. The last two classes hold cells at 0 on purpose; in the others a weak
cell's reliability is drawn from 0 to 63 and a wrong random cell's from 0 to 127, so a few of their
frames hold one too. Two runs give the same decode counts to the instruction; the whole frames' move
by up to 14.

| Frames | D-STAR, decode | D-STAR, whole frame | AMBE 3600x2450, decode | AMBE 3600x2450, whole frame |
|---|---:|---:|---:|---:|
| intact, full confidence | 3,582 → 3,584 | 171,640 → 171,642 (0.00%) | 3,997 → 3,999 | 189,968 → 189,956 (-0.01%) |
| intact, varied confidence | 3,582 → 3,584 | 174,017 → 174,012 (0.00%) | 3,997 → 3,999 | 192,325 → 192,327 (0.00%) |
| C0: one weak data cell flipped | 6,175 → 6,247 | 177,770 → 177,842 (+0.04%) | 6,576 → 6,648 | 193,957 → 194,029 (+0.04%) |
| C1: one weak cell flipped | 6,152 → 6,224 | 177,740 → 177,812 (+0.04%) | 6,544 → 6,616 | 193,912 → 193,997 (+0.04%) |
| C0 and C1: one weak cell each | 6,470 → 6,542 | 175,415 → 175,488 (+0.04%) | 6,862 → 6,934 | 192,655 → 192,713 (+0.03%) |
| C0 parity cell flipped, weak | 6,209 → 6,282 | 175,240 → 175,305 (+0.04%) | 6,610 → 6,683 | 196,996 → 197,083 (+0.04%) |
| fr[2][10] flipped, weak (D-STAR: C1's parity cell) | 6,135 → 6,207 | 175,166 → 175,237 (+0.04%) | 3,997 → 3,999 | 194,383 → 194,385 (0.00%) |
| C0: four cells flipped, all confidences equal | 6,263 → 6,336 | not compared | 6,664 → 6,737 | not compared |
| 3 + 2 cells flipped, varied confidence | 9,812 → 9,884 | 177,630 → 177,702 (+0.04%) | 10,210 → 10,282 | 197,888 → 197,960 (+0.04%) |
| 5% random errors, channel-like confidences | 6,535 → 6,600 | 174,560 → 174,632 (+0.04%) | 6,873 → 6,937 | 190,427 → 190,506 (+0.04%) |
| 10% random errors, channel-like confidences | 10,129 → 10,201 | 177,746 → 177,818 (+0.04%) | 10,181 → 10,253 | 193,255 → 193,444 (+0.10%) |
| hard input, intact | 1,889 → 1,889 | 169,955 → 169,955 (0.00%) | 1,948 → 1,948 | 187,905 → 187,905 (0.00%) |
| hard input, one error in each word | 1,910 → 1,910 | 170,000 → 169,993 (0.00%) | 1,969 → 1,969 | 187,964 → 187,964 (0.00%) |
| hard input, 5% random errors | 1,920 → 1,920 | 169,028 → 169,028 (0.00%) | 1,979 → 1,979 | 184,847 → 184,833 (-0.01%) |
| C0's cells 1 to 11 and `fr[1][0..10]` at 0, C0's cell 0 flipped at 255 | 11,596 → 11,685 | not compared | 11,997 → 12,086 | not compared |
| every third cell of both words at 0, one weak C0 data cell flipped | 10,697 → 10,837 | 179,728 → 179,867 (+0.08%) | 11,098 → 11,238 | 201,498 → 201,638 (+0.07%) |

An intact soft frame executes 2 instructions more in the channel decode in both codecs, of 3,582
and 3,997, and calls nothing new: the distance's verdict is a function of its own, kept out of line,
and an intact frame does not reach it. The difference is where the compiler places the shared
routine's loops: traced one instruction at a time (gdb, the routine's callees stepped over), the
routine executes one (D-STAR) and two (rate 33) fewer instructions other than no-ops than before,
and three and four more of the no-ops that pad its loop heads. Measured before the tie rule was
under this change, on the library of `cfb8d64`: 4 and 3 instructions more out of line, and 6 and 4
with the verdict inlined into the routine, as it was, where the longer function cost every frame two
more saved registers; that is why it is out of line. Hard-decision input is unchanged to the
instruction in the decode. In the classes of soft frames the decode changed, the decode costs 64 to
73 instructions more a frame (the call, and the count of the cells at 0), and 89 and 140 in the two
classes built with cells at 0 (a frame the distance loses skips the tie's test): 0.03 to 0.10% of a
whole frame. The same frames are played before and after in every class compared but one: in rate
33's class of 10% random errors one frame of the 1,275 holds a cell at 0 through which its verdict
changes (it is lost with the change), so that row's whole frame includes one changed verdict and
what a repeat does to the frames after it, whose samples differ too. The two rows not compared play
differently before and after or by codec: the frames of four equal flipped C0 cells are repeated and
muted at rate 33, and the frames with the parity cells at 0 are played before the change and lost
with it (three repeats and then the mute, over a run of them).

### The prediction's upper edge

The limit on the amplitude prediction's upper tap ([DVSI parity](dvsi-parity.md#the-predictions-upper-edge))
sits in two loops over the harmonics of every decoded frame of P25, ProVoice, D-STAR and rate 33,
and in one loop of each encoder. Measured with `bench_replay hard <codec> 20 3` on DVSI's `dam`
stream of each codec (`mbe_quality_reframe --from-dvsi`) and `bench_replay encode <codec> 20 3` on
its input speech, portable Release builds with SIMD, fast-math and LTO (GCC 16.2.1), the commit
before the limit (`0841347`), the limit as first committed (`2054880`: each harmonic tested against
the array's bound and against the limit, the encoders' copies extended in all 56 slots) and its
final form (`358d1f6`: one compare, the copies extended as before the limit). User-space
instructions of the whole run (`perf stat -e instructions:u`, millions, the mean of two runs; two
runs of one build differ by up to 0.016%):

| Workload | Before | First form | Final form |
|---|---:|---:|---:|
| P25 decode | 11,630.1 | 11,638.6 (+0.073%) | 11,628.0 (-0.018%) |
| D-STAR decode | 11,366.3 | 11,377.1 (+0.095%) | 11,366.3 (0.000%) |
| Rate 33 decode | 13,629.3 | 13,643.2 (+0.102%) | 13,626.6 (-0.020%) |
| IMBE encode | 28,610.0 | 28,623.6 (+0.048%) | 28,606.9 (-0.011%) |
| D-STAR encode | 37,108.0 | 37,124.3 (+0.044%) | 37,105.2 (-0.007%) |
| Rate 33 encode | 38,715.8 | 38,730.8 (+0.039%) | 38,713.6 (-0.006%) |

Time, `bench_replay <mode> <codec> 60 5`, seven alternating invocations pinned to CPU 6, twice
(one-minute load about 1.1), the median of the invocations' medians in us per frame, before against
the final form, with the two runs' changes:

| Workload | Before | Final form | Change |
|---|---:|---:|---:|
| P25 decode | 7.553, 7.543 | 7.565, 7.560 | +0.16%, +0.23% |
| D-STAR decode | 7.169, 7.171 | 7.171, 7.174 | +0.03%, +0.04% |
| Rate 33 decode | 8.718, 8.716 | 8.717, 8.729 | -0.01%, +0.15% |
| IMBE encode | 19.931, 19.935 | 19.953, 19.943 | +0.11%, +0.04% |
| D-STAR encode | 23.942, 23.929 | 23.954, 23.948 | +0.05%, +0.08% |
| Rate 33 encode | 24.995, 25.004 | 25.001, 25.006 | +0.02%, +0.01% |

The ranges of the seven invocations overlap in every row of both runs. The final form's instruction
counts are under the commit's before it by up to 0.02% (P25 and rate-33 decode fall by 0.018 and
0.020%, a little more than the 0.016% two runs of one build can differ by), so the times are not
explained by more work; they do not exclude a cost that instructions do not show. The first form
was timed the same way: -0.08 to +0.56% for the decoders, -0.51 to +0.15% for the encoders, ranges
overlapping.

One build is left out of the time table, and here is what was seen of it. The final form was first
built in another directory. In that build the rate-33 encoder's median over seven invocations was
1.87% and 1.40% over the commit's before it in the two runs; each process ran either at about 25.0
us a frame or at 25.3 to 25.7 (11 of the 14 invocations the latter, the slowest of them 2.5% over
the median of the commit before), with fewer instructions than before. The build timed above is a
second build of the same tree, and its library is the same code instruction for instruction
(compared by disassembly). Two passes with address randomization off, the environment's size
stepped through 64 values and a process called slow over 25.2 us a frame: in the first the first
build is slow at 27 of the 64, and the commit before and a third build of the same code (made
before its comments were finished) at none; in the second the first build is slow at 19, and the
second build and the commit before at none. So the slow processes go with one build of this code
and not with two others. That makes the placement of that build (its path, its mappings, the pages
its files lay on) the likely cause; it was not isolated, and an interaction of this code with
placement is not excluded by it. It is recorded because a single build would have shown it as a
cost of the change.

### The encoders' constant tables

The tone detector's Hann window (`mbe_tone_detect.c`, 160 doubles) and the cosines of the IMBE
encoder's transforms (`imbe7200x4400_enc.c`, 385 doubles) were computed with `cos()` wherever they
were used: the window for every spectrum, in each of the three encoders (99 calls a frame on DVSI's
`dam`, 117 on `dtmf`), the cosines for every quantization (203 and 651 calls more in the IMBE
encoder). Tables of 4,360 bytes hold them now.

**Cost.** `bench_replay encode` on `dam` (speech) and `dtmf`, `aa96792` against the tables, GCC 16.2.1
and Clang 23.1.7. The change in user-space instructions (`perf stat -e instructions:u`, the median of
seven runs, which differ by up to 0.3% in the tuned Release build), `dam` and `dtmf`:

| Build | D-STAR | AMBE+2 | IMBE |
|---|---:|---:|---:|
| Release, no SIMD | -1.7%, -1.7% | -1.6%, -1.6% | -5.6%, -10.0% |
| Release | -2.5%, -2.6% | -2.4%, -2.4% | -9.0%, -15.2% |
| Release, tuned for the host | -3.4%, -3.4% | -2.8%, -3.2% | -11.1%, -17.9% |
| Fast-math and LTO | -2.9%, -3.1% | -2.7%, -2.9% | -10.3%, -17.7% |
| Fast-math and LTO, tuned for the host | -0.4%, -0.5% | -0.4%, -0.4% | -4.7%, -9.4% |
| Fast-math and LTO, Clang, x86-64-v3 | -3.5%, -3.6% | -3.2%, -3.4% | -12.9%, -20.9% |

Time on `dam` in 60 rounds, before and after back to back, each build and codec pinned to a core of its
own, other builds running: the medians in us per frame, and the median of the rounds' changes with its
95% interval:

| Build | D-STAR | AMBE+2 | IMBE |
|---|---:|---:|---:|
| Release | 38.59 to 36.61, -2.9% (-4.6 to -1.5) | 42.69 to 41.02, -3.1% (-4.9 to -1.3) | 32.43 to 28.36, -11.8% (-13.6 to -10.3) |
| Release, tuned for the host | 31.69 to 30.76, -3.7% (-6.6 to -1.9) | 32.81 to 32.30, -4.9% (-6.9 to -3.0) | 26.42 to 24.00, -11.3% (-12.9 to -10.2) |
| Fast-math and LTO | 34.40 to 33.34, -2.3% (-3.8 to -0.2) | 36.75 to 34.32, -3.5% (-5.2 to -1.4) | 27.61 to 23.84, -12.3% (-15.0 to -10.6) |

Where doubles are computed in software the calls cost more. On an emulated Cortex-M33 (float in
hardware, GCC 12.2 at `-O2`, newlib) a driver that encodes the first 600 frames of each file executes,
its setup taken off, 3.8% and 3.2% fewer instructions in D-STAR and AMBE+2, and 10.0% and 25.9% fewer in
IMBE. No device was measured.

**What is sent.** The tables hold what double arithmetic gives for the formulas, so a build that
computed them so hands the same windowed samples to the FFT as before. Each encoder was compared in 14
builds over 159,578 frames: DVSI's 97 inputs and four files of synthetic tones at the detector's limits,
each from a reset encoder, with a partial last frame padded with zeros and one frame of zeros after it.

No D-STAR or AMBE+2 frame changed in any of them. In a fast-math build a tone at the detector's very limit
can still turn on a windowed sample's last place: a constructed frame that every other build sent as a
tone was voice in Clang's fast-math builds, and is a tone in all of them now.

No IMBE frame changed in the five x86-64 builds that have neither host tuning nor fast-math: GCC Debug and
Release, each with and without SIMD, and Clang Release. In the others some did:

| Build | Recordings, of 59,837 | Tones, silence and synthetic signals, of 99,741 |
|---|---:|---:|
| Release, tuned for the host | 0 | 1,907 |
| Fast-math, five x86-64 builds | 519 to 589 | 9,831 to 10,294 |
| 32-bit x86, Debug and Release | 525 and 602 | 4,864 and 6,727 |
| 32-bit x86, fast-math | 589 | 16,570 |

The cause is rounding. A flat spectrum, such as that of silence, leaves transform coefficients that are
zero but for rounding, and the sign of the rounding error picks one of the two quantizer cells that meet
at zero, which are equally near. The frames after it follow through the prediction, and a tone frame,
which is quantized several times, can end on another of its trials. As a control, the edges of all cells
were moved by a millionth of a step in both versions: no frame differs between them then, but for five in
the 32-bit fast-math build.

On average the changed frames are neither better nor worse. The mean of the frames' rms errors in the log2
amplitudes, over the 104,673 frames that are quantized once, is 0.379 before and after in every build. The
decoded level of the 54,905 tone frames lies 0.88 to 0.89 dB from its target in the mean, before and
after, and the changed ones come nearer to it about as often as they move away. A single tone frame can
move by up to 2.5 dB (3.9 in the 32-bit fast-math build); 95% of the changed ones move by 1.1 dB or less.
The decoder reads a tone in the same frames, but for one in each of Clang's fast-math builds and six in
the 32-bit fast-math build.

What the IMBE encoder sends on a flat spectrum thus depends on the build, before and after. Of the
recordings' frames the five x86-64 fast-math builds sent 528 to 592 unlike the Release build without SIMD
and host tuning, and send 3 to 11 now. In the tuned Release build, whose cosines are the same but whose
compiler forms the sums otherwise, the frames unlike that build rise from 1,727 to 3,570 of 159,578, all
the new ones in tones, silence and synthetic signals.

## TETRA Conformance

EN 300 395-4 tests a TETRA speech decoder bit for bit: TE1_46.CHD (138 little-endian 16-bit
words per frame: the bad-frame indicator, then B1..B137) decoded must equal TE2_128.PCM. The
files are in `orignl.zip` inside ETSI's en_30039504v010301p0.zip. Keep them, and any build of
ETSI's reference decoder and its output, outside the checkout; never commit them.

```sh
cmake --preset dev-debug -DMBELIB_BUILD_TOOLS=ON
cmake --build --preset dev-debug -j --target mbe_tetra_decode
./build/dev-debug/mbe_tetra_decode TE1_46.CHD /tmp/ours.pcm
python3 -I tools/quality/tetra_conformance.py compare /tmp/ours.pcm TE2_128.PCM
```

`compare` exits 0 only for identical files, as TE1_46.CHD now gives; `--gate` instead takes the
exit status from tolerance thresholds, for runs that may differ (a candidate change, say);
`--json` writes the metrics. For concealment,
`tetra_conformance.py bfi TE1_46.CHD /tmp/lossy.chd --seed 1 --rate 3` (also `--burst START:LENGTH`
and `--first N`) marks frames bad; decode the copy with both decoders and compare. Measured
results are in [docs/tetra-acelp.md](tetra-acelp.md#measured-results).

## Speech Quality Evaluation

Developer-only tooling; no new library runtime dependency. CI builds the two
quality tools and tests their filesystem helper; full quality runs remain opt-in.
The C99 `mbe_quality_eval` uses the installed public API and an independent 256-point FFT.
`mbe_quality_reframe` is a statically linked private fixture generator. A/B runs
additionally require Bash, Python 3, git, gcc/g++ (C++17), `patch`, and
coreutils. Fetching held-out speech requires network access and `ffmpeg`.
Offline reports require NumPy, SciPy, matplotlib, and pystoi; install these in a
local virtual environment rather than making them library dependencies.

The C quality tools' outputs are created with owner read/write permissions on
POSIX (`0600`, further restricted by the caller's umask). Reopening an output
truncates its contents while retaining its existing permissions (the link gate
tool's reports are new owner-only files put in place of any old one: [Damaged
frames over simulated radio links](#damaged-frames-over-simulated-radio-links)).
Windows uses CRT read/write permissions together with the directory's inherited
ACL.

### Windows

With `MBELIB_BUILD_TOOLS=ON`, `mbe_quality_eval` and `mbe_quality_reframe`
build with MSVC or MinGW for local single measurements and fixture generation.
The evaluator always links the shared library; static linking would embed one
implementation and prevent measuring a different library at runtime.

The A/B runner, calibration, and OP25 encoder build remain Linux-only. The
comparison workflow uses `LD_TRACE_LOADED_OBJECTS` to verify which shared
library was actually loaded; Windows DLL placement does not reproduce that
provenance check. Windows evaluator paths must be ordinary ASCII drive paths;
non-ASCII names, UNC, `\\?\` and `\\.\` namespaces, alternate data streams and
leaves ending in a dot or space are rejected.

### Reproducible comparison workflow

```sh
cmake --preset dev-debug -DMBELIB_BUILD_TOOLS=ON
cmake --build --preset dev-debug --parallel
tools/quality/build_op25_encoder.sh
tools/quality/fetch_speech_corpus.sh --set legacy
python3 -m venv build/quality/venv
build/quality/venv/bin/python -m pip install numpy scipy matplotlib pystoi

# Preserve source revisions in external worktrees; do not reuse a different revision.
git worktree add --detach /tmp/mbelib-quality-original 5fd3f3dd738b76bc9a8446ff4d7ae99e565e35e0
git worktree add --detach /tmp/mbelib-quality-checkpoint 8da251d105e50815514b1eee994c2c8471469654
cmake -S /tmp/mbelib-quality-original -B build/quality/original-debug \
  -DCMAKE_BUILD_TYPE=Debug -DMBELIB_BUILD_TESTS=OFF -DMBELIB_BUILD_EXAMPLES=OFF
cmake --build build/quality/original-debug --parallel
cmake -S /tmp/mbelib-quality-checkpoint -B build/quality/checkpoint-debug \
  -DCMAKE_BUILD_TYPE=Debug -DMBELIB_BUILD_TESTS=OFF -DMBELIB_BUILD_EXAMPLES=OFF
cmake --build build/quality/checkpoint-debug --parallel

tools/quality/run_quality_ab.sh build/quality/original-debug build/quality/original-debug \
  --out-dir build/quality/runs/identity-debug
tools/quality/run_quality_ab.sh build/quality/original-debug build/dev-debug \
  --out-dir build/quality/runs/original-to-final-debug
tools/quality/run_quality_ab.sh build/quality/checkpoint-debug build/dev-debug \
  --calibration-libdir build/quality/original-debug \
  --out-dir build/quality/runs/checkpoint-to-final-debug
build/quality/venv/bin/python tools/quality/analyze_quality.py report \
  --run-dir build/quality/runs/original-to-final-debug
```

The runner accepts `baseline_libdir candidate_libdir [corpus_dir]`, followed by
`--out-dir`, `--evaluator`, `--reframer`, `--calibration-libdir`, and
`--gain-profile`. Without `--out-dir`, it creates a unique directory under
`build/quality/runs/`; an explicit nonempty output directory is rejected.
Historical `build/quality/out/` and `build/quality/frames/` are not overwritten.
Current cache entries live under `build/quality/frame-cache-v3/`.

Both libraries must have compatible installed signatures/state layouts and
matched compiler/DSP options. Loader tracing checks the actual selected library,
including inode identity, and rejects `LD_PRELOAD` and unexpected extra libmbe
libraries. A sanitizer evaluator must use its instrumented library for both
operands, never loader-swap an uninstrumented baseline into that process.

Each schema-2 `manifest.json` binds library/tool/build identities, seed, flushing,
references, encoded/reframed bits, calibration records, WAVs, metric JSON, command
logs, and tables. Inputs and reports are copied into the run directory and indexed
by SHA256; analysis does not depend on the mutable frame cache. Source revision
labels require a captured matching binary hash; a checkout or directory name
alone does not prove binary provenance. Unknown source identities remain explicit.
`build/quality/checkpoint-capture.json`, when present, supplies these SHA-bound
comparison points. Same-library runs require exact PCM, frame-count, and complete
metric/null/support equality. Original-only identity controls can pass that gate
without establishing the later corrected-tone/adaptive regression gates.

### Encoder provenance, frame paths, and calibration

- Codec2 revision: `310777b1c6f1af0bc7c72f5b32f80f6fd9136962`
  (<https://github.com/drowe67/codec2>). The named **legacy/development** set is
  `hts1a`, `hts2a`, `hts1`, `kristoff`, and `ve9qrp_10s`. `hts1a` is exactly the
  first 24,000 samples of `hts1`; both remain available, but the duplicate is
  excluded from independent aggregate statistics when its parent is present.
- OP25 revision: `71abcd0ead32f86f51615ea6cc8a6a4dba4c949a`
  (<https://github.com/boatbod/op25>). Its GPL-3.0-or-later encoder and bundled
  mbelib remain in a separate executable. Never mix their incompatible
  `mbe_parms` with mbelib-neo. `op25_mbelib_gain.patch` changes disposable build
  copies only. Its AMBE2400 bridge is a decoder-targeted fixture, not an
  interoperable D-STAR transmitter or independent wire-conformance proof.
- IMBE7200 is encoded/calibrated once, then its canonical 88-bit parameters are
  reframed into both 184-bit IMBE7200 and 168-bit IMBE7100 rectangular frames.
  AMBE2450's 49-bit parameters become 96-bit frames; OP25's existing 96-bit
  AMBE2400 output is retained. Reports exercise all four actual `Framef` APIs.
  Canonical IMBE `Dataf` is an exact-PCM equality control, not a fifth independent
  codec. Reframed IMBE7100 is not a native transmitter/capture validation.
- `--gain-adjust` is log2 encoder attenuation, default `log2(7)`. Per-clip
  calibration uses only the calibration library, targeting decoded active RMS
  −3 ± 0.5 dB relative to reference, with at most six passes and lag 0…640.
  Schema-2 speech support, finite alignment/level, full reference coverage,
  and zero nonfinite float samples are mandatory. Invalid calibration fails;
  silent controls bypass calibration rather than selecting a fallback gain.
- `--flush-frames N` accepts integers 0…50, default 5. After the final nonempty
  input block, the encoder submits exactly N zero PCM blocks through its normal
  output path; ordinary partial-block padding remains. Empty input fails.
  Original sample counts and flushing are separately recorded and cache-bound.
  Five blocks cover alignment without discarding the reference tail; this is
  encoder fixture completion, not added decoder latency.

### Evaluator interface and measurements

```sh
build/quality/op25_encode --mode imbe7200 \
  --in build/quality/corpus/hts1a.raw --out build/quality/example.data.txt \
  --gain-adjust 3.4 --flush-frames 5
build/dev-debug/mbe_quality_reframe --codec imbe7100 \
  --in build/quality/example.data.txt --out build/quality/example.frames.txt
build/dev-debug/mbe_quality_eval --codec imbe7100 \
  --frames build/quality/example.frames.txt --out build/quality/example.wav \
  --ref build/quality/corpus/hts1a.raw --seed 0x12345678 \
  --json build/quality/example.json
build/dev-debug/mbe_quality_eval --decoded build/quality/example.wav \
  --ref build/quality/corpus/hts1a.raw --lag-samples 456 \
  --json build/quality/example.pcm.json
```

Use baseline calibration or a frozen profile for comparisons, not the example
gain. Frame rows are literal ASCII 0/1, including rectangular padding:
IMBE7200 accepts 88-bit Dataf or 184-bit Framef; IMBE7100 only 168-bit Framef;
either AMBE mode accepts 49-bit Dataf or 96-bit Framef. One input file uses one
selected public API, reported as `input_api`. The reframer accepts parameter
rows only and validates everything before changing its destination.

`--decoded input.raw|input.wav` is measurement-only: it rejects `--codec`,
`--frames`, `--out`, and `--seed`, and never rewrites PCM. Raw/WAV inputs must
be mono 8-kHz s16le; WAV chunks are parsed rather than assuming a fixed header.
Output WAVs preserve pre-normalization PCM. Invalid input, aliases (including
hard links and normalized not-yet-created output paths), or fewer than 256
aligned samples fail with exit 2 **before output creation**. A negative codec
status or nonfinite float PCM exits 3 with the frame index.

The 16-bit PCM written and measured comes from the codec's own public `short`
entry points, run over the same rows from a second, separately initialized and
seeded state after the float pass, so it is what a caller of those entry points
gets (the D-STAR, AMBE 3600x2450 and P25 ones round to nearest, the ProVoice
ones truncate; [DVSI parity](dvsi-parity.md#16-bit-output)). The float pass keeps
supplying the statistics, the float diagnostics below and the `--params` dump.
The two passes must agree on every frame's status, flags, error counts and
parameter bits, or the tool exits 3. Up to 2.6.8 the tool converted the float
output with `mbe_floattoshort()`.

Schema-2 metrics preserve the original supported formulas:

- `lag_samples` is the lag actually used. Optional `--lag-samples` accepts
  −160…800. Automatic alignment always runs independently: `auto_lag_samples`,
  nullable `alignment_corr`, and `alignment_at_limit` describe its estimate.
  It correlates log-RMS envelopes from centered 160-sample windows at 8-sample
  hops. Correlations within `1e-12` are tied, favoring the smallest absolute lag.
  Positive lag means decoded speech is delayed. The runner measures the
  candidate at the baseline lag, preserving common reference support/activity
  and the synthesis-join grid; differing automatic lags generate a separately
  labelled auto-alignment sensitivity report, not a claimed decoder-delay change.
- `reference_samples`, `decoded_samples`, `aligned_samples`, both signals'
  `*_trim_head`/`*_trim_tail`, `active_frames`, `spectral_frames`, and `join_count`
  expose support. Active complete 160-sample reference frames have positive
  energy within 40 dB of maximum. Boundary alignment or incomplete reference
  coverage invalidates a comparison.
- `reference_state` is exactly `no_reference`, `silent_reference`,
  `silent_decoded`, or `speech`. Speech requires positive active energy in both
  signals. Undefined reference metrics/correlation serialize as JSON `null`,
  never favorable zero LSD or zero crest error. Pure silence succeeds as an
  explicitly inapplicable speech-quality measurement.
- `level_offset_db` is decoded/reference active RMS before normalization.
  Reference-based measurements then use active-RMS-matched int16-scale signals.
  `lsd_db` is mean active-frame log-spectral distance: symmetric 256-point Hann,
  80-sample hop, bins 2…118, reference-derived power floor
  `max(1e-6 * max(reference power), 1e-20)`.
- `waveform_corr` is the normalized correlation of the two waveforms over the
  active frames, the best within 32 samples either side of the lag used
  (`waveform_shift_samples`), since that lag comes from envelopes at 8-sample
  hops and can land 16 samples from the waveforms' common timing. The other
  metrics see relative harmonic phase only indirectly (crest factor,
  short-window envelopes and spectra); this one sees the waveform itself, so two
  decoders with equal spectra and unrelated pulse positions score near 0, while
  a pulse train shifted by up to 32 samples as a whole still scores high.
  `waveform_corr_unshifted` is the same correlation with the two files sample
  against sample (the lag undone, no search), reported when the lag used is
  within 32 samples. Two decoders of the same bits share their timing, so
  between them a sample of delay, or a noise sequence one sample off, shows
  here and not in `waveform_corr`.
- `env_corr` correlates log 40-sample RMS envelopes, floored 60 dB below each
  maximum. `crest_ref_db`, `crest_dec_db`, and `crest_delta_db` are mean 20-ms
  peak/RMS values and decoded-minus-reference difference. `band_delta_db_*`
  measures active STFT power ratios in 0–500, 500–1000, 1000–2000, 2000–3000,
  and 3000–4000 Hz, plus overlapping 0–250 Hz and 3500–4000 Hz bands; the
  top one covers what `lsd_db` (up to 3687.5 Hz) leaves out. Without reference, decoded absolute
  `band_db_*` remains available where supported.
- `join_dec_db`/`join_ref_db` compare squared across-join derivatives with the
  eight neighboring derivatives on the same reference mask and actual retained
  synthesis grid; `join_excess_db` is their difference. `boundary_index_db`
  compares unshifted boundary-region and mid-frame derivative energy. These are
  **diagnostics, not standardized click detectors**: a continuous 75-Hz sine
  produces boundary index +16.61 dB and zero reference-matched join excess.
- `float_nonfinite_samples`, `float_peak`, and `float_clip_samples` inspect
  **post-library-limiter, pre-int16** PCM, using bitwise finite classification
  even under fast-math. `float_clip_samples` counts the samples at or beyond
  the codec's own float limit: since the clip level, int16 full scale on the
  D-STAR, P25 and AMBE 3600x2450 paths (`32767 / 7` and the float nearest
  `-32768 / 7`), `(32767 * 0.95) / 7` on ProVoice's (`imbe7100`); before it,
  `(32767 * 0.95) / 7` on every path. They do
  not reveal inaccessible pre-limiter peaks. PCM-input mode reports them null.
  `pcm_peak`, `pcm_rail_samples` (`abs(sample) >= 31128`), and
  `pcm_max_rail_run` are measured before normalization. `pcm_rail_samples`
  keeps its threshold, which declared gate sets read (`ours.pcm_rail_samples`,
  `encoder.pcm_rail_samples`): on the D-STAR, P25 and AMBE 3600x2450 paths it
  counts the samples at or above 95% of full scale, which since the clip level
  are no rail. Tone/erasure/repeat/mute/
  silence frame counts and C0/protected/C4/total error sums retain process-result
  context; clips with any of them are not clean speech for the checkpoint gate.

### Held-out speech and fixed operating points

```sh
tools/quality/fetch_speech_corpus.sh --set heldout
tools/quality/run_quality_ab.sh build/quality/original-debug build/dev-debug \
  build/quality/corpus-heldout \
  --gain-profile build/quality/runs/original-to-final-debug/gain-profile.json \
  --out-dir build/quality/runs/heldout-debug
build/quality/venv/bin/python tools/quality/analyze_quality.py report \
  --run-dir build/quality/runs/heldout-debug
```

The fetcher preserves `arctic_a0001.wav`…`arctic_a0010.wav` for each of
`bdl`, `rms`, `clb`, and `slt` from
<http://festvox.org/cmu_arctic/cmu_arctic/>: 40 US-English recordings from two
male and two female speakers. Original mono16-kHz/s16 WAVs and each `COPYING`
remain under `build/quality/arctic-src/`; manifests bind source/converted hashes,
conversion argv and ffmpeg version. There is no loudness normalization.
`build/quality/corpus-heldout-minus12db/` contains
`round(sample * 10**(-12/20))` copies with preserved notices and native hashes.
Missing/invalid assets fail preparation; development speech is not substituted.

For a complete original-main native legacy calibration run, `report` emits
`gain-profile.json`: schema 1, calibration library SHA256, twelve source-manifest
hashes, and the per-mode median `gain_adjust_log2` across
`hts1`, `hts2a`, `kristoff`, `ve9qrp_10s`. Fixed-profile runs validate and preserve
these exact bytes, bypass per-clip calibration, and use the same gains across
native/−12 dB levels and Debug/Release. IMBE7100 inherits IMBE7200. Held-out
failures are findings, not permission to retune gains or phase constants.

Repeat the command with the attenuated corpus and a distinct output directory.
Release uses `--evaluator build/dev-release/mbe_quality_eval` and
`--reframer build/dev-release/mbe_quality_reframe`, matched Release library
operands, and the same profile; encoded-frame hashes must match Debug.

### Controls, acceptance, and listening

```sh
build/quality/venv/bin/python tools/quality/analyze_quality.py controls \
  --evaluator build/dev-debug/mbe_quality_eval --out-dir build/quality/control-run
build/quality/venv/bin/python tools/quality/analyze_quality.py benchmark \
  --baseline build/quality/original-release/bench_synth \
  --candidate build/dev-release/bench_synth --out build/quality/benchmark-original-final.json
```

Controls exercise the real PCM-input evaluator: identity, exact ×2 gain, ±64
sample delays, silence/silence, speech/zero, too-short input, aliases, clipping,
continuous 75-Hz sine, and increasing alternating frame-boundary steps. NumPy
independently cross-checks LSD on controls and real speech. The benchmark
alternates seven process runs per variant, records stdout/build/binary/library
identities, and compares median reported `avg` CPU seconds; the cost gate is
≤10% increase, not an algorithmic-delay measurement.

`report` validates immutable snapshots and writes `analysis.json`,
`acceptance.json`, per-clip/grouped CSV tables, shared-support waveform and
reference-scaled spectrogram figures, harmonic detail, band differences, and
zoomed joins for every flagged clip. STOI/ESTOI use the complete aligned overlap,
not concatenated active snippets, and are intelligibility diagnostics—not MOS
or naturalness estimates.

Acceptance separates `correctness`, `objective_nonregression`, and `perceptual`,
each `pass`, `fail`, or `not_established`, for every actual mode:

- Correctness requires supported/full-coverage measurements, no nonfinite PCM,
  exact canonical/frame equivalence, same-library identity where applicable,
  and candidate-bound native regression evidence for corrected tones,
  nonnegative attenuation, and warmed FFT/WOLA. Checkpoint comparisons also
  require unchanged clean-speech PCM.
- Objective screens use independent per-mode clip aggregates:
  mean absolute candidate-minus-baseline LSD change ≤0.3 dB; mean envelope
  correlation decrease ≤0.01; absolute mean per-band change ≤0.5 dB; candidate
  mean join excess ≤`max(0, baseline mean) + 0.1` dB; and **mean per-clip absolute
  crest error must not increase**. Absolute signed-mean crest error is reported
  separately. Every per-clip exceedance, worst clip, rail rate/run and increase
  remains visible even when aggregate screens pass.
- Listening material is reference/A/B with shared timing, equal active RMS and
  one common extra attenuation if needed to avoid clipping. Opaque presentation
  filenames and deterministic seed `0x12345678` randomize labels. The answer key
  is under `listening/private/`; `listening/listener.csv` contains item IDs and
  blank `listener_id,preference,naturalness_a,naturalness_b,intelligibility_a,
  intelligibility_b,artifact_notes` fields. Do not expose the key to listeners.
- Each held-out run prepares twelve balanced items per codec (each speaker's
  utterances 1,2,3); legacy per-clip exceedances are separate diagnostic items.
  At least five actual listeners must each rate all twelve items before a mode
  claim. Preferences are `A`, `B`, or `tie`; ratings are integers 1…5.
  Run `report --run-dir DIR --listening-results FILE` after collection.
  Ten thousand seeded bootstrap replicates independently resample listeners
  and clips, with clip resampling stratified by speaker. Preference CI must be
  strictly positive and intelligibility CI not wholly negative for a pass;
  wholly negative preference/intelligibility means fail, otherwise preference
  is not established. Shared IMBE7100/7200 PCM does not inflate independent
  sample size. This is a small blinded engineering comparison, not an
  ITU-compliant MOS/MUSHRA study. Playback alone is not a judgment.

### DVSI reference vectors

DVSI publishes AMBE-3000 test vectors on
<https://www.dvsinc.com/dlapps/appsoft.shtml>: input speech, DVSI-encoded bit
streams and DVSI-decoded speech for D-STAR, P25 and AMBE+2 (rate 33), plus
channel-error variants. They are the closest available stand-in for real
hardware, and they let decoder output be compared with DVSI's own decoder on
identical bits.

The [site terms](https://www.dvsinc.com/terms_of_use.shtml) grant no license to
copy, modify, transfer or mirror its materials. Local measurement is the tool's
intended use; it does not establish permission. Never commit the vectors,
attach them to issues or pull requests, or use DVSI audio in published
listening material. Only URLs, SHA-256 digests and aggregate numbers belong in
this repository.

```sh
# about 223 MB of the 1.9 GB archive; a directory outside the checkout survives
# rebuilds and can be shared by several checkouts
python3 tools/quality/fetch_dvsi_vectors.py --out ../dvsi-vectors
build/dev-debug/mbe_quality_reframe --codec ambe2400 \
  --from-dvsi ../dvsi-vectors/tv-rc/dstar/dam.bit --out dam.frames
```

- The fetcher needs `curl`. It reads only the needed members of
  `get-usb/tv-rc.zip` through HTTPS range requests. It verifies each CRC-32 and writes
  `dvsi-manifest.json` with SHA-256 digests, retrieval date, source/terms URLs,
  notice hashes and restricted redistribution metadata into the output directory
  (default `../dvsi-vectors`). Reports retain this evidence and the terms notice.
  See [reference-data handling](../legal/reference-data.md) for corpus notices,
  listening-pack checks and recording user-acquired ETSI inputs.
- `tv-rc/*.pcm` are the inputs (s16le, 8 kHz). Each mode directory holds
  `X.bit` (DVSI encoder) and `X.pcm` (DVSI decoder). The fetcher takes the modes
  this library decodes: `dstar`, `p25`, `p25_nofec`, `r33` and `r34`.
  `cmprc.txt` records the rate words: D-STAR uses
  `0x0130 0x0763 0x4000 0x0000 0x0000 0x0048`.
- `tv-rc/<from>/<to>/` (only `alltone`, `dam` and `sine0_4k`) hold DVSI's rate
  conversions between those modes, made with `-rc -rd <from> -re <to>`: DVSI's
  decoded model of the `<from>` bits, re-quantized into `<to>`. They are lossy
  probes of DVSI's model, not an exact readout of it.
- `--from-dvsi` takes 9-byte D-STAR DV data (LSB first), 18-byte P25 frames, or
  9-byte rate-33 frames (MSB first, DMR interleave). It writes Framef rows for
  `mbe_quality_eval`. Bits are only deinterleaved, so the `_eN` channel-error
  variants still exercise FEC and repeat handling. A truncated final frame is
  rejected.
- The `_eN_hd` and `_eN_sd` variants carry the same channel errors, at bit
  error rates of about 1.1, 2.2, 4.9 and 10.6% for `e1`, `e2`, `e5` and `e10`.
  `_sd.bit` (DVSI's `-sdbits 4`) holds one 4-bit value per bit of the `_hd.bit`
  file, two per byte, high nibble first, in that file's MSB-first bit order;
  values 8 to 15 decide 1, so the `_hd` file is exactly their hard decisions.
  `--from-dvsi` recognizes the `_sd.bit` name and writes one lowercase hex digit
  per frame cell; `mbe_quality_eval --soft` decodes those rows through the
  `*SoftFramef` APIs, with each value's distance from 7.5 as the reliability
  (16 to 240). `--soft8` takes 8-bit confidences instead, as a receiver forms
  them: three digits per frame cell (288 a row for the AMBE codecs), the hard
  decision 0 or 1 and two lowercase hex digits of reliability, 00 to ff,
  passed to the library unchanged. The two options exclude each other, and a
  row of another length or with other digits is refused, as for `--soft`.
- Copy the inputs and DVSI's decoded files to `.raw` names before using them as
  `--ref` or `--decoded` operands. The evaluator selects the format by
  extension.

### DVSI scoreboard

`tools/quality/dvsi_scoreboard.py` runs every speech vector of the D-STAR, P25
and rate-33 sets through the tools above and writes `scoreboard.json` and
`scoreboard.md` (needs NumPy). A change is judged by scoring a baseline build
and the candidate, each aligning freely, then both again at their joint lags,
the candidate against the baseline:

```sh
SB="python3 tools/quality/dvsi_scoreboard.py --vectors ../dvsi-vectors --decode-tools build/tools-debug"
Q=build/quality/scoreboard
$SB --tools build/baseline --out $Q/baseline-free
$SB --tools build/tools-debug --out $Q/candidate-free
JOINT=$Q/baseline-free/scoreboard.json,$Q/candidate-free/scoreboard.json
$SB --tools build/baseline --out $Q/baseline --lags-from $JOINT
$SB --tools build/tools-debug --out $Q/candidate --lags-from $JOINT \
  --compare $Q/baseline/scoreboard.json --gates pitch-law
```

- **Speech:** ours vs the input, DVSI's decoder vs the input, and ours vs
  DVSI's decoder, with the `mbe_quality_eval` metrics above (absolute level,
  RMS-matched spectra and, against DVSI's decoder, `waveform_corr`).
- **Pitch:** a harmonic-peak f0 estimator measures our output, DVSI's output
  and the input on stable voiced frames and reports each against the pitch our
  decoder coded, by f0 band. A decoder that plays sharp or flat shows up as a
  ratio away from 1.
- **Encoder:** our encoding of the input (D-STAR, IMBE and AMBE+2 encoders)
  against DVSI's encoding of it, both decoded by the `--decode-tools` build
  (default `--tools`): pitch error
  against the input, octave errors, per-1 kHz-band voicing agreement, the speech
  metrics against the input, the same metrics of our decoded encoding against
  DVSI's (`encoder.vs_dvsi_bits.*`, with `encoder.level_gap_db` the unsigned
  level difference), rail samples beyond DVSI's encoding and the fraction of
  tone or silence frames. DVSI's encoding is the reference there (its active
  frames and level); DVSI's encoders delay the speech about 200 samples more
  than ours (125 for P25), past the evaluator's -160 lag limit, so ours is
  first delayed by 320 samples (240 for P25). It cannot show how DVSI hardware
  decodes our bits. Each encoding's rows are hashed (`rows_sha256`); with
  `--compare` against a baseline that recorded them, `encoder.rows_changed_vectors`
  counts the vectors whose encoder bits changed. A build whose
  `mbe_quality_encode` does not offer a codec skips that encoder, so this
  script can score a baseline built from an older checkout. Give the baseline
  and the candidate run the same `--decode-tools`, so that only the encoders
  differ (where a change moves both, decode with the candidate's decoder: it
  stands for the decoders that will receive the bits). The run records that
  decoder's identity (`decoder_identity`, a SHA-256 of its `mbe_quality_eval`
  and the library beside it), and `--compare` refuses encoder deltas between
  runs decoded by different or unrecorded decoders.
- **Encoder tones (rate 33 and D-STAR):** our encoding of each tone vector
  against DVSI's bits, frame by frame at the best frame shift (of equally good
  shifts, the one where DVSI's encoder runs a frame behind ours, as on every
  speech vector): the share of
  DVSI's tone frames we send with the same tone index
  (`tone.encoder_agreement`), the share of frames we send as a tone where DVSI
  sends voice (`tone.encoder_extra_rate`) and the mean level difference where
  both agree, in AD steps for rate 33 (`tone.encoder_level_error_ad`) and in
  steps of D-STAR's 8-bit volume (`tone.encoder_level_error_volume`).
  The tones group reports the worst vector of each and, for these, also the
  mean over vectors (`_mean`), since DVSI itself is inconsistent on its
  deliberately malformed tone vectors (`cpvbad`, `dtmfvbad`).
- Every comparison must find an alignment inside the evaluator's lag search.
  A decoder comparison without one (a silent decode, or a lag at a limit)
  fails the run. An encoding without one (one that is mostly silence frames,
  say) is left unscored, counted in `encoder.alignment_failures`, and fails
  any gate on its partition.
- **Channel errors** (`--partitions channel`): `dam`'s `_eN_hd` and `_eN_sd`
  vectors, decoded as hard and as soft decisions, against DVSI's decode of the
  same bits. A loud frame (RMS 300 or more in DVSI's decode of the clean bits)
  is muted by DVSI when its decode of the errored bits is 30 dB or more below
  that; ours is muted when the frame carries `MBE_PROCESS_FLAG_MUTE`. The
  section reports, per vector, how often our mute decisions agree with DVSI's
  on loud frames, the false and missed mute rates, the first loud frame each
  mutes, our repeat rate, and the log-spectral distance from DVSI's output on
  the loud frames with no muted frame at or next to them (a frame's spectra
  reach into its neighbours), with our output aligned and level-matched by the
  clean bits' comparison. Each run mutes its own frames, so `--compare`
  measures that distance for both runs on the frames that count in both
  (`channel.hd.lsd_common_db`) and reports their share of all the loud frames
  DVSI plays (`coverage`), so frames a run did not measure count as lost. Soft
  vectors need a baseline build whose tools read them (`--from-dvsi` of an
  `_sd.bit` file and `mbe_quality_eval --soft`): for an older library, build it
  with this checkout's `tools/quality` sources.
  Each vector is also measured without the other decoder's errored output as
  its reference: two per-frame distances by the same spectra at lag 0 and unit
  gain, our decode of the errored bits from our decode of the clean bits
  (`own_`) and DVSI's decode of the errored bits from DVSI's decode of the
  clean bits (`dvsi_`), both over DVSI's clean recording and no further. The
  frames are the loud frames of that recording that hold a spectrum's centre
  (the last frame of a recording of a whole number of frames holds none),
  muted frames among them. Per
  vector: the mean over those frames (`channel.hd.own_clean_lsd_db`,
  `dvsi_clean_lsd_db`) and the share of them strictly over 3 dB and over 6 dB
  (`own_over_3db`, `own_over_6db`, `dvsi_over_3db`, `dvsi_over_6db`, from 0 to
  1). A vector is measured in full or not at all: `clean_lsd_coverage` is 1
  when it is, and 0, with no value for the six others, when one of the other
  three decodes stops short of DVSI's clean recording (a decode cut short is
  never scored on the frames it kept) or a loud frame has no finite distance.
  A recording with no loud frame that holds a spectrum has no value for any
  of the seven. A vector's record in `scoreboard.json` carries all seven
  keys, `null` where there is no value, and the gates' namespace leaves a
  `null` out: a group's mean is then over the vectors that have a value, and
  a paired check without `require_vectors` passes over a vector that neither
  run measured. The parity columns stay for the comparisons that ask about
  parity. For P25 they are a record and no measure of quality: on the vectors
  studied, DVSI's P25 output under errors stands further from its own clean
  decode than this library's does from its own, and with hard decisions its
  decoder often does not play a frame as sent when one of the frame's Golay
  vectors holds exactly two bit errors
  ([DVSI parity](dvsi-parity.md#december-2026-p25-under-channel-errors)),
  so a change that handled P25's errors better could score worse on them. A
  gate on such a change uses the `own_` keys with two safeguards: each paired
  check names the four rates in `require_vectors`, so that a vector which one
  run or both left unmeasured fails it, and a `min` 1.0 on
  `clean_lsd_coverage` stands beside any check on a group's mean (`max`,
  `min`), which an unmeasured vector would otherwise drop out of. It goes with the
  clean-decode metrics of the speech partitions, since a change that degraded
  the clean and the errored decode alike would lower an own-clean distance.
- **Partitions** are by source recording. Several vectors are one recording
  through different filters, noise or levels (found by matching 3 s blocks of
  the inputs at any lag): `dam` and its variants (`lvl` among them),
  `fambm22a`, `tambf22a`, `ucarm15a`, `ucarf15a` and `ucarm20a`, `tambf22b` and
  `tambf32b`, and `tia11` and `p01mirs`. Each such group sits in one partition,
  and the bootstrap intervals resample whole groups. `development` and
  `validation` were both examined during earlier changes; `final` (`irstia`
  and `mark`) is scored once per change set (`--partitions final`). Not scored
  as speech: `xfer`, the DTX and channel-error variants and the synthetic
  pulse trains and sweeps. The `tones` partition covers the DTMF, single,
  KNOX, alert and call-progress vectors.
- **Tones** are compared with one acoustic detector run on both outputs, on
  windows where DVSI's output is steady: level, frequencies, balance, how
  often both agree on the tone playing, and the fraction of windows playing a
  different tone. Single tones must agree within 10 Hz (they are 31.25 Hz
  apart); each dual-tone component within 25 Hz, since DVSI plays dual tones
  up to 20 Hz off nominal and neighbouring DTMF frequencies are 73 Hz or more
  apart. Since 2.6.13 this library plays the frequencies DVSI's decoders play
  for a rate-33 or D-STAR tone, and plays the P25 tones it recognises as DVSI's
  decoder does, so a tone can also be compared with DVSI's decode sample for
  sample, frame for frame at lag 0: the correlation of each steady tone frame
  (a tone frame between two tone frames of the same tone, DVSI's output above
  a level) and the residual of a tone's first frame and of the frame after a
  tone. The scoreboard does not compute those; the figures in
  [DVSI parity](dvsi-parity.md#november-2026-tones-and-the-octave-step) were
  measured so with a local script, whose frame selection is stated there. Its
  P25 tone frames are those its own implementation of the library's tone test
  passes (both limits, 0.375 and 0.0235). That implementation is not a copy of
  the library's classifier (it lacks the positive-normal test of the tone
  magnitudes and adds 1e-12 to a denominator), but its selection agrees with
  the library's test on every one of the 26,200 frames of the P25 tone
  vectors. A selection made with another classifier counts other frames.
- `--compare` adds paired per-vector deltas with bootstrap 95% intervals and the
  worst vector, and counts the baseline's speech vectors whose PCM changed
  (`speech.pcm_changed_vectors`). Each tone vector's and each channel-error
  vector's decode of DVSI's bits is hashed by its samples (`pcm_sha256`), and
  each mode's tones and channel groups count the baseline's vectors whose
  decode changed (`tone.pcm_changed_vectors`, `channel.pcm_changed_vectors`).
  In all three counts a vector missing from the run, or without a hash in
  either run, counts as changed, so a baseline scored by a version of the
  script that recorded no hashes cannot pass an identity gate. A tone or
  channel gate set's `speech.pcm_changed_vectors` check speaks only for the
  speech vectors the run scored, counted against the baseline: a run whose
  two reports leave out the same speech vectors passes it. That the speech
  partitions are complete comes from evaluating the speech gate sets in the
  same run, as the protocol does. Both runs are
  measured at one lag per comparison, so a change that moves the evaluator's alignment
  search does not also move the samples measured: `--lags-from` takes the lags
  a scoreboard recorded (`lags` in each vector's entry, with the frame shift of
  the encoder-tone comparison), or, given two, their joint lags. Where the two
  free runs' searches disagree, the joint lag is that of the run whose
  alignment reached the higher correlation (`alignment`), since a change can
  let a decoder align where the old one could not: main's D-STAR gain law
  played onsets up to 16 dB low and pulled its alignment with DVSI's output to
  40-96 samples, where the corrected decoder aligns at -16 to 0 (P25 and rate
  33 at -16 to +16 in both builds). Without `--lags-from`, `--compare` uses
  the baseline's lags. A vector
  whose recorded lags still differ from the baseline's is not paired.
  `--gates` evaluates gate sets (a comma list) from
  `tools/quality/dvsi_gates.json`, declared before the change it judges, and
  exits non-zero when a gate fails. A gate set fails unless the run was scored
  at fixed lags and both runs scored every vector of its partition in every
  mode it gates, and a paired check fails when a metric was measured for a
  vector in only one of the two runs.
  `changed_names` (on `tone.pcm_changed_vectors` or `channel.pcm_changed_vectors`)
  holds the vectors whose two hashes differ, by name, to exactly the declared
  list, where a count would let other vectors stand in for the declared ones,
  and fails when any vector of the group lacks a hash in either run (the
  counter counts such a vector as changed; the rule takes it as no measurement).
  A paired check may list `require_vectors`: each named vector must be measured
  in both runs, or the check fails (a metric missing from both runs for a
  vector is not unpaired, and would otherwise only shrink the check's
  denominator).
  `encoder.rows_unhashed_vectors` counts, per mode, the speech vectors of either
  run whose encoder-row hash is missing on either side: the row-change counter
  skips a vector the baseline has no hash for, so an identity gate on encoder
  rows holds this count to 0 too (tone encodings record no row hash).
  `speech.pcm_unhashed_vectors` counts, per mode, the speech vectors of either
  run whose decode has no hash on either side (a vector one run did not score,
  or a hash that is not "0x" and eight hexadecimal digits). The change counter
  takes a baseline vector whose hash is missing on either side for a changed
  one, which keeps an identity gate from passing on such a run and lets a gate
  that declares how many decodes change be met by it; and it does not see a
  vector that only the candidate scored, or two equal strings that are no
  hashes. A gate that declares a number of changed decodes holds this count to
  0 beside it.
  A hash is one in the form the tools write it only (lower case for the
  SHA-256 digests, "0x" and upper case for the evaluator's): the same value in
  the other case counts as no hash, not as a second spelling that would differ
  from the first. And no gate set passes on a run that holds a vector twice
  (a partition named twice, which the script now refuses): the counters and
  the paired comparisons go through a run's records one by one.
  `all_no_increase` and `all_no_decrease` hold every vector to the limit, not
  just the mean, and a check's `min_coverage` fails it when its common frames
  are too few. `vector_max` bounds one named vector's value in the candidate run
  (`"vector": "dam_e10_sd"`, from the channel group's per-vector rows, the only
  groups that keep them), where a group's `max` would let the other vectors carry
  it; a vector without a value fails it. Every rule that compares a computed value
  with a declared bound (`max`, `min`, `min_coverage`, `all_no_increase`,
  `all_no_decrease`, `no_increase`, `no_decrease`, `increase`, `decrease`,
  `abs_delta_max` and `vector_max`) meets it within 1e-9 in the metric's unit,
  the link gate tool's tolerance (`quality_support.BOUND_TOLERANCE`): it is there
  so that a value equal to its bound does not fail by the rounding of shares
  formed from counts and of means (some 1e-13 in these units), and it is an
  allowance, under which any excess under 1e-9 passes, rounding or not (a delta
  of 7.5e-10 passes a bound of 0). That is accepted because no declared bound
  judges differences that small: the smallest bounds other than 0 are 20,000
  times the tolerance or more, and whether a decode changed at all is decided by
  hashes (`changed_names`), not by a bound of 0. The tests of `increase` and
  `decrease` on the sign of the interval stay strict. A metric that neither run reports for a
  vector (as `waveform_corr_unshifted` at a lag past 32 samples) leaves that vector out
  of a check; `every_vector` fails the check instead.
  A paired check needs its metric from both runs on every vector it covers,
  so check the baseline's coverage of a metric before declaring a gate on it:
  the P25 checks of `tone-model-tones` (the gate sets of the tone model change are
  `tone-model-development`, `-validation`, `-tones`, `-channel` and `-final`)
  fail on `knox_9`, whose P25 decode by the baseline has no steady tone window
  the detector recognises, while the candidate's has
  ([DVSI parity](dvsi-parity.md#november-2026-tones-and-the-octave-step)).
  The gate sets of the mid-frame voicing change (`mid-voicing-development`,
  `-validation`, `-tones`, `-channel` and `-final`) were declared after that
  check: the description of `mid-voicing-tones` records, from the baseline's
  own scoreboard, which tone metrics each vector can be measured on (`cp1`,
  `cpvbad` and `dtmfvbad` have no steady tone window there, and `alert`, a
  single tone with steady windows, has no balance; the description wrongly
  puts `alert` with the three)
  ([DVSI parity](dvsi-parity.md#november-2026-mid-frame-voicing)).
  The gate sets of rate 33's mid-frame pitch wave (`r33-pitch-wave-development`,
  `-validation`, `-tones`, `-channel` and `-final`, declared in `8942924`)
  record their coverage the same way, `alert` with its single tone among the
  vectors with no balance only, and check the tone measures in rate 33 alone,
  D-STAR's and P25's tone decodes by their hashes
  ([DVSI parity](dvsi-parity.md#november-2026-rate-33s-mid-frame-pitch-wave)).
  The gate sets of the mid-frame columns change (`mid-columns-development`,
  `-validation`, `-tones`, `-channel` and `-final`, declared in `3593e8c`)
  require every vector in each paired check whose metric the baseline's own
  scoreboard measured on every vector of the partition, record the coverage of
  the others in their descriptions, and gate no channel-error vector on waveform
  correlation (P25's falls with the change on the four hard-decision vectors and
  rises on the four soft-decision ones, while a spectral distance on the loud
  changed frames falls with hard decisions; the cause of the fall was not
  established). A check on a metric that applies to part of a partition cannot
  require every vector, so a vector that lost the metric in both runs would
  pass it unnoticed; the results section gives this run's coverage
  ([DVSI parity](dvsi-parity.md#november-2026-mid-frame-voicing-by-columns)).
  The gate sets of the row-17 train change (`r33-row17-train-development`, `-validation`,
  `-tones`, `-channel` and `-final`, declared in `6a32fb8`) gate rate 33's speech, tone and
  channel measures, D-STAR's and P25's decodes by their hashes, and every encoder's rows; every
  paired check of the development, validation and final sets requires every vector, and the
  tones and channel sets record the coverage of the others; where their descriptions say more
  than the checks (the channel distance's frame selection, the tones' encoder level population,
  the encoder-row counter's skipping of a vector the baseline has no hash for, and what
  validation's description says of a gain) is in the results section's notes
  ([DVSI parity](dvsi-parity.md#november-2026-the-pulse-train-through-a-row-17-frame)). An
  identity counter that skips a vector the baseline has no hash for (`encoder_row_changes()`)
  needs its coverage checked with every scoring. Mutations of the change checked to fail the
  tests: dropping the new condition fails `test_waveform_through_changes` (rate-33 rendering),
  `test_train_through_row17`, `test_row17_mark_in_codec_states` and
  `test_marks_act_in_their_own_rendering`; honouring the mark in every rendering fails
  `test_row17_mark_in_codec_states` (in D-STAR's path and in P25's alone),
  `test_marks_act_in_their_own_rendering` and `test_foreign_marks_in_history`; returning from
  `mbe_advance_subframes()` at once after a rate-33 previous model marked 6, making row 15 start
  early in the rate-33 rendering, and loading the phase of a previous model marked 6 without its
  pulses each fail `test_train_through_row17` run alone (the last also
  `test_waveform_through_changes`).
  The gate sets of the pulsed state (`pulsed-state-development`, `-validation`, `-tones`,
  `-channel` and `-final`, declared in `525d017`; `-final` scored once, on 2026-11-27, after the
  two reviews and their fixes: passed, 18 of 18) gate D-STAR's and P25's speech, tone and channel
  measures (a rise of the waveform correlation and a fall of the distance from DVSI's decode on the
  development, validation and final partitions, the distance from the input allowed to rise within
  a limit, the change's measured cost), rate 33's decodes by their hashes and every encoder's rows;
  every paired check of the development, validation and final sets requires every vector, and the
  tones and channel sets record the coverage of the others. Where their descriptions say more than
  the checks or the measurements (the rule's exceptions for the mid-frame model, where the tone
  decodes change, the alternatives they attribute to scratch library builds, what the channel and
  tone selections exclude, and that they predate P25's validity counter) is in the results
  section's notes ([DVSI parity](dvsi-parity.md#november-2026-the-pulsed-state)).
  The gate sets of the damaged-frame change (`ambe-damaged-frames-development`, `-validation`,
  `-tones`, `-channel` and `-final`) hold every speech decode, tone decode and encoder row of the
  three modes to the baseline's, and the tones set also each encoder tone figure (tone encodings
  record no row hash). The channel set names the D-STAR and rate-33 channel vectors
  whose decode and mute decisions change, bounds the library's distance from its own clean decode
  (`channel.<sd|hd>.own_clean_lsd_db`: no rise on any soft vector of D-STAR or rate 33 or any hard
  vector of D-STAR, and on `dam_e10_sd` at most 5.1 dB for D-STAR and 4.8 dB for rate 33 by
  `vector_max`), holds rate 33's hard-decision measures to the baseline's, and declares with
  measured bounds the measures of agreement with DVSI's decode that the change moves away on
  purpose (D-STAR's mute agreement and its hard-decision `channel.hd.lsd_common_db`), listing the
  earlier sets' expectations it departs from. `-final` was scored once, on 2026-12-18, on a run of
  its own, after the change had been reviewed, and passes, 9 of 9 checks. The listening-quality
  limits of the change are checked by `tools/quality/link_gates.py` (below)
  ([DVSI parity](dvsi-parity.md#december-2026-damaged-frames-with-soft-decisions)).
  The gate sets of the tie through C0's top data bit (`ambe-c0-tie-development`, `-validation`,
  `-tones`, `-channel` and `-final`, declared in `737c111`, the baseline main at `cfb8d64`) hold to
  the baseline's: every speech decode and every speech vector's encoder rows in the three modes,
  hashed in both runs; every tone decode, by name, and the tone detector's agreement on every vector
  (not the tone encodings, which record no row hash: the change touches no encoder); every channel
  decode and mute decision, by name, and on each of the eight channel vectors of every mode the
  common-frame distance from DVSI's decode, the agreement on muted frames and the shares of muted and
  repeated frames. A scratch build of the rule had been compared with main on the soft-decision
  channel vectors before the sets were declared, so they check that the committed code does what was
  measured. `-final` was scored once, on 2026-12-18, after the change had been reviewed, and passes, 12
  of 12 check lines. What the rule changes is judged by `tools/quality/link_gates.py`
  ([DVSI parity](dvsi-parity.md#december-2026-a-c0-word-level-with-its-neighbour)).
  The gate sets of the P25 gain step (`imbe-gain-step-development`, `-validation`, `-tones`,
  `-channel` and `-final`, declared in `951e78e`) compare main with the tree in which only the entry
  of TIA-102.BABA Annex F is corrected. On the P25 speech partitions: no fall of the mean
  correlation with DVSI's decode and no rise of the mean distances from DVSI's decode and from the
  input, with a rounding-sized allowance on a single vector (1e-6 of correlation, 0.002 dB); the
  level against DVSI's within 0.01 dB on the mean and 0.05 dB on a vector; the rail count; the IMBE
  encoder's two spectral distances within 0.001 dB on a mean and 0.005 dB on a vector, and its
  level gap to DVSI's encoding not rising on the mean and by at most 0.01 dB on a vector; the
  changed decodes and encoder rows by count (P25 23 of the 25, D-STAR and rate 33 none). The tones
  and channel sets name the decodes that change (`alltone` and `cpvbad`; all eight of P25's channel
  vectors; none of D-STAR's or rate 33's), hold P25's tone measures and every mode's mute decisions
  to the baseline's, and let P25's distance from its own clean decode rise on no mean and by at most
  0.001 dB on a vector. The sets of the prediction's upper edge (`prediction-edge-development`,
  `-validation`, `-tones`, `-channel` and `-final`, declared in the same commit) compare that tree
  with the branch's head in all three modes: the five gated speech measures (the waveform and the
  envelope correlation with DVSI's decode, the distances from DVSI's decode and from the input, the
  level against DVSI's) within a rounding-sized bound of the baseline's (1e-7 of correlation on a
  mean and 1e-6 on a vector; 1e-5 dB and 1e-4 dB), the rail counts equal, the count of changed
  speech decodes (D-STAR 23, P25 and rate 33 21 each), the changed tone and channel decodes by
  name, no mute change, and no encoder row changed. In the development, validation and final sets
  every paired measure against DVSI's decode, the input or DVSI's encoding, and since the first
  amendment the rail counts too, is required on every vector by at least one of its checks. Both
  families were
  declared after builds outside the repository had been measured on the development, validation,
  tone and channel vectors, so there they check that the committed code does what was measured;
  `-final` holds each vector to the per-vector limits and is scored once for each family (on
  2026-12-18: `imbe-gain-step-final` passes, 20 of 20 checks; `prediction-edge-final` fails one of
  its 27, the count of changed encoder rows in P25, the IMBE encoder's bits for `irstia` differing
  in three bits of two rows where the set allows no row to change, with every measure inside its
  bound; given as measured, no limit changed after it). After
  the review of the branch, with no limit changed, the sets were given the coverage they lacked: the
  tone measures that only some vectors have are required on those vectors (`require_vectors`, per
  mode), the rail counts on every vector, and the prediction-edge channel set holds the shares of
  loud frames more than 3 and 6 dB from the decoder's own clean decode; with a tone measure, a rail
  count or a share removed from both reports the set concerned fails, where it passed before. A
  second review found two more of the kind, amended the same way: the speech sets hold
  `speech.pcm_unhashed_vectors` to 0 (below: a count of changed decodes takes a missing hash for a
  change, so a declared number of them could be met by one), and the channel sets require the clean
  comparison's coverage on the four rates of each decision type and hold it as it was (a minimum on
  its mean passes with one rate missing from both runs) ([DVSI
  parity](dvsi-parity.md#december-2026-the-p25-gain-step-and-the-predictions-upper-edge)).

`mbe_quality_eval --params frames.jsonl` writes one JSON record per frame:
`bits` (the frame's parameter bits after FEC), `decoded` (the frame's own
model from the public `mbe_decode*Parms` decoder,
with its status), `history` (the prediction state after the frame) and `synth`
(the enhanced model synthesized). Each holds `w0` (radians per sample), `L` and
per-band `Vl`, `Ml` (linear amplitude as synthesized; for AMBE unvoiced bands
it includes the unvoiced scale factor) and `log2Ml` (the codec's log2 spectral
amplitude before that factor), plus `gamma`. `synth` also holds `PHIl` and
`PSIl`, the model's harmonic phases for the frame. Synthesis renders each voiced
harmonic with `PHIl` plus the output high-pass's phase at its frequency
(`mbe_low_band_phase()`: 180 degrees toward DC, 90 at 100 Hz, under 9 above
1 kHz), so phase readbacks can be checked against the decoder itself. Dumping
does not change the PCM.

### Damaged frames over simulated radio links

`tools/quality/link_gates.py` gates how a candidate build decodes damaged
D-STAR and rate-33 (AMBE 3600x2400 and 3600x2450) frames against a baseline
build: both decode the same received frames, every decode is scored against
the baseline's decode of the clean bits, and limits declared in the tool
(`LIMITS`) for the claim made with `--claim` are checked. It writes
`link_gates.json` and `link_gates.md` under `--out` (readable by their owner
alone): the claim, the path and SHA-256 of both library files, the SHA-256 of
every vector the run read (JSON only, `vectors_sha256`), the package versions,
the means per condition and every limit with its measured value and status.
Exit status: 0 when every limit passes, 1 when one fails or a value it
needs is missing, 2 for a usage or run error (the error on stderr). Work files
go in a private directory of the run's own under `--out`, removed at the end of
every run, failed or not. Before the first decode and after the last the run
hashes both libraries, the evaluator, the reframer and every vector it reads,
and traces the library file the loader selects for each role (a repointed link
reads as a change); it stops with status 2, naming the role or the file, when
any differs, and writes no report. A file or link changed and put back within
one run is not seen, so nothing may rebuild the libraries or the tools, or
replace a vector, while a run is going. A vector must hold whole frames
and at least the frames the run reads (a longer one is read to that count); a
decode and a cached reference must hold exactly the frames scored; anything else
is a run error too (status 2, named on stderr, no report). So are two records of
one stream (the same set, link, kind, condition and recording) at the limits'
evaluation: no run of the tool makes them, and kept, whichever came later would
decide its limits. A computed value
meets a declared bound within 1e-9 in the metric's unit
(`quality_support.BOUND_TOLERANCE`). The tolerance is there so that a value
equal to its bound does not fail by the rounding of shares formed from counts and
of means (some 1e-13 in these units); it is an allowance, under which any excess
under 1e-9 passes, rounding or not (a mean rise of 0.20000000057 points over
twelve recordings of different lengths passes a 0.2 bound). That is accepted
because no declared bound judges differences that small: the smallest bounds
other than 0 (0.001 of STOI here, 2e-5 in the scoreboard's sets) are a million
and 20,000 times the tolerance. A score that is not a finite number is written as
`null` in `link_gates.json` and as `n/a` in `link_gates.md`, and fails the limits
that need it as missing. The report files and the retained notices are
owner-only whether or not a file was there before: each is written as a new
owner-only file put in place of any old one.

- Material: DVSI's encodings, with no channel errors, of twelve `tv-rc`
  recordings (`dam`, `clean`, `tambf22a`, `tia11`, `ucarm15a`, `noisy`,
  `p01mirs`, `tambf32b`, `ucarf15a`, `fambf22c`, `dam20`, `damcar`): the
  first 3,000 frames of each, or the whole file where it is shorter, as eight
  of them are (1,275 to 3,000 frames a recording, 28,767 in all); the kinds set
  reads the first 2,000 of six (`dam` its 1,275; 11,275 in all). The counts are
  pinned in the tool (`FRAMES_USED`), and a file with fewer frames than the run
  reads from it, in `dstar/` or `r33/`, stops the run as a truncated download.
  File bits reach frame cells by the importer's own mapping
  (`mbe_quality_reframe --from-dvsi`, one bit at a time). The links that send
  three or four frames a burst score whole bursts of each recording and leave
  the rest out: the four-frame links score 28,748 of the 28,767 frames, the
  three-frame link 28,761; the report gives the frames read, scored and left out
  per set and link.
- Order on the air: D-STAR's bits are sent as D-STAR sends its DV data, each of
  the nine bytes LSB first (`mbe_encodeDStarDVData()`; DVSI's D-STAR files hold
  those bytes, which the importer reads through `mbe_decodeDStarDVData()`), in
  the GMSK link, the hard-decision channel and the kinds that damage
  consecutive bits. Rate 33's bits go in the order of DVSI's rate-33 file bytes,
  MSB first, which is DMR's order of a voice frame's 72 bits (the importer
  deinterleaves them with DMR's tables): every simulated rate-33 link sends a
  frame's bits in DMR's within-frame order, whatever its modulation, and adds no
  order of its own, so a burst of errors falls on the cells DMR would put there.
  Other air interfaces that carry this codec order the bits their own way.
- Held-out material: as the scoreboard's `final` partition, `irstia` and `mark`
  are scored once per change set (`--material final`; the default,
  `--material development`, never reads them) and never used for tuning. They
  run in the links and kinds sets (the first 3,000 frames of `irstia` and the
  922 of `mark`; 2,000 and 922 for kinds; seeds as above with the indexes 12
  and 13), with the same limits but the fading wins, which need twelve
  recordings; the hard-decision table belongs to the twelve and is not run. The
  report states the material scored. The soft-decision change of December 2026
  passed 833 of the 840 limit rows on them and missed seven, three on loud wrong
  frames and four on the kinds' STOI and PESQ, with nothing changed after the
  result ([DVSI parity](dvsi-parity.md#december-2026-damaged-frames-with-soft-decisions)).
  The verdict's cells without confidence were scored on them once more,
  declared as a further scoring, as a change to the library of `cfb8d64` and
  against the library before that soft-decision change (`2c67e24`): 837 of the
  840 rows pass, the four rows of the kinds among them, and the three
  loud-frame rows miss as before ([DVSI
  parity](dvsi-parity.md#december-2026-cells-without-confidence-in-the-soft-verdict)).
  That change and the tie rule together, as merged, were not scored on them.
- Links (`tools/quality/radio_links.py`), of two kinds. The FM links are an FM
  carrier at 48 kHz complex baseband, received through a channel filter (a
  129-tap FIR low-pass passing the channel bandwidth) by a
  limiter-discriminator; their signal-to-noise ratio is the carrier's power
  (with fading, its mean) over the noise power within the channel bandwidth.
  D-STAR: GMSK BT 0.5, 4,800 bit/s, 1.2 kHz deviation, 6.25 kHz channel, one
  frame a burst, the confidence the sampled discriminator output (1 kHz = 1)
  times 255. Rate 33: four-level FSK at 2,400 symbols/s (350 Hz per level unit,
  6.25 kHz) and at 4,800 (648 Hz, 12.5 kHz), four frames a burst, both bits of
  a dibit taking the smaller of its two bit metrics; the 4,800 link again,
  three frames a burst, each bit its own metric. The DQPSK link (rate 33,
  differential QPSK, steps of odd multiples of pi/4, 6,000 symbols/s, four
  frames a burst) is simulated at one complex sample per symbol with no channel
  filter: its signal-to-noise ratio is the signal's power over the noise power
  of one symbol-rate sample (complex Gaussian noise of variance 10^(-SNR/10) on
  symbols of unit power, after the Rayleigh gain with fading), and the receiver
  takes the phase step from one sample to the next, the phase metric (none near
  +-pi). A DQPSK condition's dB is therefore not comparable with an FM link's.
  The metrics are dsd-neo's. Frames go on the air in bursts
  of g frames every g x 20 ms with four guard symbols each side, so a fade meets
  as many frames as it would; fading is Rayleigh, 24 summed paths at 10 Hz
  Doppler. Conditions: four steady ratios (D-STAR 8 to 5 dB, the FSK links 7 to
  4, DQPSK 9 to 6) and four fading ones (22, 19, 16, 13 dB) per link.
- Kinds: the confidences of four links (D-STAR, FSK 2,400 shared, FSK 4,800
  separate, DQPSK) at two steady ratios (6 and 5 dB; DQPSK 8 and 7) and fading
  at 19 and 13 dB, six recordings (two in the final material), edited before decoding to 13 other kinds:
  all equal; one cell at 254; two levels 64/255; multiples of 85; a quarter of
  the scale; erasure marks 0/255 split at 128, 180 and 200; the parity cells of
  both Golay words without confidence and with random bits in a third of the
  frames; 18, 29 and 43 of a frame's 72 bits missing (confidence 0, random
  bits) or 43 faded to confidences 1 to 5, consecutive in the order sent, in a
  third of the frames. These are counts of bits, not times: 43 bits last 8.96 ms
  on the D-STAR link, and on the DQPSK link they touch 22 symbols, 3.67 ms, one
  of them half edited.
- Hard-decision D-STAR: antipodal bits in Gaussian noise (and noise divided by a
  10 Hz Rayleigh envelope floored at 0.05, running along the bits in air order
  at 3,600 bit/s), eleven noise levels, decoded from hard rows.
- Decoding: `mbe_quality_eval` from `--tools` with `--soft8` (hard rows for
  hard-decision D-STAR), `--params` and `--seed 1`, run once against each
  library through `LD_LIBRARY_PATH`; the loader's choice is traced first and a
  run whose loader picks another library stops. Seeds are fixed per set,
  recording and condition (the module docstring states the rule).
- Scoring, undithered and paired, of the 16-bit output: STOI and extended STOI
  over the stream; narrow-band PESQ, the mean over the 8-second windows whose
  reference has an RMS over 100 with the reference's peak scaled to 20,000 (a
  window that fails to score, or a stream without one, stops the run); loud
  wrong frames, the share of 20 ms frames 10 dB or more over the reference's
  frame and within 10 dB of its speech level or over it (speech level: the mean
  power of the reference frames within 30 dB of its loudest), and their longest
  run; speech frames silenced (within 20 dB of the speech level in the
  reference, decoded peak at most 2). Extended STOI (pystoi) perturbs its
  normalisation with NumPy's global generator; the tool seeds it before every
  call from the stream's identity, the same seed for both libraries' scores of
  a stream, so a run repeats exactly (plain STOI and PESQ draw nothing). For
  information: frames played (neither repeated, reported C0-uncorrectable nor
  muted) with a C0 word other than the reference's; frames whose two Golay words
  are the reference's but that are repeated or reported C0-uncorrectable where
  the reference's are not; and the bit error rate of what the decoders were
  given (for the kinds set after the edit, with the link's own rate beside it).

A run states what the candidate claims, and the claim picks the limits:

- `gain`: every limit below. The candidate claims to decode damaged frames
  better: in each fading condition at least 10 of the 12 recordings must score
  better in PESQ. The change that added the tool (#253: damaged soft-decision
  frames of D-STAR and rate 33, and D-STAR's hard-decision mute level) was gated
  with `gain` against the library before it. The verdict's cells without
  confidence (#260) were gated with `gain` against that same library, and with
  `no-regression` against the library before them.
- `no-regression`: every limit but the fading wins. For a later change that
  claims to leave damaged-frame decoding no worse, or is not about it but may
  touch it.
- `identical`: every paired decode of the links and kinds sets the same, PCM,
  flags and parameter bits; any difference fails (the paired limits then hold
  trivially and are not listed). For a change that claims not to alter decoding
  at all (a refactoring, a speed-up).

The hard-decision D-STAR table describes the candidate alone and is checked
under every claim; a baseline library from before #253 fails it.

The limits, each with the reason it is there:

| Set | Limit | Protects |
|---|---|---|
| links | mean STOI and extended STOI not below the baseline's by more than 0.001, PESQ by 0.01, per condition | every condition on average |
| links | no recording below by more than 0.006 (STOI, extended STOI) or 0.12 (PESQ) | a recording a mean would hide |
| links (`gain` only, development material) | at least 10 of 12 recordings better in PESQ (by more than 0.002) in each fading condition | a gain where damage is most frequent, for nearly every recording |
| links | loud wrong frames at most 0.2 points over the baseline's in the mean, 0.8 for a recording | no wrong frames played loud in place of lost ones |
| kinds | per kind and link, the mean over its four conditions not below by more than 0.03 (PESQ) and 0.002 (STOI) | callers whose confidences are equal, coarse, scaled, marks or missing |
| kinds | no condition (mean of the recordings of the material scored: six in the development material, two in the final) below by more than 0.20 (PESQ) and 0.02 (STOI) | the same callers in any one condition |
| hard-dstar | the candidate's means within 0.02 of the declared STOI and 0.5 points of the declared shares (plus their rounding) | hard-decision D-STAR as measured when the limits were set |
| links, kinds (`identical` only) | no stream whose two decodes differ | a change that claims to leave decoding alone |

```sh
python3 -m venv ../link-venv && ../link-venv/bin/pip install numpy scipy pystoi pesq
cmake -S . -B build/link-candidate -DCMAKE_BUILD_TYPE=Release -DMBELIB_BUILD_TOOLS=ON
cmake --build build/link-candidate -j
cmake -S ../baseline-checkout -B build/link-baseline -DCMAKE_BUILD_TYPE=Release
cmake --build build/link-baseline -j
../link-venv/bin/python tools/quality/link_gates.py --vectors ../dvsi-vectors \
  --tools build/link-candidate --baseline-lib build/link-baseline \
  --out build/quality/link-gates --claim no-regression --jobs 20
```

`--sets links,kinds,hard-dstar` picks sets (all by default; links and kinds
for `--material final`). The tool runs on
Linux only. A whole run (1,860 streams, 3,720 paired decodes) took about five
and a half minutes with `--jobs 20` on a 16-core desktop with other builds
running.

What it does not cover: it is a simulation, with no loss of synchronisation,
no interleaving beyond the frame's own, one Doppler rate and a receiver with
ideal timing and frequency. Its numbers are comparable within one run only:
other NumPy, SciPy, pystoi or pesq builds may move single bits of the received
frames and the scores, so the paired limits compare two libraries on the same
received frames, and the hard-decision table holds a tolerance.

### Encoder evaluation

`mbe_quality_encode` (built with `MBELIB_BUILD_TOOLS=ON`) encodes 8 kHz s16le
speech with the D-STAR (`--codec ambe2400`), AMBE+2 (`ambe2450`) or IMBE
(`imbe7200`) encoder and writes the 49- or 88-bit rows `mbe_quality_eval`
decodes, so encoder output is scored against the input with the same metrics
as decoder output. Comparing with DVSI's own encoding of the same input:

```sh
build/dev-debug/mbe_quality_encode --codec ambe2400 --in dam.raw --out dam.rows
build/dev-debug/mbe_quality_eval --codec ambe2400 --frames dam.rows --out ours.wav --ref dam.raw --json ours.json
build/dev-debug/mbe_quality_reframe --codec ambe2400 --from-dvsi ../dvsi-vectors/tv-rc/dstar/dam.bit --out dvsi.frames
build/dev-debug/mbe_quality_eval --codec ambe2400 --frames dvsi.frames --out dvsi.wav --ref dam.raw --json dvsi.json
```

Both bit streams then go through the same decoder, which itself matches DVSI's
output on DVSI's bits, so the band, LSD and envelope figures compare the
encoders. One zero flush frame (`--flush-frames`, default 1) covers the
encoders' analysis delay.

### Attribution and limitations

Shared phase regeneration and corrected WOLA were already present at checkpoint
`8da251d`; interpolation, enhancement, adaptive smoothing and most excitation
state handling predate this quality-completion work. The additional production
corrections are limited to clamping the **applied** adaptive attenuation to
nonnegative values while preserving signed threshold recurrence, and dispatching
accepted AMBE2400 tone IDs 5/6 consistently with IDs 7…122 while setting `TONE`.
Tone mapping, NOTONES behavior, limiter, codec concealment policy, public headers,
state layout and exports are unchanged. Regressions cover positive attenuation,
fade/recovery, tones and rejection thresholds, warm replay/interleaving, all
160 WOLA reconstruction samples, all 256 IMBE fundamentals, and corrected ECC.

Historical three-mode figures under the old tooling were absolute **signed-mean**
crest errors 1.225/1.941/2.086 → 0.301/0.205/0.317 dB, not mean per-clip absolute
errors. That 27-second corpus included the duplicated `hts1a`; historic tooling
hashes do not bind every report to the current evaluator/calibrator. Preserve
those artifacts as historical input, not regenerated four-mode evidence.
Spectral/envelope improvements alone never establish listener preference.
Without the specified actual human judgments, perceptual acceptance remains
`not_established`; an objective failure is a completed negative assessment,
not grounds for claiming “all modes improved.”

The completed fixed-profile assessment is preserved under
`build/quality/runs/{original-to-final-debug,checkpoint-to-final-debug,heldout-debug,heldout-minus12db-debug,heldout-release,heldout-minus12db-release}/`.
Each comparison contains its own immutable manifest and generated acceptance,
analysis, tables, figures, and listening material. `build/quality/evidence-index.json`
indexes the delivered runs, controls, compatibility proof, and benchmark results.

On the 40 held-out references (118.032 seconds), Debug and matched Release agree
on the following aggregate decisions; each level uses the same frozen gains:

| Actual frame mode | Correctness | Native objective | −12 dB objective | Perceptual |
| --- | --- | --- | --- | --- |
| IMBE7200 | pass | fail | fail | not established |
| IMBE7100 | pass | fail | fail | not established; shared IMBE PCM |
| AMBE2450 | pass | fail | fail | not established |
| AMBE2400 | pass | pass | pass | not established |

Debug IMBE mean per-clip absolute crest error increases 1.072→1.145 dB at native
level and 1.007→1.023 dB at −12 dB. AMBE2450 mean join excess increases
0.332→0.564 dB and 0.043→0.303 dB respectively, exceeding its +0.1 dB allowance.
AMBE2400 passes the aggregate screens but retains 17 native and 15 attenuated
per-clip exceptions. Mean STOI/ESTOI decrease slightly in all three independent
speech modes; they do not establish perceptual harm or preference by themselves.
There are no candidate rail-count increases in these held-out runs.
The two additional production fixes preserve all legacy clean checkpoint PCM;
the held-out screen failures concern the pre-existing branch synthesis changes,
not evidence for retuning either correction. The result does **not** establish
“all modes improved.”

After the automated assessment, the maintainer completed all 48 native-level
blinded presentations as an informal single-listener preference session:
14 baseline preferences, 14 candidate preferences, and 20 ties. These are
presentation counts, not 48 independent pairs: the two IMBE modes repeat the
same PCM comparisons. Only the first two items received full numerical ratings;
the remaining scores were left blank. The strong second-played preference
(A: 2, B: 26, ties: 20) is a playback-order concern, not proof of its cause.
The formal multi-listener perceptual result remains `not_established`.
The maintainer explicitly chose to retain the candidate despite the mixed
objective and personal listening results; that decision does not alter the
recorded measurement gates.
