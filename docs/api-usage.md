<!-- SPDX-License-Identifier: GPL-2.0-or-later -->
<!-- Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com> -->
# Using the API

The [README](../README.md#use-it) shows how to turn frames into audio, also for
[TETRA](../README.md#tetra-decoding), whose functions are all there. This page has the rest for IMBE and AMBE: what to
change in a program written for mbelib, the layout of a frame, decoding in stages, the state of a stream, lost frames,
sample scales and encoding. The [public header](../include/mbelib-neo/mbelib.h) describes each function in full.

- [Moving from mbelib](#moving-from-mbelib)
- [Which function to call](#which-function-to-call)
- [Results and errors](#results-and-errors)
- [Stream state](#stream-state)
- [Soft decisions](#soft-decisions)
- [Lost frames, repeats and muting](#lost-frames-repeats-and-muting)
- [Sample scales](#sample-scales)
- [Encoding](#encoding)
- [Repeatable output and threads](#repeatable-output-and-threads)
- [Calling the parameter decoders yourself](#calling-the-parameter-decoders-yourself)

## Moving from mbelib

A program for szechyjs/mbelib or lwvmobile/mbelib calls the processing functions like this:

```c
int errs, errs2;
char err_str[64];
mbe_processAmbe3600x2450Frame(pcm, &errs, &errs2, err_str, frame, bits, &cur, &prev, &prev_enhanced, uvquality);
```

The same call in mbelib-neo 2:

```c
mbe_process_result result;
int errors = mbe_processAmbe3600x2450Frame(pcm, &result, (const char (*)[24])frame, bits, &cur, &prev, &prev_enhanced);
```

| mbelib | mbelib-neo 2 |
|---|---|
| `#include <mbelib.h>` | `#include <mbelib-neo/mbelib.h>` |
| library `mbe` | `libmbe-neo` in pkg-config, `mbe_neo::mbe_shared` or `mbe_neo::mbe_static` in CMake |
| no return value | the number of bit errors, or a negative status |
| `errs` | `result.c0_errors` |
| `errs2` | `result.total_errors` |
| `err_str` | `mbe_formatProcessResult(str, sizeof str, &result)` |
| `uvquality` | gone: unvoiced sound comes from an FFT |
| `mbe_parms` | another layout, with more state. `un` and `repeat` are gone: `result.flags & MBE_PROCESS_FLAG_REPEAT` tells you of a repeat. Compile your program again and start with a fresh state |

- **Bits must be 0 or 1.** Other values return `MBE_STATUS_INVALID_BITS`.
- **The level is lower.** On the same AMBE+2 frames mbelib's 16-bit output is 10 to 11 dB louder, and DVSI's is within
  0.1 dB of mbelib-neo's (three speech recordings). Releases of mbelib-neo up to 2.2 were about 17 dB louder than the
  present ones and clipped 5 to 7% of the samples of normally recorded speech. Remove a gain that made up for that.
- **mbelib-neo 1** has mbelib's old functions. Its last tag is `v1.2.7`. Version 2.0.0 changed the functions and the
  structures. The shared library's `SOVERSION` is the major version, and minor releases keep the ABI.

## Which function to call

| You have | You want | Call |
|---|---|---|
| a frame | audio | `mbe_process*Frame()`, `mbe_process*Framef()` |
| a frame with soft decisions | audio | `mbe_process*SoftFrame()`, `mbe_process*SoftFramef()` |
| a frame | the parameter bits, no audio | `mbe_decode*Frame()`, `mbe_decode*SoftFrame()` |
| parameter bits | audio | `mbe_process*Data()`, `mbe_process*Dataf()` |
| the nine voice bytes of a D-STAR frame, in air order, first bit lowest, without sync and slow data | a frame | `mbe_decodeDStarDVData()` |

| Codec | Frame | Parameter bits | Data functions |
|---|---|---|---|
| AMBE 3600x2400 | `[4][24]` | `char[49]` | `mbe_processAmbe2400Data()` |
| AMBE+2 3600x2450 | `[4][24]` | `char[49]` | `mbe_processAmbe2450Data()` |
| IMBE 7200x4400 | `[8][23]` | `char[88]` | `mbe_processImbe4400Data()` |
| IMBE 7100x4400 | `[7][24]` | `char[88]`, in the order of IMBE 7200x4400 | `mbe_processImbe4400Data()` |

Frames are `char` arrays for hard decisions and `mbe_soft_bit` arrays for soft ones. A name that ends in `f` gives
`float` samples, the others 16-bit samples.

- **Fill the frame** with the received bits, deinterleaved into the rows of the code words (table below). Do not undo
  the scrambling of the later code words: the decoder does that.
- **Set the whole array to 0 first.** The decoder checks every element, also those that carry no bit.
- **The parameter bits are an output** of the frame functions. They need the array even if you do not use it.

The rows of a frame hold the code words, each with its first and most significant bit at the highest index:

| Codec | Bits | Elements in use |
|---|---|---|
| AMBE 3600x2400, AMBE+2 3600x2450 | 72 | row 0: 23 to 0, row 1: 22 to 0, row 2: 10 to 0, row 3: 13 to 0 |
| IMBE 7200x4400 | 144 | rows 0 to 3: 22 to 0, rows 4 to 6: 14 to 0, row 7: 6 to 0 |
| IMBE 7100x4400 | 142 | row 0: 18 to 0, row 1: 23 to 0, rows 2 and 3: 22 to 0, rows 4 and 5: 14 to 0, row 6: 22 to 0 |

**In stages.** Decode the frame first and synthesize later, for example to store the bits in between:

```c
mbe_process_result result;
if (mbe_decodeAmbe3600x2450Frame((const char (*)[24])frame, bits, &result) >= 0) {
    mbe_processAmbe2450Data(pcm, &result, bits, &cur, &prev, &prev_enhanced);
}
```

Pass the **whole** result on. It carries what the second call must know: how many errors C0 and C4 had, whether the
frame was too damaged to trust, and whether it comes from ProVoice. Without its flags the second call can play a damaged
frame as good speech, or ProVoice as P25.

**Parameter bits only.** Start each frame with `mbe_initProcessResult(&result)`, then set what you know:

- the number of errors: `total_errors`, and leave the other counts at 0
- the errors in C0 too: `c0_errors`, `protected_errors = total_errors - c0_errors` and `MBE_PROCESS_FLAG_C0_VALID`
- IMBE, the errors in C4: `c4_errors` and `MBE_PROCESS_FLAG_C4_VALID`. They are part of `protected_errors`
- D-STAR, a C0 that hard decisions could not correct: `MBE_PROCESS_FLAG_C0_UNCORRECTABLE`. The count alone does not make
  the frame a lost one, as it does in AMBE+2
- bits that come from soft decisions: `MBE_PROCESS_FLAG_SOFT_INPUT`, and for AMBE and AMBE+2
  `MBE_PROCESS_FLAG_SOFT_REJECTED` if the soft decoder rejected the frame
- ProVoice: `MBE_PROCESS_FLAG_PROVOICE`

Give the counts that this library's frame decoder would report, because the limits for repeats and mutes are made for
them. IMBE counts wrong data bits of the Golay words, not wrong parity bits. AMBE and AMBE+2 count both, but hard
decisions leave out D-STAR's parity bit of C1. If you give C0's or the
protected errors, they must add up to the total. Otherwise, and for an unknown flag or a count above 184, the call
returns `MBE_STATUS_INVALID_ARGUMENT`. `NULL` for the result means that nothing is known, and for IMBE
bits that they are P25's.

**ProVoice.** The 7100x4400 frame decoders convert the bits to the order of IMBE 7200x4400 and set
`MBE_PROCESS_FLAG_PROVOICE`. With that flag, `mbe_processImbe4400Data()` plays the nominal pitch of TIA-102.BABA eq 46,
where P25 plays the pitch of DVSI's P25 decoder, and it mutes with the library's comfort noise.

The decoders for single code words are public too: `mbe_golay2312()`, `mbe_hamming1511()`, `mbe_7100x4400hamming1511()`
and their `...Soft()` twins.

## Results and errors

The frame functions return the number of errors that the error correction found, or a negative status. This is not
every wrong bit: some bits of a frame have no protection. The AMBE soft decoders weight the count by reliability. The
data functions return the total of the result they were given.

- `MBE_STATUS_INVALID_ARGUMENT` (-1): a pointer is `NULL`, or a count or flag of the result makes no sense.
- `MBE_STATUS_INVALID_BITS` (-2): a bit is neither 0 nor 1. This includes the `bit` of an `mbe_soft_bit`.

| Field of `mbe_process_result` | Meaning |
|---|---|
| `c0_errors` | errors in the first code word, with `MBE_PROCESS_FLAG_C0_VALID` |
| `protected_errors` | errors in the other code words |
| `c4_errors` | IMBE: errors in code word 4, with `MBE_PROCESS_FLAG_C4_VALID`. They are part of `protected_errors` |
| `total_errors` | all errors |

| Flag | The frame |
|---|---|
| `MBE_PROCESS_FLAG_REPEAT` | was to be replaced by the last one. With `MUTE` as well, the noise plays instead |
| `MBE_PROCESS_FLAG_MUTE` | played mute noise |
| `MBE_PROCESS_FLAG_ERASURE` | was lost, or carried nothing that can be played. IMBE does not set it, nor AMBE+2 for a frame repeated for its errors or rejected by the soft decoder |
| `MBE_PROCESS_FLAG_TONE` | was a tone frame, if `ERASURE` is not set as well. With both, the bits looked like a tone frame but none was played: a lost D-STAR frame with b0 126 or 127 has both. P25 has no tone frames: its tones are voice frames without a flag |
| `MBE_PROCESS_FLAG_SILENCE` | was an AMBE+2 silence frame |
| `MBE_PROCESS_FLAG_SOFT_INPUT`, `..._C0_VALID`, `..._C4_VALID`, `..._C0_UNCORRECTABLE`, `..._SOFT_REJECTED`, `..._PROVOICE` | context for the data functions |

Several flags can be set at once. A mute can also hit a good frame, while the error rate is still high.
`mbe_formatProcessResult()` writes `=` once for each error, then `E`, `T`, `R` and `M` for erasure, tone, repeat and
mute. It leaves out the other flags, and what does not fit in the buffer.

The parameter-bit functions read their bits once, before they write anything. The bits may therefore lie in memory that
the call writes.

## Stream state

Three `mbe_parms` objects hold the state of an IMBE or AMBE stream. They must be three distinct objects.

| Object | Content |
|---|---|
| `cur_mp` | the frame being decoded |
| `prev_mp` | the last valid voice frame. The next frame is predicted from it. Also the counts of errors and repeats |
| `prev_mp_enhanced` | the last frame synthesized, for the transition to the next one. AMBE+2 also repeats from it, the others from `prev_mp` |

- Call `mbe_initMbeParms(&cur, &prev, &prev_enhanced)` before the first frame, and again to start a new stream.
- The `mbe_process*` functions update all three. Do not call `mbe_moveMbeParms()` after them: it would replace the
  prediction history, which the decoder keeps on purpose through silence, tones, repeats and mutes.
- Treat the contents as private. Element 0 of `Vl`, `PHIl` and `PSIl`, and `noiseOverlap`, hold the decoder's own state:
  frame marks, a held tone, the train of pitch pulses and the filter tracking.
- Do not move a stream between codecs. If you change between a codec's functions and `mbe_synthesizeSpeechf()` within a
  stream, the model and the noise position stay, and the unvoiced sound fades in. A stream that began with
  `mbe_synthesizeSpeechf()` can start afresh at the first AMBE or AMBE+2 call.

**State from outside.** The library checks some of a state that you stored or changed, not all. A magnitude (`Ml`)
that is negative, infinite or not a number counts as 0 in spectral enhancement, in adaptive smoothing and in the two
public synthesizers. A sample of `previousUw` that is not finite plays as 0, and so does one of `noiseOverlap` outside
0 to 53124 in `mbe_synthesizeSpeechf()`. The synthesizers skip voiced harmonics at or above half the sample rate
(`l * w0 >= pi`), which no decoded model has. Not checked: a phase (`PSIl`) that is infinite gives samples that are
not numbers in `mbe_synthesizeSpeechf()`, and a pitch (`w0`) that is not finite is not covered. P25's tone test reads
a bad magnitude in a repeated or previous model as it is.

## Soft decisions

An `mbe_soft_bit` has the hard decision in `bit` and the confidence in `reliability`: 255 is certain, 0 is no
confidence. `bit` must be 0 or 1 in any case, because the decoder still reads it.

- `mbe_softBitsFromHard()` gives all bits the same reliability. That adds no knowledge, and the result can still differ
  from hard decoding, because the soft functions count, reject and mute by rules of their own.
- `mbe_softBitsFromLlr()` takes signed values: positive is bit 1, and the size, up to 255, is the reliability.

The AMBE decoders use the parity bits of C0, and D-STAR's of C1 (`frame[2][10]`), to choose the code words. Then they
judge the frame. It counts as lost, with `MBE_PROCESS_FLAG_SOFT_REJECTED`, in two cases: the code words contradict too
much of what was received, or C0 fits no better than the word that differs from it in the top data bit alone. The exact
rule is at `mbe_decodeAmbe3600x2400SoftFrame()` in the header. Their error counts are weighted by reliability, those of
the IMBE decoders are not.

If you decode in stages and rebuild the result, mask its flags or store frames for later, keep this flag with the bits.
Without it the frame plays as the words decoded. Releases up to 2.6.15 refuse a result that carries the flag.

## Lost frames, repeats and muting

Give every frame to the decoder, also a damaged one. There is no parameter for a lost frame. The decoder finds out from
the bits and the error counts.

If a frame never came, call the codec's data function (`mbe_process*Data()`) with every parameter bit set to 1. All four
codecs read that as a lost frame, and the state goes on. Do not pass zeros: that is valid speech. Pass a fresh result
with the flags that belong to the stream:

```c
char ones[88];
memset(ones, 1, sizeof ones);
mbe_initProcessResult(&result);
/* ProVoice:                         result.flags = MBE_PROCESS_FLAG_PROVOICE; */
/* D-STAR stream of soft decisions:  result.flags = MBE_PROCESS_FLAG_SOFT_INPUT; */
mbe_processImbe4400Data(pcm, &result, ones, &cur, &prev, &prev_enhanced); /* P25 */
```

| Codec | Repeats the last frame | Mutes |
|---|---|---|
| IMBE (P25, ProVoice) | invalid pitch code, or C0 with 2 or more errors and a total of at least 10 + 40 x the error rate. Without C0's count: more than 5 errors in all | error rate above 0.0875, or the 4th repeat in a row. The 5th starts again from a default model and a count of 0, and is heard if the error rate is low |
| AMBE+2 | erasure, C0 with 4 or more errors, or rejected by the soft decoder. Without C0's count: more than 3 errors in all, or 6 and more for a tone frame that agrees with itself | error rate above 0.096, or the 4th and every further repeat in a row |
| D-STAR | b0 125 or 127 (nine bytes of `FF` among them), b0 126 with an unusable tone index, C0 not correctable, or rejected by the soft decoder | the 4th and every further repeat in a row. With hard decisions also an error level above 510, about 12% bit errors |

- The error rate and D-STAR's error level are running averages, so a mute can come with the first bad frame of a run.
- A repeat keeps its own error count, and the unvoiced noise goes on. Only the model is repeated. While a tone is
  repeated, the noise stands still.
- After a tone, an AMBE+2 repeat plays the tone again. In D-STAR a DTMF or call-progress tone goes on, and a single tone
  fades out.
- AMBE+2 silence frames are b0 124 and 125 with b1 16 to 23. They play, but the next voice frame is predicted from the
  last voice frame, not from them. With b1 0 to 15 the same codes are lost frames.
- In AMBE+2 the first muted frame fades the last one out over 80 samples. In D-STAR only the mute of the 4th repeat
  does; a mute for the error level cuts it off.
- After an AMBE+2 mute the first frame heard rises from silence. After D-STAR's 4th repeat it starts from the last good
  frame at about 10 dB less, and a b0 124 frame from silence.

Where these rules differ from TIA-102, they follow DVSI's decoders or are a choice of this library. The reasons and
measurements are in [Parity with DVSI](dvsi-parity.md#departures-from-the-specification).

**Mute noise** depends on the codec:

| Path | Noise on the 16-bit scale |
|---|---|
| P25 | uniform from -5 to +5 (TIA-102.BABA 7.8) |
| D-STAR | uniform from -0.75 to +0.75, as DVSI plays it: about a third of the 16-bit samples are +1 or -1, the others 0 |
| AMBE+2 | the same, then through the output filter, which can take a sample to 2.05 |
| ProVoice, `mbe_synthesizeSpeechf()`, `mbe_synthesizeComfortNoisef()` | the library's comfort noise |

## Sample scales

The IMBE and AMBE decoders write 160 samples per frame, 20 ms at 8 kHz.

**16-bit functions.** D-STAR, AMBE+2 and P25 round to the nearest integer and clip at -32768 and 32767. ProVoice,
`mbe_synthesizeSpeech()` and `mbe_floattoshort()` round toward zero and clip at 95% of full scale, -31128 and 31128. So
`mbe_floattoshort()` on the `float` output of D-STAR, AMBE+2 or P25 does not give quite the samples of their 16-bit
functions.

**`float` functions.** The scale is mbelib's: PCM divided by 7, before rounding. The range is that of the 16-bit
functions: full scale for D-STAR, AMBE+2 and P25, 95% of it for ProVoice and the public synthesizers.

| You want | Do |
|---|---|
| -1 to +1 | multiply by `7.0f / 32768.0f` |
| exactly the samples of the D-STAR, AMBE+2 and P25 16-bit functions | multiply by `7.0f` in `float`, not in `double`, round with `roundf()`, clip to the range of `int16_t` |
| the samples of ProVoice's 16-bit functions | `mbe_floattoshort()` |

If you cut off the fraction of `float` samples instead of rounding, D-STAR's mute noise becomes silence.

TETRA has 16-bit output only: 240 samples per frame, 30 ms at 8 kHz.

## Encoding

| Codec | Context | Speech to parameter bits | Parameter bits to frame |
|---|---|---|---|
| AMBE 3600x2400 | `mbe_ambe2400_encoder` | `mbe_encodeAmbe2400Parms()` | `mbe_encodeAmbe3600x2400Frame()`, then `mbe_encodeDStarDVData()` for the nine bytes, in the same order as for decoding |
| AMBE+2 3600x2450 | `mbe_ambe2450_encoder` | `mbe_encodeAmbe2450Parms()` | `mbe_encodeAmbe3600x2450Frame()` |
| IMBE 7200x4400 | `mbe_imbe4400_encoder` | `mbe_encodeImbe4400Parms()` | `mbe_encodeImbe7200x4400Frame()` |

`...Parms()` take `float` samples from -1 to +1, not the scale of the decoders. `...ParmsShort()` take 16-bit samples.

```c
mbe_parms cur, prev, unused;
mbe_initMbeParms(&cur, &prev, &unused);
mbe_ambe2450_encoder* enc = mbe_ambe2450EncoderAlloc(); /* NULL without memory */

/* for each 160 samples: */
char bits[49], frame[4][24];
if (mbe_encodeAmbe2450ParmsShort(enc, pcm, bits, &cur, &prev) >= 0) {
    mbe_encodeAmbe3600x2450Frame(bits, frame);
    mbe_moveMbeParms(&cur, &prev); /* the next frame is predicted from this one */
}

mbe_ambe2450EncoderFree(enc);
```

- **One context per stream.** Do not use one in two threads at once. Encoding itself allocates no memory.
- **Two `mbe_parms`.** They are the encoder's own, not those of a decoder. After every frame, copy `cur` to `prev` as
  above. For AMBE+2 and IMBE they must be distinct objects.
- **To start again,** call the `...EncoderReset()` function and `mbe_initMbeParms()`.
- **At the end,** encode one frame of zeros: the encoder is about 10 ms behind. If a call-progress tone ends with the
  input, encode two, and three for IMBE, which sends one more frame after such a tone.
- **Return value.** Negative is an error, and the context and `cur` are as before. A sample that is not finite or beyond
  2^20 is one. `mbe_encodeAmbe2450Parms()` and
  `mbe_encodeAmbe2450ParmsShort()` return `MBE_AMBE2450_FRAME_VOICE` or `MBE_AMBE2450_FRAME_TONE`, all others 0.
- **Level.** The decoded level follows the input. There is no automatic gain. Quiet input and silence are coded as quiet
  speech, as DVSI's encoder does.
- **Bits without speech.** D-STAR's `bits[24]` is spare. In the frame it becomes a parity bit. IMBE's `bits[87]` is
  the synchronization bit: the speech encoder starts it at 0 and changes it with every frame, and the frame encoder
  copies it.
- **`cur`** holds the model that a decoder of these bits has. In D-STAR `K` and `mutingThreshold` can differ. After an
  AMBE or AMBE+2 tone frame `cur` is a copy of `prev`. To hear what was sent, decode the bits with a decoder state of
  their own.

**Tones.** The AMBE and AMBE+2 encoders send DTMF, call-progress and single tones as tone frames, AMBE+2 also KNOX
tones. D-STAR has no KNOX tones and codes them as voice. The IMBE encoder sends tones as DVSI's P25 encoder does, as
voice frames with certain codes, and codes single tones 120 to 122 as speech. A call-progress tone is sent once it has
filled three frames' analysis spans in a row, and for up to two frames after it ends. The other tones are sent for
each frame in which they are detected, which takes at least 45% of the span. Where a tone follows a DTMF, KNOX or
single tone directly and the whole span shows neither, the frame sends the new one if it is a DTMF or KNOX tone that
fills the newest half, else the old one if it fills the oldest half.

**Background noise.** The encoders have no noise suppressor: background noise keeps its level. (DVSI's chips have one
that can be switched on.) For a microphone in steady noise, an application can run a suppressor over the samples before
it encodes them. Pitch and voicing are then read from the cleaner signal too.

SpeexDSP's preprocessor, for example, takes 160 signed 16-bit samples at 8 kHz at a time and adds one frame of delay. In
tests it helped speech in noise. It cost a little on clean speech, more on a clean voice that followed a noisy one, and
much on very quiet speech, and it swallowed part of fast DTMF. Limited to 9 dB (`SPEEX_PREPROCESS_SET_NOISE_SUPPRESS`,
-9) it did less harm than at its default of 15. The figures are in
[Parity with DVSI](dvsi-parity.md#encoder-voicing-over-background-noise), "What follows for this library". Check the
result at the levels you use, and leave it out for clean or already coded audio and while you send tones or data.

Keep one state for each talker, or start a new one when the talker changes. The frame that it holds back needs care:

- **To leave it** (a tone, another talker, the end of the stream), give it one frame of zeros. What comes back is the
  last frame it held. Encode that before anything else.
- **To begin,** take a new state. What it returns for its first frame only starts it up. Do not encode that.
- **In a live stream,** hold back the samples that go around it by one frame too. Then no frame is lost, sent twice or
  out of order.

The encoder's own last frame comes after that ("At the end", above).

**With other decoders.** The encoders have not been tried on the air. The D-STAR frame layout agrees with the tables of
MMDVM, and the P25 and AMBE+2 frame encoders give DVSI's frames bit for bit from DVSI's parameter bits. How the encoders
compare with DVSI's is in [Parity with DVSI](dvsi-parity.md#encoders).

## Repeatable output and threads

- With the `mbe_process*` functions, the same frames from a fresh state give the same samples as long as no frame is
  muted. Their unvoiced noise is part of the stream's state and starts from the same value in every stream.
- Mute noise comes from a generator that each thread has, for all its streams. `mbe_setThreadRngSeed(seed)` sets it
  for the calling thread. For repeatable output, set it before the stream starts, and decode nothing else in between.
  In AMBE+2 the output filter carries a little of the noise into the frames after a mute. A seed of 0 is replaced by
  another fixed value.
- `mbe_synthesizeSpeechf()` and `mbe_synthesizeSpeech()` take their first noise from the same call, but only the next
  fresh stream does. Set the seed before each.
- The last bits of IMBE and AMBE output can differ between compilers, options, C libraries and CPUs. The TETRA decoder
  gives the same samples everywhere.
- Streams with separate states can run in separate threads. The library locks nothing: protect a state that threads
  share.

`mbe_versionString()` and the macro `MBELIB_VERSION` give the version of the library and of the header.

## Calling the parameter decoders yourself

`mbe_decode*Parms()` turn parameter bits into a model (`mbe_parms`) without repeats, mutes or sound. Use them to inspect
a stream, or with `mbe_synthesizeSpeechf()`, which synthesizes as TIA-102.BABA describes and not as the codec functions
do. Its smoothing under bit errors can voice bands, also in an AMBE model.

These functions see the bits alone. Whether a frame is good enough to use is then your decision: apply the rules for
[lost frames](#lost-frames-repeats-and-muting) first. The data functions do all of this for you. You also keep two
histories:

- the **last frame synthesized**, which is the `prev_mp` of `mbe_synthesizeSpeechf()`: copy `cur_mp` to it after every
  frame you play
- the **last good voice frame**, which is the `prev_mp` of the parameter decoder: copy `cur_mp` to it before you
  synthesize, and only for a voice frame that you accept

What tells a voice frame:

- **AMBE+2:** `mbe_classifyAmbe2450Frame()` returns `MBE_AMBE2450_FRAME_VOICE`. `mbe_decodeAmbe2450Parms()` returns that
  value for silence frames too.
- **D-STAR:** `mbe_decodeAmbe2400Parms()` returns 0. Other frames leave `cur_mp` as it was.
- **IMBE:** `mbe_decodeImbe4400Parms()` returns 0. It returns 1 for a pitch code that is no speech, and
  decodes no model then. The pitch is always P25's. For ProVoice use the data function with its flag.

Two elements carry more than the model:

- **`PHIl[0]` is a frame mark.** All three decoders write it, to say how the first half of the frame sounds. In AMBE+2
  it gives the voicing there for V/UV rows 13, 15 and 17, and for rows 18 to 31 it holds the row and the pitch code.
  Only the processing functions of the same codec read it. `mbe_synthesizeSpeechf()` plays the decoded model, which
  for row 17 has no voiced band (since 2.6.13; 2.6.7 to 2.6.12 returned column 0 voiced).
- **`Vl[0]` of `prev_mp` is a held tone** in D-STAR. Since 2.6.14 every call that returns a new speech model sets
  `Vl[0]` to 0 in it, so copying that model to `prev_mp` ends the tone. This holds for the D-STAR and AMBE+2 decoders
  and for the AMBE encoders. A call that returns no new model, such as a D-STAR tone or lost frame, leaves the word
  alone. If the AMBE+2 processing functions get such a state, a frame that is no voice frame ends the held D-STAR tone
  but keeps any other word, such as P25's tone mark. One case remains: a held tone whose word also stores a history of
  32 or more harmonics uses the bit that marks a P25 tone. It stays, and the next D-STAR voice frame fades it out.
