<!-- SPDX-License-Identifier: GPL-2.0-or-later -->
<!-- Copyright (C) 2025 by arancormonk <180709949+arancormonk@users.noreply.github.com> -->
# mbelib-neo

[![CI](https://github.com/arancormonk/mbelib-neo/actions/workflows/ci.yml/badge.svg)](https://github.com/arancormonk/mbelib-neo/actions/workflows/ci.yml)
[![OpenSSF Best Practices](https://www.bestpractices.dev/projects/12975/badge)](https://www.bestpractices.dev/projects/12975)
[![OpenSSF Baseline](https://www.bestpractices.dev/projects/12975/baseline)](https://www.bestpractices.dev/projects/12975)

mbelib-neo is a C library for the speech codecs of digital radio. It turns the voice frames of P25, DMR,
D-STAR, NXDN, TETRA and other systems into 8 kHz PCM audio, and it can encode speech for three of the codecs.
It is a fork of [mbelib](https://github.com/szechyjs/mbelib).

Your program supplies the voice frames. Demodulation, the radio protocol and decryption are not part of the
library.

| Codec | Used by | Decode | Encode |
|---|---|:---:|:---:|
| IMBE 7200x4400 | P25 Phase 1 | yes | yes |
| IMBE 7100x4400 | ProVoice | yes | no |
| AMBE 3600x2400 | D-STAR | yes | yes |
| AMBE+2 3600x2450 | P25 Phase 2, DMR, NXDN, dPMR, YSF (V/D modes) | yes | yes |
| ACELP, full rate (ETSI EN 300 395-2) | TETRA | yes | no |

- The IMBE and AMBE decoders take hard or soft decisions, correct bit errors, and repeat or mute lost frames.
- For P25 Phase 1, D-STAR and AMBE+2 the reference is the output of DVSI's AMBE-3000 vocoder chip. [Parity with
  DVSI](docs/dvsi-parity.md) says what was measured and where the two differ.
- The TETRA decoder computes with integers only and passes ETSI's decoder test bit for bit.
- C99 for GCC, Clang and MSVC, on Linux, macOS and Windows, with SSE2, AVX2 and NEON code.
- The encoders have not been tried on the air with other radios.

## How it differs from mbelib

mbelib-neo comes from [lwvmobile/mbelib](https://github.com/lwvmobile/mbelib), a fork of
[szechyjs/mbelib](https://github.com/szechyjs/mbelib).

- **It is not a drop-in replacement.** The header is `<mbelib-neo/mbelib.h>`, the library is `libmbe-neo`, and the
  processing functions take other arguments. [Moving from mbelib](docs/api-usage.md#moving-from-mbelib) shows what
  to change. Tag `v1.2.7` still has the old functions.
- **New:** the encoders, the TETRA decoder, soft-decision decoding, and frame decoding without synthesis.
- **Other sound:** speech is synthesized in the way of DVSI's decoders and at about their level. mbelib plays the same
  AMBE+2 frames about 10 dB louder. Tones, silence, lost frames and muting are handled differently too.
- **Strict input:** a bit that is not 0 or 1 is an error, not undefined behaviour.
- **Other license:** the project's own work is under the GPL, version 2 or later, and some parts have other terms. See
  [License](#license).

## Patent Notice

Use and distribution of the vocoders may implicate patents. The project has
not established third-party patent clearance; educational or research use is
not asserted as an exemption. AMBE+2 and TETRA remain enabled with the open
questions recorded in [the dated patent review](legal/patents.md).

## License

The project's contributions are GPL-2.0-or-later. What comes from
[mbelib](docs/upstream-mbelib-attribution.md) and [DSD](docs/upstream-dsd-attribution.md) keeps its ISC
notice, and pffft-neo's GPL and inherited PFFFT notices are retained. The source-only OP25 quality patch
and the driver built with it are GPL-3.0-or-later. TETRA codebook data retains its ETSI attribution, while
redistribution permission and GPL compatibility remain unresolved. No blanket
license conclusion is asserted for the combined distribution.

Read the [component inventory](legal/component-table.md) and
[licensing status and retained-component exception](legal/status.md). Starting
with 2.6.0, releases include a **complete corresponding-source archive** with
the pinned FFT source, build inputs, tests and notices alongside the binaries.
See [offline source builds](docs/source-build.md) and
[release verification](docs/release-verification.md).

## Build and install

You need a C99 compiler and CMake 3.20 or later (3.21 for the presets used here).

```sh
cmake --preset dev-release
cmake --build --preset dev-release --parallel
ctest --preset dev-release
cmake --install build/dev-release --config Release --prefix /usr/local
```

- **By default the library is tuned for the CPU of the computer that builds it.** Add `-DMBELIB_ENABLE_NATIVE=OFF` to
  the first command if it will run on other computers.
- The first configure downloads one dependency, the FFT library
  [pffft-neo](https://github.com/arancormonk/pffft-neo), at a pinned revision and checks its SHA-256. It becomes part
  of the library, so your program needs no FFT library. The source archive of a release contains it. [Dependency
  management](docs/dependencies.md) explains offline builds from a Git clone.
- To uninstall, run `cmake --build build/dev-release --target uninstall`.
- Packages for Linux, macOS and Windows are on the
  [releases page](https://github.com/arancormonk/mbelib-neo/releases). [Release
  verification](docs/release-verification.md) shows how to check them.

| CMake option | Default | Effect |
|---|---|---|
| `MBELIB_ENABLE_SIMD` | ON for 64-bit targets in optimized builds and with multi-config generators, and in the `dev-release` preset | SSE2, AVX2 or NEON code. On 32-bit x86 the library then needs SSE2 |
| `MBELIB_BUILD_TESTS`, `MBELIB_BUILD_EXAMPLES` | ON | Build the tests and the example programs |
| `NOTONES` | OFF | ON: the decoders play no AMBE and AMBE+2 tones |

[Build and installation](docs/build-installation.md) has all options, Windows (MSVC and MSYS2), 32-bit and Arm
targets, and what the `dev-release` preset turns on.

## Use it

With CMake:

```cmake
find_package(mbe-neo CONFIG REQUIRED)
target_link_libraries(my_program PRIVATE mbe_neo::mbe_shared) # or mbe_neo::mbe_static
```

With pkg-config: `cc my_program.c $(pkg-config --cflags --libs libmbe-neo)`

This program reads D-STAR voice frames, nine bytes each without sync and slow data, and writes 16-bit PCM. On Windows,
switch `stdin` and `stdout` to binary mode first, as [`examples/dstar_decode.c`](examples/dstar_decode.c) does.

```c
#include <mbelib-neo/mbelib.h>
#include <stdio.h>

int main(void) {
    mbe_parms cur, prev, prev_enhanced; /* the state of one stream */
    unsigned char dv[9];
    size_t n;

    mbe_initMbeParms(&cur, &prev, &prev_enhanced); /* once, before the first frame */

    while ((n = fread(dv, 1, sizeof dv, stdin)) == sizeof dv) {
        char frame[4][24], bits[49]; /* one bit per char, 0 or 1 */
        short pcm[160];              /* 20 ms at 8 kHz */
        mbe_process_result result;

        if (mbe_decodeDStarDVData(dv, frame) < 0) {
            return 1;
        }
        int errors = mbe_processAmbe3600x2400Frame(pcm, &result, (const char (*)[24])frame, bits,
                                                   &cur, &prev, &prev_enhanced);
        if (errors < 0) { /* MBE_STATUS_INVALID_ARGUMENT or MBE_STATUS_INVALID_BITS */
            return 1;
        }
        if (result.flags & (MBE_PROCESS_FLAG_REPEAT | MBE_PROCESS_FLAG_MUTE)) {
            fprintf(stderr, "repeated or muted, %d bit errors\n", errors);
        }
        if (fwrite(pcm, sizeof pcm, 1, stdout) != 1) {
            return 1;
        }
    }
    return n != 0 || ferror(stdin) || fflush(stdout) != 0; /* n: bytes of an incomplete frame */
}
```

The other IMBE and AMBE codecs work the same way:

| Codec | One call from frame to audio | Frame | Parameter bits |
|---|---|---|---|
| IMBE 7200x4400 | `mbe_processImbe7200x4400Frame()` | `char[8][23]` | `char[88]` |
| IMBE 7100x4400 | `mbe_processImbe7100x4400Frame()` | `char[7][24]` | `char[88]` |
| AMBE 3600x2400 | `mbe_processAmbe3600x2400Frame()` | `char[4][24]` | `char[49]` |
| AMBE+2 3600x2450 | `mbe_processAmbe3600x2450Frame()` | `char[4][24]` | `char[49]` |

What to know before you call them:

- **State.** Each stream has three `mbe_parms` objects of its own. Initialize them once, pass them with every frame,
  and leave their contents alone: the decoder keeps more in them than the field names say.
- **Frames.** The arrays hold one bit per element, deinterleaved into the [rows of the code
  words](docs/api-usage.md#which-function-to-call). Set the whole array to 0 before you fill it: elements that carry no
  bit are checked too.
- **Return value.** Negative is an error, and the call wrote no audio. Zero or more is the number of bit errors that the
  error correction found. The audio is then valid, also for a frame that was repeated or muted: `result.flags` says so.
- **Lost frames.** Pass every frame you receive, damaged or not. The library decides what to repeat and when to mute,
  by the rules of each codec. For a frame that never came, see [Lost
  frames](docs/api-usage.md#lost-frames-repeats-and-muting).
- **Soft decisions.** `mbe_process*SoftFrame()` take `mbe_soft_bit` elements, a bit and its reliability from 0 to 255.
  If your demodulator can tell good bits from doubtful ones, they save more damaged frames.
- **Level.** The `short` functions give ordinary 16-bit samples. Their `float` twins (`...Framef()`) use mbelib's own
  scale: multiply by `7.0f / 32768.0f` to get -1 to +1.
- **Threads.** Streams can run in different threads. Do not use the state of one stream in two threads at once.
- **Repeatable output.** Only mute noise is random. `mbe_setThreadRngSeed()` sets its seed for the calling thread.
  The last bits of the output can differ between builds and CPUs.

[Using the API](docs/api-usage.md) covers the rest: decoding in stages, parameter bits without a frame, soft input,
what each codec does with lost frames, and encoding. The [public header](include/mbelib-neo/mbelib.h) describes every
function.

### Encoding

An encoder takes 160 samples per frame, 16-bit or `float` from -1 to +1. For AMBE+2:

1. Once per stream, call `mbe_ambe2450EncoderAlloc()`, and initialize `mbe_parms` objects for the encoder alone.
2. Per frame, `mbe_encodeAmbe2450ParmsShort()` gives the parameter bits, and `mbe_encodeAmbe3600x2450Frame()` adds the
   error correction. Then copy the state with `mbe_moveMbeParms(&cur, &prev)`: the encoder does not do it for you.
3. At the end, encode a frame of zeros to get the last 10 ms of speech.

[Encoding](docs/api-usage.md#encoding) has the code and the details, and
[`examples/dstar_encode.c`](examples/dstar_encode.c) is a complete program.

### TETRA decoding

TETRA has a decoder context in place of the three `mbe_parms`:

```c
mbe_tetra_decoder* dec = mbe_tetraDecoderAlloc(); /* one per stream; NULL without memory */
uint8_t bits[MBE_TETRA_FRAME_BITS];               /* 137 bits, one per byte */
int16_t pcm[MBE_TETRA_FRAME_SAMPLES];             /* 240 samples, 30 ms at 8 kHz */

/* for each speech frame: */
int status = mbe_tetraDecodeFrame(dec, bits, bad_frame, pcm);

mbe_tetraDecoderFree(dec);
```

- `bits` are the 137 speech bits after channel decoding, B1 to B137 in the order of EN 300 395-2, tables 3 and 4. Each
  byte must be 0 or 1.
- Set `bad_frame` when the CRC failed or the frame was stolen for signalling. The decoder then conceals the frame and
  does not read `bits`, which may be `NULL`. Before the first good frame that gives silence, but the speech after it can
  start with a loud burst, as in ETSI's decoder.
- The call returns 0 or a negative status. After an error the context and `pcm` are unchanged.
- Use one context per stream, and one thread at a time for each. `mbe_tetraDecoderReset()` starts a new stream. Decoding
  allocates no memory, and the output is the same on every computer.

[TETRA ACELP](docs/tetra-acelp.md) describes the decoder and its tests.

## Examples

A `dev-debug` or `dev-release` build makes three programs:

- `example_print_version` prints the version of the library.
- `dstar_encode` and `dstar_decode` turn a WAV file (8 kHz, mono, 16-bit) into D-STAR frames and back:

```sh
build/dev-release/dstar_encode < input.wav > output.dstar
build/dev-release/dstar_decode < output.dstar > output.wav
```

The `.dstar` file is a format of these examples, 12 bytes per frame with sync bytes, not the D-STAR signal on the air.

## Documentation

- For programs that use the library: [Using the API](docs/api-usage.md), [Build and
  installation](docs/build-installation.md), [Building the source archive offline](docs/source-build.md)
- The codecs: [Parity with DVSI](docs/dvsi-parity.md), [TETRA ACELP](docs/tetra-acelp.md)
- Releases: [Release verification](docs/release-verification.md), which also says how a release is made
- Security: [Reporting a vulnerability](SECURITY.md), [Security requirements](docs/security-requirements.md),
  [OpenSSF Baseline](docs/openssf-baseline.md)
- Development: [Contributing](CONTRIBUTING.md), [Architecture](docs/architecture.md), [Testing and
  benchmarks](docs/testing.md), [Dependencies](docs/dependencies.md), [Code
  quality](docs/code-quality-guardrails.md), [Supply chain](docs/supply-chain-guardrails.md)

## Help and contributing

Ask questions in the [discussions](https://github.com/arancormonk/mbelib-neo/discussions) and report bugs in the
[issues](https://github.com/arancormonk/mbelib-neo/issues) ([what to include](docs/issue-reporting.md)). Read
[CONTRIBUTING.md](CONTRIBUTING.md) before you open a pull request.

Release tags have the form `vX.Y.Z` and are signed. A tag starts the workflow that builds, tests and publishes the
packages.
