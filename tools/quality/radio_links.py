#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-2.0-or-later
# Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
"""Simulated radio links for AMBE voice frames, at signal level.

Each link sends the 72 channel bits of every frame in the order it is given
them and adds no order of its own; send_order() gives that order. D-STAR's is
its air order, each DV data byte LSB first. Rate 33's is the order of DVSI's
rate-33 file bytes, MSB first, which is DMR's order of a voice frame's 72 bits
(tools/quality/mbe_quality_dvsi.c deinterleaves them with DMR's tables), so
every rate-33 link sends a frame's bits in DMR's within-frame order, whatever its
modulation; other air interfaces that carry this codec order the bits their own
way. Each link adds Gaussian noise and, optionally, Rayleigh fading, so that bit
errors come as a receiver sees them (clicks, fades), and returns the hard
decisions and an 8-bit confidence per bit, formed as dsd-neo forms them. The
links are of two kinds:

- The FM links (D-STAR's GMSK, gmsk(), and the three four-level FSK links,
  fsk4()) are simulated as an FM carrier at 48 kHz complex baseband, received
  through a channel filter (a 129-tap FIR low-pass passing the channel
  bandwidth, half of it each side of the carrier) by a limiter-discriminator
  receiver. Their signal-to-noise ratio is the carrier's power (with fading,
  its mean) over the power of the noise within the channel bandwidth: 6.25 kHz
  for D-STAR and 4FSK 2400, 12.5 kHz for 4FSK 4800 (fm_receive()).
- The DQPSK link (dqpsk()) is simulated at one complex sample per symbol,
  6,000 symbols/s, with no channel filter. Its signal-to-noise ratio is the
  signal's power over the noise power of one symbol-rate sample: complex
  Gaussian noise of variance 10^(-snr/10) is added to each symbol of unit
  power, and the receiver takes the phase step from one sample to the next.

Voice frames go on the air in bursts of g frames every g x 20 ms, with GUARD
random symbols on each side of a burst, so that a fade meets as many frames as
it would on a real channel. Fading is the sum of PATHS paths of random angle
and phase at a 10 Hz Doppler rate, evaluated at the real time of each burst.

Every random draw comes from the generator passed in, in a fixed order, so a
seed gives the same frames on one machine; other NumPy or SciPy builds may move
single bits.

Needs NumPy and SciPy.
"""

import numpy as np
from scipy.signal import fftconvolve, firwin


def send_order(codec):
    """send_order(codec)[i]: the MSB-first bit of a DVSI 9-byte frame sent i-th. D-STAR sends each byte of its
    DV data LSB first (mbe_encodeDStarDVData()), and DVSI's D-STAR files hold those bytes. DVSI's rate-33
    file bytes, MSB first, are in DMR's order of a voice frame's 72 bits (the importer deinterleaves them
    with DMR's tables): rate 33's bits are sent in that order, whatever the link's modulation."""
    if codec == "ambe2400":
        return [(i & ~7) | (7 - (i & 7)) for i in range(72)]
    return list(range(72))

FS = 48000
GUARD = 4
PATHS = 24
DOPPLER_HZ = 10
SYMBOLS = (-3.0, -1.0, 1.0, 3.0)


def root_raised_cosine(sps, rolloff, span=10):
    """Unit-energy root-raised-cosine pulse, `span` symbols each side."""
    t = np.arange(-span * sps, span * sps + 1) / sps
    h = np.zeros(len(t))
    for i, x in enumerate(t):
        if abs(x) < 1e-9:
            h[i] = 1 - rolloff + 4 * rolloff / np.pi
        elif abs(abs(4 * rolloff * x) - 1) < 1e-9:
            h[i] = rolloff / np.sqrt(2) * ((1 + 2 / np.pi) * np.sin(np.pi / (4 * rolloff))
                                           + (1 - 2 / np.pi) * np.cos(np.pi / (4 * rolloff)))
        else:
            h[i] = (np.sin(np.pi * x * (1 - rolloff)) + 4 * rolloff * x * np.cos(np.pi * x * (1 + rolloff))) / (
                np.pi * x * (1 - (4 * rolloff * x) ** 2))
    return h / np.sqrt((h ** 2).sum())


def bursts(symbols, per_frame, group, fill):
    """Frames of symbols (frames x per_frame) as bursts of `group` frames with GUARD symbols from
    fill(count) on each side. Returns the stream, the index of every voice symbol in it, the first
    symbol of each burst and the stream's length."""
    stream, voice, starts, position = [], [], [], 0
    for burst in range(len(symbols) // group):
        starts.append(position)
        stream += [fill(GUARD), symbols[burst * group:burst * group + group].reshape(-1), fill(GUARD)]
        voice.append(np.arange(position + GUARD, position + GUARD + group * per_frame))
        position += 2 * GUARD + group * per_frame
    return np.concatenate(stream), np.concatenate(voice), np.array(starts), position


def rayleigh_gain(total, sps, rate, starts, group, doppler, rng):
    """Complex Rayleigh gain per sample, each burst at its time on the air (g x 20 ms apart)."""
    lengths = np.diff(np.r_[starts, total])
    t = np.concatenate([b * group * 0.02 + np.arange(n * sps) / (rate * sps) for b, n in enumerate(lengths)])
    gain = np.zeros(len(t), complex)
    for _ in range(PATHS):
        gain += np.exp(1j * (2 * np.pi * doppler * np.cos(rng.uniform(0, 2 * np.pi)) * t + rng.uniform(0, 2 * np.pi)))
    return gain / np.sqrt(PATHS)


def fm_receive(frequency, snr_db, bandwidth, gain, rng):
    """FM-modulate `frequency` (Hz per 48 kHz sample), apply the gain, add noise at snr_db in the channel
    bandwidth, filter to it and return the discriminator's output in Hz."""
    x = np.exp(1j * np.cumsum(2 * np.pi * frequency / FS)) * (1 if gain is None else gain)
    sigma = np.sqrt(10 ** (-snr_db / 10) * FS / bandwidth / 2)
    noisy = x + sigma * (rng.normal(size=len(x)) + 1j * rng.normal(size=len(x)))
    y = fftconvolve(noisy, firwin(129, bandwidth / FS), "same")
    return np.angle(y * np.conj(np.r_[y[0], y[:-1]])) * FS / (2 * np.pi)


def four_levels(bits):
    """Dibits (frames x 72 bits) as four-level symbols: the first bit the sign, the second the size."""
    high, low = bits[:, 0::2].astype(int), bits[:, 1::2].astype(int)
    return np.where(high == 1, -1.0, 1.0) * np.where(low == 1, 3.0, 1.0)


def dibit_confidences(symbol):
    """dsd-neo's bit metrics (mag0, mag1) of four-level symbols at nominal levels +-1 and +-3, each
    capped by the symbol's distance from its decision boundaries."""
    ideal = np.array([1.0, 3.0, -1.0, -3.0])
    d = (symbol[..., None] - ideal) ** 2
    m0 = np.abs(np.minimum(d[..., 0], d[..., 1]) - np.minimum(d[..., 2], d[..., 3])) * 255 / 4
    m1 = np.abs(np.minimum(d[..., 0], d[..., 2]) - np.minimum(d[..., 1], d[..., 3])) * 255 / 4
    m0, m1 = np.clip(np.rint(m0), 0, 255), np.clip(np.rint(m1), 0, 255)
    a = np.abs(symbol)
    reliability = np.clip(np.rint(np.where(a > 2, (a - 2) * 255, np.minimum(a, 2 - a) * 255)), 0, 255)
    reliability = np.minimum(np.floor(reliability * (204 + (255 >> 2)) / 256), 255)
    smaller = np.minimum(m0, m1)
    scale = np.where((smaller > 0) & (reliability < smaller), reliability / np.maximum(smaller, 1), 1.0)
    return np.floor(m0 * scale), np.floor(m1 * scale)


def phase_confidences(symbol):
    """dsd-neo's bit metrics of differential phase symbols (phase step x 4 / pi, -4 < s <= 4), capped by
    the symbol's distance from its ideal point; a step near +-pi carries none."""
    ideal = np.array([1.0, 3.0, -1.0, -3.0])
    d = (symbol[..., None] - ideal) ** 2
    m0 = np.clip(np.rint(np.abs(np.minimum(d[..., 0], d[..., 1]) - np.minimum(d[..., 2], d[..., 3])) * 255 / 4), 0, 255)
    m1 = np.clip(np.rint(np.abs(np.minimum(d[..., 0], d[..., 2]) - np.minimum(d[..., 1], d[..., 3])) * 255 / 4), 0, 255)
    a = np.abs(symbol)
    reliability = np.clip(np.floor((1 - np.minimum(np.abs(a - np.where(a >= 2, 3.0, 1.0)), 1)) * 255 + 0.5), 0, 255)
    smaller = np.minimum(m0, m1)
    scale = np.where((smaller > 0) & (reliability < smaller), reliability / np.maximum(smaller, 1), 1.0)
    return np.floor(m0 * scale), np.floor(m1 * scale)


def dibit_decisions(symbol, m0, m1, shape):
    """Hard bits and confidences (frames x 72) of four-level symbols and their two bit metrics."""
    hard, confidence = np.zeros(shape, np.uint8), np.zeros(shape)
    hard[:, 0::2] = (symbol < 0).reshape(shape[0], -1)
    hard[:, 1::2] = (np.abs(symbol) > 2).reshape(shape[0], -1)
    confidence[:, 0::2] = m0.reshape(shape[0], -1)
    confidence[:, 1::2] = m1.reshape(shape[0], -1)
    return hard, np.clip(confidence, 0, 255).astype(np.uint8)


def gmsk(bits, snr_db, doppler, rng):
    """D-STAR: GMSK BT 0.5 at 4,800 bit/s, 1.2 kHz deviation, a 6.25 kHz channel, one frame a burst;
    the confidence is the sampled discriminator output (1 = 1 kHz) times 255."""
    stream, voice, starts, total = bursts(np.where(bits == 1, 1.0, -1.0), 72, 1,
                                          lambda n: rng.choice([-1.0, 1.0], n))
    x = np.repeat(stream, 10)
    t = np.arange(-20, 21) / 10
    pulse = np.exp(-2 * (np.pi * 0.5 * t) ** 2 / np.log(2))
    gain = rayleigh_gain(total, 10, 4800, starts, 1, doppler, rng) if doppler else None
    d = fm_receive(1200 * np.convolve(x, pulse / pulse.sum(), "same"), snr_db, 6250, gain, rng)
    z = np.convolve(d, np.ones(6) / 6, "same")[5::10][:total][voice].reshape(bits.shape) / 1000.0
    return (z > 0).astype(np.uint8), np.clip(np.rint(np.minimum(np.abs(z) * 255, 255)), 0, 255).astype(np.uint8)


def fsk4(bits, snr_db, doppler, rng, rate, deviation, bandwidth, shared, group):
    """Four-level FSK through root-raised-cosine filters (roll-off 0.2) at both ends; `deviation` Hz per
    level unit. With `shared` both bits of a dibit take the smaller of its two metrics."""
    bits = bits[:len(bits) // group * group]
    sps = FS // rate
    stream, voice, starts, total = bursts(four_levels(bits), 36, group, lambda n: rng.choice(SYMBOLS, n))
    impulses = np.zeros(total * sps)
    impulses[::sps] = stream
    pulse = root_raised_cosine(sps, 0.2)
    shaped = fftconvolve(impulses, pulse, "same")
    scale = np.polyfit(stream, fftconvolve(shaped, pulse, "same")[::sps], 1)[0]
    gain = rayleigh_gain(total, sps, rate, starts, group, doppler, rng) if doppler else None
    d = fm_receive(shaped / pulse.max() * deviation, snr_db, bandwidth, gain, rng)
    z = fftconvolve(d / deviation * pulse.max(), pulse, "same")[::sps][:total][voice] / scale
    m0, m1 = dibit_confidences(z)
    if shared:
        m0 = m1 = np.minimum(m0, m1)
    return dibit_decisions(z, m0, m1, bits.shape)


def dqpsk(bits, snr_db, doppler, rng):
    """Differential QPSK (steps of odd multiples of pi/4) at 6,000 symbols/s, four frames a burst, simulated
    at one complex sample per symbol with no channel filter. snr_db is the signal's power over the noise
    power of one symbol-rate sample: complex Gaussian noise of variance 10^(-snr_db/10) is added to each
    symbol of unit power (after the Rayleigh gain, sampled once a symbol, with fading). The received symbol
    is the phase step from the previous sample times 4 / pi."""
    group = 4
    bits = bits[:len(bits) // group * group]
    stream, voice, starts, total = bursts(four_levels(bits), 36, group, lambda n: rng.choice(SYMBOLS, n))
    x = np.exp(1j * np.cumsum(stream * np.pi / 4)) * (
        rayleigh_gain(total, 1, 6000, starts, group, doppler, rng) if doppler else 1)
    sigma = np.sqrt(10 ** (-snr_db / 10) / 2)
    y = x + sigma * (rng.normal(size=total) + 1j * rng.normal(size=total))
    z = (np.angle(y * np.conj(np.r_[1, y[:-1]])) * 4 / np.pi)[voice]
    m0, m1 = phase_confidences(z)
    return dibit_decisions(z, m0, m1, bits.shape)


# key: (description, vector directory, codec, frames a burst, transmit(bits, snr_db, doppler, rng))
LINKS = {
    "dstar": ("D-STAR GMSK", "dstar", "ambe2400", 1, gmsk),
    "4fsk2400-shared": ("4FSK 2400, shared", "r33", "ambe2450", 4,
                        lambda b, s, d, r: fsk4(b, s, d, r, 2400, 350.0, 6250, True, 4)),
    "4fsk4800-shared": ("4FSK 4800, shared", "r33", "ambe2450", 4,
                        lambda b, s, d, r: fsk4(b, s, d, r, 4800, 648.0, 12500, True, 4)),
    "4fsk4800-separate": ("4FSK 4800, separate", "r33", "ambe2450", 3,
                          lambda b, s, d, r: fsk4(b, s, d, r, 4800, 648.0, 12500, False, 3)),
    "dqpsk6000": ("DQPSK 6000", "r33", "ambe2450", 4, dqpsk),
}


def transmit(link, bits, snr_db, doppler, rng):
    """Hard bits and 8-bit confidences (frames x 72, in the order supplied, which is the order sent) of `bits`
    received over `link`. `bits` must fill whole bursts of the link: no frame is dropped unsaid."""
    if len(bits) % LINKS[link][3]:
        raise ValueError(f"{link}: {len(bits)} frames do not fill whole bursts of {LINKS[link][3]}")
    return LINKS[link][4](bits, snr_db, doppler, rng)


def hard_channel(bits, sigma, fading, rng):
    """The simple bit-level channel: antipodal symbols in Gaussian noise of standard deviation sigma, with
    fading the noise divided by a 10 Hz Rayleigh envelope running along the bits in the order given (3,600
    bit/s, no gaps between frames), floored at 0.05. Hard bits."""
    if fading:
        t = np.arange(bits.size) / 3600
        gain = np.zeros(bits.size, complex)
        for _ in range(PATHS):
            gain += np.exp(1j * (2 * np.pi * DOPPLER_HZ * np.cos(rng.uniform(0, 2 * np.pi)) * t
                                 + rng.uniform(0, 2 * np.pi)))
        sigma = sigma / np.maximum(np.abs(gain) / np.sqrt(PATHS), 0.05).reshape(bits.shape)
    s = np.where(bits == 1, 1.0, -1.0) + rng.normal(0, 1, bits.shape) * sigma
    return (s > 0).astype(np.uint8)


def edit_confidences(hard, confidence, kind, codec, cell_bits, rng):
    """`hard` and `confidence` (frames x 72, in the order the link sends them) edited to `kind`, a kind of
    confidence a caller may hand the decoder: "equal" (all 255), "nearly equal" (one cell 254), "two levels
    64/255", "four levels" (multiples of 85), "quarter scale", "marks 0/255 at T" (erasure marks split at
    T), "parity bits missing", "N of 72 bits missing" (N of 18, 29, 43) or "43 of 72 bits faded, 1 to 5".
    cell_bits (4 x 24) holds the bit index of each frame cell, -1 where none. A third of the frames, drawn
    first whatever the kind, take the damage of the last five kinds: random bits without confidence on the
    parity cells of C0 and C1, or N of the frame's 72 bits, consecutive in the order sent, random with
    confidence 0 or 1 to 5."""
    hard, q = hard.copy(), confidence.astype(int)
    third = np.where(rng.random(len(q)) < 0.33)[0]
    if kind in ("equal", "nearly equal"):
        q[:] = 255
        if kind == "nearly equal":
            q[:, cell_bits[0, 10]] = 254
    elif kind.startswith("marks 0/255 at "):
        q = np.where(q >= int(kind.rsplit(" ", 1)[1]), 255, 0)
    elif kind == "two levels 64/255":
        q = np.where(q >= 128, 255, 64)
    elif kind == "four levels":
        q = np.rint(q / 85).astype(int) * 85
    elif kind == "quarter scale":
        q = np.rint(q / 4).astype(int)
    elif kind == "parity bits missing":
        extra = cell_bits[2, 10:11] if codec == "ambe2400" else np.zeros(0, int)
        parity = np.r_[cell_bits[0, 0:12], cell_bits[1, 0:11], extra].astype(int)
        q[np.ix_(third, parity)] = 0
        hard[np.ix_(third, parity)] = rng.integers(0, 2, (len(third), len(parity)))
    elif kind in ("18 of 72 bits missing", "29 of 72 bits missing", "43 of 72 bits missing",
                  "43 of 72 bits faded, 1 to 5"):
        length = int(kind.split()[0])
        for k in third:
            start = rng.integers(0, 73 - length)
            hard[k, start:start + length] = rng.integers(0, 2, length)
            q[k, start:start + length] = 0 if "missing" in kind else rng.integers(1, 6, length)
    else:
        raise ValueError(f"unknown kind of confidence {kind!r}")
    return hard, q.astype(np.uint8)


def frame_cells(hard, confidence, cells):
    """Bits and confidences (frames x 72) as frame cells (frames x 96): cells[n] is the cell of bit n;
    cells that hold no channel bit get bit 0, confidence 0."""
    bits, reliability = np.zeros((len(hard), 96), np.uint8), np.zeros((len(hard), 96), np.uint8)
    bits[:, cells] = hard
    reliability[:, cells] = confidence
    return bits, reliability


_SOFT8 = np.array([f"{b}{r:02x}" for b in (0, 1) for r in range(256)])


def soft8_rows(bits, reliability):
    """mbe_quality_eval --soft8 rows: per cell the hard decision and two hex digits of reliability."""
    table = _SOFT8[bits.astype(int) * 256 + reliability.astype(int)]
    return "".join("".join(row) + "\n" for row in table)


def hard_rows(bits):
    """mbe_quality_eval rows of literal binary digits."""
    return "".join("".join("1" if b else "0" for b in row) + "\n" for row in bits)
