#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-2.0-or-later
# Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
"""Gate the decoding of damaged D-STAR and rate-33 frames over simulated radio links.

A baseline and a candidate build of the library decode the same received frames:
DVSI's clean encodings of tv-rc recordings (twelve in the development material,
two in the final one) sent through the links of radio_links.py (bit errors and
8-bit confidences as a receiver produces them).
Every decode is scored against the baseline's decode of the clean bits at full
confidence, undithered and paired, and the limits (LIMITS) of the claim made
with --claim are checked:
  gain           every limit: the candidate improves damaged-frame decoding;
  no-regression  every limit but the fading wins: the candidate leaves it no worse;
  identical      every paired decode of the links and kinds sets the same.
The hard-dstar table, which describes the candidate alone, is checked under every
claim. Exit status: 0 every limit passes, 1 a limit fails (or a value it needs is
missing), 2 a usage or run error (on stderr). A computed value meets a declared
bound within quality_support.BOUND_TOLERANCE, 1e-9 in the metric's unit. A score
that is not a finite number is written as null and fails the limits that need it
as missing. A vector must hold whole frames and at least the frames the run
reads (a longer one is read to that count); a decode and a cached reference must
hold exactly the frames scored. Anything else is a run error, named on stderr.

Sets (the recordings counted as the development material holds them; the final
material scores irstia and mark in both soft sets):
  links       five links, four steady and four fading conditions each, twelve
              recordings, their first 3,000 frames (FRAMES_USED), soft input;
  kinds       the confidences of four links edited to 13 other kinds before
              decoding, four conditions, six recordings, 2,000 frames;
  hard-dstar  hard-decision D-STAR through a bit-level channel, eleven
              conditions, twelve recordings, against a declared table.
The report derives every count of recordings it prints from the material scored.

Seeds: links default_rng(40000 + 997 k + 31 int(2 snr) + doppler), kinds
default_rng(80000 + 997 k + 31 int(2 snr) + doppler) (the edit drawing from the
same generator after the link), hard-dstar default_rng(70000 + 131 k +
int(100 sigma) + 17 fading), with k the recording's index in RECORDINGS (the
held-out ones continuing it: irstia 12, mark 13), snr
in dB, doppler 0 or 10 (Hz), fading 0 or 1. Every decode seeds the library's
noise generator with 1. Extended STOI (pystoi) perturbs its normalisation with
NumPy's global generator: it is seeded before every call from the stream's
identity (stream_seed()), the same for the baseline's and the candidate's score
of a stream. Plain STOI and PESQ draw nothing.

Order on the air (radio_links.send_order()): D-STAR's bits are sent LSB first
within each DV data byte, as D-STAR transmits them. Rate 33's are sent in the
order of DVSI's rate-33 file bytes, MSB first, which is DMR's order of a voice
frame's 72 bits (the importer deinterleaves them with DMR's tables): every
rate-33 link sends a frame's bits in DMR's within-frame order, whatever its
modulation, and adds no order of its own; other air interfaces that carry this
codec order the bits their own way. The links that send three or four frames a
burst score each recording's whole bursts only: the report gives the frames
scored and left out per set and link.

Binaries and inputs: before the first decode the run records the library file
the loader selects for each role and the SHA-256 of both libraries, the
evaluator, the reframer and every vector it reads (vector_files()); after the
last decode it traces the selections again and hashes the files again, and
stops with status 2, naming the role or the file, when any differs. A file or
link changed and put back within one run is not seen, so nothing may rebuild the
libraries or the tools, or replace a vector, while a run is going.

Material: --material development (the default) scores the twelve recordings;
--material final scores the held-out recordings irstia and mark instead, in the
links and kinds sets, once per change set and never for tuning. The fading-wins
limit needs twelve recordings and the hard-dstar table belongs to them, so
neither applies to final. The vectors are fetched with fetch_dvsi_vectors.py and
are never committed. Only aggregate numbers and
work files (in a private directory removed at the end of every run) are written
under --out. Linux only (LD_LIBRARY_PATH). Needs NumPy,
SciPy, pystoi and pesq.
"""

import argparse
import hashlib
import importlib.util
import json
import math
import os
import platform
import shutil
import tempfile
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

# The tool's own modules (radio_links, quality_support, ...) sit beside it; worker processes import them too.
HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
PACKAGES = (("numpy", "NumPy"), ("scipy", "SciPy"), ("pystoi", "pystoi"), ("pesq", "pesq"))
SETS = ("links", "kinds", "hard-dstar")
RECORDINGS = ("dam", "clean", "tambf22a", "tia11", "ucarm15a", "noisy", "p01mirs", "tambf32b", "ucarf15a",
              "fambf22c", "dam20", "damcar")
KIND_RECORDINGS = (0, 2, 3, 4, 5, 6)
# Held out of development: read only by --material final, their indexes continuing RECORDINGS'.
FINAL_RECORDINGS = ((12, "irstia"), (13, "mark"))
MATERIALS = ("development", "final")
NUMBER_WORDS = ("no", "one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten", "eleven",
                "twelve", "thirteen", "fourteen")


def counted(count, noun):
    """`count` `noun`s, the count in words up to fourteen: counted(2, "recording") is "two recordings"."""
    number = NUMBER_WORDS[count] if 0 <= count < len(NUMBER_WORDS) else str(count)
    return f"{number} {noun}{'' if count == 1 else 's'}"


FINAL_NAMES = " and ".join(name for _, name in FINAL_RECORDINGS)
FINAL_NOTE = (f"Material final: the held-out recordings {FINAL_NAMES}, scored once per change set and never used "
              f"for tuning. The fading-wins limit needs the development material's "
              f"{counted(len(RECORDINGS), 'recording')} and is not checked; the hard-dstar set is not run.")
# The kinds of confidence of the kinds set (radio_links.edit_confidences()).
KINDS = ("equal", "nearly equal", "two levels 64/255", "four levels", "quarter scale", "marks 0/255 at 128",
         "marks 0/255 at 180", "marks 0/255 at 200", "parity bits missing", "18 of 72 bits missing",
         "29 of 72 bits missing", "43 of 72 bits missing", "43 of 72 bits faded, 1 to 5")
# The frames each recording contributes, as DVSI's tv-rc files hold them (the same count in dstar/ and
# r33/): (links and hard-dstar: the first 3,000 or the whole file; kinds: the first 2,000, or None where
# the set does not read the recording). A shorter file is a truncated download and stops the run.
FRAMES_USED = {
    "dam": (1275, 1275), "clean": (3000, None), "tambf22a": (2610, 2000), "tia11": (3000, 2000),
    "ucarm15a": (2594, 2000), "noisy": (3000, 2000), "p01mirs": (3000, 2000), "tambf32b": (2581, None),
    "ucarf15a": (2594, None), "fambf22c": (2563, None), "dam20": (1275, None), "damcar": (1275, None),
    "irstia": (3000, 2000), "mark": (922, 922),
}
CLAIMS = ("gain", "no-regression", "identical")
BUILD_NOTE = ("Received frames and scores come from NumPy, SciPy, pystoi and pesq: other builds of them may move "
              "single bits, so numbers compare within one run only.")
STEADY_DB = {"dstar": (8, 7, 6, 5), "4fsk2400-shared": (7, 6, 5, 4), "4fsk4800-shared": (7, 6, 5, 4),
             "4fsk4800-separate": (7, 6, 5, 4), "dqpsk6000": (9, 8, 7, 6)}
FADING_DB = (22, 19, 16, 13)
KIND_STEADY_DB = {"dstar": (6, 5), "4fsk2400-shared": (6, 5), "4fsk4800-separate": (6, 5), "dqpsk6000": (8, 7)}
KIND_FADING_DB = (19, 13)
DOPPLER_HZ = 10
# radio_links.LINKS' frames a burst, here without importing NumPy (the tools test checks they agree).
FRAMES_A_BURST = {"dstar": 1, "4fsk2400-shared": 4, "4fsk4800-shared": 4, "4fsk4800-separate": 3, "dqpsk6000": 4}
DECODER_SEED = 1
FLAG_REPEAT, FLAG_MUTE, FLAG_C0_UNCORRECTABLE = 0x0040, 0x0080, 0x0400
# Hard-decision D-STAR: (fading, sigma) -> bit errors %, STOI, loud wrong frames %, speech frames silenced %.
# Declared with the bits in the order of DVSI's file bytes; with them in air order ten of the eleven
# conditions stay within the limits' tolerances. The eleventh, steady noise at sigma 0.86, lies at the mute
# level, where the share of speech silenced follows which frames the noise falls on: 13 in file order, 9 in
# air order, the value the table holds since.
HARD_TABLE = {
    (0, 0.68): (7.1, 0.85, 0.7, 0), (0, 0.74): (8.8, 0.78, 1.9, 0), (0, 0.80): (10.6, 0.69, 3.1, 0),
    (0, 0.83): (11.4, 0.64, 3.7, 0), (0, 0.86): (12.2, 0.55, 4.1, 9), (0, 0.90): (13.3, 0.39, 1.7, 74),
    (1, 0.35): (5.1, 0.83, 1.8, 0), (1, 0.45): (7.8, 0.73, 3.2, 0), (1, 0.52): (9.6, 0.68, 3.9, 0),
    (1, 0.60): (11.7, 0.62, 5.8, 0), (1, 0.70): (14.2, 0.55, 7.3, 0),
}
HARD_COLUMN = {"stoi": 1, "loud": 2, "silenced": 3}
PAIRED = ("gain", "no-regression")

# The declared limits. Deltas are candidate minus baseline; bounds are in the metric's unit (shares in
# percentage points). "rounding" widens a table limit by the precision the table is printed to. A
# "{recordings}" in what a limit protects is the count its set scores of the material (protects()).
LIMITS = (
    {"id": "links-mean-stoi", "claims": PAIRED, "set": "links", "rule": "mean_drop", "metric": "stoi", "bound": 0.001,
     "protects": "intelligibility of each condition on average (mean STOI of the {recordings})"},
    {"id": "links-mean-estoi", "claims": PAIRED, "set": "links", "rule": "mean_drop", "metric": "estoi", "bound": 0.001,
     "protects": "intelligibility under fluctuating damage on average (mean extended STOI)"},
    {"id": "links-mean-pesq", "claims": PAIRED, "set": "links", "rule": "mean_drop", "metric": "pesq", "bound": 0.01,
     "protects": "quality of each condition on average (mean PESQ)"},
    {"id": "links-each-stoi", "claims": PAIRED, "set": "links", "rule": "each_drop", "metric": "stoi", "bound": 0.006,
     "protects": "every recording, where a mean would hide one that loses intelligibility"},
    {"id": "links-each-estoi", "claims": PAIRED, "set": "links", "rule": "each_drop", "metric": "estoi", "bound": 0.006,
     "protects": "every recording, by extended STOI"},
    {"id": "links-each-pesq", "claims": PAIRED, "set": "links", "rule": "each_drop", "metric": "pesq", "bound": 0.12,
     "protects": "every recording, by PESQ"},
    {"id": "links-fading-wins", "claims": ("gain",), "materials": ("development",), "set": "links", "rule": "wins", "metric": "pesq", "bound": 10, "margin": 0.002,
     "protects": "in fades, where damaged frames come most often, a gain for nearly every recording, not a few"},
    {"id": "links-mean-loud", "claims": PAIRED, "set": "links", "rule": "mean_rise", "metric": "loud", "bound": 0.2,
     "protects": "no more loud wrong frames played (10 dB or more over the reference's frame, and no more than "
                 "10 dB under its speech level) on average"},
    {"id": "links-each-loud", "claims": PAIRED, "set": "links", "rule": "each_rise", "metric": "loud", "bound": 0.8,
     "protects": "no recording with many more loud wrong frames"},
    {"id": "kinds-mean-pesq", "claims": PAIRED, "set": "kinds", "rule": "kind_mean_drop", "metric": "pesq", "bound": 0.03,
     "protects": "callers whose confidences are equal, coarse, scaled, erasure marks or missing: quality per link"},
    {"id": "kinds-mean-stoi", "claims": PAIRED, "set": "kinds", "rule": "kind_mean_drop", "metric": "stoi", "bound": 0.002,
     "protects": "those callers: intelligibility per link"},
    {"id": "kinds-condition-pesq", "claims": PAIRED, "set": "kinds", "rule": "condition_drop", "metric": "pesq", "bound": 0.20,
     "protects": "those callers in any one condition: quality"},
    {"id": "kinds-condition-stoi", "claims": PAIRED, "set": "kinds", "rule": "condition_drop", "metric": "stoi", "bound": 0.02,
     "protects": "those callers in any one condition: intelligibility"},
    {"id": "hard-dstar-stoi", "claims": CLAIMS, "set": "hard-dstar", "rule": "table", "metric": "stoi", "bound": 0.02,
     "rounding": 0.005, "protects": "hard-decision D-STAR's intelligibility as declared (HARD_TABLE)"},
    {"id": "hard-dstar-loud", "claims": CLAIMS, "set": "hard-dstar", "rule": "table", "metric": "loud", "bound": 0.5,
     "rounding": 0.05, "protects": "hard-decision D-STAR's loud wrong frames as declared"},
    {"id": "hard-dstar-silenced", "claims": CLAIMS, "set": "hard-dstar", "rule": "table", "metric": "silenced", "bound": 0.5,
     "rounding": 0.5, "protects": "hard-decision D-STAR's mutes of speech as declared (no new silenced speech)"},
    {"id": "links-identical", "claims": ("identical",), "set": "links", "rule": "identical", "metric": None,
     "bound": 0, "protects": "a change that claims to leave damaged-frame decoding alone: no decode differs"},
    {"id": "kinds-identical", "claims": ("identical",), "set": "kinds", "rule": "identical", "metric": None,
     "bound": 0, "protects": "the same for every kind of confidence"},
)


# --------------------------------------------------------------------------------------------
# What runs


def seed(task):
    k = task["index"]
    if task["set"] == "hard-dstar":
        return 70000 + 131 * k + int(task["sigma"] * 100) + 17 * task["fading"]
    base = 40000 if task["set"] == "links" else 80000
    return base + 997 * k + 31 * int(task["snr"] * 2) + DOPPLER_HZ * task["fading"]


def _conditions(steady, fading, unit):
    return [(0, value, f"steady {value:g} {unit}") for value in steady] + [
        (1, value, f"fading {value:g} {unit}") for value in fading]


def recordings(set_, material):
    """(index, name) of the recordings `set_` reads from `material`."""
    if material == "final":
        if set_ == "hard-dstar":
            raise ValueError("the hard-dstar set runs on the development material only")
        return FINAL_RECORDINGS
    indexes = KIND_RECORDINGS if set_ == "kinds" else range(len(RECORDINGS))
    return tuple((k, RECORDINGS[k]) for k in indexes)


def protects(limit, material):
    """What `limit` protects, with the count of recordings its set scores of `material`."""
    text = limit["protects"]
    if "{recordings}" not in text:
        return text
    return text.format(recordings=counted(len(recordings(limit["set"], material)), "recording"))


def plan(sets, material="development"):
    """Every task of `sets`: one stream (links, hard-dstar) or one received stream and all its kinds."""
    tasks = []
    if "links" in sets:
        for link, steady in STEADY_DB.items():
            for fading, snr, label in _conditions(steady, FADING_DB, "dB"):
                tasks += [dict(set="links", link=link, condition=label, fading=fading, snr=snr, index=k,
                               recording=name) for k, name in recordings("links", material)]
    if "kinds" in sets:
        for link, steady in KIND_STEADY_DB.items():
            for fading, snr, label in _conditions(steady, KIND_FADING_DB, "dB"):
                tasks += [dict(set="kinds", link=link, condition=label, fading=fading, snr=snr, index=k,
                               recording=name) for k, name in recordings("kinds", material)]
    if "hard-dstar" in sets:
        steady = [s for (f, s) in HARD_TABLE if not f]
        fading = [s for (f, s) in HARD_TABLE if f]
        for fade, sigma, label in _conditions(steady, fading, "sigma"):
            tasks += [dict(set="hard-dstar", link="dstar", condition=label, fading=fade, sigma=sigma, index=k,
                           recording=name) for k, name in recordings("hard-dstar", material)]
    return tasks


def expected_scopes(sets, material="development"):
    """(set, link, kind, condition) -> the recordings each scope must hold, whether it is fading and, for
    hard-dstar, its sigma."""
    scopes = {}
    for task in plan(sets, material):
        for kind in (KINDS if task["set"] == "kinds" else (None,)):
            key = (task["set"], task["link"], kind, task["condition"])
            entry = scopes.setdefault(key, {"recordings": [], "fading": task["fading"], "value": task.get("sigma")})
            entry["recordings"].append(task["recording"])
    return scopes


# --------------------------------------------------------------------------------------------
# Running the evaluator


def evaluator_environment(libdir):
    environment = dict(os.environ)
    environment.pop("LD_TRACE_LOADED_OBJECTS", None)
    environment["LD_LIBRARY_PATH"] = str(libdir)
    return environment


def check_library(evaluator, libdir, role):
    """The evaluator run with LD_LIBRARY_PATH=libdir must load libdir's libmbe-neo and no other."""
    from quality_support import trace_libraries

    result, loaded = trace_libraries(evaluator, libdir)
    if result.returncode:
        raise RuntimeError(f"{role}: loader tracing failed: {result.stderr.strip()}")
    mbe = [(name, path) for name, path in loaded if Path(name or path).name.startswith("libmbe")]
    if len(mbe) != 1 or not mbe[0][0] or not mbe[0][0].startswith("libmbe-neo.so"):
        raise RuntimeError(f"{role}: expected one libmbe-neo, the loader selected {mbe}")
    expected = Path(libdir) / mbe[0][0]
    if not expected.is_file() or not os.path.samefile(mbe[0][1], expected):
        raise RuntimeError(f"{role}: the loader selected {mbe[0][1]}, not {expected}")
    return str(expected.resolve())


def decode(context, role, codec, rows, stem, soft, frames):
    """Decode a frame file of `frames` rows with the `role` library: int16 samples (frames x 160), flags and
    parameter bits. A decode of another number of frames is an error."""
    from quality_audio import read_pcm

    wav, params = stem.with_suffix(".wav"), stem.with_suffix(".jsonl")
    command = [context["evaluator"], "--codec", codec, "--frames", rows, "--out", wav, "--params", params,
               "--seed", str(DECODER_SEED)] + (["--soft8"] if soft else [])
    result = subprocess.run([str(part) for part in command], env=evaluator_environment(context["libs"][role]),
                            capture_output=True, text=True, check=False)
    if result.returncode:
        raise RuntimeError(f"{role} decode of {rows} failed ({result.returncode}): {result.stderr.strip()}")
    records = [json.loads(line) for line in params.read_text().splitlines()]
    samples = read_pcm(wav)
    wav.unlink()
    params.unlink()
    if len(records) != frames or len(samples) != 160 * frames:
        raise RuntimeError(f"{role} decode of {rows}: {len(records)} frames and {len(samples)} samples for "
                           f"{frames} frames sent")
    return {"pcm": samples.reshape(-1, 160), "flags": [r["flags"] for r in records],
            "bits": [r["bits"] for r in records]}


def file_cells(reframer, codec, work):
    """The frame cell of each MSB-first bit of a 9-byte DVSI frame, from the repository's own importer
    (mbe_quality_reframe --from-dvsi): 72 frames, each with one bit set."""
    probe, rows = work / f"probe-{codec}.bit", work / f"probe-{codec}.txt"
    probe.write_bytes(b"".join(bytes(0x80 >> (n & 7) if i == n >> 3 else 0 for i in range(9)) for n in range(72)))
    subprocess.run([str(reframer), "--codec", codec, "--from-dvsi", str(probe), "--out", str(rows)],
                   capture_output=True, check=True)
    cells = []
    for row in rows.read_text().splitlines():
        ones = [i for i, c in enumerate(row) if c == "1"]
        if len(row) != 96 or len(ones) != 1:
            raise RuntimeError(f"{codec}: the importer does not map one file bit to one cell")
        cells.append(ones[0])
    probe.unlink()
    rows.unlink()
    if len(cells) != 72 or len(set(cells)) != 72:
        raise RuntimeError(f"{codec}: the importer's cells are not a permutation of 72 file bits")
    return cells


def frames_used(set_, recording):
    return FRAMES_USED[recording][1 if set_ == "kinds" else 0]


def load_bits(context, directory, codec, recording, frames):
    """The first `frames` frames of a vector, each frame's 72 bits in the order the link sends them. A file
    with a partial frame or fewer than `frames` frames (changed after the arguments were checked) is an
    error naming it."""
    import numpy as np
    import radio_links as rl

    path = context["vectors"] / directory / f"{recording}.bit"
    raw = np.fromfile(path, dtype=np.uint8)
    if len(raw) % 9 or len(raw) // 9 < frames:
        raise RuntimeError(f"{path}: {len(raw)} bytes; it must hold whole 9-byte frames, at least the {frames} "
                           "the run reads")
    return np.unpackbits(raw[:9 * frames]).reshape(-1, 72)[:, rl.send_order(codec)]


def sent_cells(reframer, codec, work):
    """The frame cell of each bit in the order the link sends them (file_cells() in send_order())."""
    import radio_links as rl

    cells = file_cells(reframer, codec, work)
    return [cells[n] for n in rl.send_order(codec)]


def stream_seed(record):
    """The seed of a stream's extended-STOI scores, from its identity (set, link, kind, condition,
    recording): the same for both libraries' scores, another for every other stream."""
    identity = "/".join(str(record.get(key)) for key in ("set", "link", "kind", "condition", "recording"))
    return int.from_bytes(hashlib.sha256(identity.encode()).digest()[:4], "little")


# --------------------------------------------------------------------------------------------
# Scoring


def frame_levels(frames):
    import numpy as np

    return 10 * np.log10((frames.astype(float) ** 2).mean(1) + 1e-3)


def longest_run(flags):
    best = run = 0
    for flag in flags:
        run = run + 1 if flag else 0
        best = max(best, run)
    return best


def frame_counts(reference, decoded):
    """Shares (%) of the frames: played (neither repeated, reported C0-uncorrectable nor muted) with a C0
    word other than the reference's; and with both words the reference's but repeated or reported
    C0-uncorrectable where the reference's frame was not."""
    lost = FLAG_REPEAT | FLAG_C0_UNCORRECTABLE
    count = len(decoded["flags"])
    wrong_played = sum(a[:12] != b[:12] and not f & (lost | FLAG_MUTE)
                       for a, b, f in zip(decoded["bits"], reference["bits"], decoded["flags"]))
    right_lost = sum(a[:24] == b[:24] and bool(f & lost) and not g & lost
                     for a, b, f, g in zip(decoded["bits"], reference["bits"], decoded["flags"], reference["flags"]))
    return {"wrong_c0": 100 * wrong_played / count, "right_repeated": 100 * right_lost / count}


def score(reference, decoded, with_pesq, estoi_seed):
    """Scores of `decoded` against `reference` (int16 samples, frames x 160) and their frame decisions.
    NumPy's global generator is seeded with estoi_seed just before extended STOI, which draws from it."""
    import numpy as np
    from pesq import pesq
    from pystoi import stoi

    pcm = decoded["pcm"]
    gain = 20000.0 / np.abs(reference["pcm"]).max()
    x, z = reference["pcm"].ravel() * gain, pcm.ravel() * gain
    ref_levels, dec_levels = frame_levels(reference["pcm"] * gain), frame_levels(pcm * gain)
    speech = 10 * np.log10((10 ** (ref_levels[ref_levels > ref_levels.max() - 30] / 10)).mean())
    loud = (dec_levels >= ref_levels + 10) & (dec_levels >= speech - 10)
    talking = ref_levels > speech - 20
    plain = float(stoi(x, z, 8000, extended=False))
    np.random.seed(estoi_seed)
    out = {"stoi": plain, "estoi": float(stoi(x, z, 8000, extended=True)),
           "pesq": None, "loud": 100 * float(loud.mean()), "loud_run": longest_run(loud),
           "silenced": 100 * float((np.abs(pcm).max(1) <= 2)[talking].mean())}
    if with_pesq:
        windows = [s for s in range(0, len(x) - 63999, 64000) if np.sqrt((x[s:s + 64000] ** 2).mean()) > 100]
        if not windows:
            raise RuntimeError("no 8-second window with speech to score with PESQ")
        out["pesq"] = float(np.mean([
            pesq(8000, np.rint(x[s:s + 64000]).astype(np.int16),
                 np.clip(np.rint(z[s:s + 64000]), -32768, 32767).astype(np.int16), "nb") for s in windows]))
    out.update(frame_counts(reference, decoded))
    return out


# --------------------------------------------------------------------------------------------
# One task


def reference_decode(context, codec, recording, bits, hard, work):
    """The baseline's decode of the clean bits (at full confidence for soft sets), cached per stream. A cached
    decode of another number of frames than `bits` holds is an error naming the cache file."""
    import numpy as np
    import radio_links as rl

    key = f"ref-{codec}-{recording}-{len(bits)}-{'hard' if hard else 'soft'}"
    cache = context["work"] / "references" / f"{key}.npz"
    if cache.is_file():
        with np.load(cache) as stored:
            result = {"pcm": stored["pcm"], "flags": list(stored["flags"]), "bits": list(stored["bits"])}
        if result["pcm"].shape != (len(bits), 160) or len(result["flags"]) != len(bits) \
                or len(result["bits"]) != len(bits):
            raise RuntimeError(f"{cache}: a cached decode of {result['pcm'].shape[0]} frames for {len(bits)}")
        return result
    rows = work / f"{key}.rows"
    cell_bits, cell_rel = rl.frame_cells(bits, np.full(bits.shape, 255, np.uint8), context["cells"][codec])
    rows.write_text(rl.hard_rows(cell_bits) if hard else rl.soft8_rows(cell_bits, cell_rel))
    result = decode(context, "baseline", codec, rows, work / key, not hard, len(bits))
    rows.unlink()
    temporary = cache.with_suffix(f".{os.getpid()}.npz")
    np.savez(temporary, pcm=result["pcm"], flags=np.array(result["flags"]), bits=np.array(result["bits"]))
    os.replace(temporary, cache)
    return result


def score_received(context, codec, reference, cell_bits, cell_rel, hard, work, tag, estoi_seed):
    import radio_links as rl

    import numpy as np

    rows = work / f"{tag}.rows"
    rows.write_text(rl.hard_rows(cell_bits) if hard else rl.soft8_rows(cell_bits, cell_rel))
    decoded = {role: decode(context, role, codec, rows, work / f"{tag}-{role}", not hard, len(cell_bits))
               for role in ("baseline", "candidate")}
    rows.unlink()
    out = {"baseline": score(reference, decoded["baseline"], not hard, estoi_seed)}
    same = (np.array_equal(decoded["baseline"]["pcm"], decoded["candidate"]["pcm"])
            and decoded["baseline"]["flags"] == decoded["candidate"]["flags"]
            and decoded["baseline"]["bits"] == decoded["candidate"]["bits"])
    # Identical decodes share one score (the same seed would give the same; this saves the time).
    out["candidate"] = dict(out["baseline"]) if same else score(reference, decoded["candidate"], not hard, estoi_seed)
    out["identical"] = same
    return out


def run_task(context, task):
    """Received frames of one task, decoded by both libraries and scored; one record per stream."""
    import numpy as np
    import radio_links as rl

    _, directory, codec, group, _ = rl.LINKS[task["link"]]
    bits = load_bits(context, directory, codec, task["recording"], frames_used(task["set"], task["recording"]))
    bits = bits[:len(bits) // group * group]
    work = context["work"] / f"{os.getpid()}"
    work.mkdir(exist_ok=True)
    hard = task["set"] == "hard-dstar"
    reference = reference_decode(context, codec, task["recording"], bits, hard, work)
    rng = np.random.default_rng(seed(task))
    base = {key: task[key] for key in ("set", "link", "condition", "fading", "recording")}
    if hard:
        received = rl.hard_channel(bits, task["sigma"], task["fading"], rng)
        cell_bits, _ = rl.frame_cells(received, np.zeros(bits.shape, np.uint8), context["cells"][codec])
        scores = score_received(context, codec, reference, cell_bits, None, True, work, "hard", stream_seed(base))
        return [dict(base, bit_errors=100 * float((received != bits).mean()), **scores)]
    received, confidence = rl.transmit(task["link"], bits, task["snr"], DOPPLER_HZ * task["fading"], rng)
    link_errors = 100 * float((received != bits).mean())
    if task["set"] == "links":
        cell_bits, cell_rel = rl.frame_cells(received, confidence, context["cells"][codec])
        scores = score_received(context, codec, reference, cell_bits, cell_rel, False, work, "links",
                                stream_seed(base))
        return [dict(base, bit_errors=link_errors, **scores)]
    records, state = [], rng.bit_generator.state
    cell_map = np.full(96, -1)
    cell_map[context["cells"][codec]] = np.arange(72)
    for kind in KINDS:
        rng.bit_generator.state = state  # every kind edits the same reception with the same draws
        edited, edited_q = rl.edit_confidences(received, confidence, kind, codec, cell_map.reshape(4, 24), rng)
        cell_bits, cell_rel = rl.frame_cells(edited, edited_q, context["cells"][codec])
        record = dict(base, kind=kind)
        scores = score_received(context, codec, reference, cell_bits, cell_rel, False, work, "kinds",
                                stream_seed(record))
        # bit_errors: what the decoder was given, after the edit; link_bit_errors: the link's own.
        records.append(dict(record, bit_errors=100 * float((edited != bits).mean()), link_bit_errors=link_errors,
                            **scores))
    return records


def _worker(arguments):
    context, task = arguments
    return run_task(context, task)


# --------------------------------------------------------------------------------------------
# Limits


def _value(record, role, metric):
    value = record.get(role, {}).get(metric) if isinstance(record.get(role), dict) else None
    return value if isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value) else None


def _scope_values(records, recordings, fn):
    """fn(record) for every expected recording of a scope, or None if one is missing or has no value."""
    values = []
    for recording in recordings:
        record = records.get(recording)
        value = fn(record) if record is not None else None
        if value is None:
            return None
        values.append(value)
    return values


def evaluate_limits(results, sets, claim, material="development"):
    """Each limit of `claim` and `sets` per scope: rows {id, scope, value, status (PASS, FAIL or ERROR),
    ...}. A scope with a recording missing, or a value missing, is an ERROR. A value meets its bound within
    quality_support.BOUND_TOLERANCE (within_bound()). A stream scored twice (two records of one set, link,
    kind, condition and recording) raises ValueError: no order of the records may decide a limit."""
    from quality_support import within_bound

    if claim not in CLAIMS:
        raise ValueError(f"unknown claim {claim!r}")
    scopes = expected_scopes(sets, material)
    found = {}
    for record in results:
        key = (record.get("set"), record.get("link"), record.get("kind"), record.get("condition"))
        if record.get("recording") in found.setdefault(key, {}):
            stream = ", ".join(str(part) for part in key + (record.get("recording"),) if part is not None)
            raise ValueError(f"a stream was scored twice: {stream}")
        found[key][record.get("recording")] = record
    rows = []
    for limit in LIMITS:
        if limit["set"] not in sets or claim not in limit["claims"] or material not in limit.get("materials",
                                                                                                    MATERIALS):
            continue
        metric, bound = limit["metric"], limit["bound"]

        def delta(record):
            a, b = _value(record, "candidate", metric), _value(record, "baseline", metric)
            return None if a is None or b is None else a - b

        def add(scope, value, ok, **extra):
            status = "ERROR" if value is None else ("PASS" if ok else "FAIL")
            rows.append(dict(id=limit["id"], scope=scope, value=value, bound=bound, status=status,
                             protects=protects(limit, material), **extra))

        own = {key: entry for key, entry in scopes.items() if key[0] == limit["set"]}
        if limit["rule"] in ("mean_drop", "each_drop", "mean_rise", "each_rise", "wins", "condition_drop"):
            for key, entry in own.items():
                if limit["rule"] == "wins" and not entry["fading"]:
                    continue
                scope = " / ".join(part for part in key[1:] if part is not None)
                deltas = _scope_values(found.get(key, {}), entry["recordings"], delta)
                if deltas is None:
                    add(scope, None, False)
                elif limit["rule"] in ("mean_drop", "condition_drop"):
                    add(scope, sum(deltas) / len(deltas), within_bound(-sum(deltas) / len(deltas), bound))
                elif limit["rule"] == "each_drop":
                    add(scope, min(deltas), within_bound(-min(deltas), bound))
                elif limit["rule"] == "mean_rise":
                    add(scope, sum(deltas) / len(deltas), within_bound(sum(deltas) / len(deltas), bound))
                elif limit["rule"] == "each_rise":
                    add(scope, max(deltas), within_bound(max(deltas), bound))
                else:
                    # A win is a gain beyond the margin; the count of wins meets its bound as a count.
                    wins = sum(not within_bound(d, limit["margin"]) for d in deltas)
                    add(scope, wins, wins >= bound)
        elif limit["rule"] == "kind_mean_drop":
            groups = {}
            for key, entry in own.items():
                groups.setdefault((key[1], key[2]), []).append((key, entry))
            for (link, kind), members in groups.items():
                means = []
                for key, entry in members:
                    deltas = _scope_values(found.get(key, {}), entry["recordings"], delta)
                    means.append(None if deltas is None else sum(deltas) / len(deltas))
                value = None if None in means else sum(means) / len(means)
                add(f"{link} / {kind}", value, value is not None and within_bound(-value, bound))
        elif limit["rule"] == "identical":
            # The number of streams whose two decodes differ (PCM, flags or parameter bits).
            flags = []
            for key, entry in own.items():
                flags += _scope_values(found.get(key, {}), entry["recordings"],
                                       lambda record: record.get("identical")
                                       if isinstance(record.get("identical"), bool) else None) or [None]
            value = None if None in flags else sum(not same for same in flags)
            add(f"{limit['set']}: streams whose decodes differ", value, value == 0)
        elif limit["rule"] == "table":
            for key, entry in own.items():
                expected = HARD_TABLE[(entry["fading"], entry["value"])][HARD_COLUMN[metric]]
                values = _scope_values(found.get(key, {}), entry["recordings"],
                                       lambda record: _value(record, "candidate", metric))
                value = None if values is None else sum(values) / len(values)
                tolerance = bound + limit["rounding"]
                add(key[3], value, value is not None and within_bound(abs(value - expected), tolerance),
                    expected=expected, tolerance=tolerance)
        else:
            raise ValueError(f"unknown limit rule {limit['rule']!r}")
    return rows


# --------------------------------------------------------------------------------------------
# Report


def _mean(records, role, metric):
    values = [_value(record, role, metric) for record in records]
    return None if not values or None in values else sum(values) / len(values)


def _cell(value, digits):
    """A value as printed; "n/a" for a missing one, so that a cell holding several values keeps their places
    (hard-decision rows carry no PESQ); a nonfinite one is missing too."""
    return "n/a" if value is None or not math.isfinite(value) else f"{value:.{digits}f}"


def kinds_caption(material):
    """The kinds table's caption: the conditions of each link and the recordings it averages over."""
    conditions = {}
    for task in plan(("kinds",), material):
        conditions.setdefault(task["link"], set()).add(task["condition"])
    counts = {len(names) for names in conditions.values()}
    over = counted(counts.pop(), "condition") if len(counts) == 1 else "conditions"
    return f"Kinds: means over each link's {over} and {counted(len(recordings('kinds', material)), 'recording')}."


def markdown(results, rows, sets, meta):
    """The report: the claim, the libraries and packages, the per-condition means and the limits."""
    material = meta.get("material", "development")
    lines = [f"Claim: {meta['claim']}. Material: {material}. Sets: {', '.join(sets)}.", ""]
    if material == "final":
        lines += [FINAL_NOTE, ""]
    lines += [f"- {role} library: {entry['path']} (SHA-256 {entry['sha256']})"
              for role, entry in meta["libraries"].items()]
    lines += ["- packages: " + ", ".join(f"{name} {version}" for name, version in meta["packages"].items()),
              f"- {BUILD_NOTE}", ""]
    groups = {}
    for record in results:
        groups.setdefault((record["set"], record["link"], record.get("kind"), record["condition"]), []).append(record)
    if "links" in sets or "hard-dstar" in sets:
        caption = ("Per condition, means over the recordings. Bit errors: of the bits the decoders were given. "
                   "Loud: frames 10 dB or more over the reference's and no more than 10 dB under its speech level. "
                   "Silenced: speech frames (within 20 dB of the speech level) decoded with a peak of 2 or less. "
                   "C0 wrong, played: frames neither repeated, reported C0-uncorrectable nor muted whose C0 word is "
                   "not the reference's. Right, lost: frames whose two words are the reference's but repeated or "
                   "reported C0-uncorrectable where the reference's are not. Each as baseline / candidate.")
        header = ("| Set | Link | Condition | Bit errors % | Baseline STOI ESTOI PESQ loud % silenced % | "
                  "Candidate STOI ESTOI PESQ loud % silenced % | C0 wrong, played % | Right, lost % |")
        lines += [caption, "", header, "|---|---|---|---|---|---|---|---|"]
        for (set_, link, kind, condition), records in groups.items():
            if kind is not None:
                continue
            cells = []
            for role in ("baseline", "candidate"):
                cells.append(" ".join(_cell(_mean(records, role, m), d) for m, d in (
                    ("stoi", 3), ("estoi", 3), ("pesq", 2), ("loud", 1), ("silenced", 1))))
            info = [" / ".join(_cell(_mean(records, role, m), 1) for role in ("baseline", "candidate"))
                    for m in ("wrong_c0", "right_repeated")]
            ber = sum(record["bit_errors"] for record in records) / len(records)
            lines.append(f"| {set_} | {link} | {condition} | {_cell(ber, 1)} | {cells[0]} | {cells[1]} | "
                         f"{info[0]} | {info[1]} |")
        lines.append("")
    if "kinds" in sets:
        lines += [kinds_caption(material), "",
                  "| Kind | Link | Baseline PESQ STOI | Candidate - baseline PESQ STOI |", "|---|---|---|---|"]
        merged = {}
        for (set_, link, kind, condition), records in groups.items():
            if kind is not None:
                merged.setdefault((kind, link), []).extend(records)
        for (kind, link), records in merged.items():
            base = [_mean(records, "baseline", m) for m in ("pesq", "stoi")]
            cand = [_mean(records, "candidate", m) for m in ("pesq", "stoi")]
            delta = [None if a is None or b is None else a - b for a, b in zip(cand, base)]
            lines.append(f"| {kind} | {link} | {_cell(base[0], 2)} {_cell(base[1], 3)} | "
                         f"{_cell(delta[0], 3)} {_cell(delta[1], 4)} |")
        lines.append("")
    if meta.get("frames"):
        caption = ("Frames per set and link: the links that send several frames a burst score whole bursts of "
                   "each recording.")
        lines += [caption, "", "| Set | Link | Read | Scored | Left out |", "|---|---|---|---|---|"]
        lines += [f"| {r['set']} | {r['link']} | {r['frames_read']} | {r['frames_scored']} | {r['frames_left_out']} |"
                  for r in meta["frames"]]
        lines.append("")
    lines += ["| Limit | Scope | Value | Bound | Status |", "|---|---|---|---|---|"]
    for row in rows:
        bound = f"{row['expected']} +- {row['tolerance']:g}" if "expected" in row else f"{row['bound']:g}"
        value = "missing" if row["value"] is None else f"{row['value']:.4g}"
        lines.append(f"| {row['id']} | {row['scope']} | {value} | {bound} | {row['status']} |")
    lines += ["", "Limits and what each protects:", ""]
    lines += [f"- {limit['id']}: {protects(limit, material)}" for limit in LIMITS
              if limit["set"] in sets and meta["claim"] in limit["claims"]
              and material in limit.get("materials", MATERIALS)]
    return "\n".join(lines) + "\n"


def file_sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def file_identities(paths):
    """SHA-256 of each file the run executes, loads or reads, by absolute path (a link is hashed through, so a
    link repointed reads as a changed file)."""
    return {str(Path(path).absolute()): file_sha256(path) for path in paths}


def check_selections(evaluator, libs, loaded):
    """Trace the loader's choice for each role again (check_library()) and raise RuntimeError naming the role
    and both files when it is not the file `loaded` recorded: a library link repointed during the run."""
    for role, libdir in libs.items():
        now = check_library(evaluator, libdir, role)
        if now != loaded[role]:
            raise RuntimeError(f"{role}: the loader selected {loaded[role]} before the first decode and {now} "
                               "after the last")


def check_unchanged(before):
    """Raise RuntimeError naming every file of `before` (file_identities()) whose content is no longer what it
    was: results decoded by two builds of a binary, or from two versions of a vector, must not be reported
    under one hash."""
    changed = []
    for path, sha256 in before.items():
        try:
            now = file_sha256(path)
        except OSError as error:
            now = f"unreadable ({error.strerror})"
        if now != sha256:
            changed.append(f"{path} (SHA-256 {sha256} before the first decode, {now} after the last)")
    if changed:
        raise RuntimeError("changed during the run, so its results may come from different binaries or inputs: "
                           + "; ".join(changed))


# --------------------------------------------------------------------------------------------
# Command line


def package_versions():
    """Installed versions of PACKAGES (importlib.metadata, Python 3.8 on; "unknown" before)."""
    try:
        from importlib import metadata
    except ImportError:
        return {module: "unknown" for module, _ in PACKAGES}
    return {module: metadata.version(module) for module, _ in PACKAGES}


def frames_scored(sets, material="development"):
    """Per set and link: the frames read from the recordings and the frames scored, whole bursts of the
    link's frames a burst (radio_links.LINKS) of each recording; the rest are left out."""
    groups = FRAMES_A_BURST
    links = {"links": STEADY_DB, "kinds": KIND_STEADY_DB, "hard-dstar": {"dstar": None}}
    rows = []
    for set_ in sets:
        counts = [frames_used(set_, name) for _, name in recordings(set_, material)]
        for link in links[set_]:
            scored = sum(n // groups[link] * groups[link] for n in counts)
            rows.append({"set": set_, "link": link, "frames_read": sum(counts), "frames_scored": scored,
                         "frames_left_out": sum(counts) - scored})
    return rows


def missing_packages():
    return [name for module, name in PACKAGES if importlib.util.find_spec(module) is None]


def vector_files(vectors, sets, material="development"):
    """The .bit files `sets` read from `material`, each with the frames the run takes from it; the held-out
    recordings are among them only for the final material."""
    needed = {}
    for set_ in sets:
        directories = ("dstar",) if set_ == "hard-dstar" else ("dstar", "r33")
        for directory in directories:
            for _, name in recordings(set_, material):
                needed[(directory, name)] = max(needed.get((directory, name), 0), frames_used(set_, name))
    return [(vectors / directory / f"{name}.bit", count) for (directory, name), count in sorted(needed.items())]


def vector_problems(vectors, sets, material="development"):
    """Missing and truncated vector files, as messages."""
    missing, short = [], []
    for path, count in vector_files(vectors, sets, material):
        if not path.is_file():
            missing.append(str(path))
        elif path.stat().st_size // 9 < count or path.stat().st_size % 9:
            short.append(f"{path} ({path.stat().st_size / 9:g} frames, the run reads {count})")
    problems = []
    if missing:
        problems.append("missing DVSI vectors (fetch them with tools/quality/fetch_dvsi_vectors.py): "
                        + ", ".join(missing))
    if short:
        problems.append("truncated DVSI vectors (fetch them again): " + ", ".join(short))
    return problems


def parse_arguments(argv):
    parser = argparse.ArgumentParser(description="Gate damaged-frame decoding over simulated radio links.")
    parser.add_argument("--vectors", type=Path, required=True, help="directory holding tv-rc/ from fetch_dvsi_vectors")
    parser.add_argument("--tools", type=Path, required=True,
                        help="build directory with mbe_quality_eval, mbe_quality_reframe and the candidate library")
    parser.add_argument("--baseline-lib", type=Path, required=True, help="directory holding the baseline libmbe-neo")
    parser.add_argument("--out", type=Path, required=True, help="work and report directory")
    parser.add_argument("--sets", help=f"comma list of {', '.join(SETS)} (default all; links,kinds for final)")
    parser.add_argument("--jobs", type=int, default=os.cpu_count() or 1, help="parallel streams")
    parser.add_argument("--material", default="development", choices=MATERIALS,
                        help=f"development: the {counted(len(RECORDINGS), 'recording')}; final: the held-out "
                             f"{FINAL_NAMES}, scored once per change set (links and kinds only)")
    parser.add_argument("--claim", required=True, choices=CLAIMS,
                        help="what the candidate claims: gain (every limit), no-regression (every limit but the "
                             "fading wins) or identical (every paired decode the same)")
    args = parser.parse_args(argv)
    final = args.material == "final"
    sets = args.sets.split(",") if args.sets is not None else (["links", "kinds"] if final else list(SETS))
    if not sets or any(s not in SETS for s in sets) or len(set(sets)) != len(sets):
        parser.error(f"--sets takes a comma list of distinct names from {', '.join(SETS)}")
    if final and "hard-dstar" in sets:
        parser.error("--material final runs the links and kinds sets only (the hard-dstar table belongs to the "
                     "development recordings)")
    args.sets = tuple(s for s in SETS if s in sets)
    if args.jobs < 1:
        parser.error("--jobs must be at least 1")
    if platform.system() != "Linux":
        parser.error("this tool requires Linux (LD_LIBRARY_PATH selects the library)")
    if os.environ.get("LD_PRELOAD"):
        parser.error("LD_PRELOAD must be unset for controlled library selection")
    vectors = args.vectors / "tv-rc" if (args.vectors / "tv-rc").is_dir() else args.vectors
    problems = vector_problems(vectors, args.sets, args.material)
    if problems:
        parser.error("; ".join(problems))
    args.vectors = vectors.resolve()
    for name in ("mbe_quality_eval", "mbe_quality_reframe"):
        path = args.tools / name
        if not path.is_file() or not os.access(path, os.X_OK):
            parser.error(f"missing executable {path}")
    for directory in (args.tools, args.baseline_lib):
        if not directory.is_dir() or ":" in str(directory.resolve()):
            parser.error(f"{directory}: expected a library directory without ':' in its path")
    lacking = missing_packages()
    if lacking:
        parser.error(f"needs NumPy, SciPy, pystoi and pesq (pip install numpy scipy pystoi pesq); missing: "
                     f"{', '.join(lacking)}")
    return args


def write_private(path, data):
    """Write a file the tool leaves in --out (text or bytes) readable by its owner alone, whether or not one was
    there: a new owner-only file (mkstemp) beside it is written, then put in its place, so the content is
    never readable by others and an old file's mode is not kept."""
    path = Path(path)
    descriptor, temporary = tempfile.mkstemp(prefix=f".{path.name}.", dir=str(path.parent))
    try:
        with os.fdopen(descriptor, "wb") as stream:
            stream.write(data.encode("utf-8") if isinstance(data, str) else data)
        os.replace(temporary, str(path))
    except BaseException:
        if os.path.exists(temporary):
            os.unlink(temporary)
        raise


def finite_only(value):
    """`value` with every nonfinite float replaced by None, through dicts, lists and tuples: a measurement that
    is not a number is written as null, and the report stays JSON."""
    if isinstance(value, float) and not math.isfinite(value):
        return None
    if isinstance(value, dict):
        return {key: finite_only(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [finite_only(item) for item in value]
    return value


def finish(out, results, sets, meta):
    """Evaluate the limits of meta["claim"], write link_gates.json and link_gates.md; 0 if all pass, else 1."""
    rows = evaluate_limits(results, sets, meta["claim"], meta.get("material", "development"))
    passed = all(row["status"] == "PASS" for row in rows)
    final = meta.get("material") == "final"
    report = dict(schema_version=1, sets=list(sets), decoder_seed=DECODER_SEED, note=BUILD_NOTE,
                  material_note=FINAL_NOTE if final else None, **meta,
                  limits=rows, passed=passed, streams=results)
    write_private(out / "link_gates.json", json.dumps(finite_only(report), indent=1, allow_nan=False) + "\n")
    text = markdown(results, rows, sets, meta) + f"\n{'PASS' if passed else 'FAIL'} in {meta['wall_seconds']} s\n"
    write_private(out / "link_gates.md", text)
    print(text)
    return 0 if passed else 1


def run(args):
    """Decode and score every stream of args.sets with both libraries; the exit status of finish(). The work
    directory is this run's own, private, and removed whatever happens."""
    from reference_provenance import retain_dataset

    started = time.monotonic()
    args.out.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix="link-gates-work-", dir=args.out.resolve()))
    try:
        (work / "references").mkdir()
        evaluator = (args.tools / "mbe_quality_eval").resolve()
        libs = {"baseline": args.baseline_lib.resolve(), "candidate": args.tools.resolve()}
        loaded = {role: check_library(evaluator, libdir, role) for role, libdir in libs.items()}
        reframer = (args.tools / "mbe_quality_reframe").resolve()
        # What the run executes, loads or reads, before the reframer's first call and the first decode; taken
        # again after the last decode, and the run fails if any differs.
        vectors = [path for path, _ in vector_files(args.vectors, args.sets, args.material)]
        identities = file_identities(list(loaded.values()) + [evaluator, reframer] + vectors)
        context = {"vectors": args.vectors, "evaluator": evaluator, "libs": libs, "work": work,
                   "cells": {codec: sent_cells(reframer, codec, work) for codec in ("ambe2400", "ambe2450")}}
        tasks = plan(args.sets, args.material)
        results = []
        with ProcessPoolExecutor(args.jobs) as pool:
            for done, records in enumerate(pool.map(_worker, [(context, task) for task in tasks], chunksize=1), 1):
                results += records
                if done % 20 == 0 or done == len(tasks):
                    print(f"{done}/{len(tasks)} tasks, {time.monotonic() - started:.0f} s", file=sys.stderr)
        check_selections(evaluator, libs, loaded)
        check_unchanged(identities)
    finally:
        shutil.rmtree(work, ignore_errors=True)
    meta = {
        "claim": args.claim,
        "material": args.material,
        "libraries": {role: {"path": path, "sha256": identities[path]} for role, path in loaded.items()},
        "evaluator_sha256": identities[str(evaluator)],
        "reframer_sha256": identities[str(reframer)],
        "vectors_sha256": {str(path.relative_to(args.vectors)): identities[str(path.absolute())] for path in vectors},
        "packages": package_versions(),
        "frames": frames_scored(args.sets, args.material),
        "reference_data": retain_dataset(args.vectors.parent / "dvsi-manifest.json", args.out, write_private),
        "wall_seconds": round(time.monotonic() - started, 1),
    }
    return finish(args.out, results, args.sets, meta)


def guarded(action):
    """action()'s status, or 2 with the error on stderr for anything it raises."""
    try:
        return action()
    except Exception as error:  # every run error is status 2, distinct from a failed limit
        print(f"link_gates.py: {type(error).__name__}: {error}", file=sys.stderr)
        return 2


def main(argv=None):
    for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ.setdefault(variable, "1")
    args = parse_arguments(argv)  # a usage error exits 2 here
    return guarded(lambda: run(args))


if __name__ == "__main__":
    sys.exit(main())
