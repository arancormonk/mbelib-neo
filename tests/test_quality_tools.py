#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-2.0-or-later
# Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
"""Exercise quality-tool alignment, frame widths and output permissions."""

import argparse
import contextlib
import importlib.util
import io
import json
import os
from pathlib import Path
import platform
import re
import shutil
import stat
import struct
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools/quality"))


def run(executable, *args, success=True):
    result = subprocess.run(
        [executable, *map(str, args)], capture_output=True, timeout=30,
    )
    if success:
        assert result.returncode == 0, result.stderr
    else:
        assert result.returncode != 0, result.stdout
    return result


def private_output(path):
    if os.name == "posix":
        assert stat.S_IMODE(path.stat().st_mode) == 0o600, path


def readable_by_others(path, text):
    """A new file at `path` holding `text`, made under a umask of 0o022 as a default file is, so that its group
    and others may read it (the test's own umask is 0, restored afterwards); on POSIX the mode is checked, so a
    later check that the file became private cannot pass vacuously."""
    if path.exists():
        path.unlink()
    old_mask = os.umask(0o022)
    try:
        with open(path, "w", encoding="utf-8") as stream:
            stream.write(text)
    finally:
        os.umask(old_mask)
    if os.name == "posix":
        assert stat.S_IMODE(path.stat().st_mode) & 0o077, oct(path.stat().st_mode)


def write_pcm(path, samples):
    path.write_bytes(struct.pack(f"<{len(samples)}h", *samples))


def verify(evaluator, reframer, root):
    reference = root / "reference.raw"
    decoded = root / "decoded.raw"
    report = root / "metrics.json"
    # A changing envelope gives a unique alignment peak. Check both lag signs
    # and identity; all three overlaps contain exactly the reference PCM.
    samples = [(200 + ((i // 160 * 997) % 8000)) * (1 if i % 2 else -1) for i in range(160 * 80)]
    write_pcm(reference, samples)
    for lag in (0, 80, -80):
        write_pcm(decoded, [0] * lag + samples if lag >= 0 else samples[-lag:])
        run(evaluator, "--decoded", decoded, "--ref", reference, "--json", report)
        metrics = json.loads(report.read_text())
        assert metrics["lag_samples"] == lag, metrics
        assert metrics["alignment_corr"] > 0.99, metrics
        assert abs(metrics["lsd_db"]) < 1e-10, metrics
        # The top band overlaps 3000_4000 and covers what LSD (to 3687.5 Hz) leaves out.
        assert abs(metrics["band_delta_db_3500_4000"]) < 1e-10, metrics
        assert abs(metrics["band_delta_db_0_250"]) < 1e-10, metrics
        private_output(report)

    # A decode that leads the reference by more than 160 samples lies outside the
    # search: the report says so, and the reverse comparison finds the lag.
    write_pcm(decoded, samples[176:])
    run(evaluator, "--decoded", decoded, "--ref", reference, "--json", report)
    metrics = json.loads(report.read_text())
    assert metrics["lag_samples"] == -160 and metrics["alignment_at_limit"], metrics
    run(evaluator, "--decoded", reference, "--ref", decoded, "--json", report)
    metrics = json.loads(report.read_text())
    assert metrics["lag_samples"] == 176 and not metrics["alignment_at_limit"], metrics
    private_output(report)

    write_pcm(reference, [0] * 640)
    write_pcm(decoded, [0] * 640)
    run(evaluator, "--decoded", decoded, "--ref", reference, "--json", report)
    assert json.loads(report.read_text())["alignment_corr"] is None

    frames = root / "frames.txt"
    wav = root / "decoded.wav"
    # Exercise every accepted Data/Frame width and each neighboring bad width.
    widths = {"imbe7200": (88, 184), "imbe7100": (168,), "ambe2400": (49, 96), "ambe2450": (49, 96)}
    for codec, accepted in widths.items():
        for width in accepted:
            frames.write_text(("0" * width + "\n") * 2)
            run(evaluator, "--codec", codec, "--frames", frames, "--out", wav, "--json", report)
            assert len(wav.read_bytes()) == 44 + 2 * 160 * 2
            private_output(wav)
            for bad in (width - 1, width + 1):
                frames.write_text("0" * bad + "\n")
                result = run(evaluator, "--codec", codec, "--frames", frames, "--out", wav, success=False)
                assert b"length/codec mismatch" in result.stderr

    # Per-frame model dump: parameter bits, decoded, prediction-history and
    # synthesized records.
    params = root / "params.jsonl"
    for codec, width in (("imbe7200", 88), ("imbe7200", 184), ("ambe2450", 49), ("ambe2400", 49), ("ambe2400", 96)):
        frames.write_text(("0" * width + "\n") * 3)
        run(evaluator, "--codec", codec, "--frames", frames, "--out", wav)
        plain = wav.read_bytes()
        run(evaluator, "--codec", codec, "--frames", frames, "--out", wav, "--params", params)
        assert wav.read_bytes() == plain, "dumping parameters must not change the PCM"
        private_output(params)
        records = [json.loads(line) for line in params.read_text().splitlines()]
        assert [record["f"] for record in records] == [0, 1, 2], records
        for record in records:
            assert set(record) == {"f", "flags", "errors", "bits", "decoded", "history", "synth"}, record
            assert len(record["bits"]) == (88 if codec.startswith("imbe") else 49), record
            assert set(record["bits"]) <= {"0", "1"}, record
            for key in ("history", "synth"):
                model = record[key]
                assert 9 <= model["L"] <= 56 and model["w0"] > 0, record
                assert all(len(model[field]) == model["L"] for field in ("Vl", "Ml", "log2Ml")), record
            # The synthesized model also carries the phases it was rendered with.
            synth = record["synth"]
            assert all(len(synth[field]) == synth["L"] for field in ("PHIl", "PSIl")), record
            assert "PHIl" not in record["history"] and "PHIl" not in record["decoded"], record
            decoded = record["decoded"]
            assert decoded["status"] == 0 and decoded["L"] == record["synth"]["L"], record
            assert abs(decoded["w0"] - record["history"]["w0"]) < 1e-9, record
            assert decoded["log2Ml"] == record["history"]["log2Ml"], record
    result = run(evaluator, "--decoded", reference, "--params", params, success=False)
    assert b"--params" in result.stderr
    run(evaluator, "--codec", "ambe2400", "--frames", frames, "--out", wav, "--params", frames, success=False)

    parameters = root / "parameters.txt"
    reframed = root / "reframed.txt"
    for codec, width in (("imbe7200", 184), ("imbe7100", 168), ("ambe2400", 96), ("ambe2450", 96)):
        parameters.write_text(("0" * (88 if codec.startswith("imbe") else 49) + "\n") * 2)
        run(reframer, "--codec", codec, "--in", parameters, "--out", reframed)
        assert [len(row) for row in reframed.read_text().splitlines()] == [width, width]
        private_output(reframed)
        before = reframed.read_bytes()
        parameters.write_text(parameters.read_text() + "invalid\n")
        run(reframer, "--codec", codec, "--in", parameters, "--out", reframed, success=False)
        assert reframed.read_bytes() == before

    # DVSI hard-decision vectors: whole binary frames only; a truncated tail,
    # an unsupported codec or a second input leaves the output untouched.
    vector = root / "vector.bit"
    for codec, size, width in (("imbe7200", 18, 184), ("ambe2450", 9, 96), ("ambe2400", 9, 96)):
        vector.write_bytes(bytes(range(size)) * 3)
        run(reframer, "--codec", codec, "--from-dvsi", vector, "--out", reframed)
        assert [len(row) for row in reframed.read_text().splitlines()] == [width] * 3
        private_output(reframed)
        before = reframed.read_bytes()
        vector.write_bytes(bytes(range(size)) * 3 + b"\x00")
        result = run(reframer, "--codec", codec, "--from-dvsi", vector, "--out", reframed, success=False)
        assert b"truncated DVSI frame" in result.stderr
        assert reframed.read_bytes() == before
    # DVSI's 4-bit soft-decision files (*_sd.bit): four bytes per hard-frame byte,
    # one hex digit per frame cell. A file that is not whole soft frames is refused
    # and leaves the output untouched.
    soft = root / "dam_e1_sd.bit"
    for codec, size, width in (("imbe7200", 18, 184), ("ambe2450", 9, 96), ("ambe2400", 9, 96)):
        soft.write_bytes(bytes(range(4 * size)) * 2)
        run(reframer, "--codec", codec, "--from-dvsi", soft, "--out", reframed)
        rows = reframed.read_text().splitlines()
        assert [len(row) for row in rows] == [width] * 2, rows
        assert set("".join(rows)) <= set("0123456789abcdef"), rows
        before = reframed.read_bytes()
        soft.write_bytes(bytes(4 * size) + bytes(size))
        result = run(reframer, "--codec", codec, "--from-dvsi", soft, "--out", reframed, success=False)
        assert b"truncated DVSI frame" in result.stderr
        assert reframed.read_bytes() == before
    verify_soft_decode(evaluator, reframer, root)
    vector.write_bytes(bytes(168))
    run(reframer, "--codec", "imbe7100", "--from-dvsi", vector, "--out", reframed, success=False)
    run(reframer, "--codec", "ambe2400", "--from-dvsi", vector, "--in", parameters, "--out", reframed, success=False)
    vector.write_bytes(b"")
    run(reframer, "--codec", "ambe2400", "--from-dvsi", vector, "--out", reframed, success=False)


def verify_waveform(evaluator, root):
    """waveform_corr: 1 for identical or scaled waveforms, found across a shift of up to 32 samples from the
    lag used and not beyond it, and absent without speech."""
    reference = root / "wave_ref.raw"
    decoded = root / "wave_dec.raw"
    report = root / "wave.json"
    state, samples = 12345, []
    for i in range(160 * 60):
        state = (1103515245 * state + 12345) % (1 << 31)
        samples.append(int(((state >> 8) % 8001 - 4000) * (0.5 + (i // 1600) % 3 * 0.25)))
    write_pcm(reference, samples)

    def measure(decoded_samples, *lag):
        write_pcm(decoded, decoded_samples)
        run(evaluator, "--decoded", decoded, "--ref", reference, "--json", report, *lag)
        return json.loads(report.read_text())

    for lag in (0, 80, -80):
        metrics = measure([0] * lag + samples if lag >= 0 else samples[-lag:])
        assert metrics["waveform_corr"] > 0.999 and metrics["waveform_shift_samples"] == 0, metrics
        # Sample against sample is only measured near the lag used: the files here are 80 apart.
        unshifted = metrics["waveform_corr_unshifted"]
        assert (unshifted > 0.999) if lag == 0 else (unshifted is None), metrics
    metrics = measure([v // 2 for v in samples])
    assert metrics["waveform_corr"] > 0.999 and metrics["waveform_corr_unshifted"] > 0.999, metrics
    for shift in (5, 32):
        metrics = measure([0] * shift + samples[:-shift], "--lag-samples", 0)
        assert metrics["waveform_corr"] > 0.99 and metrics["waveform_shift_samples"] == shift, metrics
        # No search: a decoder whose output sits a few samples off does not correlate.
        assert abs(metrics["waveform_corr_unshifted"]) < 0.1, metrics
    # The lag used is undone, so a forced lag does not hide the offset either.
    metrics = measure([0] * 8 + samples[:-8], "--lag-samples", 8)
    assert metrics["waveform_corr"] > 0.99 and abs(metrics["waveform_corr_unshifted"]) < 0.1, metrics
    metrics = measure([0] * 40 + samples[:-40], "--lag-samples", 0)
    assert abs(metrics["waveform_corr"]) < 0.1, metrics
    write_pcm(reference, [0] * 640)
    metrics = measure([0] * 640)
    assert metrics["waveform_corr"] is None, metrics


def encoded_soft_rows(reframer, codec, root, count):
    """Rows of `count` clean frames from the reframer's parameter-bit path (voice
    frames, b0 below 64), as literal binary digits and as fully confident soft
    values (0 and f, one hex digit per frame cell in the same order)."""
    parameters, frames = root / f"{codec}_soft_bits.txt", root / f"{codec}_soft_frames.txt"
    state, rows = 0x5EED2530, []
    for _ in range(count):
        bits = []
        for _ in range(49):
            state ^= (state << 13) & 0xFFFFFFFF
            state ^= state >> 17
            state ^= (state << 5) & 0xFFFFFFFF
            bits.append(state & 1)
        bits[0] = 0
        rows.append("".join(map(str, bits)))
    parameters.write_text("".join(row + "\n" for row in rows))
    run(reframer, "--codec", codec, "--in", parameters, "--out", frames)
    hard = frames.read_text().splitlines()
    assert len(hard) == count and all(len(row) == 96 for row in hard), codec
    return hard, [row.replace("1", "f") for row in hard]


def verify_soft_decode(evaluator, reframer, root):
    """Fully confident soft values decode as their hard decisions where nothing
    tells the decoders apart: IMBE's arbitrary channel frames, and the AMBE
    codecs' clean encoded frames and frames with one corrected error in each of
    C0 and C1, which both decoders correct alike. A heavily damaged AMBE frame
    is the intended difference: three full flips in each of C0 and C1 contradict too much of
    what was received for the soft decoders, which play it as a lost frame
    (#253), while the hard decoders correct it and play it. --soft is
    explicit."""
    hard = root / "dam_e1_hd.bit"
    soft = root / "dam_e1_sd.bit"
    hard_rows, soft_rows = root / "hard.txt", root / "soft.txt"
    hard_wav, soft_wav = root / "hard.wav", root / "soft.wav"
    hard_params, soft_params = root / "hard.jsonl", root / "soft.jsonl"
    for codec, size in (("imbe7200", 18), ("ambe2450", 9), ("ambe2400", 9)):
        if codec == "imbe7200":
            channel = bytes((37 * i + 11) % 256 for i in range(size * 4))
            hard.write_bytes(channel)
            # Each hard bit (MSB first) as the soft value 0 or 15, two per byte.
            bits = [(byte >> (7 - k)) & 1 for byte in channel for k in range(8)]
            soft.write_bytes(bytes(((15 * bits[i]) << 4) | (15 * bits[i + 1]) for i in range(0, len(bits), 2)))
            run(reframer, "--codec", codec, "--from-dvsi", hard, "--out", hard_rows)
            run(reframer, "--codec", codec, "--from-dvsi", soft, "--out", soft_rows)
        else:
            clean_hard, clean_soft = encoded_soft_rows(reframer, codec, root, 8)
            hard_rows.write_text("".join(row + "\n" for row in clean_hard))
            soft_rows.write_text("".join(row + "\n" for row in clean_soft))
        run(evaluator, "--codec", codec, "--frames", hard_rows, "--out", hard_wav)
        run(evaluator, "--codec", codec, "--frames", soft_rows, "--out", soft_wav, "--soft")
        assert soft_wav.read_bytes() == hard_wav.read_bytes(), codec
        private_output(soft_wav)
        if codec != "imbe7200":
            # Light damage: one corrected error in each of C0 (row cell 5) and
            # C1 (row cell 31, fr[1][7]; not D-STAR's parity cell fr[2][10]) in
            # every frame. Both decoders correct them with the same bits and
            # counts and play every frame alike.
            light_hard, light_soft = [], []
            for hard_row, soft_row in zip(clean_hard, clean_soft):
                hard_cells, soft_cells = list(hard_row), list(soft_row)
                for k in (5, 31):
                    hard_cells[k] = "0" if hard_cells[k] == "1" else "1"
                    soft_cells[k] = "0" if soft_cells[k] == "f" else "f"
                light_hard.append("".join(hard_cells))
                light_soft.append("".join(soft_cells))
            hard_rows.write_text("".join(row + "\n" for row in light_hard))
            soft_rows.write_text("".join(row + "\n" for row in light_soft))
            run(evaluator, "--codec", codec, "--frames", hard_rows, "--out", hard_wav, "--params", hard_params)
            run(evaluator, "--codec", codec, "--frames", soft_rows, "--out", soft_wav, "--params", soft_params, "--soft")
            hard_records = [json.loads(line) for line in hard_params.read_text().splitlines()]
            soft_records = [json.loads(line) for line in soft_params.read_text().splitlines()]
            assert all(r["errors"] == 2 for r in hard_records + soft_records), (hard_records, soft_records)
            assert [r["bits"] for r in soft_records] == [r["bits"] for r in hard_records], codec
            assert all(r["flags"] & 0x08F0 == 0 for r in hard_records + soft_records), (hard_records, soft_records)
            assert soft_wav.read_bytes() == hard_wav.read_bytes(), codec
            # Frame 3 with C0 cells 13, 17 and 21 and C1 cells 3, 10 and 17
            # (row cells 26, 33 and 40) flipped: the hard decode corrects six
            # errors and plays the frame, the soft decode rejects it (0x0800)
            # and repeats the frame before it (0x0040).
            damaged_hard, damaged_soft = list(clean_hard), list(clean_soft)
            for rows, one, zero in ((damaged_hard, "1", "0"), (damaged_soft, "f", "0")):
                cells = list(rows[3])
                for k in (13, 17, 21, 26, 33, 40):
                    cells[k] = zero if cells[k] == one else one
                rows[3] = "".join(cells)
            hard_rows.write_text("".join(row + "\n" for row in damaged_hard))
            soft_rows.write_text("".join(row + "\n" for row in damaged_soft))
            run(evaluator, "--codec", codec, "--frames", hard_rows, "--out", hard_wav, "--params", hard_params)
            run(evaluator, "--codec", codec, "--frames", soft_rows, "--out", soft_wav, "--params", soft_params, "--soft")
            hard_records = [json.loads(line) for line in hard_params.read_text().splitlines()]
            soft_records = [json.loads(line) for line in soft_params.read_text().splitlines()]
            assert [r["errors"] for r in hard_records][3] == 6, hard_records[3]
            assert hard_records[3]["flags"] & 0x0840 == 0, hard_records[3]
            assert soft_records[3]["flags"] & 0x0840 == 0x0840, soft_records[3]
            assert all(r["flags"] & 0x0840 == 0 for f, r in enumerate(soft_records) if f != 3), soft_records
            hard_pcm, soft_pcm = hard_wav.read_bytes()[44:], soft_wav.read_bytes()[44:]
            assert soft_pcm[: 2 * 160 * 3] == hard_pcm[: 2 * 160 * 3], codec
            assert soft_pcm[2 * 160 * 3 : 2 * 160 * 4] != hard_pcm[2 * 160 * 3 : 2 * 160 * 4], codec
        # Soft rows need --soft, and --soft needs channel frames of hex digits.
        result = run(evaluator, "--codec", codec, "--frames", soft_rows, "--out", soft_wav, success=False)
        assert b"binary digits" in result.stderr
        rows = soft_rows.read_text().splitlines()
        soft_rows.write_text(rows[0][:-1] + "g\n")
        result = run(evaluator, "--codec", codec, "--frames", soft_rows, "--out", soft_wav, "--soft", success=False)
        assert b"hex digits" in result.stderr
    soft_rows.write_text("0" * 49 + "\n")
    result = run(evaluator, "--codec", "ambe2450", "--frames", soft_rows, "--out", soft_wav, "--soft", success=False)
    assert b"length/codec mismatch" in result.stderr
    soft_rows.write_text(("f" * 168 + "\n") * 2)
    run(evaluator, "--codec", "imbe7100", "--frames", soft_rows, "--out", soft_wav, "--soft")
    result = run(evaluator, "--decoded", hard_wav, "--soft", success=False)
    assert b"--soft" in result.stderr


def verify_int16_entry_points(evaluator, reframer, root):
    """The decoded PCM is what the codec's own int16 entry points return: the AMBE
    paths' mute noise, under one 16-bit step in the float output (rate 33's
    noise through its high-pass over time can pass it, 1.2 to 1.3 steps measured), rounds to 0 on
    about two thirds of the samples and +-1 on the rest (truncating the float
    output would leave the muted frames silent)."""
    for codec in ("ambe2400", "ambe2450"):
        parameters, frames = root / f"{codec}_bits.txt", root / f"{codec}_frames.txt"
        wav, params = root / f"{codec}.wav", root / f"{codec}.jsonl"
        # D-STAR's error level mutes six corrections a frame from the 189th frame on.
        count = 240 if codec == "ambe2400" else 160
        state, rows = 0x2400C3C3, []
        for _ in range(count):
            bits = []
            for _ in range(49):
                state ^= (state << 13) & 0xFFFFFFFF
                state ^= state >> 17
                state ^= (state << 5) & 0xFFFFFFFF
                bits.append(state & 1)
            bits[0] = 0  # b0 below 64: voice
            rows.append("".join(map(str, bits)))
        parameters.write_text("".join(row + "\n" for row in rows))
        run(reframer, "--codec", codec, "--in", parameters, "--out", frames)
        damaged = []
        for row in frames.read_text().splitlines():
            cells = list(row)
            # Three corrected C0 data bits and three corrected C1 bits a frame:
            # enough for the error level (D-STAR) or rate (rate 33) to mute.
            for k in (12, 13, 14, 35, 36, 37):
                cells[k] = "1" if cells[k] == "0" else "0"
            damaged.append("".join(cells))
        frames.write_text("".join(row + "\n" for row in damaged))
        run(evaluator, "--codec", codec, "--frames", frames, "--out", wav, "--params", params)
        data = wav.read_bytes()[44:]
        samples = struct.unpack(f"<{len(data) // 2}h", data)
        records = [json.loads(line) for line in params.read_text().splitlines()]
        assert len(samples) == 160 * len(records) == 160 * count
        assert all(record["errors"] == 6 for record in records), records[-1]
        muted = [record["f"] for record in records if record["flags"] & 0x80]
        assert len(muted) > 30, (codec, len(muted))
        assert codec != "ambe2400" or muted == list(range(188, count)), muted[:3]
        # The first muted frame of a run may fade the last frame out over its
        # first 80 samples; D-STAR's second half is the noise alone, where rate
        # 33's high-pass over time rings the fade on, so rate 33's first muted
        # frame is left out whole.
        def kept(f):
            return range(0, 160) if f - 1 in muted else (range(80, 160) if codec == "ambe2400" else range(0))

        noise = [samples[160 * f + i] for f in muted for i in kept(f)]
        assert set(noise) <= {-1, 0, 1}, (codec, sorted(set(noise)))
        nonzero = sum(1 for v in noise if v) / len(noise)
        assert 0.27 < nonzero < 0.40, (codec, nonzero)


def verify_dvsi_selection():
    """The fetcher takes every supported mode, its no-FEC variant and the transcodes between them."""
    path = Path(__file__).resolve().parents[1] / "tools" / "quality" / "fetch_dvsi_vectors.py"
    spec = importlib.util.spec_from_file_location("fetch_dvsi_vectors", path)
    assert spec is not None and spec.loader is not None, path
    fetcher = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(fetcher)
    wanted = [
        "tv-rc/dam.pcm", "tv-rc/cmprc.txt", "tv-rc/dstar/dam.bit", "tv-rc/dstar/dam_e1_sd.pcm",
        "tv-rc/p25/dam.pcm", "tv-rc/p25_nofec/dam.bit", "tv-rc/r33/dam.bit", "tv-rc/r34/dam.pcm",
        "tv-rc/dstar/p25/dam.bit", "tv-rc/r33/p25/alltone.bit", "tv-rc/p25/p25_nofec/sine0_4k.bit",
        "tv-rc/p25_nofec/dstar/dam.bit", "tv-rc/r34/r33/dam.bit",
    ]
    unwanted = [
        "tv-rc/r0/dam.bit", "tv-rc/r62/dam.pcm", "tv-rc/dstar/r0/dam.bit", "tv-rc/r33/r63/dam.bit",
        "tv-rc/r0/p25/dam.bit", "tv-rc/dstar/p25/extra/dam.bit", "tv-rc/readme.txt",
    ]
    def selected(name):
        return any(fetcher.member_matches(name, pattern) for pattern in fetcher.DEFAULT_PATTERNS)
    assert [name for name in wanted if not selected(name)] == []
    assert [name for name in unwanted if selected(name)] == []


def verify_soft8(evaluator, reframer, root):
    """--soft8 rows (hard decision, then two hex digits of reliability) at reliability ff decode intact
    encoded frames as their hard rows do; malformed rows and --soft with --soft8 are refused."""
    parameters, frames = root / "soft8_bits.txt", root / "soft8_frames.txt"
    soft_rows, hard_wav, soft_wav = root / "soft8_rows.txt", root / "soft8_hard.wav", root / "soft8_soft.wav"
    for codec, width, cells in (("imbe7200", 88, 184), ("imbe7100", 88, 168), ("ambe2400", 49, 96),
                                ("ambe2450", 49, 96)):
        state, rows = 0x5EED8 + cells, []
        for _ in range(24):
            bits = []
            for _ in range(width):
                state ^= (state << 13) & 0xFFFFFFFF
                state ^= state >> 17
                state ^= (state << 5) & 0xFFFFFFFF
                bits.append(state & 1)
            bits[0] = 0  # voice, not a tone or erasure code
            rows.append("".join(map(str, bits)))
        parameters.write_text("".join(row + "\n" for row in rows))
        run(reframer, "--codec", codec, "--in", parameters, "--out", frames)
        hard_rows = frames.read_text().splitlines()
        assert all(len(row) == cells for row in hard_rows), codec
        soft_rows.write_text("".join("".join(c + "ff" for c in row) + "\n" for row in hard_rows))
        run(evaluator, "--codec", codec, "--frames", frames, "--out", hard_wav)
        run(evaluator, "--codec", codec, "--frames", soft_rows, "--out", soft_wav, "--soft8")
        assert soft_wav.read_bytes() == hard_wav.read_bytes(), codec
        private_output(soft_wav)
        good = "".join(c + "ff" for c in hard_rows[0])
        for bad, message in ((good[:-1] + "g", b"hex digits"), (good[:-1] + "F", b"hex digits"),
                             ("2" + good[1:], b"hard decision"), (good[:-1], b"length/codec mismatch"),
                             (good + "0", b"length/codec mismatch")):
            soft_rows.write_text(bad + "\n")
            result = run(evaluator, "--codec", codec, "--frames", soft_rows, "--out", soft_wav, "--soft8",
                         success=False)
            assert message in result.stderr, (codec, message, result.stderr)
    soft_rows.write_text(good + "\n")
    result = run(evaluator, "--codec", "ambe2450", "--frames", soft_rows, "--out", soft_wav, "--soft", "--soft8",
                 success=False)
    assert b"exclude each other" in result.stderr
    result = run(evaluator, "--codec", "ambe2450", "--frames", soft_rows, "--out", soft_wav, "--soft8", "--soft8",
                 success=False)
    assert b"duplicate option" in result.stderr
    result = run(evaluator, "--decoded", hard_wav, "--soft8", success=False)
    assert b"--soft8" in result.stderr
    # The reliability is read, in its digits' order: one C0 cell (row cell 5) of frame 2 flipped. Below 0x80
    # the soft decoders do not count it as an error, at 0x80 and over they correct it; the decoded bits are
    # the same either way. 1f and f1 differ only in the order of their digits.
    params = root / "soft8.jsonl"
    for codec in ("ambe2400", "ambe2450"):
        clean, _ = encoded_soft_rows(reframer, codec, root, 4)
        seen = {}
        for reliability in ("7f", "80", "1f", "f1"):
            rows = [[c + "ff" for c in row] for row in clean]
            rows[2][5] = ("0" if clean[2][5] == "1" else "1") + reliability
            soft_rows.write_text("".join("".join(row) + "\n" for row in rows))
            run(evaluator, "--codec", codec, "--frames", soft_rows, "--out", soft_wav, "--params", params, "--soft8")
            records = [json.loads(line) for line in params.read_text().splitlines()]
            seen[reliability] = (records[2]["errors"], records[2]["bits"])
            assert [r["errors"] for r in records[:2] + records[3:]] == [0, 0, 0], (codec, records)
        assert [seen[r][0] for r in ("7f", "80", "1f", "f1")] == [0, 1, 0, 1], (codec, seen)
        assert len({bits for _, bits in seen.values()}) == 1, (codec, seen)


def verify_python37():
    """The test registers for Python 3.7: what it imports parses as 3.7 and calls nothing newer. ast checks
    the grammar (assignment expressions, positional-only parameters); the walk finds library calls of 3.8
    and later, and importlib.metadata (3.8) outside a fallback for ImportError."""
    if sys.version_info < (3, 8):
        return  # this interpreter is the proof; ast.parse() has no feature_version before 3.8
    import ast

    root = Path(__file__).resolve().parents[1]
    files = [Path(__file__).resolve()] + [root / "tools" / "quality" / f"{name}.py" for name in (
        "fetch_dvsi_vectors", "link_gates", "radio_links", "quality_support", "reference_provenance",
        "quality_audio")]
    methods = {"is_relative_to", "removeprefix", "removesuffix", "with_stem"}
    qualified = {("math", "prod"), ("math", "isqrt"), ("math", "dist"), ("math", "comb"), ("math", "perm"),
                 ("statistics", "fmean"), ("statistics", "geometric_mean"), ("functools", "cached_property"),
                 ("functools", "cache"), ("shlex", "join"), ("ast", "unparse"), ("random", "randbytes")}
    keywords = {"missing_ok", "dirs_exist_ok"}
    newer_modules = {"importlib.metadata", "zoneinfo", "graphlib"}
    problems = []
    for path in files:
        source = path.read_text(encoding="utf-8")
        tree = ast.parse(source, filename=str(path), feature_version=(3, 7))
        guarded = set()
        for node in ast.walk(tree):
            if isinstance(node, ast.Try) and any(
                    isinstance(h.type, ast.Name) and h.type.id == "ImportError" for h in node.handlers):
                guarded |= {id(child) for statement in node.body for child in ast.walk(statement)}
        for node in ast.walk(tree):
            line = getattr(node, "lineno", 0)
            if isinstance(node, ast.Attribute):
                if node.attr in methods or (isinstance(node.value, ast.Name)
                                            and (node.value.id, node.attr) in qualified):
                    problems.append(f"{path.name}:{line}: {node.attr}")
                if isinstance(node.value, ast.Name) and node.value.id == "importlib" and node.attr == "metadata":
                    problems.append(f"{path.name}:{line}: importlib.metadata")
            elif isinstance(node, ast.keyword) and node.arg in keywords:
                problems.append(f"{path.name}:{line}: {node.arg}=")
            elif isinstance(node, (ast.Import, ast.ImportFrom)) and id(node) not in guarded:
                names = [alias.name for alias in node.names] if isinstance(node, ast.Import) else [
                    node.module or ""] + [f"{node.module}.{alias.name}" for alias in node.names]
                problems += [f"{path.name}:{line}: import {name}" for name in names if name in newer_modules]
        # A self-documenting f-string field (3.8: a name followed by "=" before the closing brace) is not a
        # grammar error to ast.parse() with feature_version.
        problems += [f"{path.name}: self-documenting f-string" for _ in re.finditer(r"\{[A-Za-z_][\w.]*=\}", source)]
    assert problems == [], problems


def load_link_gates():
    path = Path(__file__).resolve().parents[1] / "tools" / "quality" / "link_gates.py"
    spec = importlib.util.spec_from_file_location("link_gates", path)
    assert spec is not None and spec.loader is not None, path
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@contextlib.contextmanager
def environment(name, value):
    """The environment variable `name` set to `value` (unset for None) for the block, as it was afterwards."""
    saved = os.environ.get(name)
    if value is None:
        os.environ.pop(name, None)
    else:
        os.environ[name] = value
    try:
        yield
    finally:
        if saved is None:
            os.environ.pop(name, None)
        else:
            os.environ[name] = saved


def gate_error(gates, argv):
    """parse_arguments(argv) must refuse; returns what it printed."""
    stream = io.StringIO()
    with contextlib.redirect_stderr(stream):
        try:
            gates.parse_arguments([str(value) for value in argv])
        except SystemExit as stop:
            assert stop.code == 2, stop.code
            return stream.getvalue()
    raise AssertionError(f"accepted {argv}")


def fake_results(gates, sets, material="development"):
    """Made-up scores for every stream of `sets` that pass every limit: the candidate a little better."""
    results = []
    for task in gates.plan(sets, material):
        for kind in (gates.KINDS if task["set"] == "kinds" else (None,)):
            base = {"stoi": 0.9, "estoi": 0.85, "pesq": 3.0, "loud": 1.0, "silenced": 0.0}
            cand = dict(base, pesq=3.01)
            if task["set"] == "hard-dstar":
                # Hard-decision streams are scored without PESQ.
                base = dict(base, pesq=None)
                _, stoi, loud, silenced = gates.HARD_TABLE[(task["fading"], task["sigma"])]
                cand = dict(base, stoi=stoi, loud=loud, silenced=silenced)
            record = {key: task[key] for key in ("set", "link", "condition", "fading", "recording")}
            if kind is not None:
                record["kind"] = kind
            results.append(dict(record, bit_errors=5.0, baseline=base, candidate=cand, identical=False))
    return results


def failing(gates, results, sets=("links", "kinds", "hard-dstar"), claim="gain", material="development"):
    rows = gates.evaluate_limits(results, sets, claim, material)
    return {(row["id"], row["status"]) for row in rows if row["status"] != "PASS"}


def verify_link_gate_figures(gates):
    """What the report's figures count, on made-up records: C0 words played wrong (repeats, frames reported
    C0-uncorrectable and muted frames are not played), right words lost, frames scored per link, and the
    vector files a choice of sets reads."""
    zero = "0" * 49
    wrong = "1" + "0" * 48
    reference = {"bits": [zero] * 6, "flags": [0, 0, 0, 0, 0x40, 0]}
    decoded = {"bits": [wrong, wrong, wrong, zero, zero, zero], "flags": [0, 0x80, 0x40, 0x40, 0x400, 0]}
    counts = gates.frame_counts(reference, decoded)
    assert counts == {"wrong_c0": 100 / 6, "right_repeated": 100 / 6}, counts
    frames = {(row["set"], row["link"]): row for row in gates.frames_scored(gates.SETS)}
    assert frames[("links", "dstar")]["frames_left_out"] == 0
    assert (frames[("links", "4fsk2400-shared")]["frames_read"], frames[("links", "4fsk2400-shared")]["frames_scored"]) \
        == (28767, 28748)
    assert frames[("links", "4fsk4800-separate")]["frames_scored"] == 28761
    assert frames[("kinds", "4fsk4800-separate")]["frames_read"] == 11275
    # Requirements per directory and recording: the hard set reads D-STAR's files only.
    needed = {(path.parent.name, path.stem): count
              for path, count in gates.vector_files(Path("v"), ("kinds", "hard-dstar"))}
    kind_names = {gates.RECORDINGS[k] for k in gates.KIND_RECORDINGS}
    assert {name for directory, name in needed if directory == "r33"} == kind_names
    assert {name for directory, name in needed if directory == "dstar"} == set(gates.RECORDINGS)
    assert needed[("r33", "tia11")] == 2000 and needed[("dstar", "tia11")] == 3000 and needed[("r33", "dam")] == 1275
    assert not any("ms" in kind.split() for kind in gates.KINDS), gates.KINDS


def verify_link_gate_limits(gates):
    """The declared limits on made-up numbers: a pass, each kind of failure, a missing value as an error."""
    sets = ("links", "kinds", "hard-dstar")
    assert failing(gates, fake_results(gates, sets)) == set()

    def listed(claim, results=None):
        rows = gates.evaluate_limits(results or fake_results(gates, sets), sets, claim)
        return {row["id"] for row in rows}

    paired = {limit["id"] for limit in gates.LIMITS if "no-regression" in limit["claims"]}
    table = {"hard-dstar-stoi", "hard-dstar-loud", "hard-dstar-silenced"}
    # The wins limit belongs to the gain claim alone; the hard table to every claim.
    assert listed("gain") == paired | {"links-fading-wins"}
    assert listed("no-regression") == paired and "links-fading-wins" not in paired and table <= paired
    assert listed("identical") == table | {"links-identical", "kinds-identical"}

    def edited(change):
        results = fake_results(gates, sets)
        for record in results:
            change(record)
        return failing(gates, results)

    def where(record, set_, condition, recordings=None, kind=None, link="dstar"):
        return (record["set"] == set_ and record["link"] == link and condition in (None, record["condition"])
                and (recordings is None or record["recording"] in recordings)
                and (kind is None or record.get("kind") == kind))

    def shift(metric, value, **match):
        def change(record):
            if where(record, **match):
                record["candidate"][metric] = record["baseline"][metric] + value
        return change

    def offset(metric, value, **match):
        def change(record):
            if where(record, **match):
                record["candidate"][metric] += value
        return change

    cases = (
        (shift("stoi", -0.002, set_="links", condition="steady 8 dB"), {"links-mean-stoi"}),
        (shift("estoi", -0.01, set_="links", condition="steady 7 dB", recordings=("tia11",)), {"links-each-estoi"}),
        (shift("pesq", -0.02, set_="links", condition="steady 6 dB"), {"links-mean-pesq"}),
        (shift("pesq", -0.13, set_="links", condition="steady 5 dB", recordings=("dam",)), {"links-each-pesq"}),
        # Ties do not count as better: three recordings tied leave nine wins of the ten required.
        (shift("pesq", 0.0, set_="links", condition="fading 22 dB", recordings=("dam", "clean", "tia11")),
         {"links-fading-wins"}),
        (shift("loud", 0.3, set_="links", condition="fading 19 dB"), {"links-mean-loud"}),
        (shift("loud", 1.0, set_="links", condition="fading 16 dB", recordings=("noisy",)), {"links-each-loud"}),
        (shift("pesq", -0.05, set_="kinds", condition=None, kind="four levels"), {"kinds-mean-pesq"}),
        (shift("stoi", -0.03, set_="kinds", condition="fading 13 dB", kind="equal"),
         {"kinds-condition-stoi", "kinds-mean-stoi"}),
        # The hard-decision table: the candidate's own means against declared values and their tolerance.
        (offset("stoi", -0.03, set_="hard-dstar", condition="steady 0.68 sigma"), {"hard-dstar-stoi"}),
        (offset("loud", 0.6, set_="hard-dstar", condition="steady 0.9 sigma"), {"hard-dstar-loud"}),
        (offset("silenced", 1.1, set_="hard-dstar", condition="fading 0.7 sigma"), {"hard-dstar-silenced"}),
        (offset("silenced", 0.9, set_="hard-dstar", condition="fading 0.7 sigma"), set()),
    )
    for change, expected in cases:
        assert edited(change) == {(name, "FAIL") for name in expected}, (expected, edited(change))
    # no-regression: a candidate that ties everywhere passes; gain does not (no fading wins).
    tied = fake_results(gates, sets)
    for record in tied:
        if record["set"] != "hard-dstar":
            record["candidate"] = dict(record["baseline"])
    assert failing(gates, tied, claim="no-regression") == set()
    assert {name for name, _ in failing(gates, tied)} == {"links-fading-wins"}
    # identical: passes when every links and kinds decode is the same, fails on one that differs, and needs
    # the flag of every stream.
    same = fake_results(gates, sets)
    for record in same:
        record["identical"] = True
    assert failing(gates, same, claim="identical") == set()
    next(r for r in same if r["set"] == "kinds")["identical"] = False
    assert failing(gates, same, claim="identical") == {("kinds-identical", "FAIL")}
    del next(r for r in same if r["set"] == "links")["identical"]
    assert ("links-identical", "ERROR") in failing(gates, same, claim="identical")
    # The held-out material (made-up numbers): links and kinds of irstia and mark, no fading-wins limit under
    # any claim (it needs twelve recordings), no hard-dstar set.
    final_sets = ("links", "kinds")
    assert {task["recording"] for task in gates.plan(final_sets, "final")} == {"irstia", "mark"}
    assert {(task["recording"], task["index"]) for task in gates.plan(("links",), "final")} == {("irstia", 12),
                                                                                                ("mark", 13)}
    held = fake_results(gates, final_sets, "final")
    for claim in ("gain", "no-regression"):
        rows = gates.evaluate_limits(held, final_sets, claim, "final")
        assert {row["id"] for row in rows} == paired - table and all(row["status"] == "PASS" for row in rows)
    assert {row["id"] for row in gates.evaluate_limits(held, final_sets, "identical", "final")} == {
        "links-identical", "kinds-identical"}
    held[0]["candidate"]["pesq"] -= 0.2
    # Of two recordings, one 0.2 down moves the mean 0.1 down: both PESQ limits fail.
    assert failing(gates, held, final_sets, "gain", "final") == {("links-each-pesq", "FAIL"),
                                                                ("links-mean-pesq", "FAIL")}
    assert failing(gates, fake_results(gates, final_sets), final_sets, "gain", "final") >= {
        ("links-mean-stoi", "ERROR")}
    # A value missing, or a recording missing, is an error, never skipped.
    results = fake_results(gates, sets)
    results[0]["candidate"]["stoi"] = None
    assert ("links-mean-stoi", "ERROR") in failing(gates, results)
    assert ("links-each-stoi", "ERROR") in failing(gates, results)
    results = [r for r in fake_results(gates, sets) if not (r["set"] == "hard-dstar" and r["recording"] == "dam")]
    assert {name for name, status in failing(gates, results)} == {"hard-dstar-stoi", "hard-dstar-loud",
                                                                    "hard-dstar-silenced"}
    assert {status for _, status in failing(gates, results)} == {"ERROR"}
    results = [r for r in fake_results(gates, sets) if r["set"] != "kinds"]
    assert {status for _, status in failing(gates, results)} == {"ERROR"}
    assert failing(gates, results, ("links", "hard-dstar")) == set()
    # A stream scored twice (the same set, link, kind, condition and recording) is a run error, not a limit's
    # verdict: whichever record comes first, and when the two are equal too. Kept, the later one would decide.
    # Streams that differ in their kind alone are no duplicates (fake_results() holds them, and passes above).
    results = fake_results(gates, sets)
    for set_ in ("links", "kinds", "hard-dstar"):
        twin = next(r for r in results if r["set"] == set_ and r["recording"] == "dam")
        worse = dict(twin, candidate=dict(twin["candidate"], stoi=twin["candidate"]["stoi"] - 0.5))
        for doubled in (results + [worse], [worse] + results, results + [dict(twin)]):
            try:
                gates.evaluate_limits(doubled, sets, "gain")
            except ValueError as error:
                assert "scored twice" in str(error) and "dam" in str(error) and set_ in str(error), error
            else:
                raise AssertionError(f"a {set_} stream scored twice was accepted")
            stream = io.StringIO()
            with contextlib.redirect_stderr(stream):
                assert gates.guarded(lambda doubled=doubled: gates.evaluate_limits(doubled, sets, "gain")) == 2
            assert "scored twice" in stream.getvalue(), stream.getvalue()
    # Through the run's last step: status 2 for that reason, and no report written.
    with tempfile.TemporaryDirectory(prefix="mbe-link-gates-twice-") as directory:
        meta = {"claim": "gain", "material": "development", "wall_seconds": 0.0}
        stream = io.StringIO()
        with contextlib.redirect_stderr(stream):
            assert gates.guarded(lambda: gates.finish(Path(directory), results + [dict(results[0])], sets, meta)) == 2
        assert "scored twice" in stream.getvalue(), stream.getvalue()
        assert not list(Path(directory).iterdir())


def verify_link_gates(evaluator, reframer, root):
    """The gate tool's command line, its limits, and its links where NumPy and SciPy are present."""
    gates = load_link_gates()
    verify_link_gate_limits(gates)
    verify_bound_tolerance(gates)
    verify_link_gate_figures(gates)
    verify_report_files(gates, root)
    tools = Path(evaluator).resolve().parent
    out = root / "gates"
    common = ["--tools", tools, "--baseline-lib", tools, "--out", out, "--claim", "gain"]
    if platform.system() != "Linux":
        message = gate_error(gates, ["--vectors", root] + common)
        assert "requires Linux" in message, message
        return
    # The tool refuses an inherited LD_PRELOAD (the run clears it for every other check here).
    with environment("LD_PRELOAD", "libm.so.6"):
        message = gate_error(gates, ["--vectors", root] + common)
    assert "LD_PRELOAD must be unset" in message, message
    for argv, expected in ((["--sets", "links,bogus"] + common, "--sets"),
                           (["--sets", "links,links"] + common, "--sets"),
                           (["--jobs", "0"] + common, "--jobs"), (common[:-2], "--claim"),
                           (["--material", "heldout"] + common, "invalid choice"),
                           (["--material", "final", "--sets", "links,hard-dstar"] + common,
                            "links and kinds sets only"), (common[:-1] + ["better"], "invalid choice")):
        message = gate_error(gates, ["--vectors", root] + argv)
        assert expected in message, (argv, message)
    message = gate_error(gates, ["--vectors", root] + common)
    assert "missing DVSI vectors" in message and "dstar/dam.bit" in message, message
    vectors = root / "vectors" / "tv-rc"
    for directory in ("dstar", "r33"):
        (vectors / directory).mkdir(parents=True, exist_ok=True)
        for name in gates.RECORDINGS:
            (vectors / directory / f"{name}.bit").write_bytes(bytes(9 * max(gates.FRAMES_USED[name][0], 2000)))
    # A truncated download: fewer frames than the run reads from the file.
    (vectors / "r33" / "tia11.bit").write_bytes(bytes(9 * 2999))
    message = gate_error(gates, ["--vectors", vectors.parent] + common)
    assert "truncated DVSI vectors" in message and "r33/tia11.bit (2999 frames, the run reads 3000)" in message
    (vectors / "r33" / "tia11.bit").write_bytes(bytes(9 * 3000))
    # The held-out recordings (made-up files here): their counts are pinned and checked as the others'.
    message = gate_error(gates, ["--vectors", vectors.parent, "--material", "final"] + common)
    assert "missing DVSI vectors" in message and "r33/irstia.bit" in message and "dstar/mark.bit" in message
    for directory in ("dstar", "r33"):
        (vectors / directory / "irstia.bit").write_bytes(bytes(9 * 3000))
        (vectors / directory / "mark.bit").write_bytes(bytes(9 * 922))
    (vectors / "dstar" / "mark.bit").write_bytes(bytes(9 * 921))
    message = gate_error(gates, ["--vectors", vectors.parent, "--material", "final"] + common)
    assert "truncated DVSI vectors" in message and "dstar/mark.bit (921 frames, the run reads 922)" in message
    (vectors / "dstar" / "mark.bit").write_bytes(bytes(9 * 922))
    # The development material never reads the held-out recordings.
    assert not {path.stem for path, _ in gates.vector_files(vectors, gates.SETS)} & {"irstia", "mark"}
    message = gate_error(gates, ["--vectors", vectors.parent, "--tools", root, "--baseline-lib", tools, "--out", out,
                                 "--claim", "gain"])
    assert "missing executable" in message, message
    saved = sys.modules.get("pesq")
    sys.modules["pesq"] = None  # import pesq now fails
    try:
        message = gate_error(gates, ["--vectors", vectors.parent] + common)
    finally:
        if saved is None:
            del sys.modules["pesq"]
        else:
            sys.modules["pesq"] = saved
    assert "needs NumPy, SciPy, pystoi and pesq" in message and "pesq" in message.split("missing:")[-1], message
    verify_link_gate_runs(gates, tools, vectors.parent, root)
    verify_identity_check(gates, root)
    if importlib.util.find_spec("numpy") is None or importlib.util.find_spec("scipy") is None:
        print("NumPy or SciPy not available: link simulation checks skipped")
        return
    verify_radio_links(gates, reframer, root)
    verify_dstar_air_order(gates, reframer, root)
    verify_kinds_records(gates, evaluator, reframer, root)
    verify_worker_reads(gates, evaluator, reframer, root)
    if importlib.util.find_spec("pystoi") is None or importlib.util.find_spec("pesq") is None:
        print("pystoi or pesq not available: extended-STOI seeding checks skipped")
        return
    verify_estoi_seed(gates, root)
    verify_run_identities(gates, evaluator, vectors.parent, root)
    print("link simulation, extended-STOI seeding and run identity checks: ran")


def fnv1a(cells):
    """FNV-1a over cell numbers, as tests/test_quality_dvsi.c's test_bijection() hashes a layout's cells."""
    value = 2166136261
    for cell in cells:
        value = ((value ^ cell) * 16777619) & 0xFFFFFFFF
    return value


def verify_dstar_air_order(gates, reframer, root):
    """The tool sends D-STAR's bits in air order, bit i & 7 of DV data byte i >> 3: its cells are the ones
    tests/test_quality_dvsi.c pins for the "ambe2400" layout (hash 0x77B5C5C4), where each air bit's cell is
    the one mbe_decodeDStarDVData() sets for that bit. DVSI's D-STAR file bytes are those DV data bytes: the
    importer (mbe_quality_reframe --from-dvsi) hands them to mbe_decodeDStarDVData(), which reads each byte
    LSB first. file_cells() numbers the file's bit positions MSB first, so file bit 8 (i >> 3) + 7 - (i & 7)
    is air bit i. Rate 33's bits go in the order of its file bytes, MSB first."""
    import numpy as np
    import radio_links as rl

    work = root / "air"
    work.mkdir(exist_ok=True)
    imported = gates.file_cells(reframer, "ambe2400", work)
    sent = gates.sent_cells(reframer, "ambe2400", work)
    assert fnv1a(sent) == 0x77B5C5C4, hex(fnv1a(sent))
    assert all(imported[8 * (i >> 3) + 7 - (i & 7)] == sent[i] for i in range(72))
    rate33_sent, rate33_file = gates.sent_cells(reframer, "ambe2450", work), gates.file_cells(reframer, "ambe2450",
                                                                                                work)
    assert rate33_sent == rate33_file
    # load_bits() hands the links each frame's bits in the order sent.
    vectors = root / "air-vectors"
    for directory in ("dstar", "r33"):
        (vectors / directory).mkdir(parents=True, exist_ok=True)
    raw = np.random.default_rng(31).integers(0, 256, 9 * 3, dtype=np.uint8)
    for directory in ("dstar", "r33"):
        (vectors / directory / "dam.bit").write_bytes(raw.tobytes())
    context = {"vectors": vectors}
    dstar = gates.load_bits(context, "dstar", "ambe2400", "dam", 3)
    r33 = gates.load_bits(context, "r33", "ambe2450", "dam", 3)
    for f in range(3):
        frame = raw[9 * f:9 * f + 9]
        assert dstar[f].tolist() == [(int(frame[i >> 3]) >> (i & 7)) & 1 for i in range(72)]
        assert r33[f].tolist() == [(int(frame[i >> 3]) >> (7 - (i & 7))) & 1 for i in range(72)]
    assert rl.send_order("ambe2400")[:9] == [7, 6, 5, 4, 3, 2, 1, 0, 15]


def verify_bound_tolerance(gates):
    """A computed value meets a declared bound within quality_support.BOUND_TOLERANCE: shares and means at a bound
    but for their last place pass (each rise, each drop, a table limit), and values over it by more fail."""
    sets = ("links", "kinds", "hard-dstar")

    def failed(change):
        results = fake_results(gates, sets)
        for record in results:
            change(record)
        return {name for name, _ in failing(gates, results)}

    def one(record, set_="links", condition="steady 8 dB"):
        return record["set"] == set_ and record["link"] == "dstar" and record["condition"] == condition and (
            set_ == "hard-dstar" or record["recording"] == "dam")

    def loud(before, after):
        def change(record):
            if one(record):
                record["baseline"]["loud"], record["candidate"]["loud"] = before / 3000 * 100, after / 3000 * 100
        return change

    # 4 and 28 loud frames of 3,000: a rise of 0.8 points, the bound, computed as 0.8000000000000002.
    assert 28 / 3000 * 100 - 4 / 3000 * 100 > 0.8
    assert "links-each-loud" not in failed(loud(4, 28))
    assert "links-each-loud" in failed(loud(4, 29))

    def stoi(value, **where):
        def change(record):
            if one(record, **where):
                record["candidate"]["stoi"] = value
        return change

    # A drop of 0.006 STOI, the each-recording bound, computed as 0.006000000000000005; a millionth more fails.
    assert 0.894 - 0.9 < -0.006
    assert "links-each-stoi" not in failed(stoi(0.894))
    assert "links-each-stoi" in failed(stoi(0.894 - 1e-6))
    # The table: 0.875 against 0.85 declared, tolerance 0.02 + 0.005, computed as 0.025000000000000022.
    assert abs(0.875 - 0.85) > 0.025
    assert "hard-dstar-stoi" not in failed(stoi(0.875, set_="hard-dstar", condition="steady 0.68 sigma"))
    assert "hard-dstar-stoi" in failed(stoi(0.875 + 1e-6, set_="hard-dstar", condition="steady 0.68 sigma"))


def verify_report_files(gates, root):
    """The report is written private and valid: over files group and others may read its files are 0600 (where the platform
    has such modes), as a retained notice is; a nonfinite score is written as null, the limits that need it fail
    as missing, and quality_support.load_json() reads the report."""
    from quality_support import digest, load_json
    from reference_provenance import retain_dataset

    out = root / "report-files"
    out.mkdir(exist_ok=True)
    sets = ("links", "kinds", "hard-dstar")
    meta = {"claim": "gain", "wall_seconds": 1.0, "packages": {"numpy": "9.9"}, "frames": gates.frames_scored(sets),
            "libraries": {role: {"path": f"/{role}/libmbe-neo.so.2", "sha256": role[0] * 64}
                          for role in ("baseline", "candidate")}}
    for name in ("link_gates.json", "link_gates.md"):
        readable_by_others(out / name, "old\n")
    results = fake_results(gates, sets)
    results[0]["candidate"]["stoi"] = float("nan")
    with contextlib.redirect_stdout(io.StringIO()):
        status = gates.finish(out, results, sets, meta)
    assert status == 1, status
    private_output(out / "link_gates.json")
    private_output(out / "link_gates.md")
    assert sorted(path.name for path in out.iterdir()) == ["link_gates.json", "link_gates.md"], list(out.iterdir())
    report = load_json(out / "link_gates.json")
    assert report["streams"][0]["candidate"]["stoi"] is None, report["streams"][0]
    scope = f"{results[0]['link']} / {results[0]['condition']}"
    statuses = {row["id"]: row["status"] for row in report["limits"] if row["scope"] == scope}
    assert statuses["links-mean-stoi"] == "ERROR" and statuses["links-each-stoi"] == "ERROR", statuses
    assert not any(row["status"] == "FAIL" for row in report["limits"]), report["limits"]
    assert "nan" not in (out / "link_gates.md").read_text()
    # A retained notice of the reference data, written over a file group and others may read.
    data = root / "notice-data"
    data.mkdir(exist_ok=True)
    (data / "NOTICE.txt").write_text("notice\n")
    manifest = data / "dvsi-manifest.json"
    manifest.write_text(json.dumps({"acquisition": {"notices": [{"file": "NOTICE.txt",
                                                                 "sha256": digest(data / "NOTICE.txt")}]}}))
    (out / "notices").mkdir(exist_ok=True)
    readable_by_others(out / "notices" / "0-NOTICE.txt", "old\n")
    retained = retain_dataset(manifest, out, gates.write_private)
    assert retained["notices"][0]["file"] == "notices/0-NOTICE.txt", retained
    assert (out / "notices" / "0-NOTICE.txt").read_text() == "notice\n"
    private_output(out / "notices" / "0-NOTICE.txt")


def verify_worker_reads(gates, evaluator, reframer, root):
    """What a worker reads is checked against what it asked for: a vector with a frame too few or a partial
    frame, a decode of another number of frames and a cached reference of another length each end the task
    with status 2 and a message naming the file; a link refuses frames that do not fill whole bursts."""
    import numpy as np
    import radio_links as rl

    tools = Path(evaluator).resolve().parent
    vectors, work = root / "read-vectors", root / "read-work"
    (vectors / "dstar").mkdir(parents=True, exist_ok=True)
    (work / "references").mkdir(parents=True, exist_ok=True)
    context = {"vectors": vectors, "evaluator": Path(evaluator).resolve(), "work": work,
               "libs": {"baseline": tools, "candidate": tools},
               "cells": {codec: gates.sent_cells(reframer, codec, work) for codec in ("ambe2400", "ambe2450")}}
    task = next(t for t in gates.plan(("links",)) if t["link"] == "dstar" and t["recording"] == "dam")
    vector = vectors / "dstar" / "dam.bit"
    frames = gates.frames_used("links", "dam")

    def status_of(action):
        stream = io.StringIO()
        with contextlib.redirect_stderr(stream):
            status = gates.guarded(action)
        return status, stream.getvalue()

    for size in (9 * (frames - 1), 9 * frames + 1):
        vector.write_bytes(bytes(size))
        status, message = status_of(lambda: gates.run_task(context, task))
        assert status == 2 and str(vector) in message, (size, status, message)
    vector.write_bytes(bytes(9 * frames))
    loaded = gates.load_bits(context, "dstar", "ambe2400", "dam", frames)
    assert loaded.shape == (frames, 72), loaded.shape
    rows = work / "two.rows"
    rows.write_text(("0" * 96 + "\n") * 2)
    status, message = status_of(lambda: gates.decode(context, "baseline", "ambe2400", rows, work / "two", False, 3))
    assert status == 2 and str(rows) in message and "for 3 frames sent" in message, (status, message)
    decoded = gates.decode(context, "baseline", "ambe2400", rows, work / "two", False, 2)
    assert decoded["pcm"].shape == (2, 160), decoded["pcm"].shape
    bits = np.zeros((3, 72), np.uint8)
    cache = work / "references" / "ref-ambe2400-dam-3-hard.npz"
    np.savez(cache, pcm=np.zeros((2, 160)), flags=np.zeros(2, int), bits=np.array(["0" * 49] * 2))
    status, message = status_of(lambda: gates.reference_decode(context, "ambe2400", "dam", bits, True, work))
    assert status == 2 and str(cache) in message, (status, message)
    status, message = status_of(lambda: rl.transmit("dqpsk6000", np.zeros((5, 72), np.uint8), 9, 0,
                                                    np.random.default_rng(1)))
    assert status == 2 and "whole bursts" in message, (status, message)


def verify_kinds_records(gates, evaluator, reframer, root):
    """One kinds task on made-up frames, decoding and scoring stubbed: thirteen records, each kind's
    bit_errors those of the bits the decoder was given after the edit and link_bit_errors the link's own,
    and every stream its own extended-STOI seed."""
    import numpy as np

    tools = Path(evaluator).resolve().parent
    vectors, work = root / "kinds-vectors", root / "kinds-work"
    (vectors / "dstar").mkdir(parents=True, exist_ok=True)
    (work / "references").mkdir(parents=True, exist_ok=True)
    frames = gates.frames_used("kinds", "dam")
    (vectors / "dstar" / "dam.bit").write_bytes(
        np.random.default_rng(5).integers(0, 256, 9 * frames, dtype=np.uint8).tobytes())
    context = {"vectors": vectors, "evaluator": Path(evaluator).resolve(), "work": work,
               "libs": {"baseline": tools, "candidate": tools},
               "cells": {codec: gates.sent_cells(reframer, codec, work) for codec in ("ambe2400", "ambe2450")}}
    seeds = []

    def stub(context, codec, reference, cell_bits, cell_rel, hard, work, tag, estoi_seed):
        seeds.append(estoi_seed)
        return {"baseline": {}, "candidate": {}, "identical": True}

    task = next(t for t in gates.plan(("kinds",)) if t["link"] == "dstar" and t["recording"] == "dam")
    saved = gates.score_received
    gates.score_received = stub
    try:
        records = gates.run_task(context, task)
    finally:
        gates.score_received = saved
    assert [r["kind"] for r in records] == list(gates.KINDS)
    by_kind = {r["kind"]: r for r in records}
    link = by_kind["equal"]["link_bit_errors"]
    assert 0 < link < 20 and all(r["link_bit_errors"] == link for r in records)
    for kind in ("equal", "four levels", "marks 0/255 at 128"):
        assert by_kind[kind]["bit_errors"] == link, kind  # these edit confidences only
    for kind in ("parity bits missing", "43 of 72 bits missing", "43 of 72 bits faded, 1 to 5"):
        assert by_kind[kind]["bit_errors"] != link, kind  # these replace bits with random ones
    assert seeds == [gates.stream_seed(r) for r in records] and len(set(seeds)) == len(seeds)


def verify_estoi_seed(gates, root):
    """Extended STOI draws from NumPy's global generator; score() seeds it, so the same inputs score the
    same twice and in another process, and the seed matters where a stretch is muted."""
    import numpy as np

    rng = np.random.default_rng(11)
    envelope = np.repeat(rng.uniform(200, 3000, 25), 1280)
    speech = (rng.normal(size=envelope.size) * envelope).astype(np.int16).astype(float)
    muted = speech.copy()
    muted[8000:16000] = 0
    reference = {"pcm": speech.reshape(-1, 160), "flags": [0] * 200, "bits": ["0" * 49] * 200}
    decoded = {"pcm": muted.reshape(-1, 160), "flags": [0] * 200, "bits": ["0" * 49] * 200}
    first = gates.score(reference, decoded, False, 1234)["estoi"]
    again = gates.score(reference, decoded, False, 1234)["estoi"]
    other = gates.score(reference, decoded, False, 1235)["estoi"]
    assert again == first and other != first, (first, again, other)
    np.save(root / "speech.npy", speech)
    np.save(root / "muted.npy", muted)
    program = (
        "import sys; sys.path.insert(0, sys.argv[1]); import numpy as np; import link_gates as g; "
        "s, m = np.load(sys.argv[2]), np.load(sys.argv[3]); "
        "r = {'pcm': s.reshape(-1, 160), 'flags': [0] * 200, 'bits': ['0' * 49] * 200}; "
        "d = {'pcm': m.reshape(-1, 160), 'flags': [0] * 200, 'bits': ['0' * 49] * 200}; "
        "print(repr(g.score(r, d, False, 1234)['estoi']))")
    result = subprocess.run([sys.executable, "-c", program, str(Path(gates.__file__).parent),
                             str(root / "speech.npy"), str(root / "muted.npy")],
                            capture_output=True, text=True, timeout=120, check=True)
    assert result.stdout.strip() == repr(first), (result.stdout, first)
    record = {"set": "links", "link": "dstar", "condition": "steady 6 dB", "recording": "dam"}
    assert gates.stream_seed(record) == gates.stream_seed(dict(record))
    assert gates.stream_seed(record) != gates.stream_seed(dict(record, recording="clean"))


def report_cells(text, prefix):
    """The cells of the report's table row that starts with `prefix`."""
    row = next(line for line in text.splitlines() if line.startswith(prefix))
    return [cell.strip() for cell in row.strip().strip("|").split("|")]


def verify_link_gate_runs(gates, tools, vectors, root):
    """Exit status 2 for a run error, leaving no work files; 0 and 1 from the limits; the report's record, its
    counts of recordings those of the material scored and a missing value printed in its place."""
    out, empty = root / "gate-run", root / "no-library"
    empty.mkdir(exist_ok=True)
    args = argparse.Namespace(vectors=vectors / "tv-rc", tools=tools, baseline_lib=empty, out=out,
                              sets=("links",), jobs=1, claim="gain", material="development")
    stream = io.StringIO()
    with contextlib.redirect_stderr(stream):
        status = gates.guarded(lambda: gates.run(args))
    assert status == 2, status
    assert "RuntimeError" in stream.getvalue() and "baseline" in stream.getvalue(), stream.getvalue()
    assert [path.name for path in out.iterdir()] == [], list(out.iterdir())
    sets = ("links", "kinds", "hard-dstar")
    meta = {"claim": "no-regression", "wall_seconds": 1.0, "packages": {"numpy": "9.9"},
            "frames": gates.frames_scored(sets),
            "libraries": {role: {"path": f"/{role}/libmbe-neo.so.2", "sha256": role[0] * 64}
                          for role in ("baseline", "candidate")}}
    with contextlib.redirect_stdout(io.StringIO()):
        status = gates.finish(out, fake_results(gates, sets), sets, meta)
    assert status == 0, status
    text = (out / "link_gates.md").read_text()
    assert "Claim: no-regression" in text and "b" * 64 in text and "numpy 9.9" in text and "single bits" in text
    assert "| links | 4fsk2400-shared | 28767 | 28748 | 19 |" in text and "C0 wrong, played %" in text, text
    assert "Kinds: means over each link's four conditions and six recordings." in text, text
    assert "mean STOI of the twelve recordings" in text, text
    # Hard-decision rows carry no PESQ: each role's cell keeps its five places, the third n/a.
    cells = report_cells(text, "| hard-dstar | dstar | steady 0.68 sigma |")
    assert cells[4].split() == ["0.900", "0.850", "n/a", "1.0", "0.0"], cells
    assert cells[5].split() == ["0.850", "0.850", "n/a", "0.7", "0.0"], cells
    report = json.loads((out / "link_gates.json").read_text())
    assert report["claim"] == "no-regression" and report["frames"] == gates.frames_scored(sets)
    private_output(out / "link_gates.md")
    private_output(out / "link_gates.json")
    failed = fake_results(gates, sets)
    failed[0]["candidate"]["stoi"] -= 0.1
    with contextlib.redirect_stdout(io.StringIO()):
        status = gates.finish(out, failed, sets, meta)
    assert status == 1, status
    verify_final_report(gates, root)


def verify_final_report(gates, root):
    """With the final material every count of recordings the report and the limits in its JSON give is the
    two held-out recordings', in both sets."""
    out = root / "gate-run-final"
    out.mkdir(exist_ok=True)
    sets = ("links", "kinds")
    meta = {"claim": "gain", "material": "final", "wall_seconds": 1.0, "packages": {"numpy": "9.9"},
            "frames": gates.frames_scored(sets, "final"),
            "libraries": {role: {"path": f"/{role}/libmbe-neo.so.2", "sha256": role[0] * 64}
                          for role in ("baseline", "candidate")}}
    with contextlib.redirect_stdout(io.StringIO()):
        status = gates.finish(out, fake_results(gates, sets, "final"), sets, meta)
    assert status == 0, status
    text = (out / "link_gates.md").read_text()
    assert "Kinds: means over each link's four conditions and two recordings." in text, text
    assert "mean STOI of the two recordings" in text, text
    # "twelve" only where the final note names what the fading-wins limit needs; "six" nowhere.
    assert text.count("twelve") == 1 and "development material's twelve recordings" in text, text
    assert " six " not in text, text
    assert "| links | 4fsk2400-shared | 3922 | 3920 | 2 |" in text, text
    report = json.loads((out / "link_gates.json").read_text())
    stoi = [row for row in report["limits"] if row["id"] == "links-mean-stoi"]
    assert stoi and all(row["protects"].endswith("(mean STOI of the two recordings)") for row in stoi), stoi
    assert not any("twelve" in row["protects"] or "six" in row["protects"] for row in report["limits"])
    assert report["material_note"] == gates.FINAL_NOTE and "irstia and mark" in gates.FINAL_NOTE


def verify_identity_check(gates, root):
    """check_unchanged() passes when no file changed since file_identities() and fails, naming the file, when
    one changed or is gone."""
    files = root / "identities"
    files.mkdir(exist_ok=True)
    first, second = files / "first", files / "second"
    first.write_bytes(b"one")
    second.write_bytes(b"two")
    before = gates.file_identities([first, second])
    gates.check_unchanged(before)
    for change in (lambda: second.write_bytes(b"three"), second.unlink):
        change()
        try:
            gates.check_unchanged(before)
        except RuntimeError as error:
            message = str(error)
        else:
            raise AssertionError("a changed file passed the identity check")
        assert str(second.resolve()) in message and str(first.resolve()) not in message, message


def copy_build(tools, copied):
    """The evaluator, the reframer and the library files and links of `tools` copied into `copied`, links as
    links; returns the SONAME link (libmbe-neo.so.N), which the evaluator asks the loader for."""
    soname = None
    for path in [tools / "mbe_quality_eval", tools / "mbe_quality_reframe"] + sorted(tools.glob("libmbe-neo.so*")):
        if path.is_symlink():
            os.symlink(os.readlink(path), copied / path.name)
            if re.fullmatch(r"libmbe-neo\.so\.[0-9]+", path.name):
                soname = copied / path.name
        else:
            shutil.copy(path, copied / path.name)
    assert soname is not None, sorted(path.name for path in copied.iterdir())
    return soname


def identity_run(gates, stub, copied, vectors, out):
    """A run of `copied` with gates.plan stubbed by `stub`: its status and what it printed on stderr."""
    args = argparse.Namespace(vectors=vectors / "tv-rc", tools=copied, baseline_lib=copied, out=out,
                              sets=("links",), jobs=1, claim="gain", material="development")
    stream, saved = io.StringIO(), gates.plan
    gates.plan = stub
    try:
        with contextlib.redirect_stderr(stream), contextlib.redirect_stdout(io.StringIO()):
            status = gates.guarded(lambda: gates.run(args))
    finally:
        gates.plan = saved
    return status, stream.getvalue()


def verify_run_identities(gates, evaluator, vectors, root):
    """A run whose reframer changes, whose SONAME link is repointed to another library file (the old one left
    in place), or one of whose vectors is replaced by other data of the same length, between the first and the
    last decode stops with status 2, naming the file or the selection, and writes no report; unchanged, the same
    run reports, with the vectors' hashes. Copies of the tools and the library stand for a
    build, in a private directory beside the build's own (not under the temporary root, which may be
    mounted noexec); the plan is stubbed to no streams."""
    tools = Path(evaluator).resolve().parent
    copied = Path(tempfile.mkdtemp(prefix="link-gates-identity-", dir=tools))
    try:
        soname = copy_build(tools, copied)
        reframer = copied / "mbe_quality_reframe"
        original = soname.resolve()
        other = copied / f"{original.name}.other"
        shutil.copy(original, other)

        def rebuilt(sets, material="development"):
            with open(reframer, "ab") as stream:
                stream.write(b"\0")
            return []

        def repointed(sets, material="development"):
            link = copied / "repointed.link"
            os.symlink(other.name, link)
            os.replace(link, soname)
            return []

        vector = vectors / "tv-rc" / "r33" / "tia11.bit"
        kept = vector.read_bytes()

        def replaced(sets, material="development"):
            other_data = vectors / "tia11.bit.new"
            other_data.write_bytes(bytes(range(256)) * (len(kept) // 256) + bytes(len(kept) % 256))
            os.replace(other_data, vector)
            return []

        def unchanged(sets, material="development"):
            return []

        status, message = identity_run(gates, rebuilt, copied, vectors, root / "identity-run-rebuilt")
        assert status == 2 and "changed during the run" in message and str(reframer.resolve()) in message, message
        assert not (root / "identity-run-rebuilt" / "link_gates.md").exists()
        status, message = identity_run(gates, repointed, copied, vectors, root / "identity-run-repointed")
        assert status == 2, (status, message)
        assert "baseline: the loader selected" in message and str(original) in message and str(other) in message, \
            message
        assert original.is_file() and soname.resolve() == other.resolve()
        assert not (root / "identity-run-repointed" / "link_gates.md").exists()
        try:
            status, message = identity_run(gates, replaced, copied, vectors, root / "identity-run-replaced")
        finally:
            vector.write_bytes(kept)
        assert status == 2 and "changed during the run" in message and str(vector) in message, (status, message)
        assert not (root / "identity-run-replaced" / "link_gates.md").exists()
        status, message = identity_run(gates, unchanged, copied, vectors, root / "identity-run-unchanged")
        assert status == 0, (status, message)
        assert (root / "identity-run-unchanged" / "link_gates.md").is_file()
        report = json.loads((root / "identity-run-unchanged" / "link_gates.json").read_text())
        assert report["vectors_sha256"]["r33/tia11.bit"] == gates.file_sha256(vector), report["vectors_sha256"]
        assert len(report["vectors_sha256"]) == 2 * len(gates.RECORDINGS), sorted(report["vectors_sha256"])
    finally:
        shutil.rmtree(copied)


def verify_radio_links(gates, reframer, root):
    import numpy as np
    import radio_links as rl

    bits = np.random.default_rng(253).integers(0, 2, (240, 72)).astype(np.uint8)
    # Measured with these bits and seed 1 (D-STAR 6.1%, 4FSK 2400 shared 6.7%, 4800 shared 7.7%, 4800
    # separate 7.9%, DQPSK 7.4%), and on DVSI's recordings 5.9, 7.1, 8.2, 8.1 and 7.2%.
    lowest = {"dstar": (5, 0.045, 0.075), "4fsk2400-shared": (4, 0.055, 0.095), "4fsk4800-shared": (4, 0.06, 0.10),
              "4fsk4800-separate": (4, 0.065, 0.10), "dqpsk6000": (6, 0.055, 0.09)}
    # The report's frames a burst are the links' own.
    assert gates.FRAMES_A_BURST == {link: entry[3] for link, entry in rl.LINKS.items()}, gates.FRAMES_A_BURST
    for link, (snr, low, high) in lowest.items():
        hard, confidence = rl.transmit(link, bits[:48], 40, 0, np.random.default_rng(1))
        assert np.array_equal(hard, bits[:48]), link
        assert confidence.min() >= 200 and confidence.mean() >= 240, (link, confidence.min(), confidence.mean())
        hard, confidence = rl.transmit(link, bits, snr, 0, np.random.default_rng(1))
        assert low <= (hard != bits).mean() <= high, (link, (hard != bits).mean())
        assert confidence[hard != bits].mean() < confidence[hard == bits].mean(), link
        again = rl.transmit(link, bits, snr, 10, np.random.default_rng(7))
        repeated = rl.transmit(link, bits, snr, 10, np.random.default_rng(7))
        reseeded = rl.transmit(link, bits, snr, 10, np.random.default_rng(8))
        assert all(np.array_equal(a, b) for a, b in zip(again, repeated)), link
        assert not np.array_equal(again[1], reseeded[1]), link
    faded = [rl.hard_channel(bits, 0.8, 1, np.random.default_rng(3)) for _ in range(2)]
    steady = rl.hard_channel(bits, 0.8, 0, np.random.default_rng(3))
    assert np.array_equal(faded[0], faded[1])
    assert 0.08 < (steady != bits).mean() < 0.13
    # Four-level symbols: both metrics 255 at a nominal level; 0.5 (half way to the sign boundary) and 2.2
    # (near the size boundary) by hand: |min(d1, d3) - min(d2, d4)| x 255 / 4 rounded, d the squared
    # distances from 1, 3, -1 and -3.
    m0, m1 = rl.dibit_confidences(np.array([1.0, -3.0, 0.5, -0.5, 2.2, 1.9]))
    assert m0.tolist() == [255, 255, 128, 128, 255, 255] and m1.tolist() == [255, 255, 255, 255, 51, 26]
    # Phase steps: a step of pi (4) carries nothing, 2 (90 degrees off both neighbours) no size bit, 3.75 is
    # capped at its distance from 3: (1 - 0.75) x 255 + 0.5, floored, 64.
    m0, m1 = rl.phase_confidences(np.array([1.0, 4.0, 2.0, 2.5, -2.5, 3.75]))
    assert m0.tolist() == [255, 0, 255, 255, 255, 64] and m1.tolist() == [255, 0, 0, 128, 128, 64]
    hard, _ = rl.dibit_decisions(np.array([1.0, 3.0, -1.0, -3.0] * 9), *rl.dibit_confidences(
        np.array([1.0, 3.0, -1.0, -3.0] * 9)), (1, 72))
    assert hard[0, :8].tolist() == [0, 0, 0, 1, 1, 0, 1, 1]
    # The file-bit to cell mapping is the importer's: DVSI frames through mbe_quality_reframe --from-dvsi
    # give the rows the mapping builds.
    work = root / "links"
    work.mkdir(exist_ok=True)
    frames = np.random.default_rng(9).integers(0, 256, (5, 9)).astype(np.uint8)
    vector, rows = work / "frames.bit", work / "frames.txt"
    vector.write_bytes(frames.tobytes())
    for codec in ("ambe2400", "ambe2450"):
        cells = gates.file_cells(reframer, codec, work)
        run(reframer, "--codec", codec, "--from-dvsi", vector, "--out", rows)
        cell_bits, _ = rl.frame_cells(np.unpackbits(frames, axis=1), np.zeros((5, 72), np.uint8), cells)
        assert rows.read_text() == rl.hard_rows(cell_bits), codec
        soft = rl.soft8_rows(*rl.frame_cells(np.unpackbits(frames, axis=1), np.full((5, 72), 200, np.uint8), cells))
        assert [len(row) for row in soft.splitlines()] == [288] * 5 and soft.count("c8") == 5 * 72, codec


if __name__ == "__main__":
    verify_dvsi_selection()
    verify_python37()
    with tempfile.TemporaryDirectory(prefix="mbe-quality-tools-") as directory:
        # Children inherit this permissive mask; outputs must still be private.
        old_mask = os.umask(0)
        try:
            verify(sys.argv[1], sys.argv[2], Path(directory))
            verify_waveform(sys.argv[1], Path(directory))
            verify_int16_entry_points(sys.argv[1], sys.argv[2], Path(directory))
            verify_soft8(sys.argv[1], sys.argv[2], Path(directory))
            # The link gates refuse an LD_PRELOAD that ctest's caller may have set; their checks run without it.
            with environment("LD_PRELOAD", None):
                verify_link_gates(sys.argv[1], sys.argv[2], Path(directory))
        finally:
            os.umask(old_mask)
