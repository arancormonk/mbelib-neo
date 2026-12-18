#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-2.0-or-later
"""Exercise quality-tool alignment, frame widths and output permissions."""

import importlib.util
import json
import os
from pathlib import Path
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


if __name__ == "__main__":
    verify_dvsi_selection()
    with tempfile.TemporaryDirectory(prefix="mbe-quality-tools-") as directory:
        # Children inherit this permissive mask; outputs must still be private.
        old_mask = os.umask(0)
        try:
            verify(sys.argv[1], sys.argv[2], Path(directory))
            verify_waveform(sys.argv[1], Path(directory))
            verify_int16_entry_points(sys.argv[1], sys.argv[2], Path(directory))
        finally:
            os.umask(old_mask)
