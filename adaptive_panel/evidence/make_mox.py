"""Reproduce MOX_PROTOCOL.md. Keep make_air.py in the same directory.
Usage: python make_mox.py --out reproducible  # public download ~175 MiB
       python make_mox.py --input modulation.zip --out reproducible
"""
import argparse
import csv
from datetime import datetime as DT, timedelta as TD
from hashlib import sha256
import io
import json
from pathlib import Path
from urllib.request import urlopen
from zipfile import ZipFile

import numpy as np

from make_air import require, ridge

URL = "https://archive.ics.uci.edu/static/public/487/gas+sensor+array+temperature+modulation.zip"
DIGEST = "cb5ce4a6af1a51b933d1979952d7845f0e9baac54e15a81a1e3599e8b85905d4"
INNER = "4a6b4e3609aeff297dcbed084e7c85f1c88a8c5219417afebe99281c369dcd11"
LOCK = "8dd5d680ab9bad465eae456d25cd4f4a2004eb29b7d49c6dc752abe3a8bece4d"
PANEL = "mox_chamber_CO"
HEADER = ["Time (s)", "CO (ppm)", "Humidity (%r.h.)", "Temperature (C)",
          "Flow rate (mL/min)", "Heater voltage (V)"] + [
              f"R{i} (MOhm)" for i in range(1, 15)]


def aggregate(z, filename):
    with z.open(filename) as f:
        header = f.readline().decode("ascii").strip().split(",")
        require(header == HEADER, f"schema changed in {filename}")
        table = np.loadtxt(f, delimiter=",", dtype=np.float64)
    t = table[:, 0]
    require(np.isfinite(t).all() and len(np.unique(t)) == len(t),
            "invalid or duplicate timestamps")
    require(t[0] == 0 and t[-1] == np.max(t) and t[-1] >= 90900,
            "incomplete run")
    selected = (t >= 900) & (t < 90900) & (t % 900 >= 300) & (t % 900 < 780)
    kept = table[selected]
    require(np.all(np.diff(kept[:, 0]) > 0), "backward step within retained windows")
    require(np.isfinite(kept).all() and (kept[:, 6:] > 0).all(), "bad selected readings")
    slots = (kept[:, 0] // 900).astype(int)
    bounds = np.searchsorted(slots, np.arange(1, 102))
    features, labels, counts = [], [], []
    for left, right in zip(bounds[:-1], bounds[1:]):
        part = kept[left:right]
        high = part[:, 5] > 0.55
        counts.append([int((~high).sum()), int(high.sum())])
        require(min(counts[-1]) >= 200, "too few records in a heater state")
        require(np.ptp(part[:, 1]) == 0, "CO not constant in selected window")
        labels.append(part[0, 1])
        # The block order keeps the first 16 features exactly nested in the full 30.
        blocks = [part[:, 2:4].mean(axis=0)]
        for band in (slice(6, 13), slice(13, 20)):
            for mask in (~high, high):
                blocks.append(np.log(part[mask, band]).mean(axis=0))
        features.append(np.concatenate(blocks))
    counts = np.asarray(counts)
    checks = {"file": filename, "elapsed_seconds": float(t[-1]),
              "raw_rows": len(table), "selected_rows": len(kept),
              "backward_steps": int(np.sum(np.diff(t) < 0)),
              "minimum_rows_low_high": [int(x) for x in counts.min(axis=0)],
              "slots": len(labels)}
    return np.stack(features), np.asarray(labels), checks


def build(data):
    require(sha256(data).hexdigest() == DIGEST, "UCI ZIP hash changed")
    with ZipFile(io.BytesIO(data)) as outer:
        inner = outer.read("gas-sensor-array-temperature-modulation.zip")
    require(sha256(inner).hexdigest() == INNER, "nested ZIP hash changed")
    audits, rows = [], []
    with ZipFile(io.BytesIO(inner)) as z:
        runs = sorted(s for s in z.namelist() if s.endswith(".csv"))
        require(len(runs) == 13 and runs[0] == "20160930_203718.csv", "runs changed")
        last = DT.min
        for j, name in enumerate(runs):
            start = DT.strptime(name, "%Y%m%d_%H%M%S.csv")
            require(start > last, "overlapping chamber runs")
            x, y, checks = aggregate(z, name)
            last = start + TD(seconds=checks["elapsed_seconds"])
            checks["unit"] = j if j else "train"
            audits.append(checks)
            require(x.shape == (100, 30) and y.shape == (100,), "incomplete slots")
            if not j:
                x0, y0 = x, y
                continue
            base, augmented = [ridge(x0[:, :n], y0, x[:, :n]) for n in (16, 30)]
            e, h = y - base, augmented - base
            B, A, Q = np.mean(e**2), np.mean(e*h), np.mean(h**2)
            require(np.isfinite([B, A, Q]).all() and min(B, Q) > 0 and
                    A*A <= B*Q*(1 + 1e-12), "invalid moment matrix")
            require(np.isclose(B - 2*A + Q, np.mean((y - augmented)**2),
                               rtol=1e-12, atol=1e-13), "loss identity failure")
            rows.append([PANEL, j, *[format(v, ".17g") for v in (B, A, Q)], len(y)])
    return rows, dict(panel=PANEL, protocol_sha256=LOCK, url=URL,
                      sha256=DIGEST, nested_sha256=INNER,
                      train_exposures=100, test_exposures=1200, runs=audits)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", type=Path, help="Local copy of the unmodified outer UCI ZIP")
    p.add_argument("--out", type=Path, default=Path("."))
    args = p.parse_args()
    protocol = Path(__file__).with_name("MOX_PROTOCOL.md")
    require(sha256(protocol.read_bytes().replace(b"\r\n", b"\n")).hexdigest() == LOCK,
            "protocol hash mismatch")
    if args.input:
        data = args.input.read_bytes()
    else:
        with urlopen(URL, timeout=240) as handle:
            data = handle.read()
    rows, audit = build(data)
    args.out.mkdir(parents=True, exist_ok=True)
    with (args.out / "mox_moments.csv").open("w", encoding="utf8", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["panel", "unit", "B", "A", "Q", "n"])
        writer.writerows(rows)
    (args.out / "mox_audit.json").write_text(
        json.dumps(audit, indent=2, ensure_ascii=False) + "\n", encoding="utf8")
    print(PANEL, audit["train_exposures"], "training,", audit["test_exposures"], "test exposures")


if __name__ == "__main__":
    main()
