"""Reproduce the fixed air-quality panel in AIR_PROTOCOL.md. Python 3.10+, NumPy.
Usage: python make_air.py --out reproducible  # public download in memory
       python make_air.py --input air+quality.zip --out reproducible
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

URL = "https://archive.ics.uci.edu/static/public/360/air+quality.zip"
DIGEST = "d4a64013fb385288a8a48d9d193ca7079b2e1bbddf6f8d458feb8c08ab2b8a2a"
LOCK = "ffb34131226f002074ce9b0790b4af5ae3110d412d83e968f37634274410c589"
FIELDS = ["CO(GT)", "PT08.S1(CO)", "T", "RH", "PT08.S2(NMHC)",
          "PT08.S3(NOx)", "PT08.S4(NO2)", "PT08.S5(O3)"]
PANEL = "air_quality_CO"
START, CUT, STOP = DT(2004, 3, 15), DT(2004, 10, 18), DT(2005, 4, 4)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def load(data):
    require(sha256(data).hexdigest() == DIGEST, "UCI archive hash changed")
    with ZipFile(io.BytesIO(data)) as z:
        blob = z.read("AirQualityUCI.csv")
    reader = csv.reader(io.StringIO(blob.decode("utf-8-sig")), delimiter=";")
    header = next(reader)
    require(header[:2] == ["Date", "Time"], "unexpected time columns")
    cols = [header.index(c) for c in FIELDS]
    days, rows = [], []
    n_total, n_blank = 0, 0
    for row in reader:
        if not any(x.strip() for x in row):
            n_blank += 1
            continue
        timestamp = DT.strptime(row[0] + " " + row[1], "%d/%m/%Y %H.%M.%S")
        require(timestamp == DT(2004, 3, 10, 18) + TD(hours=n_total),
                "non-hourly, reordered or duplicated clock label")
        n_total += 1
        if START <= timestamp < STOP:
            values = [float(row[j].strip().replace(",", ".") or "nan") for j in cols]
            if np.isfinite(values).all() and -200.0 not in values:
                days.append((timestamp - CUT).days // 7)
                rows.append(values)
    require(n_total == 9357 and timestamp == DT(2005, 4, 4, 14), "time coverage changed")
    return np.asarray(days), np.asarray(rows, dtype=float), {
        "n_timestamps": n_total, "n_blank_rows": n_blank,
        "n_excluded_partial_weeks": n_total - 55 * 168,
        "n_incomplete_in_full_weeks": 55 * 168 - len(days),
        "csv_sha256": sha256(blob).hexdigest()}


def ridge(train_x, train_y, test_x):
    scale = train_x.std(axis=0, ddof=0)
    require(np.all(scale > 0), "constant training column")
    mu, y0 = train_x.mean(axis=0), train_y.mean()
    z = (train_x - mu) / scale
    beta = np.linalg.solve(z.T @ z + 0.3 * len(z) * np.eye(z.shape[1]),
                           z.T @ (train_y - y0))
    return y0 + ((test_x - mu) / scale) @ beta


def build(data):
    weeks, table, audit = load(data)
    training, test = weeks < 0, weeks >= 0
    require(training.sum() >= 1000, "insufficient training records")
    preds = [ridge(table[training, 1:end], table[training, 0], table[test, 1:end])
             for end in (4, 8)]
    e, h = table[test, 0] - preds[0], preds[1] - preds[0]
    outputs, windows = [], []
    for j in range(24):
        mask = weeks[test] == j
        n = int(mask.sum())
        require(n >= 48, f"insufficient complete records in week {j+1}")
        ej, hj = e[mask], h[mask]
        B, A, Q = np.mean(ej**2), np.mean(ej*hj), np.mean(hj**2)
        require(np.isfinite([B, A, Q]).all() and min(B, Q) > 0 and
                A*A <= B*Q*(1 + 1e-12), "invalid moment matrix")
        loss = np.mean((table[test, 0][mask] - preds[1][mask])**2)
        require(np.isclose(B - 2*A + Q, loss, atol=1e-13, rtol=1e-12),
                "loss identity failure")
        outputs.append([PANEL, j + 1, *[format(x, ".17g") for x in (B, A, Q)], n])
        windows.append(dict(unit=j + 1, start=(CUT + TD(weeks=j)).date().isoformat(),
                            exclusive_stop=(CUT + TD(weeks=j+1)).date().isoformat(),
                            paired=n, missing=168-n))
    require(sum(row[-1] for row in outputs) == int(test.sum()), "coverage error")
    audit.update(dict(panel=PANEL, protocol_sha256=LOCK, url=URL, sha256=DIGEST,
                      response=FIELDS[0], base=FIELDS[1:4], added=FIELDS[4:],
                      training_rows=int(training.sum()), test_rows=int(test.sum()),
                      target_weeks=windows))
    return outputs, audit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, help="Local copy of the unmodified UCI ZIP")
    parser.add_argument("--out", type=Path, default=Path("."))
    args = parser.parse_args()
    protocol = Path(__file__).with_name("AIR_PROTOCOL.md")
    require(sha256(protocol.read_bytes().replace(b"\r\n", b"\n")).hexdigest() == LOCK,
            "protocol hash mismatch")
    if args.input:
        data = args.input.read_bytes()
    else:
        with urlopen(URL, timeout=120) as handle:
            data = handle.read()
    outputs, audit = build(data)
    args.out.mkdir(parents=True, exist_ok=True)
    with (args.out / "air_moments.csv").open("w", encoding="utf8", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["panel", "unit", "B", "A", "Q", "n"])
        writer.writerows(outputs)
    (args.out / "air_audit.json").write_text(
        json.dumps(audit, indent=2, ensure_ascii=False) + "\n", encoding="utf8")
    print(PANEL, audit["training_rows"], "training,", audit["test_rows"], "paired target rows")


if __name__ == "__main__":
    main()
