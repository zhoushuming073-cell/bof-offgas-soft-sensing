"""Reproduce LONDON_PROTOCOL.md. Keep make_air.py and the protocol alongside.
Python >=3.11, pandas 2.2.3, NumPy 2.3.5. No raw records written to outputs.
Usage: python make_london.py --out reproducible  # ~345 MiB download in memory
       python make_london.py --input /path/to/nodefiles --out reproducible
"""
import argparse
import csv
from hashlib import sha256
import io
import json
from pathlib import Path
from urllib.request import urlopen

import numpy as np
import pandas as pd

from make_air import require, ridge

SHA = "2efb7b335ee3266cc724772b8c8b04e3ff361bbe"
BASE = f"https://media.githubusercontent.com/media/AndresMercad0/qm-airquality-network-data/{SHA}/data/"
LOCK = "f23c147d36a8a1e1b3d7495664806c2e25243021db12ddde0dcb754a237db6a0"
HASH = {
    "node_3.csv": "70be1ec7140f3cd2c539214a4e4b8dfdf81751a9636e16cf5f6988fc44ce4d3f",
    "node_5.csv": "86e8e0e94432f532e39aa10e5d69b99374016a64009e54d3d2ccd0760b00984f",
    "reference/node_TH2_MER.csv": "17206f9952d9006bca1ee8c8623e3def9fd768bd94d503ddaebf781eb2c59c27",
    "reference/node_TH7_KEMP.csv": "9519a5287f9cb420c2c07ff7987c0d464c4ddad474cddc9193b5d2c68c779754"}
SITE = {3: "TH2_MER", 5: "TH7_KEMP"}
FEATURES = ["no2_low_mgsv2_raw", "temperature_low_sht45_celsius",
            "humidity_low_sht45_percentage", "no2_mid_alphasense_op1_voltage",
            "no2_mid_alphasense_op2_voltage"]
LABEL = "no2_high_met_one_ug_m3"
START, CUT, END = [pd.Timestamp(s, tz="UTC") for s in
                   ("2025-04-21", "2025-10-20", "2026-06-08")]


def fetch(folder, file, cols):
    if folder is None:
        with urlopen(BASE + file, timeout=240) as f:
            payload = f.read()
    else:
        path = folder / file
        if not path.is_file():
            path = folder / Path(file).name
        payload = path.read_bytes()
    require(sha256(payload).hexdigest() == HASH[file], f"{file}: hash mismatch")
    data = pd.read_csv(io.BytesIO(payload), usecols=["timestamp_utc", *cols])
    data.index = pd.to_datetime(data.pop("timestamp_utc"), format="ISO8601", utc=True)
    require(data.index.is_unique and not data.index.hasnans, f"{file}: bad time index")
    mask = (data.index >= START) & (data.index < END)
    data = data.loc[mask, cols].sort_index()
    return data.loc[np.isfinite(data.to_numpy()).all(axis=1)]


def aligned(folder, site):
    raw = fetch(folder, f"node_{site}.csv", FEATURES)
    reference = fetch(folder, f"reference/node_{SITE[site]}.csv", [LABEL])
    require(reference.index.equals(reference.index.floor("15min")), "off-grid reference")
    grouped = raw.resample("15min", closed="left", label="left")
    averages = grouped.mean().loc[grouped.size() >= 10]
    paired = averages.join(reference, how="inner", validate="one_to_one")
    blocks = paired.resample("4h", closed="left", label="left")
    out = blocks.mean().loc[blocks.size() >= 12]
    require(np.isfinite(out.to_numpy()).all(), "nonfinite block value")
    return out


def evaluate(tables, src, dst):
    panel = f"london_{src}to{dst}_NO2"
    source = tables[src].loc[tables[src].index < CUT]
    require(len(source) >= 500, "insufficient source blocks")
    target = tables[dst].loc[tables[dst].index >= CUT]
    calendar = pd.date_range(CUT, END, freq="7D", inclusive="left")
    require(len(calendar) == 33, "bad calendar")
    out, weeks = [], []
    for start in calendar:
        until = start + pd.Timedelta(days=7)
        group = target.loc[(target.index >= start) & (target.index < until)]
        n = len(group)
        weeks.append(dict(start=start.date().isoformat(), end_exclusive=until.date().isoformat(),
                          n=n, unit=len(out)+1 if n >= 32 else None))
        if n < 32:
            continue
        base, augmented = [
            ridge(source[FEATURES[:p]].to_numpy(), source[LABEL].to_numpy(),
                  group[FEATURES[:p]].to_numpy()) for p in (3, 5)]
        y = group[LABEL].to_numpy()
        e, h = y - base, augmented - base
        B, A, Q = np.mean(e**2), np.mean(e*h), np.mean(h**2)
        require(np.isfinite([B, A, Q]).all() and min(B, Q) > 0 and
                A*A <= B*Q*(1 + 1e-12), "invalid moment matrix")
        require(np.isclose(B - 2*A + Q, np.mean((y - augmented)**2),
                           rtol=1e-12, atol=1e-11), "loss identity failure")
        out.append([panel, len(out) + 1, *[format(x, ".17g") for x in (B, A, Q)], n])
    require(len(out) >= 12 and sum(w["n"] for w in weeks) == len(target),
            "insufficient eligible weeks or unmatched blocks")
    audit = dict(panel=panel, train_node=src, test_node=dst, train_blocks=len(source),
                 test_blocks_before_week_filter=len(target),
                 test_blocks=sum(v[-1] for v in out), eligible_weeks=len(out), weeks=weeks)
    return out, audit


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", type=Path, help="Directory containing the four LFS files")
    p.add_argument("--out", type=Path, default=Path("."))
    args = p.parse_args()
    spec = Path(__file__).with_name("LONDON_PROTOCOL.md")
    require(sha256(spec.read_bytes().replace(b"\r\n", b"\n")).hexdigest() == LOCK,
            "protocol hash mismatch")
    tables = {site: aligned(args.input, site) for site in SITE}
    records, variants = [], []
    for src, dst in ((3, 5), (5, 3)):
        rows, checks = evaluate(tables, src, dst)
        records.extend(rows)
        variants.append(checks)
        print(checks["panel"], checks["train_blocks"], "training,",
              checks["test_blocks"], "target blocks,", len(rows), "target weeks")
    audit = dict(protocol_sha256=LOCK, source_snapshot=SHA, folder_url=BASE,
                 sha256=HASH, base=FEATURES[:3], added=FEATURES[3:],
                 reference=LABEL, directions=variants)
    args.out.mkdir(parents=True, exist_ok=True)
    with (args.out / "london_moments.csv").open("w", encoding="utf8", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["panel", "unit", "B", "A", "Q", "n"])
        writer.writerows(records)
    (args.out / "london_audit.json").write_text(
        json.dumps(audit, indent=2, ensure_ascii=False) + "\n", encoding="utf8")


if __name__ == "__main__":
    main()
