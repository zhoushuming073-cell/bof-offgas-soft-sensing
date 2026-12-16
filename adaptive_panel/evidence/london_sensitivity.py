"""Independent implementation of the post-hoc voltage conversion in LONDON_SENSITIVITY.md.
Data acknowledgement and transformation sources: see that file and LONDON_PROTOCOL.md.
Run alongside make_london.py and make_air.py. Raw network files can be supplied via --input.
"""
import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import pandas as pd

import make_london as m
from make_air import require, ridge

LOCK = "af331654f3a70c962d38c5084000b750a17d5a0bd3e7c540eae84a77d5419886"
Z = "electrochemical_no2_converted"
SHEETS = {3: (230.0, 233.0, 0.288), 5: (247.0, 245.0, -0.303)}


def matched(folder, site):
    # Device constants: Mercado-Velazquez et al., Sensors 2026, Table A6.
    raw = m.fetch(folder, f"node_{site}.csv", m.FEATURES)
    ref = m.fetch(folder, f"reference/node_{m.SITE[site]}.csv", [m.LABEL])
    a, b, gain = SHEETS[site]
    temperature = raw[m.FEATURES[1]]
    f = np.interp(temperature, np.arange(-30, 51, 10),
                  (1.3, 1.3, 1.3, 1.3, 1, .6, .4, .2, -1.5))
    signal = 1000*raw[m.FEATURES[3]] - a - f*(1000*raw[m.FEATURES[4]] - b)
    raw[Z] = signal * 46.0055*101325*.001 / (abs(gain)*8.314*(temperature+273.15))
    require(np.isfinite(raw[Z]).all(), "undefined converted value")
    quarters = raw.resample("15min", closed="left", label="left")
    paired = quarters.mean().loc[quarters.size() >= 10].join(ref, how="inner",
                                                            validate="one_to_one")
    blocks = paired.resample("4h", closed="left", label="left")
    return blocks.mean().loc[blocks.size() >= 12]


def assess(tables, src, dst, original, weeks):
    source, target = tables[src], tables[dst]
    source = source.loc[source.index < m.CUT]
    target = target.loc[target.index >= m.CUT].copy()
    panel = f"london_{src}to{dst}_NO2"
    weeks_original = next(v for v in weeks["directions"] if v["panel"] == panel)
    orig = original.loc[original["panel"] == panel].sort_values("unit")
    y = source[m.LABEL].to_numpy()
    cols = m.FEATURES[:3] + [Z]
    b, f = [ridge(source[cols[:p]].to_numpy(), y, target[cols[:p]].to_numpy())
            for p in (3, 4)]
    target["base"], target["aug"] = b, f
    target["week"] = (target.index - m.CUT).days // 7
    counts = target.groupby("week").size().reindex(range(33), fill_value=0)
    require(counts.tolist() == [v["n"] for v in weeks_original["weeks"]],
            "calendar or block count changed")
    eligible = target[target.week.isin(counts[counts >= 32].index)]
    rows, drift = [], {}
    for col in m.FEATURES + [Z]:
        x, z = source[col], eligible[col]
        drift[col] = dict(n_target=len(z), outside_source=int(((z<x.min()) | (z>x.max())).sum()),
                          mean_shift_sd=float((z.mean()-x.mean())/x.std(ddof=0)))
    for i, (week, g) in enumerate(eligible.groupby("week"), 1):
        e, h = g[m.LABEL] - g.base, g.aug - g.base
        B, A, Q = (e**2).mean(), (e*h).mean(), (h**2).mean()
        require(B > 0 and Q > 0 and A*A <= B*Q*(1+1e-12) and
                np.isclose(B - 2*A + Q, ((g[m.LABEL]-g.aug)**2).mean(),
                           rtol=1e-12, atol=1e-11), "invalid moments")
        prior = orig.iloc[i-1]
        require(prior.unit == i and prior.n == len(g) and
                np.isclose(B, prior.B, rtol=1e-12, atol=1e-11) and
                weeks_original["weeks"][week]["unit"] == i, "paired comparison changed")
        rows.append([panel + "_converted", i, *[format(x, ".17g") for x in (B, A, Q)], len(g)])
    require(len(rows) == len(orig), "omitted unit")
    return rows, drift


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", type=Path)
    p.add_argument("--out", type=Path, default=Path("."),
                   help="Directory with the locked London output CSV and JSON")
    args = p.parse_args()
    protocol = Path(__file__).with_name("LONDON_SENSITIVITY.md")
    require(sha256(protocol.read_bytes().replace(b"\r\n", b"\n")).hexdigest() == LOCK,
            "sensitivity protocol hash mismatch")
    original = pd.read_csv(args.out / "london_moments.csv")
    weeks = json.loads((args.out / "london_audit.json").read_text(encoding="utf8"))
    require(weeks["protocol_sha256"] == m.LOCK, "parent protocol mismatch")
    tables = {s: matched(args.input, s) for s in m.SITE}
    allrows, diagnostics = [], {"post_hoc": True, "protocol_sha256": LOCK}
    for src, dst in ((3, 5), (5, 3)):
        rows, drift = assess(tables, src, dst, original, weeks)
        diagnostics[rows[0][0]] = drift
        allrows.extend(rows)
    with (args.out / "london_converted.csv").open("w", encoding="utf8", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["panel", "unit", "B", "A", "Q", "n"])
        writer.writerows(allrows)
    (args.out / "london_shift.json").write_text(
        json.dumps(diagnostics, indent=2) + "\n", encoding="utf8")


if __name__ == "__main__":
    main()
