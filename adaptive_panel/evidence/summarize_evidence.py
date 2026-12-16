"""Summarize external panels at t=1. No model fitting, rank selection or inference.

Run: python summarize_evidence.py --path rebuilt --verify-against .
With no --path, summarize the CSVs beside this script to standard output.
"""
import argparse
import csv
import math
from pathlib import Path
from statistics import median
import sys

FILES = ("air_moments.csv", "mox_moments.csv", "london_moments.csv", "london_converted.csv")
FIELDS = ("panel", "unit", "B", "A", "Q", "n")


def check(ok, message):
    if not ok:
        raise ValueError(message)


def load(root):
    panels = {}
    for f in FILES:
        with (root / f).open(encoding="utf-8", newline="") as stream:
            table = csv.DictReader(stream)
            check(tuple(table.fieldnames or ()) == FIELDS, f + ": unexpected schema")
            rows = list(table)
            check(rows, f + ": empty file")
            for row in rows:
                name = row["panel"]
                values = panels.setdefault(name, [])
                check(int(row["unit"]) == len(values) + 1, f + ": unit sequence")
                b, a, q = (float(row[k]) for k in ("B", "A", "Q"))
                n = int(row["n"])
                check(all(map(math.isfinite, (b, a, q))) and b > 0 and q > 0 and n > 0,
                      name + ": invalid moment or sample count")
                check(a*a <= b*q*(1+1e-10), name + ": moments violate Cauchy-Schwarz")
                values.append((b, a, q, n))
    for name, vals in panels.items():
        if name.endswith("_converted"):
            other = panels[name.removesuffix("_converted")]
            check(len(other) == len(vals), name + ": target units differ")
            for (b, _, _, n), (b0, _, _, n0) in zip(vals, other):
                check(n == n0 and math.isclose(b, b0, rel_tol=1e-11, abs_tol=1e-11),
                      name + ": inconsistent raw/converted baseline")
    return panels


def compare(panels, gold):
    check(panels.keys() == gold.keys(), "Panel IDs differ")
    worst = 0.0
    for name, vals in panels.items():
        check(len(vals) == len(gold[name]), "Unit counts differ: " + name)
        for unit, (x, y) in enumerate(zip(vals, gold[name]), 1):
            label = f"{name} unit {unit}: "
            check(x[-1] == y[-1], label + "paired row counts differ")
            for key, v, w in zip(("B", "A", "Q"), x[:3], y[:3]):
                check(math.isclose(v, w, rel_tol=1e-9, abs_tol=1e-9), label + key + " differs")
                worst = max(worst, abs(v - w))
            check(classify(*x[:3]) == classify(*y[:3]), label + "signs differ")
    print(f"Verified {len(panels)} matched panel variants; max absolute moment difference "
          f"{worst:.4g}", file=sys.stderr)


def classify(b, a, q):
    return a <= 0, 2*a < q, 2*a - q < -0.01*b


def summarize(panels):
    yield ("panel", "units", "paired_rows", "nonpositive_A", "negative_gain",
           "loss_gt_1pct_B", "mean_B", "mean_A", "mean_Q", "mean_augmented_mse",
           "mean_gain", "median_gain", "row_weighted_gain")
    for name, values in panels.items():
        u = len(values)
        n = sum(v[3] for v in values)
        b, a, q = [math.fsum(col)/u for col in list(zip(*values))[:3]]
        gains = [2*x[1]-x[2] for x in values]
        flags = list(zip(*(classify(*x[:3]) for x in values)))
        out = (b, a, q, b - 2*a + q, math.fsum(gains)/u, median(gains),
               math.fsum(g*x[3] for g, x in zip(gains, values))/n)
        yield (name, u, n, *map(sum, flags), *(format(x, ".12g") for x in out))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--path", type=Path, default=Path(__file__).resolve().parent)
    p.add_argument("--verify-against", type=Path)
    args = p.parse_args()
    panels = load(args.path)
    if args.verify_against is not None:
        compare(panels, load(args.verify_against))
    csv.writer(sys.stdout, lineterminator="\n").writerows(summarize(panels))


if __name__ == "__main__":
    main()
