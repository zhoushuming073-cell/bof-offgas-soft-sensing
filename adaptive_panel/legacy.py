"""Rebuild the historical illustrations, not new independent validation.

Usage: python -B legacy.py --bof ../results/refocus/units.csv.gz --out regenerated
Optionally supply the two original UCI archives with --drift and --turbine.
Absent UCI inputs are fetched from the public source and checked in memory.
The BOF replay reads *derived scores* only, never original workbooks.
"""
import argparse
from collections import defaultdict
import csv
from hashlib import sha256
import gzip
import io
from itertools import combinations
from pathlib import Path
from urllib.request import urlopen
from zipfile import ZipFile
import numpy as np
from evidence.make_air import ridge, require


DIGEST = {
    "bof": "116c71c04d5fada083c15a61f3a2fb85c42b2cd58164299c128111a076a7d1c3",
    "drift": "98fe3a30981a222dd4518fbcc3dddd45d5c0ce9b03ef6dc6fe5cf7a04cfbff5e",
    "turbine": "55fdb1acc25f05bd9c77aac285c424e9154ffb0dbf1bbadb56b69a1142231295"}
URL = {
    "drift": "https://archive.ics.uci.edu/static/public/270/gas+sensor+array+drift+dataset+at+different+concentrations.zip",
    "turbine": "https://archive.ics.uci.edu/static/public/551/gas+turbine+co+and+nox+emission+data+set.zip"}


def source(key, path):
    if path is None:
        with urlopen(URL[key], timeout=120) as resp:
            data = resp.read()
    else:
        data = Path(path).read_bytes()
    require(sha256(data).hexdigest() == DIGEST[key], f"input changed: {key}")
    return data


def archived(rows):
    seen = defaultdict(set)
    for r in rows:
        if [r[k] for k in ("dataset", "scope", "scheme", "model", "prep", "fold", "stage")] != [
                "BOF", "full", "hold", "ridge", "SNV", "fixed", "-1"]:
            continue
        group = r["direction"] + "_" + r["gas"]
        require(r["unit"] not in r["train"].split("|") and r["unit"] not in seen[group],
                "duplicate or in-training heat")
        seen[group].add(r["unit"])
        b, a, q = map(float, (r["rb"], r["A"], r["Q"]))
        require(abs(b-2*a+q-float(r["rf"])) < 1e-9, "BOF identity failure")
        yield [group, r["domain"], r["unit"], b, a, q, int(r["n"])]
    require({k:len(v) for k,v in seen.items()} == {"BC_CO":8, "BC_CO2":8, "CB_CO":7, "CB_CO2":7},
            "historical panel schema changed")


def paired(name, X, y, groups, base_width, valid, targets):
    # Training groups carry -1. Only X enters predictions.
    train = groups == -1
    test = ~train
    p, f = [ridge(X[train,:width], y[train], X[test,:width])
            for width in (base_width, X.shape[1])]
    err, add = y[test]-p, f-p
    require(np.all(np.isfinite(err+add)), "nonfinite paired estimates")
    for unit in [*valid, *targets]:
        select = groups[test] == unit
        n = int(select.sum())
        require(n > 0, "empty unit")
        b, a, q = [np.mean(v[select]) for v in (err**2, err*add, add**2)]
        require(b > 0 and q > 0 and a*a <= b*q*(1+1e-10) and
                np.isclose(b-2*a+q, np.mean((err[select]-add[select])**2),
                           rtol=1e-10, atol=1e-10), "moment failure")
        yield [name, "S" if unit in valid else "T", unit, b, a, q, n]


def array_rows(archive):
    """UCI 270. Train on two of 1-3, validate on 4-5, target 6-10; code 6 incomplete."""
    batches = defaultdict(list)
    with ZipFile(io.BytesIO(archive)) as z:
        for b in range(1,11):
            for line in z.read(f"batch{b}.dat").splitlines():
                first, *values = line.split()
                code, ppm = first.split(b";")
                idx, value = zip(*(v.split(b":") for v in values))
                require(list(map(int, idx)) == list(range(1,129)), "incorrect feature sequence")
                batches[int(code), b].append([float(ppm), *map(float, value)])
    require(sum(len(v) for v in batches.values()) == 13910, "UCI 270 input count")
    require([b for b in range(1,11) if (6,b) not in batches] == [3,4,5], "code 6 changed")
    for code in range(1,6):
        for i, j in combinations((1,2,3), 2):
            indices = [i,j,*range(4,11)]
            table = np.vstack([batches[code,b] for b in indices])
            group = np.repeat([-1,-1,*range(4,11)], [len(batches[code,b]) for b in indices])
            require(table.shape == (len(group),129) and np.isfinite(table).all(), "UCI 270 schema")
            yield from paired(f"UCI270_{code}_{i}{j}", table[:,1:], table[:,0], group,
                              64, [4,5], range(6,11))


def turbine_rows(archive):
    """UCI 551. Frozen 2011-12 models; years 2013-15 for ordered calibration and testing."""
    fields = "AT AP AH TEY AFDP GTEP TIT TAT CDP".split()
    blocks, ids = [], []
    with ZipFile(io.BytesIO(archive)) as z:
        for year in range(2011,2016):
            reader = csv.DictReader(io.StringIO(z.read(f"gt_{year}.csv").decode("utf-8-sig")))
            block = np.array([[float(r[f]) for f in fields+["CO","NOX"]] for r in reader])
            blocks.append(block)
            ids.extend([year if year >= 2013 else -1]*len(block))
    all_data = np.vstack(blocks)
    require(all_data.shape == (36733,11) and np.isfinite(all_data).all(), "UCI 551 schema")
    for index, gas in enumerate(["CO","NOX"],9):
        yield from paired("UCI551_"+gas, all_data[:,:9], all_data[:,index],
                          np.array(ids), 4, [], [2013,2014,2015])


def save(out, records):
    out.mkdir(exist_ok=True, parents=True)
    with (out/"historical.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f,lineterminator="\n")
        w.writerow(["panel","domain","unit","B","A","Q","n"])
        for panel, domain, unit, b, a, q, count in records:
            w.writerow([panel,domain,unit,*[format(x,".17g") for x in (b,a,q)],count])


def run(bof, drift, turbine, out):
    rows = csv.DictReader(io.StringIO(gzip.decompress(source("bof", bof)).decode("utf-8")))
    save(out,[*archived(rows), *array_rows(source("drift",drift)), *turbine_rows(source("turbine",turbine))])


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bof", type=Path, required=True)
    p.add_argument("--drift", type=Path)
    p.add_argument("--turbine", type=Path)
    p.add_argument("--out", type=Path, default=Path("regenerated"))
    run(**vars(p.parse_args()))
