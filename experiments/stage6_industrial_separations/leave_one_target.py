"""Retrospective leave-one-target-heat audit of the observed separation groups.
Uses the two archived result packages; no fitting and no target-based selection.
"""
import argparse
import hashlib
from itertools import combinations
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd

K = "direction valid k model prep gas".split()
TOL = 1e-8
FULL_SHA = "117eba6c84c5068e5a3c0797866530052a4a2488a863b05c4ed47bc747fe0fb4"
SEP_SHA = "0c8ed8d37920f0103c78b9badb0b67303f83d0cffa5c91107032c6772a7e3c81"

def digest(p):
    with open(p, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("full_zip", type=Path)
    parser.add_argument("separation_zip", type=Path)
    parser.add_argument("--output", type=Path, default=Path("leave_one_target.csv"))
    a = parser.parse_args()
    assert digest(a.full_zip) == FULL_SHA and digest(a.separation_zip) == SEP_SHA
    with ZipFile(a.full_zip) as z:
        u = pd.read_csv(z.open("sensitivity_units.csv.gz"), compression="gzip")
    with ZipFile(a.separation_zip) as z:
        g = pd.read_csv(z.open("graph_groups.csv"))
    assert len(u) == 35680 and len(g) == 1320
    rows = []
    for row in g[g.separation].itertuples():
        d = u[u.scheme == "equal"]
        for k in K:
            d = d[d[k] == getattr(row, k)]
        s = d[d.domain == "S"].set_index("train")
        t = d[d.domain == "T"]
        assert s.index.is_unique and t.unit.nunique() == 4
        m = row.margin
        good = s[s.D > np.maximum(TOL, m*s.rb)].index
        for unit in sorted(t.unit.unique()):
            v = t[t.unit != unit].groupby("train")[["D","rb"]].mean().loc[good]
            lim = np.maximum(TOL, m*v.rb)
            v["z"] = np.where(v.D > lim, 1, np.where(v.D < -lim, -1, 0))
            pairs = [(i,j) for i,j in combinations(v.index,2)
                     if v.loc[i,"z"]*v.loc[j,"z"] == -1]
            edges = [(i,j) for i,j in pairs
                     if len(set(i.split("|"))-set(j.split("|"))) == 1]
            rows.append([*[getattr(row,k) for k in K], m, unit,
                         len(pairs), len(edges), bool(pairs and not edges)])
    d = pd.DataFrame(rows, columns=K+["margin","omitted_target","opposite_pairs","local_pairs","separation"])
    assert len(d) == 32
    d.to_csv(a.output, index=False)
    print(d.groupby(K+["margin"]).separation.agg(["sum","count"]).to_string())

if __name__ == "__main__":
    main()
