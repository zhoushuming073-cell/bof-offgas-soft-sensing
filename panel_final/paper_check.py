"""Exact decision checks for claims specific to the final article.
Run python -B paper_check.py ../adaptive_panel. Decimal strings are exact.
The oracle's comparisons are explained in Appendix B of the paper.
"""
from fractions import Fraction as F
from collections import defaultdict
from itertools import combinations
from math import comb
from pathlib import Path
import csv
import json
import sys

from math_check.exact_arbiter import Exact

HERE = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Leave Python assertions enabled.")


def check(base):
    def rows(path):
        with (base / path).open(encoding="utf8", newline="") as f:
            return list(csv.DictReader(f))

    # The six-point example: acceptance cannot mean retaining one boundary.
    e = [-1, -2, -3, -4, 10, 20]
    law = Exact([v*v for v in e], [100*v for v in e], [10000]*6, F(1,100))
    examples = [(0,1,2,3), (0,3,4,5), (0,2,3,4)]
    assert [law.classify(c)[0][8] for c in examples] == [0,0,1]
    assert set(examples[0]) & set(examples[1]) <= set(examples[2])
    print("Boundary counterexample: 0, 0, 1 breaches.")

    # Primary threshold, inverse designs, positive-tolerance extrema.
    n,k,h = 24,4,8
    assert [comb(n-i,k) for i in (7,8)] == [2380,1820]
    assert [next(j for j in range(1,n-i+1) if 5*comb(n-i,j)<=comb(n,j))
            for i in (1,2,4,8)] == [20,13,8,4]
    for delta,want in [(0,3422),(1,3338)]:
        a=[comb(16,4)+8*comb(j,2)*(15-j)-comb(j+delta,4) for j in range(16)]
        assert max(a)==want and a.index(want)==9 and a.count(want)==1
    # Quota witness: first half positions 1..8 and 21..24; other half 9..20.
    # Test the joint sign/order criterion by LAST SAMPLED P (not the path DP).
    # One-based position 9 is P, as are positions 21--24.
    cnt = 0
    early = list(range(1,9))+list(range(21,25))
    for l in combinations(early,2):
        for r in combinations(range(9,21),2):
            C=sorted(l+r)
            good=[u for u,i in enumerate(C,1) if i==9 or i>20]
            if not good:
                continue
            z=min(1+int(len(good)==1),max(good))
            cnt+=C[z-1]-z>=8
    assert cnt==2156
    assert comb(8,2)**2==784 and comb(12,2)**2==4356
    print("Threshold, inverse design, extrema and 2+2 witness: PASS.")

    records = defaultdict(list)
    for path in ["evidence/air_moments.csv","evidence/mox_moments.csv",
                 "evidence/london_moments.csv","evidence/london_converted.csv",
                 "stratified/outputs/rouen_moments.csv"]:
        for row in rows(path):
            records[row["panel"]].append(row)
    expected = json.loads((HERE/"source_check.json").read_text())["replay"]["opportunities"]
    signs = {r["panel"]:r["signs"] for r in rows("stratified/outputs/quota_panel_summary.csv")}
    assert len(expected)==len(records)==8
    for info in expected:
        p=info["panel"]
        samples=records[p]
        n=len(samples)
        assert [int(row["unit"]) for row in samples]==list(range(1,n+1))
        oracle=Exact(*([row[v] for row in samples] for v in ("B","A","Q")),F(1,100))
        assert "".join("D" if a<=0 else "P" for a in oracle.A)==signs[p]
        d=sum(a<=0 for a in oracle.A)
        vulnerable=[row[0]+1 for row in oracle.tab]
        if p=="air_quality_CO":
            assert vulnerable==[11,15,19,20]
        if p=="london_5to3_NO2":
            assert signs[p]=="D"*18+"P"
        if p=="mox_chamber_CO":
            assert all(2*a>q for a,q in zip(oracle.A,oracle.Q))
        if p.startswith("rouen_ase"):
            assert len(vulnerable)==(4 if "ase12" in p else 1)
        changed=more=delta=0
        for C in combinations(range(n),4):
            if sum(oracle.A[i]<=0 for i in C)!=3:
                continue
            # A relaxed action is strictly larger iff the first sampled
            # cap is unique, <1, and m_C crosses it. Equality is exact.
            increase=any(i in C and sum(le[j] for j in C)==1
                         and up[max(C,key=rank.__getitem__)]
                         for i,_,le,up,rank,_ in oracle.tab)
            v,_=oracle.classify(C)
            assert v[8]>=v[7] and (increase or v[8]==v[7])
            changed+=increase
            more+=v[8]>v[7]
            delta+=v[8]-v[7]
        result=dict(panel=p,n=n,adverse=d,draws=comb(n,4),enabled=comb(d,3)*(n-d),
                    changes=changed,more_breaches=more,extra_breaches=delta)
        assert result==info,(result,info)
        print(p, "enabled / changed / more:",info["enabled"],changed,more)
    print("Exact changes, signs, example counts and Figure 5 support: PASS.")


if __name__=="__main__":
    check(Path(sys.argv[1]) if len(sys.argv)>1 else HERE.parent/"adaptive_panel")
