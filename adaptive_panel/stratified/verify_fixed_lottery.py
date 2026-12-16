"""Exact same-budget fixed-rank comparator for the hour-band quota lottery.

All outputs are finite-design calculations, not money/time saved or a field
protocol. The cut (<=144 paired hours) and alpha=1/3 are post-lock extensions.
"""
from argparse import ArgumentParser
import csv
from fractions import Fraction as F
import json
from math import comb
from pathlib import Path

from quota import allocations,choose
from verify_lottery import N,H


def probability_vector(alpha,risks):
    j=next(j for j in range(4) if risks[j] <= alpha <= risks[j+1])
    w=(alpha-risks[j])/(risks[j+1]-risks[j])
    p=tuple(1-w if i==j else w if i==j+1 else F(0) for i in range(5))
    return p,j


def audit(base):
    with (base/"evidence"/"air_moments.csv").open(encoding="utf-8",newline="") as f:
        rows=[int(r["n"]) for r in csv.DictReader(f)]
    low=[v for v in rows if v<=144]; high=[v for v in rows if v>144]
    assert (len(low),len(high))==N
    m0,m1=F(sum(low),len(low)),F(sum(high),len(high))
    assert m0<m1
    A=tuple(tuple(F(choose(N[0]-L,q)*choose(N[1]-E,4-q),comb(N[0],q)*comb(N[1],4-q))
                      for q in range(5)) for L,E in allocations(N,H))
    all_high=A[0]
    assert all_high==tuple(F(v,170) for v in (9,21,45,90,170))
    incr=tuple(b-a for a,b in zip(all_high,all_high[1:]))
    assert all(0<a<b for a,b in zip(incr,incr[1:]))
    out={}
    for alpha in (F(1,5),F(1,3),F(1711,5313)):
        p,j=probability_vector(alpha,all_high)
        expected=sum(i*w for i,w in enumerate(p))
        # A nonnegative dual for the H_low=0 row, plus the normalization.
        lam=1/(all_high[j+1]-all_high[j])
        d0=j-lam*all_high[j]
        assert all(d0+lam*r>=i for i,r in enumerate(all_high))
        assert expected==d0+lam*alpha
        # Feasibility across every adversarial allocation of h positions.
        worst=max(sum(b*c for b,c in zip(p,a)) for a in A)
        assert worst==alpha
        mean=m0*expected+m1*(4-expected)
        out[str(alpha)]=dict(quota_probabilities=tuple(map(str,p)),
          expected_low_count=str(expected),expected_hour_pairs=str(mean),
          expected_hour_pairs_decimal=float(mean),worst_case=str(worst),
          dual_normalization=str(d0),dual_all_high=str(lam),
          any_unrepresented_band=str(p[0]+p[-1]))
    assert out["1/5"]["quota_probabilities"]==("0","11/24","13/24","0","0")
    assert out["1/3"]["quota_probabilities"]==("0","0","20/27","7/27","0")
    return dict(all_high_risk=tuple(map(str,all_high)),low_band_hours=str(m0),
                high_band_hours=str(m1),allocations=len(A),comparators=out)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Do not disable assertions.")
    p=ArgumentParser(description=__doc__)
    p.add_argument("--base",type=Path,default=Path(__file__).resolve().parent.parent)
    args=p.parse_args()
    print(json.dumps(audit(args.base),indent=2,sort_keys=True))
