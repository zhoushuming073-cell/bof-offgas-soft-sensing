"""Independent exact check of the editor's post-lock two-band quota lottery.

Input: only the round-one Air moments, exact integer draft weights, and four
reported binding word compositions. Geometry replay uses no production DP.
Weights give mass per named draw, not mass per quota. See QUOTA_THEORY.md.
"""
from argparse import ArgumentParser
import csv
from fractions import Fraction as F
import json
from math import comb
from pathlib import Path

from quota import sharp_mixture,first_relaxation_mixture,share_word
from verify_quota import direct_score

N=(7,17)
Q=tuple((j,4-j) for j in range(5))
Z=tuple(comb(7,j)*comb(17,4-j) for j in range(5))
M=(89484115,94822645,105566815,107855593,183490207)
R=(1,1,1,2)
H=8
ALPHA=F(1,3)
BINDING=((2,8),(4,5),(5,4),(7,2))


def solve_exact(A,b):
    A=[[F(t) for t in [*v,c]] for v,c in zip(A,b)]
    for j in range(len(A)):
        i=next(i for i in range(j,len(A)) if A[i][j])
        A[j],A[i]=A[i],A[j]
        p=A[j][j]
        A[j]=[v/p for v in A[j]]
        for l in range(len(A)):
            if l!=j and A[l][j]:
                q=A[l][j]
                A[l]=[b-q*a for a,b in zip(A[j],A[l])]
    return tuple(r[-1] for r in A)


def binding_word(j):
    H0,H1=0,8
    L0,L1=7,8
    return tuple([(1,1)]*H1+[(1,0)]+[(0,1)]*j[0]+[(0,0)]*(L0-j[0])+
                 [(1,1)]*j[1]+[(1,0)]*(L1-j[1]))


def check(base):
    W=dict(zip(Q,M))
    mass=sum(z*w for z,w in zip(Z,M))
    assert mass==1036423042620
    probability=tuple(F(z*w,mass) for z,w in zip(Z,M))
    summary={}
    for name,fun in (("word_DP",sharp_mixture),("composition_formula",first_relaxation_mixture)):
        result=fun(N,W,R,H) if name=="word_DP" else fun(N,W,H)
        assert result.fraction==ALPHA
        weighted=sum(m*direct_score(result.word,q,R,H) for m,q in zip(M,Q))
        assert weighted==result.count==mass//3
        summary[name]=dict(word=share_word(result.word),adverse=result.d,
                           risk_numerator=weighted,denominator=mass)
    # Derive exact dual multipliers from the active word scores, calculated
    # by geometric draw replay, never the editor's coefficient function.
    A=tuple(tuple(direct_score(binding_word(d),q,R,H) for q in Q) for d in BINDING)
    assert all(sum(m*v for m,v in zip(M,a))==mass//3 for a in A)
    dual=solve_exact(list(zip(Z,*A)),[j*z for j,z in enumerate(Z)])
    assert all(u>=0 for u in dual[1:])
    p=sum(j*v for j,v in enumerate(probability))
    assert dual[0]+ALPHA*sum(dual[1:])==p
    with (base/"evidence"/"air_moments.csv").open(encoding="utf-8",newline="") as f:
        hrs=[int(r["n"]) for r in csv.DictReader(f)]
    lo=[s for s in hrs if s<=144]
    hi=[s for s in hrs if s>144]
    assert (len(lo),len(hi))==N
    mean=F(sum(lo),len(lo))*p+F(sum(hi),len(hi))*(4-p)
    srs=F(4*sum(hrs),len(hrs))
    reference_class_risk=sharp_mixture(N,{q:1 for q in Q},R,H)
    assert reference_class_risk.fraction==F(3422,10626)
    return dict(n=N,quota_order=Q,draw_mass=M,total_mass=mass,
                p_by_quota=tuple(map(str,probability)),witnesses=summary,
                independent_active_rows=A,dual=tuple(map(str,dual)),
                expected_low_weeks=str(p),expected_low_weeks_decimal=float(p),
                expected_reference_hours=str(mean),expected_reference_hours_decimal=float(mean),
                srs_reference_hours=str(srs),srs_reference_hours_decimal=float(srs),
                srs_reference_class_risk=str(reference_class_risk.fraction),
                min_saving_vs_srs=float(srs-mean))


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Do not disable assertions.")
    p=ArgumentParser(description=__doc__)
    p.add_argument("--base",type=Path,default=Path(__file__).resolve().parent.parent)
    a=p.parse_args()
    print(json.dumps(check(a.base),indent=2,sort_keys=True))
