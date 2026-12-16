"""Replay the locked quota design on pinned panel moments from both rounds.

    python -B replay_quota.py --base path/to/adaptive_panel --out rebuilt

The independent calibration indices, frozen predictions and endpoint are never
chosen from held-out outcomes. Oracle sign counts are clearly labeled.
"""
from argparse import ArgumentParser
from collections import defaultdict
import csv
from fractions import Fraction
from functools import lru_cache
from itertools import combinations_with_replacement
from math import comb
from pathlib import Path
import sys

import numpy as np
import quota

HERE=Path(__file__).resolve().parent
ALLOW=("0","0.01","0.05")
RR={"1111":(1,1,1,1),"1112":(1,1,1,2)}
ALPHA=Fraction(1,5)
FILES=("air_moments.csv","mox_moments.csv","london_moments.csv","london_converted.csv")


def panel_data(base,rouen):
    by=defaultdict(list)
    for f in [*(Path(base)/"evidence"/x for x in FILES),Path(rouen)]:
        with f.open(encoding="utf-8",newline="") as stream:
            for q in csv.DictReader(stream):
                by[q["panel"]].append(q)
    if len(by)!=8:
        raise ValueError("need all eight named variants including two Rouen transfers")
    return dict(by)


@lru_cache(None)
def lookup(dims,q,r,h,d,zero,mean):
    return quota.sharp(dims,q,r,h,d=d,zero=zero,mean=mean)


def uni_fixed(dims,qs,r,h):
    return Fraction(*quota.fixed(dims,qs,r,h)[:2])


def selection(dims,qs,h):
    f=uni_fixed(dims,qs,1,h)
    l=lookup(dims,qs,RR["1112"],h,None,False,False).fraction
    if f>ALPHA:
        return (0,)*4,(0,)*4,f,l,0
    if l>ALPHA:
        return RR["1111"],RR["1111"],f,l,1
    allowed=[r for r in combinations_with_replacement(range(1,5),4)
             if (uni_fixed(dims,qs,r[0],h) if len(set(r))==1 else
                 lookup(dims,qs,r,h,None,False,False).fraction)<=ALPHA]
    return (max(allowed,key=lambda r:(sum(r),r)),
            max(r for r in allowed if len(set(r))==1),f,l,len(allowed))


def edge_text(r):
    return ''.join(map(str,r))


def designs(panels):
    for n in sorted({len(r) for r in panels.values()}):
        sizes=((n+1)//2,n//2)
        h=quota.min_tail((n,),(4,))
        for name,x,q in (("pooled",(n,),(4,)),("quota",sizes,(2,2))):
            a,b,v1,v2,m=selection(x,q,h)
            yield dict(n=n,design=name,strata=",".join(map(str,x)),quotas=",".join(map(str,q)),
                       k=4,original_h=h,smallest_certified_rank1_h=quota.min_tail(x,q),
                       possible_monotone_tables=35,feasible=m,
                       selected=edge_text(a),fixed=edge_text(b),
                       rank1_at_h=str(v1),first_relaxation_at_h=str(v2),
                       rank1_pct=100*float(v1),first_relaxation_pct=100*float(v2))


def fractions(n,k,h,c,b,mean,d=None):
    # With unknown signs, all-P makes the fixed tail and mean independent of
    # the allowance. For the mean use the word DP. A simultaneous-tail
    # construction also works for rank one (see quota.rank1_profile).
    if c=="0" and b==RR["1112"]:
        # The only extra rank (at a=3) still lies inside the D tie.
        b=RR["1111"]
    if d is None and b==RR["1112"] and not mean:
        return quota.first_relaxation(n,k,h)
    if d is None and len(set(b))==1 and b[0] and not mean:
        score,tot,alloc=quota.fixed(n,k,b[0],h)
        w=tuple((g,0) for g,l in enumerate(alloc) for _ in range(l))+tuple(
            (g,0) for g,l in enumerate(alloc) for _ in range(n[g]-l))
        return quota.Certificate(score,tot,(0,)*len(n),w,0)
    return lookup(n,k,b,h,d,c=="0",mean)


def calculations(panels,st,full):
    density=[]
    rows=[]
    actions=[]
    cost=[]
    the_bounds=[]
    for name,records in panels.items():
        B,A,Q=st.columns(records)
        n=len(A)
        n0=(n+1)//2
        halves=(n0,n-n0)
        s=np.array([int(r["n"]) for r in records])
        h_main=quota.min_tail((n,),(4,))
        cal,held=st.draws(n,4,False)
        count0=(cal<n0).sum(axis=1)
        mm,pooled,a=st.optimum(A,Q,cal)
        masks=dict(pooled=np.full(len(cal),True,dtype=bool),
                   quota=count0==2,prefix=np.arange(len(cal))==0)
        assert masks["quota"].sum()==comb(halves[0],2)*comb(halves[1],2)
        cost_counts=s[cal].sum(axis=1)
        d_low=int((A[:n0]<=0).sum())
        d_hi=int((A[n0:]<=0).sum())
        d_total=d_low+d_hi
        for design,use in masks.items():
            ct=cost_counts[use]
            cost.append(dict(panel=name,design=design,n=n,n_early=n0,n_late=n-n0,draws=int(use.sum()),
                    no_reference_early=int((use&(count0==0)).sum()),
                    no_reference_late=int((use&(count0==4)).sum()),
                    min_paired=int(ct.min()),mean_paired=float(ct.mean()),max_paired=int(ct.max())))
        for c in ALLOW:
            caps=st.caps(B,A,Q,float(c))
            votes=st.decisions(mm,pooled,a,caps,cal)
            sorted_caps=np.sort(caps[cal],axis=1)
            safe=(caps==1)
            count_risk=int((~safe).sum())
            for design,use in masks.items():
                if c=="0.01":
                    for ad in range(5):
                        sec=use&(a==ad)
                        actions.append(dict(panel=name,design=design,adverse_early=d_low,adverse_late=d_hi,
                               sampled_adverse=ad,draws=int(sec.sum()),
                               active_rank1=int((sec&(votes["rank1"]>0)).sum()),
                               changed_1112=int((sec&(votes["1112"]>votes["rank1"])).sum())))
                for key,x in votes.items():
                    result=st.count_metrics(B,A,Q,held[use],x[use],caps,h_main)
                    rows.append(dict(panel=name,design=design,n=n,n_early=n0,n_late=n-n0,
                                     h=h_main,c=c,rule=key,adverse=d_total,
                                     at_risk=count_risk,**result))
            if c=="0.01":
                density.append(dict(panel=name,n=n,d=d_total,
                      signs=''.join('D' if t<=0 else 'P' for t in A),
                      at_risk=count_risk,baseline=float(B.mean()),
                      full_gain=float((2*A-Q).mean()),full_median=float(np.median(2*A-Q))))
        if not full:
            continue
        # Exact profiles include c=0 and one positive allowance. Theoretical
        # count is the same for every c>0; empirical profiles do not assume it.
        for c in ("0","0.01","0.05"):
            caps=st.caps(B,A,Q,float(c))
            votes=st.decisions(mm,pooled,a,caps,cal)
            for name_r,r in RR.items():
                x=votes["rank1" if name_r=="1111" else "1112"]
                vio=st.strict_breaches(x[:,None],caps[held]).sum(axis=1)
                for design,nv,kv,dv in (
                        ("pooled",(n,),(4,),(d_total,)),
                        ("quota",halves,(2,2),(d_low,d_hi))):
                    true=vio[masks[design]]
                    for h in range(0,n-3):
                        mean=h==0
                        hh=max(1,h)
                        uv=fractions(nv,kv,hh,c,r,mean)
                        ov=fractions(nv,kv,hh,c,r,mean,dv)
                        a0=int(np.sum(true)) if mean else int(np.count_nonzero(true>=h))
                        assert ov.total==uv.total==(len(true)*(n-4) if mean else len(true))
                        assert a0<=ov.count<=uv.count, (name,design,name_r,h,c,a0,ov.count,uv.count)
                        the_bounds.append(dict(panel=name,design=design,c=c,
                                ranking=name_r,endpoint="mean" if mean else "tail",h=h,denom=uv.total,
                                observed=a0,known_sign_vector=",".join(map(str,dv)),
                                oracle=ov.count,universal=uv.count,
                                worst_vector=",".join(map(str,uv.d)),
                                attaining_word=quota.share_word(uv.word),
                                oracle_word=quota.share_word(ov.word)))
    return rows,actions,cost,density,the_bounds


def save(path,rows):
    rr=list(rows)
    if not rr:
        raise ValueError("empty output")
    with path.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rr[0].keys(),lineterminator="\n")
        w.writeheader();w.writerows(rr)


def build(base,rouen,out,full=True):
    # Use the actual pinned empirical solver, and nothing from the old outputs.
    sys.path.insert(0,str(base.resolve()))
    import study
    sys.path.pop(0)
    panels=panel_data(base,rouen)
    D=list(designs(panels))
    P,A,C,S,T=calculations(panels,study,full)
    out.mkdir(parents=True,exist_ok=True)
    for name,data in (("quota_design",D),("quota_performance",P),("quota_activation",A),
                       ("quota_costs",C),("quota_panel_summary",S)):
        save(out/(name+".csv"),data)
    if full:
        save(out/"quota_bounds.csv",T)
    assert len(P)==648 and len(A)==120 and len(C)==24 and len(S)==8
    print(len(D),"designs,",len(P),"performance rows,",len(T),"observed <= oracle <= universal checks",flush=True)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--base",type=Path,default=HERE.parent,help="prior adaptive_panel root")
    p.add_argument("--rouen",type=Path,default=HERE/"outputs"/"rouen_moments.csv")
    p.add_argument("--out",type=Path,default=Path("rebuilt"))
    p.add_argument("--primary-only",action="store_true",help="skip full sharp worst-case profiles")
    a=p.parse_args()
    if not __debug__:
        raise SystemExit("Do not disable assertions.")
    build(a.base,a.rouen,a.out,not a.primary_only)


if __name__=="__main__":
    main()
