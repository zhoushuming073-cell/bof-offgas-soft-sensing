"""Produce the analysis tables and integer certificates. Defaults never modify released tables."""
from argparse import ArgumentParser
from collections import defaultdict
import csv
from fractions import Fraction
from functools import lru_cache
import json
from math import comb
from pathlib import Path

from certificate import sharp, frontier, witness_count, first_rank_design
from evidence.marginal_price import marginal
from study import HERE, ensure, run as empirical, inputs, write_csv, replay


@lru_cache(maxsize=None)
def get(n,k,r,h,d,zero,mean):
    u = sharp(n,k,r,h=h,d=d,zero=zero,mean=mean)
    ensure(u.count == witness_count(u.word,k,r,h=h,zero=zero,mean=mean), "traceback failed")
    return u


def design_tables(output):
    alpha = Fraction(1,5)
    summary, maps, frontier_rows = {}, [], []
    for n in (24,12,21,19):
        k, N = 4, comb(n,4)
        h = first_rank_design(n,k,alpha)
        choice,fixed,tree=frontier(n,k,h,alpha)
        ensure(choice is not None and fixed is not None,"design has no feasible rule")
        floor = marginal(n,k,1,h)
        role = "primary" if n==24 else "supplementary"
        summary[str(n)] = dict(role=role,k=k,h=h,denominator=N,
                             prior_numerator=comb(n-h+1,k),alpha=str(alpha),
                             feasible=sum(ok for _,_,ok in tree),maps=len(tree),
                             selected=choice,fixed=fixed,first_price=floor)
        for r,c,ok in tree:
            name = "".join(map(str,r))
            if r==(1,1,1,2):
                ensure(c.count==floor["relaxed"],"first-price mismatch")
            for zero in (False,True):
                for metric in ("batch","any","mean"):
                    level = 1 if metric=="any" else h
                    cert=get(n,k,r,level,None,zero,metric=="mean")
                    if not zero and metric=="batch":
                        ensure(cert.count==c.count, "frontier disagreement")
                    maps.append(dict(n=n,k=k,h=level,role=role,map=name,rank_sum=sum(r),
                                     tolerance="zero" if zero else "positive",metric=metric,
                                     numerator=cert.count,denominator=cert.total,
                                     worst_d=cert.d,witness=cert.word,positive_batch_feasible=int(ok),
                                     selected=int(choice==r)))
        # Retrospective Pareto breakpoints. Separate batch-tail probability from utility.
        costs = sorted(set(c.count for _,c,_ in tree))
        prev = None
        for cap in costs:
            eligible = [r for r,c,_ in tree if c.count<=cap]
            v=max(eligible,key=lambda z:(sum(z),z))
            if v!=prev:
                frontier_rows.append(dict(n=n,k=k,h=h,threshold_numerator=cap,denominator=N,
                    chosen="".join(map(str,v)),rank_sum=sum(v),
                    fixed_rank=max(r[0] for r in eligible if r[0]==r[-1])))
            prev=v
    write_csv(output/"certificates.csv",maps)
    write_csv(output/"frontier.csv",frontier_rows)
    (output/"design.json").write_text(json.dumps(summary,indent=2)+"\n",encoding="utf-8")
    return summary


def tail_profiles(panels):
    for name,rows in panels.items():
        if name.startswith("UCI551"):
            continue  # Chronological use only.
        n=len(rows)
        d=sum(float(r["A"])<=0 for r in rows)
        k=4 if n>=12 else 2
        for ranks in ([(1,)*4,(1,1,1,2)] if k==4 else [(1,1)]):
            for total in (None,d):
                for zero in (False,True):
                    for h in [*range(1,n-k+1),None]:
                        cert=get(n,k,ranks,h or 1,total,zero,h is None)
                        yield dict(panel=name,n=n,k=k,map="".join(map(str,ranks)),
                            tolerance="zero" if zero else "positive",
                            information="oracle_d" if total is not None else "unknown_d",
                            metric="mean" if h is None else "tail",h=h if h else "",
                            numerator=cert.count,denominator=cert.total,
                            worst_d=cert.d,witness=cert.word)


def ordered_checks(panels):
    # Descriptive post hoc sensitivity. Vary prefix length, not the source fit.
    for name,rows in panels.items():
        if name.startswith(("BC_", "CB_", "UCI")):
            continue
        for k in range(1,len(rows)):
            for entry in replay(name,rows,k,1,["0.01"],False,True):
                if entry["rule"] != "rank1":
                    continue
                yield dict(panel=name,k=k,observed_D=sum(float(x["A"])<=0 for x in rows[:k]),
                    last_calibration_unit=rows[k-1]["unit"],first_test_unit=rows[k]["unit"],
                    **{p:entry[p] for p in ("positions","breaches","mix","gain","worst","downside")})


def verify_bounds(output):
    def read(name):
        with (output/name).open(encoding="utf-8") as f:
            return list(csv.DictReader(f))
    idx={(e["panel"],e["map"],e["tolerance"],e["information"],e["metric"],e["h"]):
         Fraction(int(e["numerator"]),int(e["denominator"])) for e in read("tails.csv")}
    checked=0
    for e in read("performance.csv"):
        if e["design"]!="uniform" or e["rule"] not in ("1112","rank1"):
            continue
        label="1"*int(e["k"]) if e["rule"]=="rank1" else "1112"
        regime="zero" if float(e["c"])==0 else "positive"
        for metric,field,den,h in (("mean","breaches","positions",""),
                                    ("tail","any","draws","1"),
                                    ("tail","tail","draws",e["h"])):
            actual=Fraction(int(e[field]),int(e[den]))
            a,b=[idx[e["panel"],label,regime,info,metric,h] for info in ("oracle_d","unknown_d")]
            ensure(actual<=a<=b, (e["panel"],e["rule"],field,actual,a,b))
            checked+=1
    return checked


def main(out):
    out.mkdir(parents=True,exist_ok=True)
    designs=design_tables(out)
    ensure(designs["24"]["selected"]==(1,1,1,1),"locked rule changed; revise interpretation")
    n=empirical(out)
    panels=inputs()
    m=write_csv(out/"tails.csv",tail_profiles(panels))
    write_csv(out/"ordered_sensitivity.csv",ordered_checks(panels))
    checks=verify_bounds(out)
    print(f"{n} empirical cells, {m} bound cells, {checks} actual <= oracle <= universal checks")


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,default=HERE/"regenerated")
    main(p.parse_args().out)
