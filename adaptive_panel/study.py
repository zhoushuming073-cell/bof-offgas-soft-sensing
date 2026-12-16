"""Replay all empirical configurations from frozen paired moments.

Uniform calibration subsets are never treated as independent trials. Prefix
results describe earlier-to-later use; no prefix is assigned a rank guarantee.
The first relaxation (1112) is a stress test, NOT the selected 20% rule.
"""
import argparse
from collections import defaultdict
from itertools import combinations
from math import comb
from pathlib import Path
import csv
import numpy as np

from certificate import first_rank_design

HERE = Path(__file__).resolve().parent
MAIN = ("air_moments.csv", "mox_moments.csv", "london_moments.csv", "london_converted.csv")
LEVELS = ["0", "0.01", "0.05"]


def ensure(ok, msg):
    if not ok:
        raise ValueError(msg)


def columns(rows):
    data = np.array([[float(r[x]) for x in ("B","A","Q")] for r in rows]).T
    B, A, Q = data
    ensure(np.isfinite(data).all() and (B >= 0).all() and (Q > 0).all()
           and (A*A <= B*Q*(1+1e-9)).all(), "invalid moments")
    return B,A,Q


def inputs(root=HERE):
    panels = defaultdict(list)
    for f in [*(root/"evidence"/f for f in MAIN),root/"inputs"/"historical.csv"]:
        with f.open(encoding="utf-8", newline="") as s:
            for row in csv.DictReader(s):
                if row.get("domain","T") == "T":
                    panels[row["panel"]].append(row)
    ensure(len(panels) == 27, "unexpected panel list")
    for name, rows in panels.items():
        ensure(len(set(r["unit"] for r in rows)) == len(rows)
               and all(int(r["n"]) > 0 for r in rows), name+": unit identity")
        if name.startswith(("BC_", "CB_")):
            ensure(len(rows) == (6 if name.startswith("BC") else 4), name+": BOF count")
        else:
            labels = [int(r["unit"]) for r in rows]
            start = 6 if name.startswith("UCI270") else 2013 if name.startswith("UCI551") else 1
            ensure(labels == list(range(start,start+len(rows))), name+": unexpected order")
    return panels


def optimum(A, Q, cal):
    """Solve the scalar minimax independently by bracketing active gradients.

    Each row is a calibration draw. Only its own sampled moments enter the
    bracket and gradient. For a tie, the gradient of any maximizer is a valid
    subgradient. If all clipped unit optima coincide, the bracket is a point.
    """
    a, q = A[cal], Q[cal]
    u = np.clip(a/q, 0., 1.)
    lo, hi = u.min(axis=1), u.max(axis=1)
    ind = np.arange(len(cal))
    # Factored differences avoid subtracting almost identical peak gains.
    for _ in range(60):
        x = ((lo+hi)/2)[:,None]
        loss = (u-x)*(2*a-q*(u+x))
        active = loss.argmax(axis=1)
        grad = q[ind,active]*x[:,0] - a[ind,active]
        lo = np.where(grad < 0, x[:,0], lo)
        hi = np.where(grad < 0, hi, x[:,0])
    minimax = (lo+hi)/2
    pooled = np.clip(a.sum(axis=1)/q.sum(axis=1),0.,1.)
    return minimax, pooled, (a <= 0).sum(axis=1)


def caps(B, A, Q, c):
    """Stable upper root of Q*t^2 - 2*A*t <= c*B on [0,1]."""
    ensure(c >= 0,"negative tolerance")
    rad = np.hypot(A, np.sqrt(c*B*Q))
    top = (rad+A)/Q
    np.divide(c*B, rad-A, out=top, where=A < 0)
    return np.clip(top,0.,1.)


def decisions(mm, pooled, adverse, limits, cal):
    s = np.sort(limits[cal], axis=1)
    first = s[:,0]
    one = np.ones_like(mm)
    result = dict(off=0*one, half=0.5*one, full=one, mean=pooled, mm=mm,
                  cap=first, cap_mean=np.minimum(first,pooled),rank1=np.minimum(first,mm))
    if cal.shape[1] == 4:
        result["1112"] = np.minimum(mm,np.where(adverse==3,s[:,1],first))
    ensure((result["rank1"][adverse==cal.shape[1]] == 0).all(),"all-D activation")
    return result


def strict_breaches(t, boundary):
    """Count strict cap exceedances, refusing unresolved near-ties.

    Equal stored values are not violations. For a cap of zero any positive
    action strictly breaches by definition. Elsewhere, unequal inputs within
    32 eps require re-solving at higher precision instead of an arbitrary
    tolerance. Integer worst-case certificates never depend on this code.
    """
    delta=t-boundary
    unresolved=(boundary>0)&(delta!=0)&(np.abs(delta)<=32*np.finfo(float).eps)
    if np.any(unresolved):
        raise ArithmeticError("near-tied cap: resolve with higher precision")
    return delta>0


def count_metrics(B,A,Q,held,x,limits,h):
    # Each row of held is the ordered complement of the corresponding cal draw.
    t = x[:,None]
    a, q = A[held], Q[held]
    g = t*(2*a-q*t)
    u = np.clip(a/q,0.,1.)
    regret = (u-t)*(2*a-q*(u+t))
    # Comparing to the same stored caps preserves harmless equality at a cap.
    violations = strict_breaches(t,limits[held]).sum(axis=1)
    ensure((regret >= -1e-9).all(), "negative regret")
    return dict(draws=len(held), positions=held.size, breaches=int(violations.sum()),
                any=int(np.count_nonzero(violations)), tail=int((violations>=h).sum()),
                mix=float(x.mean()), gain=float(g.mean()),
                worst=float(regret.max(axis=1).mean()), downside=float(np.maximum(-g,0.).mean()),
                off_draws=int((x==0).sum()))


def draws(n,k,ordered_only):
    cal = np.array([range(k)] if ordered_only else list(combinations(range(n),k)), dtype=int)
    complementary = np.ones((len(cal),n), dtype=bool)
    complementary[np.arange(len(cal))[:,None],cal]=False
    held = np.nonzero(complementary)[1].reshape(len(cal),n-k)
    ensure(len(cal) == (1 if ordered_only else comb(n,k)), "incomplete population")
    return cal,held


def replay(name,rows,k,h,levels,uniform,prefix):
    B,A,Q = columns(rows)
    n,d = len(A), int((A<=0).sum())
    cal,held=draws(n,k,not uniform)
    mm, pooled, adverse = optimum(A,Q,cal)
    ensure(np.array_equal(cal[0], np.arange(k)), "first split is not the prefix")
    designs = (["uniform"] if uniform else []) + (["prefix"] if prefix else [])
    for level in levels:
        limits = caps(B,A,Q,float(level))
        votes = decisions(mm,pooled,adverse,limits,cal)
        for rule, x in votes.items():
            for design in designs:
                use = slice(None) if design=="uniform" else slice(0,1)
                metrics = count_metrics(B,A,Q,held[use],x[use],limits,h)
                yield dict(panel=name,design=design,n=n,d=d,k=k,h=h,c=level,rule=rule,**metrics,
                           units_at_risk=int((limits<1.).sum()),
                           different_from_rank1=int((x[use]!=votes["rank1"][use]).sum()))


def scenarios(panels):
    for name,rows in panels.items():
        if name.startswith(("BC_","CB_")):
            yield from replay(name,rows,2,1,["0","1e-8","0.01","0.05"],True,False)
        elif name.startswith("UCI270"):
            yield from replay(name,rows,2,1,[*LEVELS,"0.1"],True,True)
        elif name.startswith("UCI551"):
            for k in (1,2):
                yield from replay(name,rows,k,1,LEVELS,False,True)
        else:
            k=4
            yield from replay(name,rows,k,first_rank_design(len(rows),k),LEVELS,True,True)


def differences(panels):
    """Expose the sign opportunities of the post-lock 1112 diagnostic."""
    for name,rows in panels.items():
        if name.startswith(("BC_","CB_","UCI")):
            continue
        B,A,Q = columns(rows)
        n,k = len(A),4
        cal,held=draws(n,k,False)
        mm,pooled,a=optimum(A,Q,cal)
        s=caps(B,A,Q,0.01)
        rules=decisions(mm,pooled,a,s,cal)
        sorted_s=np.sort(s[cal],axis=1)
        for j in range(k+1):
            z=a==j
            yield dict(panel=name,nonpositive=j,draws=int(z.sum()),
                       changed=int((z & (rules["1112"]>rules["rank1"])).sum()),
                       positive_action=int((z & (mm>0)).sum()),
                       mm_below_second=int((z & (mm<sorted_s[:,1])).sum()),
                       prefix=int(a[0]==j))


def write_csv(path, data):
    out = list(data)
    ensure(out,"empty export")
    with path.open("w", encoding="utf-8", newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(out[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    return len(out)


def run(output, root=HERE):
    output.mkdir(exist_ok=True, parents=True)
    panels=inputs(root)
    nr=write_csv(output/"performance.csv", scenarios(panels))
    ensure(nr==1508, f"unexpected number of panel summaries: {nr}")
    write_csv(output/"activation.csv", differences(panels))
    return nr


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,default=Path("regenerated"))
    args=p.parse_args()
    print(run(args.out),"panel-design-tolerance-rule rows")
