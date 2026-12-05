#!/usr/bin/env python3
"""Stage 13: unknown-reference anchor design and finite-sample e-process check.
Requires numpy/scipy. All worlds and observations are synthetic.
"""
import json, math
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from scipy.special import xlogy


def kl(a,b):
    a=float(np.clip(a,1e-12,1-1e-12)); b=float(np.clip(b,1e-12,1-1e-12))
    return a*math.log(a/b)+(1-a)*math.log((1-a)/(1-b))


def target_table(pi, f_w, s_w, f_g, s_g):
    out=np.zeros((2,2))
    for v,pv in [(0,1-pi),(1,pi)]:
        pw=f_w if v==0 else s_w
        pg=f_g if v==0 else s_g
        for w in [0,1]:
            for g in [0,1]:
                out[w,g]+=pv*(pw if w else 1-pw)*(pg if g else 1-pg)
    return out


def latent_from_target(pw, h, f, s):
    eta=(h-f)/(s-f)
    return eta, float(pw@eta)


def build_worlds():
    base=target_table(.4,.10,.70,.20,.70)
    p_w=base.sum(axis=1)
    h=base[:,1]/p_w
    worlds={
        "A":{"f":.20,"s":.70},
        "B":{"f":.04,"s":.64},
        "Q2":{"f":.20,"s":.62},
        "Q3":{"f":.04,"s":.70}
    }
    out={}
    tables={}
    for name,g in worlds.items():
        eta,q=latent_from_target(p_w,h,g["f"],g["s"])
        # Reconstruct P(W,G) from P(W), P(V|W), and G|V.
        tab=np.zeros((2,2))
        for w in [0,1]:
            for v in [0,1]:
                pv=p_w[w]*(eta[w] if v else 1-eta[w])
                pg=g["s"] if v else g["f"]
                tab[w,1]+=pv*pg
                tab[w,0]+=pv*(1-pg)
        out[name]={**g,"eta_given_W":eta.tolist(),"prevalence":q}
        tables[name]=tab
    return base,p_w,h,out,tables


def anchor_design():
    dminus=kl(.20,.04)
    dplus=kl(.70,.62)
    logalpha=math.log(20)
    nminus=math.ceil(logalpha/dminus)
    nplus=math.ceil(logalpha/dplus)
    # Three-alternative LP: Q3 is separated only by negative controls;
    # Q2 is separated only by positive controls. Unit costs.
    fit=linprog([1,1],A_ub=[[-dminus,0],[0,-dplus]],
                b_ub=[-1,-1],bounds=[(0,None),(0,None)],method="highs")
    return {
        "negative_anchor_KL_for_Q3":dminus,
        "positive_anchor_KL_for_Q2":dplus,
        "continuous_lower_bound_counts":[1/dminus,1/dplus],
        "continuous_cost_coefficient":1/dminus+1/dplus,
        "log_threshold":logalpha,
        "integer_counts":{"negative":nminus,"positive":nplus},
        "integer_cost":nminus+nplus,
        "lp_solution":fit.x.tolist(),
        "lp_cost":float(fit.fun)
    }


def eprocess_sim(reps=20000,seed=3):
    rng=np.random.default_rng(seed)
    f_s={"A":(.20,.70),"B":(.04,.64),"Q2":(.20,.62),"Q3":(.04,.70)}
    nminus,nplus=18,214
    log_threshold=math.log(20)
    results={}
    for world,(f,s) in f_s.items():
        km=rng.binomial(nminus,f,size=reps)
        kp=rng.binomial(nplus,s,size=reps)
        lrs=[]
        for alt,(fa,sa) in f_s.items():
            if alt=="A": continue
            # log L_A / L_alt for the two anchor streams
            lr=(km*np.log(.20/fa)+(nminus-km)*np.log(.80/(1-fa))
                +kp*np.log(.70/sa)+(nplus-kp)*np.log(.30/(1-sa)))
            lrs.append(lr)
        loge=np.min(np.vstack(lrs),axis=0)
        hits=int(np.sum(loge>=log_threshold))
        ph=hits/reps
        z=1.959963984540054
        den=1+z*z/reps
        mid=(ph+z*z/(2*reps))/den
        half=z*math.sqrt(ph*(1-ph)/reps+z*z/(4*reps*reps))/den
        results[world]={
            "certificates":hits,"reps":reps,"rate":ph,
            "wilson95":[mid-half,mid+half],
            "mean_log_e":float(loge.mean()),
            "log_e_quantiles":np.quantile(loge,[.05,.5,.95]).tolist()
        }
    return results


def main():
    base,pw,h,worlds,tables=build_worlds()
    diffs={name:float(np.max(np.abs(tab-base))) for name,tab in tables.items()}
    result={
        "base_target_table":base.tolist(),
        "p_W":pw.tolist(),"P_G1_given_W":h.tolist(),
        "worlds":worlds,"max_abs_target_table_differences":diffs,
        "qmax":.45,"anchor_design":anchor_design(),
        "eprocess":eprocess_sim()
    }
    out=json.dumps(result,indent=2)
    print(out)
    Path("/tmp/stage13_anchor_summary.json").write_text(out+"\n",encoding="utf-8")


if __name__=="__main__":
    main()
