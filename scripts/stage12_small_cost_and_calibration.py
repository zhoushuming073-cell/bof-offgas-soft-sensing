#!/usr/bin/env python3
"""Stage 12 reproducibility: small-c0 rate, dual allocation, continuous local design,
unknown-reference non-identification, calibration RMSE, and non-oracle pilot.
Requires numpy/scipy. Run from repository root:
  python scripts/stage12_small_cost_and_calibration.py
  python scripts/stage12_small_cost_and_calibration.py --quick
All data are synthetic; no BOF claim.
"""
import argparse, json, math
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar


def kl(a, b):
    a=float(np.clip(a,1e-12,1-1e-12)); b=float(np.clip(b,1e-12,1-1e-12))
    return a*math.log(a/b)+(1-a)*math.log((1-a)/(1-b))


def z_from_t(eta, t):
    eta=np.asarray(eta,dtype=float); t=np.asarray(t,dtype=float)
    return 2*eta/((1-t)+np.sqrt((1-t)**2+4*t*eta))


def inner_rate(lam, eta, p, costs, qmax):
    if float(p@eta)>=qmax: return 0.0, eta.copy()
    w=np.array([lam,1-lam])/costs
    def get_z(mu): return z_from_t(eta,mu*p/w)
    hi=1.0
    while float(p@get_z(hi))<qmax: hi*=2
    mu=brentq(lambda v:float(p@get_z(v)-qmax),0.0,hi,xtol=1e-11)
    z=get_z(mu)
    return float(sum(w[i]*kl(eta[i],z[i]) for i in range(2))),z


def optimal_share(eta,p,costs,qmax):
    if float(p@eta)>=qmax: return .5,0.0
    fit=minimize_scalar(lambda lam:-inner_rate(lam,eta,p,costs,qmax)[0],
                        bounds=(1e-5,1-1e-5),method="bounded",
                        options={"xatol":2e-7})
    lam=float(fit.x)
    return lam,inner_rate(lam,eta,p,costs,qmax)[0]


def glr_stat(k,n,p,qmax):
    phat=k/n
    if float(p@phat)>=qmax: return 0.0
    def get_z(mu): return z_from_t(phat,mu*p/n)
    hi=1.0
    while float(p@get_z(hi))<qmax: hi*=2
    mu=brentq(lambda v:float(p@get_z(v)-qmax),0.0,hi,xtol=1e-10)
    z=get_z(mu)
    return float(sum(n[i]*kl(phat[i],z[i]) for i in range(2)))


def wilson(success,total,z=1.959963984540054):
    phat=success/total; den=1+z*z/total
    mid=(phat+z*z/(2*total))/den
    half=z*math.sqrt(phat*(1-phat)/total+z*z/(4*total*total))/den
    return [mid-half,mid+half]


def small_c0_rate():
    p,eta,z0,a,hmax=.5,.2,.6,.5,.2
    k0=kl(eta,z0); kp=(z0-eta)/(z0*(1-z0)); y0=1/k0
    cp=1/(2*p*(1-p)); A=a*a*kp*kp/(4*cp*k0**3)
    rows=[]
    def xreq(y):
        def ratio(h):
            if h<1e-10: return 0.0
            return max(0.0,1-y*kl(eta,z0-a*h))/kl(p,p+h)
        fit=minimize_scalar(lambda h:-ratio(h),bounds=(1e-8,hmax),
                            method="bounded",options={"xatol":1e-12})
        return max(ratio(float(fit.x)),ratio(hmax))
    for c0 in [1e-2,1e-3,1e-4,1e-5,1e-6]:
        fit=minimize_scalar(lambda y:y+c0*xreq(y),bounds=(y0+1e-8,y0+2),
                            method="bounded",options={"xatol":1e-11})
        gap=float(fit.fun-y0)
        rows.append({"c0":c0,"gold_excess":float(fit.x-y0),
                     "proxy_units":float(xreq(float(fit.x))),
                     "cost_gap":gap,"gap_over_sqrt_c0":gap/math.sqrt(c0)})
    return {"J0":y0,"A":A,"sqrt_coefficient":2*math.sqrt(A),"rows":rows}


def dual_check():
    p=np.array([.8,.2]); eta=np.array([.1,.9]); c=np.array([1.,4.]); qmax=.3
    lam,rho=optimal_share(eta,p,c,qmax)
    _,z=inner_rate(lam,eta,p,c,qmax)
    kv=np.array([kl(eta[i],z[i]) for i in range(2)])
    j0=1/rho; y=j0*np.array([lam,1-lam])/c
    return {"cost_shares":[lam,1-lam],"least_favourable_zeta":z.tolist(),
            "kl_vector":kv.tolist(),"kl_per_cost":(kv/c).tolist(),
            "rho":rho,"J0":j0,"primal_y":y.tolist(),
            "primal_cost":float(c@y),"primal_information":float(y@kv),
            "dual_mass":j0,"dual_resource_use":(j0*kv).tolist(),
            "cost_capacity":c.tolist()}


def continuous_local():
    eta=lambda x:.1+.4*x
    cost=lambda x:1+x
    sig=lambda x:math.sqrt(eta(x)*(1-eta(x)))
    gap=.02
    integral=quad(lambda x:math.sqrt(cost(x))*sig(x),0,1)[0]
    j=2*integral**2/gap**2
    rows=[]
    for k in [10,20,50,100,200,500]:
        x=(np.arange(k)+.5)/k
        e=.1+.4*x; s=np.sqrt(e*(1-e)); c=1+x
        jk=2*(np.mean(np.sqrt(c)*s))**2/gap**2
        rows.append({"bins":k,"coefficient":float(jk),
                     "relative_error":float(abs(jk-j)/j)})
    return {"continuous_coefficient":j,"audit_density_shape":"sqrt(eta*(1-eta)/cost)",
            "discretization":rows}


def nonidentification():
    def table(pi,fw,sw,fg,sg):
        out=np.zeros((2,2))
        for v,pv in [(0,1-pi),(1,pi)]:
            pw=fw if v==0 else sw; pg=fg if v==0 else sg
            for w in [0,1]:
                for g in [0,1]:
                    out[w,g]+=pv*(pw if w else 1-pw)*(pg if g else 1-pg)
        return out
    a=table(.4,.10,.70,.20,.70); b=table(.6,.04,.54,.04,.64)
    return {"world_A":{"pi":.4,"W_fpr":.10,"W_sens":.70,"G_fpr":.20,"G_sens":.70},
            "world_B":{"pi":.6,"W_fpr":.04,"W_sens":.54,"G_fpr":.04,"G_sens":.64},
            "observed_table":a.tolist(),"max_abs_difference":float(np.max(np.abs(a-b))),
            "qmax":.5,"anchor_negative_KL":kl(.2,.04),
            "anchor_positive_KL":kl(.7,.64)}


def calibration_rmse(reps=5000,seed=20261214):
    rng=np.random.default_rng(seed); p=np.array([.8,.2]); eta=np.array([.1,.9])
    s,f=.9,.1; h=f+(s-f)*eta; q=float(p@eta); mt=200; rows=[]
    for nc in [20,50,100,200,500]:
        vals=[]
        for _ in range(reps):
            hh=rng.binomial(mt,h)/mt; sh=rng.binomial(nc,s)/nc; fh=rng.binomial(nc,f)/nc
            if sh-fh<=.1: continue
            eh=np.clip((hh-fh)/(sh-fh),0,1)
            vals.append(float(p@eh))
        a=np.asarray(vals)
        rows.append({"anchor_n_each_class":nc,"target_n_each_stratum":mt,
                     "valid_reps":int(a.size),"reps":reps,
                     "q_rmse":float(np.sqrt(np.mean((a-q)**2))),
                     "q_bias":float(np.mean(a-q)),
                     "q_quantiles":np.quantile(a,[.025,.975]).tolist(),
                     "anchor_cost_if_unit_cost_one":2*nc})
    exact=math.sqrt(p[0]**2*eta[0]*(1-eta[0])/mt+p[1]**2*eta[1]*(1-eta[1])/mt)
    return {"truth_q":q,"sensitivity":s,"false_positive":f,
            "exact_gold_q_rmse":exact,"rows":rows}


def simulate(reps_base=5000,reps_pilot=1000,reps_null=2000,seed=20261211,
             budget=3000.,explore=.10):
    p=np.array([.8,.2]); eta=np.array([.1,.9]); c=np.array([1.,4.])
    qmax=.30; alpha=.05; rng=np.random.default_rng(seed)
    lam0,rho=optimal_share(eta,p,c,qmax); lamrand=.5
    base={}
    for name,lam in [("oracle",lam0),("random",lamrand)]:
        n=np.floor(budget*np.array([lam,1-lam])/c).astype(int)
        hit=0
        for _ in range(reps_base):
            k=rng.binomial(n,eta); stat=glr_stat(k,n,p,qmax)
            th=math.log(1/alpha)+float(np.log(n+1).sum())
            hit+=int(stat>=th)
        base[name]={"successes":hit,"reps":reps_base,"power":hit/reps_base,
                    "wilson95":wilson(hit,reps_base),"mean_cost":float(n@c),
                    "n":n.tolist(),"cost_share_first":lam}
    pilot={}
    for m0 in [5,10,20,30,50,75,100,150,200]:
        hit=0; cost_sum=0.; lam_sum=0.; pilot_cost=m0*float(c.sum())
        for _ in range(reps_pilot):
            k0=rng.binomial(m0,eta); ehat=(k0+.5)/(m0+1)
            lh,_=optimal_share(ehat,p,c,qmax)
            lam=(1-explore)*lh+explore*lamrand
            rem=budget-pilot_cost
            n=np.maximum(1,np.floor(rem*np.array([lam,1-lam])/c).astype(int))
            k=rng.binomial(n,eta); stat=glr_stat(k,n,p,qmax)
            th=math.log(1/alpha)+float(np.log(n+1).sum())
            hit+=int(stat>=th); cost_sum+=pilot_cost+float(n@c); lam_sum+=lam
        pilot[str(m0)]={"successes":hit,"reps":reps_pilot,"power":hit/reps_pilot,
                        "wilson95":wilson(hit,reps_pilot),
                        "mean_total_cost":cost_sum/reps_pilot,
                        "mean_cost_share_first":lam_sum/reps_pilot,
                        "pilot_cost":pilot_cost}
    eta0=np.array([.2,.7]); null={}
    for m0 in [0,5,20,50]:
        false=0
        for _ in range(reps_null):
            if m0==0: lam=lamrand
            else:
                k0=rng.binomial(m0,eta0); ehat=(k0+.5)/(m0+1)
                lh,_=optimal_share(ehat,p,c,qmax)
                lam=(1-explore)*lh+explore*lamrand
            pc=m0*float(c.sum()); rem=budget-pc
            n=np.maximum(1,np.floor(rem*np.array([lam,1-lam])/c).astype(int))
            k=rng.binomial(n,eta0); stat=glr_stat(k,n,p,qmax)
            th=math.log(1/alpha)+float(np.log(n+1).sum())
            false+=int(stat>=th)
        null[str(m0)]={"false_certificates":false,"reps":reps_null}
    return {"truth":{"p":p.tolist(),"eta":eta.tolist(),"q":float(p@eta),
                     "qmax":qmax,"costs":c.tolist(),"budget":budget,
                     "alpha":alpha,"exploration_mix":explore},
            "oracle":{"cost_share_first":lam0,"information_rate":rho,"J0":1/rho},
            "baseline":base,"pilot":pilot,"null_stress":null}


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--quick",action="store_true")
    ap.add_argument("--output",default="")
    args=ap.parse_args()
    rb,rp,rn,rc=(500,150,300,500) if args.quick else (5000,1000,2000,5000)
    result={"small_c0_rate":small_c0_rate(),"dual_allocation":dual_check(),
            "continuous_local":continuous_local(),
            "unknown_gold_nonidentification":nonidentification(),
            "gold_calibration":calibration_rmse(rc),
            "non_oracle_pilot":simulate(rb,rp,rn)}
    out=json.dumps(result,indent=2)
    print(out)
    if args.output:
        path=Path(args.output); path.parent.mkdir(parents=True,exist_ok=True)
        path.write_text(out+"\n",encoding="utf-8")


if __name__=="__main__":
    main()
