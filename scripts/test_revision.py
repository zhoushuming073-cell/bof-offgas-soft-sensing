from itertools import combinations
import numpy as np,pandas as pd
from revision_bounds import interval,oracle,out
from revision_zenodo import plan,replay

def test_rate_dp_against_exhaustive_lp():
    rng=np.random.default_rng(875)
    for d in [.13,.31,.67,1.]:
        y=np.clip(.5+np.cumsum(rng.uniform(-d,d,6)),0,1); a=rng.normal(size=len(y))
        front=[]
        for k in range(len(y)+1):
            front.append(min(interval(y,a,-a@y,list(q),1,d)[1] for q in combinations(range(len(y)),k)))
        if front[0]>1e-6:
            k,v=oracle(y,a,1,d,1e-6)
            np.testing.assert_allclose(v,front[:k+1],atol=1e-8)
            assert k==next(i for i,z in enumerate(front) if z<1e-6)

def test_threshold():
    a=pd.read_csv(out/'strata.csv')
    for (_,_,gamma),g in a.groupby(['eta','cost','gamma']):
        w=g.pi*g.r; cost=np.sqrt(g.c)
        ratio=lambda mask:(gamma/2-(g.pi*g.s)[~mask].sum())/(w*cost)[mask].sum()
        best=max(ratio(np.array([bool(i&2**j) for j in range(3)])) for i in range(1,8))
        assert abs(best-g.root.iloc[0])<1e-10
        assert abs(ratio(g.active)-best)<1e-10

def test_bof():
    a=pd.read_csv(out/'bof_folds.csv')
    assert len(a)==480
    assert (a[a.split=='LOHO'].groupby(['model','gas']).n.sum()==12449).all()
    assert (a[a.model=='mean'].D==0).all()
    b=pd.read_csv(out/'bounds.csv')
    assert ((b.lower<=b.D)&(b.D<=b.upper)).all()
    for col in ['k','width']:
        x=b.pivot(index=['gas','heat'],columns='envelope',values=col)
        assert ((x.rate<=x.observed+1e-8)&(x.observed<=x.wide+1e-8)).all()
    hist=pd.read_csv('results/claim3_redesign/oracle_budget.csv').query("split=='B_to_C'")
    pairs=hist.merge(b.query("envelope=='wide'"),on=['gas','heat'])
    assert len(pairs)==12 and (pairs.k==pairs.min_oracle_labels).all()
    np.testing.assert_allclose(pairs.D,-pairs.true_delta,atol=1e-9,rtol=0)
    for name,c,n in [('prefix','maxerr',420),('legacy_prefix','max_abs_diff',200)]:
        x=pd.read_csv(out/(name+'.csv'));assert len(x)==n and x[c].max()<1e-10

def test_replay():
    a=pd.read_csv(out/'zenodo.csv')
    assert len(a)==108 and (a.rep==1000).all()
    np.testing.assert_allclose(a.correct+a.wrong+a.abstain,1)
    assert a.box_ok.all() and (a.mean_n<=303).all()
    # Census and null must not accidentally be labelled a positive success.
    z=pd.read_csv(out/'conditions.csv'); c=np.ones(3)
    P=plan(*[z[s].values for s in ['b','f','mu','delta']],1,c,.08)
    for method in ['uniform','static','bet']:
        res=replay(np.zeros(303),np.zeros(303),P,c,'shuffle',method,.08,rep=3)
        assert res['abstain']==1
