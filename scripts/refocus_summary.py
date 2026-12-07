"""Unit-level summaries. Intervals condition on fitted folds, not on frame independence."""
import numpy as np,pandas as pd
from pathlib import Path

OUT=Path('results/refocus');seed=20261208
keys='dataset scope direction scheme model prep gas'.split()
def ci(a):return np.quantile(a,[.025,.975])
def weights(rng,n):
    return rng.multinomial(n,[1/n]*n,size=5000)/n
def summarize(g,tag):
    z=dict(zip(keys,tag));zen=z['dataset']=='Zenodo'
    s=g[g.domain=='S'].sort_values('unit');t=g[g.domain=='T'].sort_values(['fold','unit'])
    assert s.unit.is_unique
    rng=np.random.default_rng(seed)
    ns=len(s);nt=t.unit.nunique()
    ws=weights(rng,ns);wt=ws if zen else weights(rng,nt)
    if zen:
        t=t.sort_values('unit')
        assert (s.unit.values==t.unit.values).all()
    elif z['scheme']=='loho':
        assert (s.fold==s.unit).all() and len(t)==ns*nt
        assert np.array_equal(t.fold.unique(),s.unit.values)
    else:assert len(t)==nt
    z.update(nS=ns,nT=nt)
    sim={}
    for mode,u in [('S',s),('T',t)]:
        a=u.mean(numeric_only=True)
        for k in ('rb','rf','D','A','Q','half'):z[k+mode]=a[k]
        for k in ['b','f']:
            z['rmse'+k+mode]=np.sqrt(a['r'+k])
            z['r2'+k+mode]=1-a['r'+k]/(a.y2-a.y**2) if zen else a['r2'+k]
        z['G'+mode]=a.D/a.rb
        z['cos'+mode]=a.A/np.sqrt(a.rb*a.Q) if a.Q>0 else np.nan
        z['scale'+mode]=np.sqrt(a.Q/a.rb)
        for k in ['D','rb','A','Q','rf','half']:
            v=u[k].to_numpy()
            if mode=='S':samp=ws@v
            elif zen or z['scheme']=='hold':samp=wt@v
            else:samp=((ws@v.reshape(ns,nt))*wt).sum(1)
            sim[k+mode]=samp
        sim['G'+mode]=sim['D'+mode]/sim['rb'+mode]
        for k in ('b','f'):
            sim['rmse'+k+mode]=np.sqrt(sim['r'+k+mode])
            if zen:
                var=ws@u.y2.values-(ws@u.y.values)**2
                r2=1-sim['r'+k+mode]/var
            else:
                v=u['r2'+k].to_numpy()
                if mode=='S':r2=ws@v
                elif z['scheme']=='hold':r2=wt@v
                else:r2=((ws@v.reshape(ns,nt))*wt).sum(1)
            sim['r2'+k+mode]=r2
    z['T']=z['DT']-z['DS'];z['align']=2*(z['AT']-z['AS']);z['energy']=z['QS']-z['QT']
    assert abs(z['T']-z['align']-z['energy'])<1e-8
    sim['T']=sim['DT']-sim['DS'];sim['align']=2*(sim['AT']-sim['AS']);sim['energy']=sim['QS']-sim['QT']
    for k,v in sim.items():z[k+'_lo'],z[k+'_hi']=ci(v)
    z['rho']=z['GT']/z['GS'] if z['DS_lo']>0 and z['GS']>=.05 else np.nan
    z['pattern']='source_nonpositive' if z['DS']<=0 else 'reversal' if z['DT']<0 else 'attenuation' if z['T']<0 else 'preserved'
    z['driver']='no_decline' if z['T']>=0 else ('alignment' if z['align']<z['energy'] else 'energy')
    z['opposing']=z['align']*z['energy']<0
    return z
def main():
    df=pd.read_csv(OUT/'units.csv.gz',dtype={'unit':str,'fold':str,'direction':str})
    primary=df[df.stage==-1]
    # Post hoc influence of each validation fold on the *reported average*.
    # This does not remove a heat from other training sets.
    by=primary.query("dataset=='BOF' and scheme=='loho'").groupby(keys+['fold','domain']).D.mean().unstack()
    totals=by.groupby(level=keys).transform('sum')
    count=by.groupby(level=keys).transform('size')
    by['otherS']=(totals.S-by.S)/(count-1)
    by['otherT']=(totals['T']-by['T'])/(count-1)
    by.to_csv(OUT/'influence.csv')
    results=pd.DataFrame([summarize(g,tag) for tag,g in primary.groupby(keys)])
    results.to_csv(OUT/'summary.csv',index=False)
    z=results.query("dataset=='BOF' and scheme=='hold' and scope=='full' and model=='ridge' and prep=='SNV'").copy()
    const=20000*np.sqrt(np.log(12/.05)/2)
    z['source_lower']=np.maximum(-10000,z.DS-const/np.sqrt(z.nS))
    z['target_upper']=np.minimum(10000,z.DT+const/np.sqrt(z.nT))
    z['change_upper']=np.minimum(20000,z['T']+const*np.sqrt(1/z.nS+1/z.nT))
    z['H1a']=z.source_lower>0;z['H1b']=z.H1a&(z.change_upper<0);z['H1c']=z.H1b&(z.target_upper<0)
    z[keys+['nS','nT','DS','DT','T','source_lower','target_upper','change_upper','H1a','H1b','H1c']].to_csv(OUT/'gates.csv',index=False)
    st=df[df.stage>=0].groupby(keys+['domain','stage'])[['D','A','Q','half']].mean().reset_index()
    assert (df.query("stage>=0").groupby(keys+['domain','unit','fold']).size()==3).all()
    eq=st.groupby(keys+['domain'])[['D','A','Q','half']].mean().reset_index();eq['stage']='equal'
    pd.concat([st,eq]).to_csv(OUT/'stage_mix.csv',index=False)
    print(results.query("scope=='full' and scheme!='hold'")[['dataset','direction','gas','model','prep','DS','DT','T','align','energy','halfT','pattern']].round(4).to_string(index=False))
    print('max prefix',pd.read_csv(OUT/'prefix.csv').maxdiff.max())
    print('formal',z[['H1a','H1b','H1c']].sum().to_dict())
if __name__=='__main__':main()
