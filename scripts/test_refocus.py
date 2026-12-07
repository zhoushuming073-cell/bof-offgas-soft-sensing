from pathlib import Path
import hashlib,json
import numpy as np,pandas as pd
O=Path('results/refocus')
def read(name):
    return pd.read_csv(O/name,dtype={'direction':str,'fold':str,'unit':str})
def test_integrity():
    meta=json.loads((O/'manifest.json').read_text())
    for file in ['PRIMARY_EXPERIMENT_PROTOCOL.md','scripts/refocus.py','scripts/revision_bof.py','experiments/claim2_matched/run.py','experiments/claim2_matched/prepare.py','experiments/external_validation_round1/run_zenodo_transfer.py']:
        assert hashlib.sha256(Path(file).read_bytes()).hexdigest()==meta['hashes'][Path(file).name]
    x=read('prefix.csv')
    assert len(x)>1000 and x.maxdiff.max()<1e-10
    assert read('metrology.csv').scored.sum()==12449
    assert read('hall_days.csv').rows.sum()==248502
    assert len(read('repeat.csv'))==303
def test_frozen_split():
    x=read('units.csv.gz').query('stage==-1')
    for _,g in x[x.dataset=='BOF'].groupby(['scope','scheme','direction','fold','model','prep','gas']):
        assert g.train.nunique()==1 and g.unit.is_unique
        assert not set(g.train.iloc[0].split('|')) & set(g.unit)
        assert g.domain.nunique()==2
        assert set(g.query("domain=='S'").unit.str[1])=={g.direction.iloc[0][0]}
        assert set(g.query("domain=='T'").unit.str[1])=={g.direction.iloc[0][1]}
        if g.scope.iloc[0]=='omit57':assert '6C02057' not in g.train.iloc[0] and '6C02057' not in set(g.unit)
    for _,g in x[x.dataset=='Zenodo'].groupby(['model','prep']):
        assert len(g)==606 and g.unit.nunique()==303
        assert (g.groupby('unit').fold.nunique()==1).all()
        assert (g.groupby('unit').domain.nunique()==2).all()
def test_accounting():
    x=read('units.csv.gz')
    np.testing.assert_allclose(x.D,x.rb-x.rf,atol=1e-9,rtol=0)
    np.testing.assert_allclose(x.D,2*x.A-x.Q,atol=1e-9,rtol=0)
    np.testing.assert_allclose(x.half,x.A-.25*x.Q,atol=1e-9,rtol=0)
    z=read('summary.csv')
    assert len(z)==180
    np.testing.assert_allclose(z['T'],z['align']+z.energy,atol=1e-9,rtol=0)
    assert z.loc[(z.DS_lo<=0)|(z.GS<.05),'rho'].isna().all()
    assert len(read('gates.csv'))==4
    for gas in ['CO','CO2']:
        assert len(z.query('dataset=="BOF" and gas==@gas'))==88
def test_unit_weights_and_shared_baseline():
    x=read('units.csv.gz').query('stage==-1')
    cols='dataset scope direction scheme model gas fold domain unit'.split()
    # For each BOF split the process-only model is common to every spectral treatment.
    assert x[x.dataset=='BOF'].groupby(cols).rb.nunique().max()==1
    a=read('summary.csv')
    for row in a.itertuples():
        g=x[(x.scope==row.scope)&(x.direction==row.direction)&(x.scheme==row.scheme)&(x.model==row.model)&(x.gas==row.gas)&(x.prep==row.prep)]
        for dom in ['S','T']:
            assert abs(g[g.domain==dom].groupby('unit').D.mean().mean()-getattr(row,'D'+dom))<1e-9

def test_influence_and_gates():
    z=read('summary.csv')
    g=read('gates.csv')
    assert np.array_equal(g.H1a,g.source_lower>0)
    assert np.array_equal(g.H1b,g.H1a & (g.change_upper<0))
    assert np.array_equal(g.H1c,g.H1b & (g.target_upper<0))
    a=read('influence.csv')
    keys='dataset scope direction scheme model prep gas'.split()
    a=a.merge(z[keys+['nS','DS','DT']],on=keys,validate='many_to_one')
    assert len(a)==(4+6+4+5)*22
    for d in 'ST':
        np.testing.assert_allclose((a.nS-1)*a['other'+d]+a[d],a.nS*a['D'+d],atol=1e-9)
    assert (z.loc[z.AT<=0,'halfT']<=1e-9).all()
