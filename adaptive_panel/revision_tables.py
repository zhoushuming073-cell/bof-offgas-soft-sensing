"""Generate or verify the round-two LaTeX tables from released results."""
from pathlib import Path
from fractions import Fraction as F
from argparse import ArgumentParser
import json
import csv

HERE=Path(__file__).resolve().parent
QUOTA=HERE/'stratified'/'outputs'
REC=HERE/'recovery'


def read(name):
    with (QUOTA/name).open(encoding='utf8') as f:
        return list(csv.DictReader(f))


def pct(v):
    return f'{100*float(F(v)):.2f}'


def macro(name,rows):
    return '\\newcommand{\\'+name+'}{%\n'+' \\\\\n'.join(' & '.join(r) for r in rows)+' \\\\%\n}\n'


def generate():
    out='% Generated with revision_tables.py from audited summaries.\n'
    design=read('quota_design.csv')
    rows=[]
    for n in sorted(set(int(d['n']) for d in design)):
        a,b=sorted((v for v in design if int(v['n'])==n),key=lambda d:d['design'])
        assert a['design']=='pooled' and b['design']=='quota'
        for v in (a,b):
            assert v['original_h']==v['smallest_certified_rank1_h']
            assert v['selected']=='1111' and v['feasible']=='1'
        rows.append([str(n),a['original_h'],pct(a['rank1_at_h']),pct(b['rank1_at_h']),'',
                     pct(a['first_relaxation_at_h']),pct(b['first_relaxation_at_h'])])
    out+=macro('quotaDesignRows',rows)
    costs=json.loads((REC/'summary.json').read_text(encoding='utf8'))
    rows=[]
    for key,name in [('uniform','Uniform'),('576','Uniform to 576'),('hard','Uniform to 646'),
                     ('monotone','Two ceilings'),('all','Minimize mean'),('limited','Cap then mean')]:
        val=costs['replay'][key]
        assert not F(val['batch'])
        rows.append([name,f"{float(F(val['cost'])):.2f}",str(val['max_rows']),pct(val['risk']),
                     pct(val['any']),f"{val['gain']:.4f}"])
    hard=json.loads((REC/'hard_summary.json').read_text(encoding='utf8'))
    assert F(hard['572']['lower'])>F(1,5)>=F(hard['573']['upper'])
    v=hard['feasible_design']
    rows.insert(-1,['Minimize cap',f"{float(F(v['cost'])):.2f}",str(v['max_rows']),
                    pct(hard['573']['upper']),pct(v['any']),f"{v['gain']:.4f}"])
    out+=macro('costDesignRows',rows)
    perf=read('quota_performance.csv')
    cert=read('quota_bounds.csv')
    rows=[]
    for i in [4,12]:
        for law,tag in [('pooled','Uniform'),('quota','Quota'),('prefix','Prefix')]:
            d,=[x for x in perf if x['panel'].startswith(f'rouen_ase{i}_') and x['design']==law
                and x['c']=='0.01' and x['rule']=='rank1']
            assert d['h']=='4'
            upper='--'
            if law!='prefix':
                v,=[x for x in cert if x['panel']==d['panel'] and x['design']==law
                    and x['c']=='0.01' and x['ranking']=='1111' and x['h']=='4']
                assert v['denom']==d['draws'] and v['observed']==d['tail']
                upper=v['universal']+'/'+d['draws']
            rows.append([f'ASE{i}' if law=='pooled' else '',tag,d['any']+'/'+d['draws'],
                         d['tail']+'/'+d['draws'],upper,f"{float(d['gain']):.3f}",
                         f"{float(d['worst']):.3f}"])
    out+=macro('rouenRows',rows)
    paired=json.loads((HERE/'qa'/'joint_bof.json').read_text(encoding='utf8'))
    rows=[]
    for code,label in [('BC','6C'),('CB','6B')]:
        for x in paired['observed'][code]['profile']:
            rows.append([label if x['h']==1 else '',*[str(x[j]) for j in ('h','CO','CO2','either','upper_either','distinct','upper_distinct')]])
    out+=macro('jointRows',rows)
    return out


if __name__=='__main__':
    if not __debug__: raise SystemExit('No -O')
    p=ArgumentParser(description=__doc__)
    p.add_argument('--write',action='store_true',help='replace generated LaTeX in recovery/')
    arg=p.parse_args()
    path=REC/'exhibits.tex'
    output=generate()
    if arg.write:
        path.write_text(output,encoding='utf8')
    else:
        assert output==path.read_text(encoding='utf8')
    print('Verified four round-two tables.')
