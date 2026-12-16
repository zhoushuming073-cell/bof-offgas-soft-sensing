"""Check the label-free lottery and the person-readable mask, not a simulation."""
from pathlib import Path
import csv
from fractions import Fraction as F
import json
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from draw_reference import examine,draws,read_mask


def main():
    if not __debug__:
        raise RuntimeError('No -O')
    mask=read_mask()
    with (ROOT/'evidence'/'air_moments.csv').open(encoding='utf8') as f:
        expected={int(r['unit']):int(r['n']) for r in csv.DictReader(f)}
    assert mask==expected
    release=json.loads((ROOT/'recovery'/'summary.json').read_text(encoding='utf8'))
    hard=json.loads((ROOT/'recovery'/'hard_summary.json').read_text(encoding='utf8'))
    out={}
    for law,result in (('min-mean',release['replay']['all']),('min-max',hard['feasible_design']),
                       ('max-then-mean',release['replay']['limited'])):
        chosen=examine(law)
        rows=list(draws(law))
        Z=chosen['total_tickets']
        assert len(rows)==len({C for C,w,t in rows})==chosen['support']
        assert all(type(w)==int and w>0 and len(C)==len(set(C))==4 and
                   sum(mask[i] for i in C)==t for C,w,t in rows)
        assert sum(w for C,w,t in rows)==Z
        assert F(chosen['expected_rows'])==F(result['cost']) and chosen['max_rows']==result['max_rows']
        for j in [11,19]:
            inc=F(sum(w for C,w,t in rows if j in C),Z)
            assert inc==F(result['inclusion_'+str(j)])
        assert 1-inc==F(result['any'])
        for threshold in [576,646]:
            assert F(sum(w for C,w,t in rows if t>threshold),Z)==F(result['above_'+str(threshold)])
        for i in [0,1,Z//3,Z//2,Z-1]:
            x=examine(law,ticket=i)
            before=sum(w for C,w,t in rows if C<x['weeks'])
            assert before<=i<before+F(x['draw_probability'])*Z
        for i in [-1,Z]:
            try:
                examine(law,ticket=i)
            except ValueError:
                continue
            raise AssertionError('out of range ticket')
        out[law]=chosen
    print(json.dumps(out,indent=2))


if __name__=='__main__': main()
