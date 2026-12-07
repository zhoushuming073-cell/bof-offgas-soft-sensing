"""Outcome-blind feasibility audit; not admission or model fitting.
Usage: python audit_pharma_metadata.py Laboratory.csv Process.zip
"""
import hashlib
import json
import sys
import zipfile
from pathlib import Path
from itertools import permutations
import pandas as pd

LOT = ['api_batch', 'smcc_batch', 'lactose_batch', 'starch_batch']
Y = 'dissolution_av'
META = ['batch', 'code', 'strength', 'start', *LOT]
TRACE = ['batch', 'code', 'campaign']


def digest(path):
    with open(path, 'rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def audit(lab, trace):
    # Input contains only identifiers and a Boolean reference availability flag.
    assert set(lab) == set(META + ['has_y'])
    assert set(trace) == set(TRACE)
    assert not lab['batch'].duplicated().any(), 'duplicate reference key'
    assert lab[META[:4]].notna().all().all(), 'missing lab identifier'
    assert trace.notna().all().all(), 'missing trace identifier'
    trace = trace.drop_duplicates()
    assert not trace['batch'].duplicated().any(), 'ambiguous campaign or code'
    z = lab.merge(trace, on='batch', how='outer', suffixes=('', '_trace'), indicator=True, validate='one_to_one')
    counts = z['_merge'].value_counts().to_dict()
    z = z[z['_merge'] == 'both'].copy()
    assert z['code'].eq(z['code_trace']).all(), 'code mismatch'
    mixed = set(z.groupby('campaign')['strength'].nunique().loc[lambda x: x > 1].index)
    # Do not split mixed-strength campaigns across domains.
    z = z[~z['campaign'].isin(mixed) & z['has_y'].eq(True)].copy()
    g = z.groupby(['strength', 'campaign']).size().rename('n').reset_index()
    domains = {}
    for strength, t in g.groupby('strength'):
        n = len(t); big = int((t.n >= 10).sum())
        domains[str(strength)] = {'campaigns': n, 'rows': int(t.n.sum()), 'campaigns_ge_10': big,
                                  'main_source_count_gate': n >= 8 and big >= 5,
                                  'small_source_count_gate': n >= 7 and big >= 4,
                                  'target_count_gate': n >= 4}
    dirs = []
    for s, t in permutations(domains, 2):
        a, b = domains[s], domains[t]
        src, tgt = z[z.strength == s], z[z.strength == t]
        # Shared lots across strength domains: diagnostic, not proof of dependence.
        overlap = {c: len(set(src[c].dropna()) & set(tgt[c].dropna())) for c in LOT}
        dirs.append(dict(source=s, target=t, main_count_gate=a['main_source_count_gate'] and b['target_count_gate'],
                         small_count_gate=a['small_source_count_gate'] and b['target_count_gate'], shared_lots=overlap))
    return dict(join_counts={str(k): int(v) for k, v in counts.items()}, mixed_strength_campaigns=len(mixed),
                domains=domains, directions=dirs, status='COUNT_SCREEN_ONLY_NOT_ADMITTED')


def read_inputs(lab_path, trace_zip):
    lab = pd.read_csv(lab_path, sep=';', usecols=META + [Y], dtype=str)
    # Retain only whether a finite numeric lab reference exists; never print values.
    y = pd.to_numeric(lab.pop(Y), errors='coerce')
    lab['has_y'] = y.notna() & y.abs().ne(float('inf'))
    parts = []
    with zipfile.ZipFile(trace_zip) as z:
        names = [n for n in z.namelist() if n.lower().endswith('.csv')]
        assert names, 'no CSV traces'
        for n in names:
            with z.open(n) as f:
                for chunk in pd.read_csv(f, sep=';', usecols=TRACE, dtype=str, chunksize=100_000):
                    parts.append(chunk.drop_duplicates())
    return lab, pd.concat(parts, ignore_index=True).drop_duplicates()


def selftest():
    rows, tr = [], []
    for s, sizes in [('A', [10]*5+[1]*3), ('B', [10]*4+[1]*3), ('C', [1]*4)]:
        for i, n in enumerate(sizes):
            for j in range(n):
                b = f'{s}{i}:{j}'; c = f'{s}{i}'
                rows.append([b, s, s, 'date', 'shared', c, c, c, True]); tr.append([b, s, c])
    lab = pd.DataFrame(rows, columns=META+['has_y']); trace = pd.DataFrame(tr, columns=TRACE)
    a = audit(lab, trace)
    assert a['domains']['A']['main_source_count_gate']
    assert a['domains']['B']['small_source_count_gate'] and not a['domains']['B']['main_source_count_gate']
    assert a['domains']['C']['target_count_gate'] and not a['domains']['C']['small_source_count_gate']
    assert all(d['shared_lots']['api_batch']==1 for d in a['directions'])
    # Campaign spanning two strengths must be removed from BOTH roles.
    trace.loc[trace.batch=='C0:0', 'campaign'] = 'A0'
    a = audit(lab, trace)
    assert a['mixed_strength_campaigns']==1 and not a['domains']['A']['main_source_count_gate']
    assert not a['domains']['C']['target_count_gate']
    try:
        audit(pd.concat([lab, lab.iloc[:1]]), trace)
    except AssertionError:
        pass
    else:
        raise AssertionError('duplicate must fail')
    print('synthetic metadata tests passed; no industrial outcomes evaluated')


if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        selftest()
    else:
        p, q = map(Path, sys.argv[1:])
        a = audit(*read_inputs(p, q))
        a['sha256'] = {p.name: digest(p), q.name: digest(q)}
        print(json.dumps(a, indent=2, ensure_ascii=False))
