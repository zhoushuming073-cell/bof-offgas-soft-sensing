"""Outcome-blind count gate; necessary only, never a dataset admission.
Input CSV: domain,unit,cluster,row,reference_id,valid (0/1).
One record per unique observed reference; valid includes feature/time eligibility.
Cluster is highest documented common dependency; no inference from row counts.
No target magnitudes, features or model fitting. Strict conservative design:
if any cluster contains multiple units or domains, require a separately locked
aggregation/selection design, rather than counting those units as independent.
"""
import argparse, csv, hashlib, itertools, json
from collections import defaultdict
from pathlib import Path

FIELDS = {'domain','unit','cluster','row','reference_id','valid'}

def audit(records):
    units, clusters, rows, refs = {}, defaultdict(set), set(), set()
    counts = defaultdict(int)
    for r in records:
        if set(r) != FIELDS or any(not str(r[f]).strip() for f in FIELDS):
            raise ValueError('exact nonempty metadata-only schema required')
        d,u,c,i,ref,valid = (r[f] for f in ('domain','unit','cluster','row','reference_id','valid'))
        if valid not in ('0','1'): raise ValueError('valid must be 0 or 1')
        if i in rows or ref in refs: raise ValueError('duplicate row/reference ID')
        rows.add(i); refs.add(ref)
        if u in units and units[u] != (d,c): raise ValueError('unit crosses domain/cluster')
        units[u] = (d,c); clusters[c].add(u)
        counts[u] += int(valid)
    if not units: raise ValueError('empty metadata')
    ambiguous = sorted(c for c, us in clusters.items() if len(us)>1)
    domains = defaultdict(list)
    for u,(d,c) in units.items(): domains[d].append(u)
    stats = {d:{'nonempty':sum(counts[u]>0 for u in us), 'at_least_10':sum(counts[u]>=10 for u in us)} for d,us in sorted(domains.items())}
    directions=[]
    for s,t in itertools.permutations(sorted(domains),2):
        for K in (5,4):
            a,b=stats[s],stats[t]
            enough=(a['nonempty']>=K+3 and a['at_least_10']>=K and b['nonempty']>=4)
            directions.append(dict(source=s,target=t,K=K,k=2,count_feasible=enough and not ambiguous,
                count_only=enough,source_shortfall=max(0,K+3-a['nonempty']),
                train_shortfall=max(0,K-a['at_least_10']),target_shortfall=max(0,4-b['nonempty'])))
    return dict(status='B0_UNVERIFIED',domains=stats,ambiguous_clusters=ambiguous,directions=directions,
                note='Necessary counts only; physical independence, provenance, license, reference, temporal order, and locked roles require separate verification.')

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('metadata',type=Path);a=p.parse_args()
    with a.metadata.open(newline='',encoding='utf-8-sig') as f: result=audit(list(csv.DictReader(f)))
    result['sha256']=hashlib.sha256(a.metadata.read_bytes()).hexdigest()
    print(json.dumps(result,indent=2,ensure_ascii=False))

if __name__=='__main__': main()
