"""Translate the Air certificates to a named four-week lottery.

This file deliberately loads NO prediction errors or hidden reference values.
Default: verify support and print a summary. With --ticket T return the unique
draw for integer 0 <= T < Z. With --random generate one uniform integer using
the OS source. Repeating until a convenient draw appears invalidates the law.
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import csv
import json
import secrets

ROOT=Path(__file__).resolve().parent
ARCHIVE=ROOT/'recovery'


def read_mask():
    with (ARCHIVE/'air_mask.csv').open(encoding='utf8') as f:
        reader=csv.DictReader(f)
        if reader.fieldnames!=['week','paired_records']:
            raise ValueError('use only the frozen eligibility mask')
        ordered=[(int(r['week']),int(r['paired_records'])) for r in reader]
    if [w for w,n in ordered]!=list(range(1,25)):
        raise ValueError('exactly 24 eligible weeks required')
    return dict(ordered)


def draws(option):
    costs=read_mask()
    datafile={'min-mean':'primal_dual.json','min-max':'hard_game.json',
              'max-then-mean':'limited_primal_dual.json'}[option]
    data=json.loads((ARCHIVE/datafile).read_text(encoding='utf8'))
    levels=data['levels']
    counts=Counter(costs.values())
    if sorted(counts)!=levels or [counts[j] for j in levels]!=data['sizes']:
        raise ValueError('wrong record counts')
    def profile(C):
        group=Counter(costs[i] for i in C)
        return tuple(group[j] for j in levels)
    sets=list(combinations(sorted(costs),4))
    kinds=sorted({profile(C) for C in sets})
    sol=data['573'] if option=='min-max' else data
    a={kinds[j]:v for j,v in sol['per_subset']}
    if len(a)!=len(sol['per_subset']) or any(type(v)!=int or v<=0 for v in a.values()):
        raise ValueError('corrupt weights')
    for C in sets:
        w=a.get(profile(C),0)
        if w:
            yield C,w,sum(costs[i] for i in C)


def examine(option, ticket=None, random=False):
    outcomes=list(draws(option))
    Z=sum(v for _,v,_ in outcomes)
    out=dict(law=option,total_tickets=Z,support=len(outcomes),
             max_rows=max(w for _,_,w in outcomes),
             expected_rows=str(Fraction(sum(v*w for _,v,w in outcomes),Z)))
    if random: ticket=secrets.randbelow(Z)
    if ticket is None: return out
    if not 0<=ticket<Z: raise ValueError('ticket must satisfy 0 <= T < total_tickets')
    t=0
    for C,v,c in outcomes:
        if t<=ticket<t+v:
            out.update(ticket=ticket,weeks=C,paired_records=c,draw_probability=str(Fraction(v,Z)))
            return out
        t+=v
    raise ArithmeticError('ticket not allocated')


if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('law',choices=['min-mean','min-max','max-then-mean'])
    g=p.add_mutually_exclusive_group()
    g.add_argument('--ticket',type=int)
    g.add_argument('--random',action='store_true')
    args=p.parse_args()
    print(json.dumps(examine(args.law,args.ticket,args.random),indent=2))
