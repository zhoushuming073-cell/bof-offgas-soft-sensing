#!/usr/bin/env python3
"""Independent critical-value and effect-size audit of fixed finite panels.

No production import. Pairwise lower-bound certificates, 58-digit decimal
arithmetic and direct quadratic inequality tests. Usage:
  python3 -B independent_panel.py PATH_TO_PRIMARY_CSV PATH_TO_AIR_MOMENTS
Optional additional moments CSV(s): schema panel,unit,B,A,Q,n.
"""
from decimal import Decimal as D, getcontext
from itertools import combinations
import csv, math, json, sys
from collections import defaultdict, Counter
from pathlib import Path
from hashlib import sha256
getcontext().prec=58
ZERO, ONE = D(0), D(1)
EPS=D('1e-40')

class Unit:
    def __init__(self,row):
        self.label=row['unit']
        self.B=D(row['B'] if 'B' in row else row['rb'])
        self.A=D(row['A'])
        self.Q=D(row['Q'])
        assert self.B>=0 and self.Q>0 and self.A**2<=self.B*self.Q
        self.u=max(ZERO,min(ONE,self.A/self.Q))
        self.opt=self.g(self.u)
        if 'rf' in row:
            err=max(abs(self.B-self.g(ONE)-D(row['rf'])),
                    abs(self.g(ONE)-D(row['D'])),abs(self.g(D('.5'))-D(row['half'])))
            assert err<D('3e-11'),row
    def g(self,x):
        return x*(2*self.A-self.Q*x)
    def reg(self,x):
        return self.opt-self.g(x)
    def root(self,c):
        return min(ONE,(self.A+(self.A*self.A+c*self.B*self.Q).sqrt())/self.Q)

def pair(p,q):
    # 1D Helly: maximum over pairwise lower bounds attains the full
    # minimax value. Verify attainment explicitly for each calibration set.
    if p.u>q.u:
        p,q=q,p
    lo,hi=p.u,q.u
    if hi==lo:
        return ZERO,lo
    for _ in range(172):
        y=(lo+hi)/2
        if p.reg(y)>q.reg(y):
            hi=y
        else:
            lo=y
    t=(lo+hi)/2
    return max(p.reg(t),q.reg(t)),t

def avg(values):
    return sum(values)/len(values)

def panel(data,k,h,tolerance='.01',ranks=None):
    c=D(tolerance)
    I=range(len(data))
    if ranks is None: ranks=(1,)*k
    roots=[u.root(c) for u in data]
    pairs={(i,j):pair(data[i],data[j]) for i,j in combinations(I,2)}
    totals,details=defaultdict(Counter),{}
    nsplit=0
    for sub in combinations(I,k):
        cal=[data[i] for i in sub]
        test=[i for i in I if i not in sub]
        a=sum(x.A<=0 for x in cal)
        # A zero or missing all-adverse rank turns off only the sign rule.
        r=ranks[a] if a<k else 0
        z,t=max(pairs[p] for p in combinations(sub,2)) if k>=2 else (ZERO,cal[0].u)
        assert max(u.reg(t) for u in cal) <= z+EPS
        mu=max(ZERO,min(ONE,sum(u.A for u in cal)/sum(u.Q for u in cal)))
        sorted_roots=sorted(roots[i] for i in sub)
        cap=sorted_roots[r-1] if r else ZERO
        actions={'off':ZERO,'half':D('.5'),'full':ONE,'mean':mu,'mm':t,
                 'cap':sorted_roots[0],'cap_mean':min(mu,sorted_roots[0]),
                 'rank1':min(t,sorted_roots[0]),'adaptive':min(t,cap)}
        split={}
        for rule,x in actions.items():
            m=totals[rule]
            gains=[data[j].g(x) for j in test]
            margins=[-(g+c*data[j].B) for j,g in zip(test,gains)]
            v=sum(y>EPS for y in margins)
            # Explicit equality guard, not a probability-based tie-breaking rule.
            assert all((y>EPS)==(x>roots[j]) for y,j in zip(margins,test)),(rule,x,margins)
            if rule in ('cap','rank1','cap_mean','adaptive'):
                assert sum(-u.g(x)>c*u.B+EPS for u in cal) <= max(0,(r if rule=='adaptive' else 1)-1)
            W=max(data[j].opt-g for j,g in zip(test,gains))
            gain=avg(gains)
            m['V']+=v
            m['any']+=int(v>0)
            m['tail']+=int(v>=h)
            m['gain']+=gain
            m['worst']+=W
            m['downside']+=avg([max(-g,ZERO) for g in gains])
            m['mix']+=x
            if nsplit==0: split[rule]=[float(x),v,float(gain),float(W)]
        if not nsplit: details['ordered_first_only']=split
        nsplit+=1
    for rule,m in totals.items():
        m['fraction']=m['V']/(nsplit*(len(data)-k))
        for field in ('gain','worst','downside','mix'):
            m[field]=float(m[field]/nsplit)
    return dict(n=len(data),d=sum(u.A<=0 for u in data),k=k,h=h,c=tolerance,
                splits=nsplit,metrics=totals,**details)

def load_primary(path):
    out=defaultdict(list)
    with open(path,newline='') as f:
        for row in csv.DictReader(f):
            if (row['dataset'],row['scope'],row['scheme'],row['model'],row['prep'],row['fold'],row['stage'])!=(
                    'BOF','full','hold','ridge','SNV','fixed','-1'):
                continue
            assert row['unit'] not in row['train'].split('|')
            if row['domain']=='T':
                out[row['direction']+'_'+row['gas']].append(Unit(row))
    assert len(out)==4 and sorted(map(len,out.values()))==[4,4,6,6]
    return out

def load_other(path):
    out=defaultdict(list)
    with open(path,newline='') as f:
        for r in csv.DictReader(f):
            out[r.get('panel','external')].append(Unit(r))
    return out

def audit(primary,*files):
    panels=load_primary(primary)
    answer={name:panel(rows,2,1) for name,rows in panels.items()}
    for c in ('0','1e-8','0.05'):
        answer['BC_CO2_c='+c]=panel(panels['BC_CO2'],2,1,c)
    for p in files:
        for name,rows in load_other(p).items():
            k=min(len(rows)-1,4)
            h=next((i for i in range(1,len(rows)-k+1)
                    if 5*math.comb(len(rows)-i,k)<=math.comb(len(rows),k)),1)
            answer[name]=panel(rows,k,h)
    return answer

if __name__=='__main__':
    print(json.dumps(audit(*sys.argv[1:]),indent=2))

