"""Offline reconstruction and optional independent audits; no downloads, no overwrites."""
from argparse import ArgumentParser
from contextlib import contextmanager
import csv
from fractions import Fraction
from hashlib import sha256
import json
from math import isclose
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from study import HERE, ensure, caps, strict_breaches
from certificate import sharp
import build
import report
import numpy as np


def files_at_release(root=HERE):
    manifest=root/"MANIFEST.sha256"
    for record in manifest.read_text(encoding="utf-8").splitlines():
        checksum,name=record.split("  ",1)
        file=root/name
        ensure(not file.is_symlink() and file.is_file() and root in file.resolve().parents,name)
        ensure(sha256(file.read_bytes()).hexdigest()==checksum,"checksum mismatch: "+name)
        yield name


def strict_tests():
    # x=.1, A=-1,B=21,Q=1: equality in exact arithmetic, one ulp below x in binary64.
    s=caps(np.array([21.]),np.array([-1.]),np.array([1.]),0.01)
    t=np.array([0.1])
    if s[0]==t[0]:
        ensure(not strict_breaches(t,s)[0],"incorrectly charged exact tie")
    else:
        try:
            strict_breaches(t,s)
        except ArithmeticError:
            pass
        else:
            raise AssertionError("unequal near-tie did not cause a stop")
    ensure(not strict_breaches(s,s)[0],"identical cap should be safe")
    ensure(strict_breaches(np.array([1e-30]),np.array([0.]))[0],"positive vs zero")
    ensure(sharp(20,18,[8]*18,observed=17).probability==Fraction(25,36),"conditional interior maximum")
    ensure(sharp(20,18,[8]*18,observed=17,zero=True).count==0,"zero tie")


def compare(path,reference):
    if path.read_bytes()==reference.read_bytes():
        return
    ensure(path.suffix=='.csv',"changed non-CSV exhibit: "+path.name)
    with path.open(encoding='utf-8') as f,reference.open(encoding='utf-8') as g:
        a,b=list(csv.DictReader(f)),list(csv.DictReader(g))
    ensure(len(a)==len(b) and a and list(a[0])==list(b[0]),path.name)
    for ix,(row,base) in enumerate(zip(a,b),start=2):
        for name,val in row.items():
            if val!=base[name]:
                ensure(name in ('mix','gain','worst','downside') and
                       isclose(float(val),float(base[name]),abs_tol=1e-10,rel_tol=1e-11),
                       f"{path.name}:{ix}:{name}")


def run_qa():
    calls={name:[f'qa/{name}.py'] for name in ('dp_crosscheck','challenge','scope_checks',
         'monotone_ceiling','atomic_bounds','conditional_counts','randomized_policy')}
    calls['marginal_crosscheck']=['-c','from marginal_crosscheck import audit; '
           'from evidence.marginal_price import marginal; import json; print(json.dumps(audit(candidate=marginal)))']
    for name in ('tables_audit','empirical_check','offline_audit'):
        calls[name]=[f'qa/{name}.py','.']
    calls['marginal_price']=['evidence/marginal_price.py','--check']
    env=dict(os.environ,PYTHONPATH=os.pathsep.join([str(HERE),str(HERE/'qa')]))
    env.pop('PYTHONOPTIMIZE',None)
    for test,cmd in calls.items():
        ref=HERE/('evidence' if test=='marginal_price' else 'qa')/(test+'.json')
        actual=subprocess.check_output([sys.executable,'-B',*cmd],cwd=HERE,env=env,text=True)
        ensure(json.loads(actual)==json.loads(ref.read_text(encoding='utf-8')),test+" output differs")
        print("passed:",test,flush=True)



def revision_checks(audit):
    """Check certificate games and all round-two tables; no optimizer or downloads."""
    env=dict(os.environ,PYTHONPATH=os.pathsep.join([str(HERE),str(HERE/'qa')]))
    env.pop('PYTHONOPTIMIZE',None)
    def check(program, expected=None):
        actual=subprocess.check_output([sys.executable,'-B',program],cwd=HERE,env=env,text=True)
        if expected:
            gold=json.loads((HERE/expected).read_text(encoding='utf-8'))
            ensure(json.loads(actual)==gold,'changed result: '+program)
        print('passed:',program,flush=True)
    check('recovery.py','recovery/summary.json')
    check('hard_budget.py','recovery/hard_summary.json')
    check('band_lottery.py','recovery/band.json')
    check('revision_tables.py')
    check('qa/draw_checks.py','qa/draw_checks.json')
    if not audit:
        return
    check('qa/fixed_vectors.py','qa/fixed_vectors.json')
    check('qa/joint_bof.py','qa/joint_bof.json')
    check('qa/zeta_audit.py','qa/zeta_audit.json')
    subprocess.run([sys.executable,'-B','stratified/verify_round2.py','--base',str(HERE)],
                   cwd=HERE,env=env,check=True)
    print('passed: uniform, quota, cost and independent audits',flush=True)

def main():
    if not __debug__:
        raise SystemExit("Run without -O; assertions are required for the secondary audit.")
    p=ArgumentParser(description=__doc__)
    p.add_argument('--audit',action='store_true',help='also run independent, slower oracles and certificates')
    p.add_argument('--edited',action='store_true',help='for development only: skip release manifest')
    options=p.parse_args()
    if not options.edited:
        print(len(list(files_at_release())),"release files sha256-verified")
    strict_tests()
    with TemporaryDirectory(prefix='panel-check-') as tmp:
        out=Path(tmp)
        build.main(out)
        report.exhibits(out)
        refs={p.name for p in (HERE/'results').iterdir() if p.is_file()}
        ensure(refs=={p.name for p in out.iterdir()},"unexpected output set")
        for name in sorted(refs):
            compare(out/name,HERE/'results'/name)
        print("reproduced",len(refs),"result files",flush=True)
    if options.audit:
        run_qa()
    revision_checks(options.audit)


if __name__=='__main__':
    main()
