"""Verify the round-two artifact offline, without updating an archived file.

    python -B stratified/verify_round2.py --base .
    python -B stratified/verify_round2.py --base . --rouen-raw dir_with_originals
"""
from argparse import ArgumentParser
import csv
from hashlib import sha256
import json
from math import isclose
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
BASE_SHA={
    "evidence/air_moments.csv":"ba4b0ffa7f7f2ac110d6913f656ab3d9131333303f67ab70527fdb67dff6c456",
    "evidence/mox_moments.csv":"b461f25e2ef6f35c67e86288912c7194b4a4d35f6076d212bd1885dbc8ace027",
    "evidence/london_moments.csv":"c1a64cc77256a16b0bae203fa1f829a9bb55ff6581a10fd95a3cd111766fd1f7",
    "evidence/london_converted.csv":"c8154ea68954ec81726ca67c3bff9559810211865f4d14292ab96e2d9dbb4dbb",
    "study.py":"99ec4db532e2ccbb3edf1a83124a976454849daa55fd1c92f8d0a02b06259d7a",
}


def checked(file,digest,root):
    if file.is_symlink() or not file.is_file() or root not in file.resolve().parents:
        raise ValueError("not a regular release file: "+str(file))
    if sha256(file.read_bytes()).hexdigest()!=digest:
        raise ValueError("checksum disagrees: "+str(file))


def check_files(base):
    for f,d in BASE_SHA.items():
        checked(base/f,d,base)
    manifest=HERE/"MANIFEST.sha256"
    seen=set()
    for line in manifest.read_text(encoding="utf-8").splitlines():
        digest,name=line.split("  ",1)
        assert name not in seen and name!="MANIFEST.sha256","invalid manifest"
        checked(HERE/name,digest,HERE)
        seen.add(name)
    # No undeclared files in the release folder, aside from local Python caches.
    assert seen=={p.relative_to(HERE).as_posix() for p in HERE.rglob("*")
                  if p.is_file() and "__pycache__" not in p.parts and p!=manifest},"manifest coverage"
    print(len(seen),"overlay files and",len(BASE_SHA),"pinned base inputs verified",flush=True)


def run(cmd):
    return subprocess.check_output([sys.executable,"-B",*map(str,cmd)],cwd=HERE,text=True)


def compare(current,expected,fields,atol):
    if current.read_bytes()==expected.read_bytes():
        return
    if current.suffix!=".csv":
        raise ValueError("non-CSV output changed: "+expected.name)
    def read(f):
        with f.open(encoding="utf-8",newline="") as s:
            return list(csv.DictReader(s))
    a,b=read(current),read(expected)
    assert len(a)==len(b) and a and list(a[0])==list(b[0]),expected.name
    for i,(r,s) in enumerate(zip(a,b)):
        for f,z in r.items():
            if s[f]!=z:
                assert f in fields and isclose(float(z),float(s[f]),rel_tol=1e-11,abs_tol=atol),(expected.name,i,f)


def main():
    if not __debug__:
        raise SystemExit("Do not disable assertions.")
    p=ArgumentParser(description=__doc__)
    p.add_argument("--base",type=Path,default=HERE.parent)
    p.add_argument("--rouen-raw",type=Path)
    a=p.parse_args()
    base=a.base.resolve()
    check_files(base)
    for script,gold,opts in (("verify_quota.py","quota_test.json",[]),
                             ("verify_lottery.py","lottery_check.json",["--base",base]),
                             ("verify_fixed_lottery.py","fixed_lottery_check.json",["--base",base])):
        actual=json.loads(run([script,*opts]))
        assert actual==json.loads((HERE/gold).read_text(encoding="utf-8")),gold
        print("passed",script,flush=True)
    output=HERE/"outputs"
    with TemporaryDirectory(prefix="fixed-quota-") as temp:
        t=Path(temp)
        print(run(["replay_quota.py","--out",t,"--base",base]).strip(),flush=True)
        files=set(f.name for f in output.glob("quota_*.csv"))
        assert files=={p.name for p in t.glob("*.csv")} and len(files)==6
        for f in sorted(files):
            compare(t/f,output/f,{"mix","gain","worst","downside"},1e-10)
        if a.rouen_raw:
            q=t/"rouen"
            print(run(["rouen.py","--input",a.rouen_raw.resolve(),"--out",q]).strip(),flush=True)
            compare(q/"rouen_moments.csv",output/"rouen_moments.csv",{"B","A","Q"},1e-9)
            compare(q/"rouen_audit.json",output/"rouen_audit.json",set(),0)
    print("Final check passed; originals unchanged.")


if __name__=="__main__":
    main()
