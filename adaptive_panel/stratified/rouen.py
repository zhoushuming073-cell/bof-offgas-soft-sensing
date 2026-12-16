"""Version-verified Rouen V2 raw-to-moments replay (see ROUEN_LOCK.md).

Run: python -B rouen.py --out rebuilt
Or --input dir_with_the_two_original_csvs. NumPy 2.3.5; no uploads.
"""
from argparse import ArgumentParser
from collections import Counter
import csv
from datetime import datetime,timedelta,timezone
from hashlib import sha256
from io import StringIO
import json
from math import isfinite
from pathlib import Path
from urllib.request import Request,urlopen

import numpy as np

HERE=Path(__file__).resolve().parent
LOCK="4e2b69efbf942f6efb43e2da10e89c34dfa05f98b2a32a18b7d695610283f99e"
BASE="https://data.mendeley.com/public-files/datasets/82dnstrd93/files/"
RECORDS=(
    ("ASE4.csv","baa43a8a-4593-4c41-a5fb-7b529afd479a",459491,
     "76d1fc176f0709f922846805b6a9d89184856fff4a1008e0d432ec605d07ea3a","SUD3","QDP"),
    ("ASE12.csv","44f1e090-71ec-4164-9259-a57758eddd30",446568,
     "2b10da0b2c66707afc1378cd0c149923730ffc7da49a6f3ff3be348a48114767","QDP","SUD3"))
FEATURES=("ASE_NO2","ASE_T","ASE_HR","ASE_NO","ASE_CO","ASE_Ox")
TRAIN0=datetime(2021,11,1,tzinfo=timezone.utc)
TRAIN1=datetime(2021,11,29,tzinfo=timezone.utc)
TARGET0=datetime(2021,12,20,tzinfo=timezone.utc)
TARGET1=datetime(2022,3,21,tzinfo=timezone.utc)
WK=timedelta(days=7)


def require(ok,message):
    if not ok:
        raise ValueError(message)


def load(record,raw):
    name,ident,size,digest,source,destination=record
    url=BASE+ident+"/file_downloaded"
    if raw:
        buf=(raw/name).read_bytes()
    else:
        with urlopen(Request(url,headers={"User-Agent":"Mozilla/5.0"}),timeout=120) as u:
            buf=u.read(size+1)
    require(len(buf)==size and sha256(buf).hexdigest()==digest,"source length or digest changed")
    rd=csv.DictReader(StringIO(buf.decode("utf-8-sig")),delimiter=";")
    require({"date","Location","SUD3_NO2","QDP_NO2",*FEATURES}.issubset(rd.fieldnames),
            "source schema changed")
    all_clock=set()
    all_rows=Counter()
    input_groups={"train":Counter(),"test":Counter()}
    blocks=[dict(calendar_week=j+1,
                 start=(TARGET0+j*WK).isoformat(),
                 exclusive_stop=(TARGET0+(j+1)*WK).isoformat(),
                 recorded=0, matching_site=0,incomplete=0,complete=0)
            for j in range(13)]
    excluded=Counter()
    tr,x,yy,w=[],[],[],[]
    for r in rd:
        t=datetime.strptime(r["date"],"%Y-%m-%d %H:%M").replace(tzinfo=timezone.utc)
        require(t not in all_clock and t.minute==0,"duplicated or off-hour UTC stamp")
        all_clock.add(t)
        loc=r["Location"]
        require(loc in ("NA","QDP","SUD3"),"invalid station/location")
        all_rows[loc]+=1
        if TRAIN0<=t<TRAIN1:
            group,station,log="train",source,None
        elif TARGET0<=t<TARGET1:
            group,station="test",destination
            j=(t-TARGET0)//WK
            log=blocks[j]
        else:
            excluded["outside_time_windows"]+=1
            continue
        input_groups[group]["timestamp_rows"]+=1
        if log is not None:
            log["recorded"]+=1
        if loc!=station:
            input_groups[group]["site_not_eligible"]+=1
            continue
        vals=[float(r[f]) if r[f] not in ("NA","") else float("nan")
              for f in (*FEATURES,station+"_NO2")]
        if log is not None:
            log["matching_site"]+=1
        if not all(map(isfinite,vals)):
            input_groups[group]["incomplete"]+=1
            if log is not None:
                log["incomplete"]+=1
            continue
        input_groups[group]["complete_unfiltered"]+=1
        input_groups[group]["negative_reference_unfiltered"]+=int(vals[-1]<0)
        if log is None:
            tr.append(vals)
        else:
            x.append(vals[:-1])
            yy.append(vals[-1])
            w.append(j)
            log["complete"]+=1
    audit=dict(file=name,url=url,source_sha256=digest,bytes=size,archive_rows=len(all_clock),
               full_archive_location_counts=dict(all_rows),source_site=source,target_site=destination,
               start=min(all_clock).isoformat(),end=max(all_clock).isoformat(),
               outside_time_windows=excluded["outside_time_windows"],
               inclusion={k:dict(v) for k,v in input_groups.items()},calendar=blocks)
    return np.asarray(tr,dtype=float),np.asarray(x,dtype=float),np.asarray(yy),np.asarray(w),audit


def ridge(x,y,z):
    mu=x.mean(axis=0)
    sd=x.std(axis=0,ddof=0)
    require((sd>0).all(),"constant training predictor")
    t=(x-mu)/sd
    y0=y.mean()
    beta=np.linalg.solve(t.T@t+0.3*len(t)*np.eye(x.shape[1]),t.T@(y-y0))
    return y0+(z-mu)/sd@beta


def fit_one(record,raw):
    tr,x,y,w,audit=load(record,raw)
    good=np.array([z["complete"] >= 96 for z in audit["calendar"]])
    require(len(tr)>=336 and int(good.sum())>=10,"predeclared availability hurdle not met")
    npred=(x[good[w]],y[good[w]],w[good[w]])
    x,y,w=npred
    b,p=(ridge(tr[:,:m],tr[:,-1],x[:,:m]) for m in (3,6))
    e=y-b
    u=p-b
    rows=[]
    panel="rouen_"+str(audit["file"]).replace(".csv","").lower()+"_"+audit["source_site"]+"_to_"+audit["target_site"]+"_NO2"
    for i,j in enumerate(np.nonzero(good)[0],1):
        ix=(w==j)
        n=int(ix.sum())
        ex,ux=e[ix],u[ix]
        B,A,Q=(np.mean(v) for v in (ex**2,ex*ux,ux**2))
        require(B>0 and Q>0 and A*A<=B*Q*(1+1e-12),"invalid unit moments")
        require(np.isclose(B-2*A+Q,np.mean((y[ix]-p[ix])**2),rtol=1e-12,atol=1e-12),
                "paired loss identity failure")
        require(n==audit["calendar"][j]["complete"],"incomplete window ledger")
        audit["calendar"][j]["eligible_unit"]=i
        rows.append((panel,i,*[format(t,".17g") for t in (B,A,Q)],n))
    require(sum(r[-1] for r in rows)==len(y),"calendar pairing mismatch")
    audit.update(panel=panel,train_rows=len(tr),target_rows=len(y),target_units=int(good.sum()),
                 negative_reference_rows=dict(train=int((tr[:,-1]<0).sum()),target=int((y<0).sum())))
    return rows,audit


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path)
    p.add_argument("--out",type=Path,default=Path("rebuilt"))
    a=p.parse_args()
    require(sha256((HERE/"ROUEN_LOCK.md").read_bytes().replace(b"\r\n",b"\n")).hexdigest()==LOCK,
            "frozen protocol digest disagrees")
    rows,ledger=[],[]
    for r in RECORDS:
        m,u=fit_one(r,a.input)
        rows.extend(m)
        ledger.append(u)
    a.out.mkdir(exist_ok=True,parents=True)
    with (a.out/"rouen_moments.csv").open("w",encoding="utf-8",newline="") as o:
        w=csv.writer(o,lineterminator="\n")
        w.writerow(("panel","unit","B","A","Q","n"))
        w.writerows(rows)
    report=dict(protocol_sha256=LOCK,dataset="https://doi.org/10.17632/82dnstrd93.2",
                citation="Bobbia, Michel and Thulliez, Emma (2024), Mendeley Data V2. ATMO Normandie.",
                right="CC BY 4.0, source raw measurements not redistributed",
                response_unit="micrograms per cubic meter",method="hourly complete cases, ridge 0.3",
                baseline=list(FEATURES[:3]),added=list(FEATURES[3:]),devices=ledger)
    (a.out/"rouen_audit.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    for a in ledger:
        print(a["panel"],a["train_rows"],a["target_rows"],a["target_units"],
              a["negative_reference_rows"])


if __name__=="__main__":
    main()
