from pathlib import Path
from zipfile import ZipFile
from tempfile import TemporaryDirectory
from concurrent.futures import ProcessPoolExecutor
from pyxlsb import open_workbook
import numpy as np, hashlib, re, json
ROOT=Path(__file__).resolve().parent
ARCHIVE=ROOT.parent/'Data.zip'
def one(name):
 with ZipFile(ARCHIVE) as z, TemporaryDirectory() as td:
  data=z.read(name); sha=hashlib.sha256(data).hexdigest(); p=Path(td)/'a.xlsb';p.write_bytes(data)
  with open_workbook(p) as b, b.get_sheet(1) as s:
   rows=s.rows(); head=[c.v for c in next(rows)]; a=np.array([[c.v for c in r] for r in rows],dtype=float)
  h=re.search(r'Heat No\. (\w+)',name)[1]; assert a.shape[1]==2051 and np.isfinite(a).all() and (np.diff(a[:,0])==1).all()
  wl=np.array(head[1:-3],float); x=a[:,1:-3]; O=a[:,-3];gas=a[:,-2:]; assert (np.diff(O)>=0).all()
  np.savez_compressed(ROOT/f'{h}.npz',O=O,gas=gas,spec=np.log1p(x).mean(axis=1))
  return dict(heat=h,sha256=sha,rows=len(a),channels=len(wl),sat=int((x>=65535).sum()),first_log_mean=float(np.log1p(x[0]).mean()),zero_fraction=float((np.diff(O)==0).mean()),dose=float(O[-1]-O[0]))
if __name__=='__main__':
 assert hashlib.file_digest(ARCHIVE.open('rb'),'sha256').hexdigest()=='cb662ce5ea17c247d0733ec8a4245fec37abf82d823a0ddc08597b300d95a727'
 with ZipFile(ARCHIVE) as z: names=sorted(n for n in z.namelist() if n.endswith('.xlsb'))
 with ProcessPoolExecutor(max_workers=5) as ex: result=list(ex.map(one,names))
 print(json.dumps(result,indent=2));(ROOT/'data_audit.json').write_text(json.dumps(result,indent=2)+'\n')
