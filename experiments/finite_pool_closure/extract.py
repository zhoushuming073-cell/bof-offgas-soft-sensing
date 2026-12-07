from pathlib import Path
from zipfile import ZipFile
from tempfile import TemporaryDirectory
from concurrent.futures import ProcessPoolExecutor
from pyxlsb import open_workbook
import numpy as np, hashlib, re, sys
R=Path(__file__).resolve().parent; Z=Path(sys.argv[1]) if len(sys.argv)>1 else R.parent/'Data.zip'
def one(name):
 h=re.search(r'Heat No\. (\w+)',name)[1]
 with ZipFile(Z) as z, TemporaryDirectory() as td:
  p=Path(td)/'a.xlsb';p.write_bytes(z.read(name))
  with open_workbook(p) as b,b.get_sheet(1) as s:
   it=s.rows();head=[c.v for c in next(it)]; a=np.array([[c.v for c in row] for row in it],dtype=np.float32)
 assert a.shape[1]==2051 and np.isfinite(a).all() and (np.diff(a[:,0])==1).all()
 wl=np.array(head[1:-3],float); x=a[:,1:-3]; assert (np.diff(wl)>0).all() and (x>=0).all()
 np.savez(R/(h+'.npz'),x=x,wl=wl,O=a[:,-3],gas=a[:,-2:]);print(h,len(a),int((x>=65535).sum()),flush=True)
if __name__=='__main__':
 with Z.open('rb') as f: print('sha256',hashlib.file_digest(f,'sha256').hexdigest(),flush=True)
 with ZipFile(Z) as z:names=[n for n in z.namelist() if n.endswith('.xlsb')]
 with ProcessPoolExecutor(max_workers=5) as ex:list(ex.map(one,names))
