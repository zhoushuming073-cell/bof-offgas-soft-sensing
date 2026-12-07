"""Compare public Table 1 fingerprint of An et al. 2026 against archive (no raw export)."""
from pathlib import Path
from zipfile import ZipFile
from tempfile import TemporaryDirectory
from concurrent.futures import ProcessPoolExecutor
from pyxlsb import open_workbook
import hashlib,sys,re,json
ARCH=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent.parent/'Data.zip'
EXPECTED=(339.390,339.764,1023.303)
PUBLIC=[(276.,276.,698.,0.05,0.),(269.,269.,904.,0.05,0.),(249.,249.,954.,0.05,0.)]

def scan(name):
 with ZipFile(ARCH) as z, TemporaryDirectory() as tmp:
  p=Path(tmp)/'heat.xlsb';p.write_bytes(z.read(name))
  with open_workbook(p) as b,b.get_sheet(1) as s:
   it=s.rows();h=[c.v for c in next(it)]; wl=tuple(h[i] for i in (1,2,-4));n=0;seq=[];singles=[0]*3;triple=0
   if wl!=EXPECTED:return dict(heat=re.search(r'6[BC]\d+',name)[0],wavelength_match=False,rows_scanned=0,single_matches=None,consecutive_triples=None)
   for row in it:
    n+=1;t=tuple(row[i].v for i in (1,2,-4,-2,-1));seq=(seq+[t])[-3:]
    for j,r in enumerate(PUBLIC):singles[j]+=int(t==r)
    if seq==PUBLIC:triple+=1
   return dict(heat=re.search(r'6[BC]\d+',name)[0],wavelength_match=True,rows_scanned=n,single_matches=singles,consecutive_triples=triple)
if __name__=='__main__':
 with ARCH.open('rb') as f:sha=hashlib.file_digest(f,'sha256').hexdigest()
 assert sha=='cb662ce5ea17c247d0733ec8a4245fec37abf82d823a0ddc08597b300d95a727'
 with ZipFile(ARCH) as z:names=[n for n in z.namelist() if n.endswith('.xlsb')]
 with ProcessPoolExecutor(max_workers=5) as pool:rows=list(pool.map(scan,names))
 out={'raw_sha256':sha,'public_doi':'10.3390/app16063059','method':'exact published Table 1 first three rows, 3 selected wavelengths and two gas readings; all consecutive positions on matching grids; CO2 before CO per archive header','results':rows}
 Path(__file__).with_name('source_overlap_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
