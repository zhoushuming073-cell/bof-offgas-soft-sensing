"""Optional public source retrieval; no credentials or repository access.
Review SOURCE_GUIDE.md first. This utility will not run unless given --download.
All files stay in the chosen new or existing input directory. Existing inputs
are never replaced. Run with Python 3.11+ and source_check.py alongside it.
"""
from argparse import ArgumentParser
from hashlib import file_digest, sha256
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.request import Request, urlopen
from source_check import SHA

LONDON=('https://media.githubusercontent.com/media/AndresMercad0/'
        'qm-airquality-network-data/2efb7b335ee3266cc724772b8c8b04e3ff361bbe/data/')
ROUEN='https://data.mendeley.com/public-files/datasets/82dnstrd93/files/'
URLS={
    'air.zip':'https://archive.ics.uci.edu/static/public/360/air+quality.zip',
    'mox.zip':'https://archive.ics.uci.edu/static/public/487/gas+sensor+array+temperature+modulation.zip',
    'ASE4.csv':ROUEN+'baa43a8a-4593-4c41-a5fb-7b529afd479a/file_downloaded',
    'ASE12.csv':ROUEN+'44f1e090-71ec-4164-9259-a57758eddd30/file_downloaded',
    'node_3.csv':LONDON+'node_3.csv',
    'node_5.csv':LONDON+'node_5.csv',
    'node_TH2_MER.csv':LONDON+'reference/node_TH2_MER.csv',
    'node_TH7_KEMP.csv':LONDON+'reference/node_TH7_KEMP.csv',
}


def fetch(root):
    if set(URLS)!=set(SHA):
        raise ValueError('URL and checksum key sets do not match')
    root.mkdir(exist_ok=True,parents=True)
    for name,url in URLS.items():
        target=root/name
        if target.is_symlink():
            raise RuntimeError('Refusing a symlink: '+name)
        if target.exists():
            with target.open('rb') as old:
                if file_digest(old,'sha256').hexdigest()!=SHA[name]:
                    raise RuntimeError('Hash mismatch, refusing to overwrite '+name)
            print('Already verified:',name,flush=True)
            continue
        print('Retrieving',name,flush=True)
        digest=sha256()
        temp=None
        try:
            with NamedTemporaryFile(dir=root,delete=False) as f:
                temp=Path(f.name)
                req=Request(url,headers={'User-Agent':'FinitePanelReplication/1.0'})
                with urlopen(req,timeout=240) as stream:
                    if not stream.geturl().startswith('https://'):
                        raise RuntimeError('Non-HTTPS destination')
                    size=0
                    while block:=stream.read(1024*1024):
                        size+=len(block)
                        if size>250*1024*1024:
                            raise RuntimeError('Unexpectedly large public input: '+name)
                        digest.update(block)
                        f.write(block)
            if digest.hexdigest()!=SHA[name]:
                raise RuntimeError('Source changed or download failed: '+name)
            target.hardlink_to(temp)  # atomic creation; fails rather than replacing a file
            print('Verified',name,size,'bytes',flush=True)
        finally:
            if temp:
                temp.unlink(missing_ok=True)


if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('directory',type=Path)
    p.add_argument('--download',action='store_true',help='Retrieve about 522 MiB of public files')
    a=p.parse_args()
    if not a.download:
        for filename,url in URLS.items():
            print(filename,url,SHA[filename])
    else:
        fetch(a.directory)
