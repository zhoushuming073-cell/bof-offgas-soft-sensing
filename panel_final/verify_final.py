"""End-to-end verification, no downloads, no writes to the research tree.

python -B verify_final.py
python -B verify_final.py --full --build [--raw DIR] [--strict-binary]
The optional --build requires standard pdflatex and bibtex binaries.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import os
import re
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent


def verify_manifest(folder):
    manifest = folder / 'MANIFEST.sha256'
    checked = []
    for line in manifest.read_text(encoding='utf8').splitlines():
        digest, name = line.split('  ', 1)
        p = folder / name
        assert p.is_file() and not p.is_symlink() and folder in p.resolve().parents, name
        assert sha256(p.read_bytes()).hexdigest() == digest, name
        assert name not in checked, name
        checked.append(name)
    print(folder.name, len(checked), 'manifest entries verified.', flush=True)


def run(cmd, cwd, env):
    proc = subprocess.run([str(x) for x in cmd], env=env, cwd=cwd,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          encoding='utf8', errors='replace')
    if proc.returncode:
        raise RuntimeError(' '.join(map(str,cmd[:3]))+'\n'+proc.stdout[-4000:])
    return proc.stdout


def article_files(src):
    text=(src/'paper.tex').read_text()
    cites={key for group in re.findall(r'\\cite(?:\[[^\]]*\])?\{([^}]+)\}',text)
               for key in group.split(',')}
    refs=re.findall(r'@\w+\s*\{([^,]+),',(src/'references.bib').read_text())
    assert len(cites)==len(refs)==23 and set(refs)==cites
    tags=re.findall(r'\\label\{([^}]+)\}',text)
    assert len(tags)==len(set(tags))
    assert set(re.findall(r'\\(?:eq)?ref\{([^}]+)\}',text))<=set(tags)
    assert text.count(r'\begin{theorem}')==3 and text.count(r'\begin{proposition}')==3
    assert text.count(r'\begin{table}')==3 and text.count(r'\begin{figure}')==5
    print('Article: 23 references; labels resolved; 3 theorems, 3 propositions, 3 tables, 5 figures.',flush=True)


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--base', type=Path, default=HERE.parent/'adaptive_panel')
    parser.add_argument('--raw', type=Path, help='Local directory with all eight original files')
    parser.add_argument('--full', action='store_true', help='Also run both full independent checks and the frozen audit')
    parser.add_argument('--build', action='store_true', help='Recompile article into a temporary directory')
    parser.add_argument('--strict-binary', action='store_true', help='Require byte-identical rebuilt figures and article')
    args=parser.parse_args()
    if not __debug__:
        raise ValueError('Python assertions are required')
    if args.strict_binary and not args.build:
        parser.error('--strict-binary requires --build')
    base=args.base.resolve()
    verify_manifest(HERE)
    verify_manifest(base)
    article_files(HERE)
    with TemporaryDirectory(prefix='panel-replay-') as temp:
        work=Path(temp)
        env=dict(os.environ, MPLCONFIGDIR=str(work/'mpl-cache'),
                 SOURCE_DATE_EPOCH='1797436800', FORCE_SOURCE_DATE='1',
                 PYTHONDONTWRITEBYTECODE='1', PYTHONHASHSEED='0',
                 OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
        env.pop('PYTHONOPTIMIZE',None)
        def py(name,*extra,cwd=HERE):
            print('Checking',name,flush=True)
            return run([sys.executable,'-B',name,*extra],cwd,env)
        print(py('paper_check.py',base).strip(),flush=True)
        for program,record in [('short_window','results'),('zero_limits','zero_results'),
                               ('range_check','range_results')]:
            got=json.loads(py('lit_check/'+program+'.py'))
            expected=json.loads((HERE/'lit_check'/(record+'.json')).read_text())
            assert got==expected,program
        print(py('math_check/final_limit_check.py').strip(),flush=True)
        print(py('math_extension/check_range.py').strip(),flush=True)
        exact=py('math_check/exact_arbiter.py',base)
        assert exact.strip().endswith('exact check PASS')
        print(exact.strip(),flush=True)
        extra=['--raw',args.raw.resolve()] if args.raw else []
        result=json.loads(py('source_check.py',base,*extra))
        archived=json.loads((HERE/'source_check.json').read_text())
        for key in ('performance_rows','opportunities','discrete_disagreements'):
            assert result['replay'][key]==archived['replay'][key]
        print('Numerical discrepancies:',result['replay']['largest_abs_numeric_deviation'],flush=True)
        if args.raw:
            refit=result['refit']
            assert not refit['not_found']
            assert refit['sha256']==archived['refit']['sha256']
            def sizes(info):
                return sorted((x['panel'],x['train'],x['target'],x['units']) for x in info['source_checks'])
            assert sizes(refit)==sizes(archived['refit'])
            print('All eight public files hash-checked; all eight refits checked against frozen moments.',flush=True)
        else:
            print('Public source refits skipped: use --raw DIR for this separate test.',flush=True)
        if args.full:
            checks=py('math_check/independent.py',base)
            assert checks.strip().endswith('PASS')
            print(checks.strip(),flush=True)
            print(py('verify.py','--audit',cwd=base).strip(),flush=True)
        rebuilt=work/'figures'
        py('exhibits.py',base,'--out',rebuilt)
        assert {p.name for p in rebuilt.iterdir()}=={p.name for p in (HERE/'figures').iterdir() if not p.name.startswith('.')}
        def same(file):
            identical=(work/file).read_bytes()==(HERE/file).read_bytes()
            if not identical and (file.suffix=='.tex' or args.strict_binary):
                raise AssertionError('Rebuild differs: '+str(file))
            status='identical' if identical else 'binary differs (renderer-dependent)'
            print(str(file)+': '+status,flush=True)
        for p in sorted(rebuilt.iterdir()):
            same(p.relative_to(work))
        if args.build:
            for name in ['paper.tex','references.bib']:
                shutil.copyfile(HERE/name,work/name)
            tex=['pdflatex','-no-shell-escape','-interaction=nonstopmode','-halt-on-error','paper.tex']
            run(tex,work,env)
            bib=run(['bibtex','paper'],work,env)
            assert 'Warning--' not in bib
            run(tex,work,env)
            run(tex,work,env)
            log=(work/'paper.log').read_text(encoding='utf8',errors='replace')
            assert not any(s in log for s in [r'Overfull \hbox',r'Overfull \vbox','Missing character:',
                                               'undefined references','undefined citations',
                                               'Rerun to get cross-references right','multiply defined'])
            same(Path('paper.pdf'))
        print('PASS: requested checks complete; source and release files unchanged.',flush=True)


if __name__=='__main__':
    main()
