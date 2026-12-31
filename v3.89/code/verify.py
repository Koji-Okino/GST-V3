"""Reproduce the discrete computation, compare the outputs and optionally check the PDF."""
import argparse, os, subprocess, sys, tempfile, zipfile
from pathlib import Path
from rebuild import ROOT, PDF, digest
import finish
if not __debug__: raise RuntimeError('Use Python without optimization.')
os.chdir(ROOT)
ap=argparse.ArgumentParser()
ap.add_argument('--archive',type=Path)
ap.add_argument('--standalone',type=Path)
ap.add_argument('--rebuild',action='store_true')
ap.add_argument('--pdf',action='store_true')
ap.add_argument('--search-products',action='store_true')
ap.add_argument('--work',type=Path,help='Keep intermediate files in this new directory')
ap.add_argument('--calculation-only',action='store_true',help='Omit manifest and document checks')
o=ap.parse_args()
def run(*args,**kw):
    subprocess.run([str(s) for s in args],check=True,**kw)
def same(a,b):
    if a.read_bytes()!=b.read_bytes(): raise RuntimeError(f'mismatch: {a} vs {b}')
if not o.calculation_only:
    manifest=ROOT/'SHA256SUMS.txt'
    files={manifest.name:manifest}
    for line in manifest.read_text().splitlines():
        sha,name=line.split('  ')
        assert name not in files and digest(ROOT/name)==sha,name
        files[name]=ROOT/name
    print('SHA-256 entries verified:',len(files)-1)
    if o.archive:
        with zipfile.ZipFile(o.archive) as z:
            assert sorted(z.namelist())==sorted(files)
            for name,f in files.items(): assert z.read(name)==f.read_bytes()
        print('Archive members verified:',len(files))
    if o.standalone:
        same(o.standalone,ROOT/PDF)
        print('Standalone PDF matches packaged copy.')
    run(sys.executable,'-B','code/documents.py')
def calculate(folder):
    assert digest(ROOT/'data/input.txt') == '563e9441b1c88193fa642da5abf0bc2a4066e029d4697b7d2507fd939da99eed'
    inputs=(ROOT/'data/input.txt').read_text().splitlines()
    p=''.join(t.split()[0]+'\n' for t in inputs).encode()
    for name in ['words','check_products','wr_audit']+(['seek_products'] if o.search_products else []):
        run('g++','-O3','-std=c++17',f'code/{name}.cpp','-o',folder/name)
    print('Compiled C++17 programs.',flush=True)
    words=folder/'words.txt'
    with words.open('wb') as f,(folder/'orders.txt').open('wb') as g:
        run(folder/'words',input=p,stdout=f,stderr=g)
    starts=(folder/'orders.txt').read_text().splitlines()
    assert [(r.split()[0],r.split()[-1]) for r in starts]==[(r.split()[0],r.split()[-1]) for r in inputs]
    assert digest(words) == '0ce11759eb58c04dc12443fcc7b71300be7f7b1bc5af730e2af70e77a507a384'
    print('Initial order counts verified:',len(inputs),'profiles. Words SHA-256:',digest(words))
    if o.search_products:
        with words.open('rb') as f,(folder/'regenerated.txt').open('wb') as g:
            run(folder/'seek_products',stdin=f,stdout=g,stderr=subprocess.DEVNULL)
        same(folder/'regenerated.txt',ROOT/'data/products.txt')
        print('Reproduced the product certificate stream.')
    with (folder/'products.txt').open('wb') as f:
        run(folder/'check_products',words,'data/products.txt',folder/'retained.txt',stdout=f)
    finish.run(folder)
    with (folder/'pre_wr.txt').open('rb') as f,(folder/'wr_audit.txt').open('wb') as g:
        run(folder/'wr_audit',stdin=f,stdout=g)
    same(folder/'wr_audit.txt',folder/'survivors.txt')
    print('C++ and Python quartet tests give the identical list.')
    for name in ('products','stages','survivors','candidates','example','summary'):
        same(folder/(name+'.txt'),ROOT/'results'/(name+'.txt'))
    print('All six result files agree byte for byte.')
    if o.rebuild:
        run(sys.executable,'-B','code/rebuild.py',folder/'typeset')
        run(sys.executable,'-B','code/pdf_check.py',folder/'typeset')
    elif o.pdf:
        run(sys.executable,'-B','code/pdf_check.py')
if o.work:
    o.work.mkdir()
    calculate(o.work.resolve())
else:
    with tempfile.TemporaryDirectory() as tmp:
        calculate(Path(tmp))
