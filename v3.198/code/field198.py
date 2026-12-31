"""Recompute each signed minor with C++17. Write only in a temporary directory."""
import os,sys,platform,subprocess,math,tempfile
from pathlib import Path
from runpy import run_path
from concurrent.futures import ThreadPoolExecutor
here=Path(__file__).resolve().parent
run_path(str(here/'limit.py'))
p1,p2=2147483647,2147483629
def check(mode):
    assert mode in ('both','second','sample')
    prime=p2 if mode=='second' else p1
    assert all(prime%a for a in range(2,math.isqrt(prime)+1))
    jobs=int(os.environ.get('GST_RANK_JOBS','8'))
    if not 1<=jobs<=8:raise ValueError('Choose 1 to 8 rank workers')
    with tempfile.TemporaryDirectory() as td:
        root=Path(td)
        exe=root/('rank.exe' if os.name=='nt' else 'rank')
        flags=['-std=c++17','-O3']
        if platform.machine().lower() in ('x86_64','amd64'):flags+=['-march=native']
        if mode=='both':flags+=['-DBOTH']
        if mode=='sample':flags+=['-DCOMPARE']
        subprocess.run([os.environ.get('CXX','g++'),*flags,str(here/'shifted.cpp'),'-o',str(exe)],check=True)
        parts=[root/str(i) for i in range(jobs)]
        temp=[p.open('wb') for p in parts]
        expected=[p.with_suffix('.exp').open('wb') for p in parts]
        n=total=0
        with (here.parent/'data/ten.tsv').open('rb') as f:
            for j,row in enumerate(f,1):
                line,d1,d2=row.rstrip(b'\n').rsplit(b'\t',2)
                if mode=='sample':
                    r,k,mask=map(int,line.rsplit(b'\t',3)[1:])
                    if j%211 and mask==1073741823 and k!=11 and 64<r<9991:continue
                val=d2 if mode=='second' else d1
                assert 0<int(val)<prime
                temp[n%jobs].write(line+b'\n')
                expected[n%jobs].write(val+b'\n')
                n+=1
                total+=int(val)
        assert j==1650024 and (n==j or mode=='sample')
        for h in temp+expected:h.close()
        def worker(p):
            with p.open('rb') as inp,p.with_suffix('.out').open('wb') as out:
                subprocess.run([str(exe)],stdin=inp,stdout=out,check=True)
            assert p.with_suffix('.out').read_bytes().replace(b'\r\n',b'\n')==p.with_suffix('.exp').read_bytes()
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            list(pool.map(worker,parts))
    print('Mode, prime, signed nonzero minors, sum of residues',mode,prime,n,total)
    if mode!='second':print('Same-field matrix entries compared',n*36*30)
    if mode=='sample':print('Scalar checks for both quadratic bases',2*n)
