"""Check the first determinant column. The second uses the same bounded driver."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from math import isqrt
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory
import os, subprocess
here=Path(__file__).resolve().parent
run_path(str(here/'limit.py'))
source=run_path(str(here/'screen9.py'))

def verify(other=False, compare=False):
    prime=998244353 if other else 1000000007
    assert all(prime%i for i in range(2,isqrt(prime)+1))
    name='other9' if other or compare else 'rank9'
    jobs=int(os.environ.get('GST_RANK_JOBS','3'))
    if not 1<=jobs<=3:raise ValueError('Choose 1, 2 or 3 jobs.')
    with TemporaryDirectory() as folder:
        root=Path(folder)
        exe=root/(name+'.exe' if os.name=='nt' else name)
        subprocess.run([os.environ.get('CXX','g++'),'-std=c++17','-O3',*(['-DGST_COMPARE_9'] if compare else []),
                        str(here/(name+'.cpp')),'-o',str(exe)],check=True)
        def inp(j):return root/('input'+str(j))
        def out(j):return root/('output'+str(j))
        handles=[inp(j).open('wb') for j in range(jobs)]
        try:
            with source['cert'].open('rb') as f:
                assert next(f)==source['header']
                for n,line in enumerate(f):
                    handles[n%jobs].write(b'\t'.join(line.split(b'\t')[:8 if other or compare else 7])+b'\n')
        finally:
            for f in handles:f.close()
        def run(j):
            with inp(j).open('rb') as fin,out(j).open('wb') as fout:
                subprocess.run([str(exe)],stdin=fin,stdout=fout,check=True)
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            list(pool.map(run,range(jobs)))
        count=total=0
        digest=sha256()
        handles=[out(j).open('rb') for j in range(jobs)]
        try:
            for n,row in enumerate(source['rows']()):
                answer=tuple(map(int,next(handles[n%jobs]).split()))
                assert answer==(row[-1:] if other else row[8:9] if compare else row[:9]), row
                assert 0<answer[-1]<prime
                total=(total+answer[-1])%prime
                digest.update(str(answer[-1]).encode()+b'\n')
                count+=1
            assert all(f.read(1)==b'' for f in handles)
        finally:
            for f in handles:f.close()
        assert count==707562
        if compare:print("Both methods matched every entry before elimination:",count*26*22)
        print("Prime",prime,"verified",count,"nonzero minors of order 22")
        print("Sum modulo prime",total)
        print("SHA256 of determinant column with LF",digest.hexdigest())

if __name__=='__main__':
    verify()
