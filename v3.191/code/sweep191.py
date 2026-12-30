"""Compile and rerun both centered computations. Print one record per triple."""
from pathlib import Path
from runpy import run_path
import os, subprocess, tempfile
from math import gcd
from collections import Counter
from functools import cache
here=Path(__file__).resolve().parent
run_path(str(here/'limit.py'))

@cache
def count(w,b):
    if w==0: return 1
    return sum(count(w-l,l) for l in range(b,w+1))

def verify(raw):
    got={}
    for line in raw.decode('ascii').splitlines():
        e,m,q,i,j,r,h,nrows,ncols,rank=map(int,line.split())
        k=(i+1)*(j+1)
        assert h==min(e-1,k) and k>=6 and r==i*e+j*m==e*m-e-m-q
        assert ncols==rank==sum(count(w,2) for w in range(h))
        d=r-h+1
        assert nrows==sum(count(w,3) for w in range(d%2,min(d,20)+1,2))
        assert (e,m,q) not in got
        got[e,m,q]=h
    expected={}
    for e in range(7,40):
        for m in range(e+1,81-e):
            if gcd(e,m)>1: continue
            for i in range(1,81//e+1):
                for j in range(1,(80-e*i)//m+1):
                    q=e*m-(i+1)*e-(j+1)*m
                    k=(i+1)*(j+1)
                    if q>m and k>=6: expected[e,m,q]=min(e-1,k)
    assert got==expected and len(got)==1589
    assert Counter(got.values())==dict(enumerate((832,137,348,120,117,12,23),6))

with tempfile.TemporaryDirectory() as folder:
    exe=Path(folder)/('sweep.exe' if os.name=='nt' else 'sweep')
    results=[]
    for p in [65537,65521]:
        subprocess.run([os.environ.get('CXX','g++'),'-std=c++17','-O3',f'-DPRIME={p}',
                       str(here/'sweep.cpp'),'-o',str(exe)],check=True)
        raw=subprocess.check_output([str(exe)]).replace(b'\r\n',b'\n')
        verify(raw)
        results.append(raw)
    assert results[0]==results[1]
    print(results[0].decode('ascii'),end='')
