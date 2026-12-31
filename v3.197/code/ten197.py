"""At h=k=10, only two elementary exclusions and the bound 190 are needed."""
import os,subprocess,sys
from math import gcd
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
from runpy import run_path
here=Path(__file__).resolve().parent
run_path(str(here/'limit.py'))
def pairs():
    for e in range(11,190):
        for m in range(e+1,190):
            if gcd(e,m)!=1:continue
            for i,j in [(0,9),(9,0),(1,4),(4,1)]:
                r=i*e+j*m
                q=e*m-e-m-r
                if q<=m:continue
                if i*j==0:
                    h,b=(e,m) if i else (m,e)
                    if h>=9+2*((9+b-11)//(b-10)):continue
                else:
                    c=max((e-9)//2,1+min((e-11+j)//2,(e-j-1)//4))
                    if m>=3*i+2*((i+c-1)//c)*j+11:continue
                yield e,m,q,i,j,r,10
data=list(pairs())
assert len(data)==120
blocks=Counter((i,j) for e,m,q,i,j,r,k in data)
assert blocks=={(0,9):3,(1,4):38,(4,1):70,(9,0):9}
text=''.join(' '.join(map(str,row))+'\n' for row in data)
def run(second=False):
    with TemporaryDirectory() as d:
        exe=Path(d)/('ten.exe' if os.name=='nt' else 'ten')
        subprocess.run([os.environ.get('CXX','g++'),'-std=c++17','-O3','-DGST_TEN','-DGST_COMPARE_9',
                      *(['-DGST_SECOND'] if second else []),str(here/'other9.cpp'),'-o',str(exe)],check=True)
        values=subprocess.check_output([str(exe)],input=text.encode('ascii'))
    rows=[tuple(map(int,line.split())) for line in values.splitlines()]
    assert len(rows)==120 and all(mask.bit_count()==30 and v for mask,v in rows)
    return rows
a,b=run(),run(True)
print('Two methods and two fields, h=k=10, rank 30, cases:',len(data))
print('Index pairs:',sorted(blocks.items()))
print('e m q i j r k mask det1000000007 det998244353')
for t,(mask,x),(other,y) in zip(data,a,b,strict=True):
    assert mask==other
    print(*t,mask,x,y)
