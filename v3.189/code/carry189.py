"""Cross-check the previous fifth-coefficient table and additional generator boundaries."""
from pathlib import Path
from runpy import run_path
from math import gcd
from csv import DictReader
from flint import fmpq, fmpq_mat
from functools import cache

here = Path(__file__).resolve().parent
run_path(str(here/'limit.py'))
root=here.parent

def table(name):
    with (root/name).open(encoding='utf8',newline='') as f:
        return list(DictReader(f,delimiter='\t'))

def triple(z):
    return tuple(int(z[k]) for k in 'emq')

prior = {triple(z): int(z['dependent']) for z in table('data/coeff188.tsv')
         if z['h']=='5' and z['d']=='1'}
screen = table('results/screen189.tsv')
pool = {triple(z) for z in screen}
assert len(prior)==343 and len(pool)==17875
assert pool & prior.keys()=={(7,9,24)}
assert prior[7,9,24]==0
print('Compared with [1] fifth-coefficient data:',len(prior),'coprime checks')
print('Section 2 residual list',len(pool),'overlap 1 at 7 9 24',
      'after overlap',len(pool-prior.keys()))

# Exact rank in the original centered coefficient variables for the overlap.
e,m,q=7,9,24
W=q+5
@cache
def basis(n,r):
    if n==0:
        return [()]
    if r<2 or n<0:
        return []
    return basis(n,r-1)+[v+(r,) for v in basis(n-r,r)]

@cache
def series(u,n):
    if n==0:
        return {():fmpq(1)}
    coeff={}
    for k in range(2,min(n,e)+1):
        for v,b in series(u,n-k).items():
            t=tuple(sorted(v+(k,)))
            coeff[t]=coeff.get(t,0)+b*fmpq(k*(e+u)-n*e,e*n)
    return coeff

ambient={v:h for h,v in enumerate(basis(W,e))}
A=[]
for u,hmax in [(m,e-1),(q,5)]:
    for h in range(1,hmax+1):
        for t in basis(W-u-h,e):
            row=[0]*len(ambient)
            for v,b in series(u,u+h).items():
                row[ambient[tuple(sorted(t+v))]]=b
            A.append(row)
r0=fmpq_mat(A[:-1]).rank()
r1=fmpq_mat(A).rank()
assert (r0,r1)==(189,190)
print('Rational ranks before and after C5',r0,r1)

# Keep the Section 2 order and all columns. Export the exact work list.
import argparse
parser=argparse.ArgumentParser()
parser.add_argument('--out',type=Path)
dest=parser.parse_args().out
work=[z for z in screen if triple(z) not in prior]
counts=[sum(z['j']=='1' for z in work),sum(z['i']=='1' for z in work),
        sum(min(int(z['i']),int(z['j']))>=2 for z in work)]
assert len(work)==17874 and counts==[8944,865,8065]
assert {int(z['k']) for z in work}=={(i+1)*(j+1) for i in range(1,11)
                                         for j in range(1,6) if 5<=(i+1)*(j+1)<=23}
print('Unresolved: j=1, i=1, both at least 2:',*counts)
cols='emqijk'
raw=('\t'.join(cols)+'\n'+''.join('\t'.join(z[k] for k in cols)+'\n' for z in work)).encode('ascii')
if dest:
    dest.mkdir(parents=True,exist_ok=True)
    (dest/'open189.tsv').write_bytes(raw)
else:
    assert (root/'results/open189.tsv').read_bytes()==raw

# Same kernel engine as the 14 examples in Section 3, now for Theorem 5.
weights=run_path(str(here/'generators189.py'))['weights']
examples=total=0
for i in (2,3,4):
    for H in range(3,2*i+2):
        for M in range(i+2,min(12,3*i+3)):
            if H<2*min(i,M-i) or H*M<=(i+1)*H+2*M or gcd(H,M)>1:
                continue
            examples+=1
            total+=weights(H,M,i,boundary=True)
assert (examples,total)==(18,175)
print(examples,'additional cases',total,'minimal generator weights verified')
