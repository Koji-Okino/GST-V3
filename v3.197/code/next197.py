"""Two enumerations for h=10. This script computes the input range only."""
from runpy import run_path
from pathlib import Path
from collections import Counter
from hashlib import sha256

R=run_path(str(Path(__file__).resolve().with_name('screen9.py')))
n=9
R['caps'][n]=(3*n*n+15*n+2)//2
assert R['caps'][n]==190
def code(t):
    e,m,q,i,j,r,k=t
    assert 11<=e<m<190 and q==e*m-e-m-r and q>m and r==i*e+j*m and k==(i+1)*(j+1)>n
    # e,m,i,j determine all other entries, each below 256.
    return e<<24|m<<16|i<<8|j
inputs={}
for t in R['again'](n):
    e,m,q,i,j,r,k=t
    stage=0
    if i*j:
        c=max((e-max(n,j))//2,min((e-n+j)//2,(e-j+3)//4))
        if R['dp'](i,j,c)<=m-n-2*j:stage=1
        elif (m-n-2-3*i)//(2*j)*c>=i:stage=2
    v=code(t)
    assert v not in inputs
    inputs[v]=stage
stages=Counter()
small=Counter()
edge=set()
pure=0
lo=10**8
hi=0
summ=sha256()
for t in R['cases'](n):
    e,m,q,i,j,r,k=t
    stage=0
    if i*j:
        c=max((e-max(n,j))//2,1+min((e-n-2+j)//2,(e-j-1)//4))
        if n+R['weight'](i,j,c)<=m:stage=1
        elif 3*i+2*((i+c-1)//c)*j+n+2<=m:stage=2
    assert inputs.pop(code(t))==stage
    stages[stage]+=1
    if stage:continue
    if k==10:small[i,j]+=1;edge.add(t)
    pure+=i*j==0
    lo=min(lo,r)
    hi=max(hi,r)
    summ.update(('\t'.join(map(str,t))+'\n').encode())
assert not inputs
with (Path(__file__).resolve().parents[1]/'results'/'ten197.log').open('rb') as f:
    for _ in range(3):next(f)
    assert edge=={tuple(map(int,row.split()[:7])) for row in f} and len(edge)==120
assert sum(stages.values())==2623781 and stages=={0:1650144,1:1099,2:972538}
print('Remaining after the k=10 comparison',stages[0]-len(edge))
print('Index ten, initial, cap, conductor, remaining',sum(stages.values()),stages[1],stages[2],stages[0])
print('Pure, mixed, r range',pure,stages[0]-pure,lo,hi)
print('Minimum k=10',sum(small.values()),sorted(small.items()))
print('Survivors, SHA256 of e,m,q,i,j,r,k TSV with LF and no header',summ.hexdigest())
