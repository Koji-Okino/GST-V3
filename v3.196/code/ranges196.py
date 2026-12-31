"""Diagnostics only. Neither Theorem 2 nor Theorem 3 needs these counts."""
from runpy import run_path
from collections import Counter
from pathlib import Path
here=Path(__file__).resolve().parent
run_path(str(here/'limit.py'))
S=run_path(str(here/'screen8.py'))
for n in (7,8):
 C=Counter()
 S['caps'][n]=[252,157][n-7]
 s=set(S['again'](n))
 for row in S['cases'](n):
    s.remove(row)
    e,m,q,i,j,r,k=row
    C['all']+=1
    if not i*j:C['pure']+=1
    if i*j:
        c=max((e-max(n,j))//2,1+min((e-n-2+j)//2,(e-j-1)//4))
        if n+S['weight'](i,j,c)<=m:
            C['cap']+=1
            continue
        if 3*i+2*((i+c-1)//c)*j+n+2<=m:
            C['new']+=1
            continue
    C['remaining']+=1
    C['rmax']=max(r,C['rmax'])
    if k==n+1:C[i,j]+=1
 assert not s
 goal=(481371,296,215291,265784,287,4087) if n==7 else (1139329,682,431085,707562,496,6630)
 assert tuple(C[t] for t in ('all','cap','new','remaining','pure','rmax'))==goal
 assert C['all']==C['cap']+C['new']+C['remaining']
 print('Index',n+1,'input, larger cap, further exclusions, left, pure, max r',*goal)
 tiny=sorted((k,v) for k,v in C.items() if type(k)==tuple)
 print('Smallest k',n+1,'left',sum(v for k,v in tiny),tiny)
