"""Recover the residual edge degrees by counting the complementary labels.
Use the common endpoints and unordered degree lists, without a permutation loop.
"""
from itertools import combinations as choose
from collections import Counter
from pathlib import Path
from runpy import run_path
here=Path(__file__).resolve().parent
run_path(str(here/'limit.py'))
root=here.parent
head,*rows=(root/'data/gap189.tsv').read_text().splitlines(keepends=True)
I=set(range(5))
edges=[frozenset(p) for p in choose(sorted(I),2)]
out=[head]
boundary=[head]
cnt=Counter()
removed={}
star=[]
stat=Counter()
for ri,row in enumerate(rows,1):
    n,A,E,code,status,res=row.split()
    n,A,E=map(int,(n,A,E))
    u=list(map(int,code[:5]))
    p=dict(zip(edges,map(int,code[5:]),strict=True))
    assert sum(u)==A and 7*n-3*(sum(u)+sum(p.values()))==6
    t=dict(zip(edges,map(int,res.split(',')),strict=True))
    assert sum(t.values())==E and min(t.values())>=0
    for e in edges:
        z=n-sum(u[c] for c in I-e)-p[e]-sum(p[frozenset(k)] for k in choose(I-e,2))
        assert z==t[e]
    centres=I.intersection(*(e for e in edges if t[e]))
    reason=set()
    for a in centres:
        C=I-{a}
        b,={u[c]+p[frozenset([a,c])] for c in C}
        h=n-u[a]-2*b
        rem=[e for e in edges if a not in e]
        assert all(p[e]+p[frozenset(C-e)]==h for e in rem)
        stat[A,h,b]+=1
        if E==8 and (h,A,u[a],b)==(4,4,2,3):star.append(ri)
        if h<=0 or h%2:continue
        if 2*b>2*A+h: reason.add(4)
        y=sorted(p[e] for e in rem)
        if (h,u[a],y)==(2,0,[0,1,1,1,1,2]) and n>=12 and n>2*A+2:reason.add(1)
        if (h,A)==(4,2):reason.add(2)
        if (h,A,u[a],b)==(4,3,1,5) and sorted(u[i] for i in C)==[0,0,1,1] and not any(i%2 for i in y):reason.add(3)
    if reason:
        case,=reason
        removed[ri]=case
        print(ri,n,E,code,case)
    else:
        out.append(row)
        if E==8:boundary.append(row)
        cnt[n,E]+=1
for k,L in [('gap',out),('boundary',boundary)]:
    assert (root/'results'/(k+'190.tsv')).read_bytes()==''.join(L).encode()
    print(k,len(L)-1)
assert removed=={1:2,9:2,19:2,186:1,187:3,195:3}
assert cnt=={(12,8):51,(12,10):56,(12,12):75,(15,10):165,(15,12):46}
assert star==[137,139,142,145,147,150]
print('Retained E=8 rows at (m,A,a0,b)=(2,4,2,3):', *star)
