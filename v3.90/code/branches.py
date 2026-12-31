"""Necessary conditions from the real or conjugate factors of two clean matchings."""
from itertools import combinations
from collections import Counter
from functools import lru_cache
from pathlib import Path
import sys

SPLITS = tuple("12345") + tuple(i+j for i,j in combinations("12345",2))
EDGES = SPLITS[5:]
def degree(p,e):
    return 9-sum(int(n) for A,n in zip(SPLITS,p) if len(set(A)&set(e))!=1)
@lru_cache(None)
def cases(p):
    m={e:int(n) for e,n in zip(EDGES,p[5:])}
    q={e:degree(p,e) for e in EDGES}
    result=[]
    for a,b,c,d in combinations('12345',4):
        M=((a+b,c+d),(a+c,b+d),(a+d,b+c))
        eps=(1,-1,1)
        for i,j in combinations(range(3),2):
            if any(q[e] for e in M[i]+M[j]):continue
            h=sum(m[e] for e in M[i])
            assert h==sum(m[e] for e in M[j])
            rem=M[3-i-j]
            result.append((a+b+c+d,h,M[i],M[j],rem,eps[i]*eps[j],sum(m[e] for e in rem)))
    return result
def observed(w,letters,e):
    out=set()
    s=1
    for c,A in zip(w,letters):
        v=int(e[0] in A)-int(e[1] in A)
        if v:out.add(s*v*(1 if c.isupper() else -1))
        else:s=-s
    assert len(out)<=1
    return next(iter(out),0)
def changes(seq,h):
    if not seq:return 0
    return sum(x!=y for x,y in zip(seq,seq[1:]+[seq[0]*(-1)**h]))
def check_case(w,letters,h,I,J,K,sign,m):
    # The product of signs is unknown if some residual has no visible sample.
    for e in I+J:sign*=observed(w,letters,e)
    s=t=1
    used=[0,0]; samples=[[],[]]
    for e in letters:
        if e in I:
            s=-s
            samples[0].append(t);samples[1].append(-t)
        elif e in J:
            t=-t
            samples[0].append(s);samples[1].append(s)
        elif e in K:
            # s+t=0 if s=-t, s-t=0 if s=t at a target.
            branch=int(s==t)
            used[branch]+=2
            samples[1-branch].append(s)
    # Each omitted pair of degrees requires four more degrees in one
    # real branch, including two unrecorded orders at a marked point.
    hidden=m-sum(used)//2
    assert hidden>=0 and hidden%2==0
    # For conjugate factors there is no real target root. If no
    # target letter is seen, permit all unrecorded orders to be
    # nonreal. Each pair can contribute two to each conjugate branch.
    if sign>=0 and not sum(used):return ''
    if sign>0:return 'conjugate'
    if any(u>h for u in used):return 'capacity'
    if sum((h-u)//4 for u in used)<hidden//2:return 'hidden'
    room=[h-u-changes(seq,h) for u,seq in zip(used,samples)]
    if min(room)<0 or sum(r//4 for r in room)<hidden//2:return 'variation'
    return ''
def reason(p,w):
    letters=[SPLITS[ord(c.upper())-65] for c in w]
    for quartet,h,I,J,K,sg,m in cases(p):
        failed=check_case(w,letters,h,I,J,K,sg,m)
        if failed:return quartet,h,failed
    return None
if __name__=='__main__':
    path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/'data/survivors.txt'
    n=Counter()
    for p,w in map(str.split,path.read_text().splitlines()):
        why=reason(p,w)
        if why:n[p,why]+=1
    for item,num in n.items():print(*item,num)
    print('Total',sum(n.values()))
