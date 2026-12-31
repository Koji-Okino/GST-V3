"""Additional integer-only verification of twoaxis.json with direct inhomogeneous evaluation.

No imports from the distributed checker. Evaluate the combined polynomial on
the full row-major set of coordinate unit-vector pairs. Pure bilinearity makes
these finitely many evaluations equivalent to the coefficient identity.
"""
import limit
from itertools import combinations, product
from pathlib import Path
from string import ascii_uppercase
from math import gcd
import json,sys
QF='FHIJLNO'
labels=dict(zip(ascii_uppercase,[(i,) for i in range(5)]+list(combinations(range(5),2))))
rows=[]
for u in product(range(-2,3),repeat=5):
    if sum(u) or gcd(*u)!=1 or u<tuple(-i for i in u):continue
    v={c:sum(u[j] for j in labels[c]) for c in 'ABFGHIJKLMNO'}
    n=9-sum(1+int(c in QF) for c in v if v[c]==0)
    rows.append((v,n))
assert len(rows)==165

def signed(word,j):
    c=word[j%len(word)]
    s=(-1)**(int(c.islower())+j//len(word))
    return c.upper(),s

def vectors(word,d,start,stop):
    n=len(word)
    p=word.upper().index(start)
    q=word.upper().index(stop)
    marks=[j for j in range(n) if j!=p and j!=q]
    absent=[c for c in QF if c not in word.upper()]
    m=len(marks)+len(absent)+1
    labels=marks+absent+['total']
    def form(terms):
        return tuple(terms.get(key,0) for key in labels)
    def key(j):return j%n
    def diff(u,v):return tuple(a-b for a,b in zip(u,v))
    strict={form({key(i):1,key(i+1):-1}) for i in range(p+1,p+n-1)}
    eq=set()
    res=set()
    for v,t in rows:
        if v[start]==0:continue
        coeff={'total':1}
        for c in absent:
            if not v[c]:coeff[c]=-1
        prev=p
        first,initial=signed(word,p)
        last=initial*v[start]
        parity=1
        intervals=[]
        for j in range(p+1,p+n+1):
            c,h=signed(word,j)
            if v[c]==0:
                coeff[key(j)]=-2 if c in d else -1
                if c not in d:parity*=-1
            else:
                if key(j)==q:
                    # Direct endpoint ratio at the pole and zero after discarding
                    # all invisible factors of odd multiplicity in this arc.
                    eps=1 if initial*v[start]*h*v[c]*parity>0 else -1
                curr=h*v[c]*parity
                if curr*last<0:intervals.append((prev,j))
                last=curr
                prev=j
        z=form(coeff)
        if t==0:eq.add(z)
        if t in (1,2) and v[stop]!=0:res.add((t,z,eps,len(intervals)))
        assert len(intervals)<=t
        if t==len(intervals) and t>0:
            if intervals[0][0]!=p:
                lower=form({key(i):1 for i,j in intervals})
                strict.add(diff(lower,z))
            if intervals[-1][1]!=p+n:
                upper=form({key(j):1 for i,j in intervals})
                strict.add(diff(z,upper))
    return sorted(strict),sorted(eq),sorted(res),len(marks),m

def verify(item):
    _,word,d,p,q,pairs=item
    A,H,W,s,m=vectors(word,d,p,q)
    B,J,_,_,_=vectors(word,d,q,p)
    T=[r for n,r,eps,ct in W if n==1]
    D=[(r,eps) for n,r,eps,ct in W if n==2]
    n1=len(A)*len(B)+m-s-1
    n2=n1+(m-s-1)+len(D)
    assert all(k>=0 and (k>=n2 or c>0) for k,c in pairs)
    assert any(k<n1 for k,c in pairs)
    assert len(set(k for k,c in pairs))==len(pairs)
    for i,j in product(range(m),repeat=2):
        one=int(i==0 and j==0)
        f=[a[i]*b[j] for a in A for b in B]
        f.extend(int(i==j==k)-4*one for k in range(s,m-1))
        f.extend(-int(i==j==k) for k in range(s,m-1))
        f.extend(-eps*r[i]*r[j] for r,eps in D)
        f.extend(eq[i]*int(j==k) for eq in H for k in range(m))
        f.extend(eq[j]*int(i==k) for eq in J for k in range(m))
        f.extend(int(i==j==k)-one for k in range(1,s))
        f.extend(r[i]*r[j]-one for r in T)
        assert sum(f[k]*v for k,v in pairs)==0,(word,i,j)
    return m*m

path=Path(sys.argv[1] if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/'data/twoaxis.json')
checks=[verify(x) for x in json.loads(path.read_text())]
assert len(checks)==13 and sum(checks)==1736
print('Bilinear identities:',len(checks),'evaluation counts:',checks,'total:',sum(checks))
