"""Helpers from GST v3.94 for signed orbits, forced arcs and moment forms."""
import limit
from fractions import Fraction as F
from itertools import combinations, permutations
from functools import lru_cache
if not __debug__: raise RuntimeError("Enable assertions")
LET="ABCDEFGHIJKLMNO"
SETS=[(i,) for i in range(5)]+list(combinations(range(5),2))
S=dict(zip(LET,SETS))
@lru_cache(None)
def maps(p):
    out=[]
    for perm in permutations(range(5)):
        tab=''.join(LET[SETS.index(tuple(sorted(perm[i] for i in entry)))] for entry in SETS)
        if ''.join(p[LET.index(c)] for c in tab)==p:
            out.append(str.maketrans(LET+LET.lower(),tab+tab.lower()))
    return out

def orbit(p,w):
    out=set()
    for sub in maps(p):
        for v in (w,w[::-1]):
            word=v.translate(sub)
            k=word.upper().index('A')
            t=word[k:]+word[:k].swapcase()
            out.add(t if t.startswith('A') else t.swapcase())
    return out

def classes(p,w):
    d=dict(zip(LET,map(int,p)))
    assert all(d[c]-w.upper().count(c) in (0,2) for c in S)
    return d

def split(p,w,r,b):
    """Rotate to end at positive pole. Return visible signs and forced residual intervals."""
    assert len(b)==5 and all(type(i) is int for i in b) and sum(b)==0 and any(b)
    d=classes(p,w); n=len(w); t=w.upper()
    a={c:sum(b[i] for i in e) for c,e in S.items()}
    hidden=[c for c in S if not a[c] and d[c]]
    rem=9-sum(d[c] for c in hidden)
    # The pole has index n, duplicate at zero with opposite sign. Finite positions 1 through n-1.
    marks=w[r+1:].swapcase()+w[:r+1]
    if marks[-1].islower():marks=marks.swapcase()
    sign=[(i,(-1 if c.islower() else 1)*(1 if a[c.upper()]>0 else -1))
          for i,c in enumerate(marks,1) if a[c.upper()]]
    if not sign:return
    assert sign[-1][0]<=n
    f,s=sign[0]
    prev=sign[-1][0]-n
    pair=[(prev,-sign[-1][1])]+sign
    arcs=[]
    for (i,x),(j,y) in zip(pair,pair[1:]):
        if x*(-1)**(j-i-1)!=y:
            if i<0:arcs.append((i,j));continue
            arcs.append((i,j))
    if rem!=len(arcs):return
    A=a[t[r]]
    # A negative left index identifies a forced interval crossing the pole.
    pre=sign[-1][1]*(-1)**(n-sign[-1][0]-1) if not A else None
    return (hidden,A,arcs,pre)

def plus(*terms):
    out={}
    for t in terms:
        for i,c in t.items(): out[i]=out.get(i,0)+c
    return {i:c for i,c in out.items() if c}
def times(c,x):
    return {j:c*u for j,u in x.items() if c*u}
def prod(x,y):
    out={}
    for i,a in x.items():
        for j,b in y.items():
            z=(i,j) if i<=j else (j,i)
            out[z]=out.get(z,0)+a*b
    return {i:c for i,c in out.items() if c}
def sq(x):return prod(x,x)
def sub(x,y):return plus(x,times(-1,y))

def setup(p,w,r,contrasts):
    """Linear equations, strict linear forms, signed moment equations and discriminant columns."""
    n=len(w);t=w.upper();d=classes(p,w)
    assert type(r) is int and 0<=r<n and t.count(t[r])==d[t[r]]
    # Number finite marks 1,...,n-1. Fix 1 at the origin. Next come hidden traces, four sigma variables and residual roots.
    chart=t[r+1:]+t[:r]
    pos=lambda i: {i:1} if i>1 else {}
    hs=[c for c in S if d[c]-t.count(c)==2]
    tr={c:{n+i:1} for i,c in enumerate(hs)}
    start=n+len(hs); k=start+4
    strict=[sub(pos(i+1),pos(i)) for i in range(1,n-1)]
    linear=[];mom=[];extra=[]
    for b in contrasts:
        h,A,arcs,pre=split(p,w,r,b)
        sigma={start+i:b[i] for i in range(4) if b[i]}
        real=[pos(i) for i,c in enumerate(chart,1) if c in h]
        edge=None
        for i,j in arcs:
            if i<0:edge=(i+n,j);continue
            u={k:1};k+=1
            real.append(u)
            if i>0: strict.append(sub(u,pos(i)))
            if j<n: strict.append(sub(pos(j),u))
        hidden=[tr[c] for c in hs if c in h]
        Z=plus(*real,*hidden)
        if A:
            linear.append(sub(times(A,Z),sigma))
            moment=plus(*(times(2*A*A,sq(v)) for v in real),*(times(A*A,sq(v)) for v in hidden),times(-2,sq(sigma)))
            coefficients=[4*A*z for z in b[:4]]+[-A*A*int(c in h) for c in hs]
        else:
            if edge:
                for q in edge:
                    moment=times(-pre,prod(sigma,plus(Z,pos(q))))
                    coefficients=[pre*z for z in b[:4]]+[0]*len(hs)
                    mom.append(moment);extra.append(coefficients)
                continue
            strict.append(times(-pre,sigma))
            moment=prod(sigma,Z)
            coefficients=[-z for z in b[:4]]+[0]*len(hs)
        mom.append(moment);extra.append(coefficients)
    return linear,strict,mom,extra,k

def eliminate(linear,k):
    # All solutions of the homogeneous linear equations in free variables.
    images=[{i:1} for i in range(k)]
    for e in linear:
        m=plus(*(times(c,images[i]) for i,c in e.items()))
        if not m:continue
        j=max(m)
        rule=times(-F(1,m.pop(j)),m)
        for i,v in enumerate(images):
            if j in v:
                z=v.pop(j)
                images[i]=plus(v,times(z,rule))
    assert all(not plus(*(times(c,images[i]) for i,c in e.items())) for e in linear)
    return images
