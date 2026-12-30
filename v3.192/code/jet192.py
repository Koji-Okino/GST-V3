"""A rank certificate with the degree-one column left free."""
from pathlib import Path
from runpy import run_path
from itertools import permutations,product
from math import isqrt
here=Path(__file__).resolve().parent
run_path(str(here/'limit.py'))
p=10009
assert all(p%a for a in range(2,isqrt(p)+1))
I=next(a for a in range(1,p) if (1+a*a)%p==0)
def inv(a):
    return pow(a,-1,p)
def phi(z):
    return 361*(1-z*z)%p,z*(931+31*z)%p
def cols(x,y):
    return ((x,y),(-y,x),(y,x),(x,-y))
def k(j,V,T):
    a,b=V
    c,d=T
    return (I*(a*c+b*d),a*c-b*d,a*d+b*c)[j]%p
def K(j,z):
    v=phi(z)
    return k(j,v,v)
def derivative(j,z):
    return 2*k(j,phi(z),(-722*z,931+62*z))%p
def cross(x,y):
    return tuple((x[u-2]*y[u-1]-x[u-1]*y[u-2])%p for u in range(3))
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))%p
def sub(a,b,f=1):
    return tuple((x-f*y)%p for x,y in zip(a,b))
def mul(f,y):
    return tuple((f*t)%p for t in y)
def addrows(coeffs,rows):
    return tuple(dot(coeffs,col) for col in zip(*rows))
def label(i,z):
    v=phi(z)
    L=cols(*v)[i]
    U=(0,inv(L[0])) if L[0] else (-inv(L[1]),0)
    E=tuple(k(j,L,L)*inv(K(j,z))%p for j in range(3))
    B=tuple(k(j,L,U)*inv(K(j,z))%p for j in range(3))
    return E,B
A,B=2,3
def interpolation(j):
    # The lists below are the two roots over i,-i,1,-1,0,infinity.
    pairs=[((-19-171*I)*inv(82),(19-760*I)*inv(1601)),
           ((-19+171*I)*inv(82),(19+760*I)*inv(1601)),
           (-19*inv(7),19*inv(56)),(-19*inv(55),19*inv(6)),
           (-1,1),(-931*inv(31),0)]
    for t,pair in zip((I,-I,1,-1,0,None),pairs):
        for z in pair:
            x,y=phi(z)
            assert (x-t*y if t is not None else y)%p==0
    roots=[t for t in range(p) if K(j,t)==0]
    groups=[[roots.index(r%p) for r in pair] for pair in pairs[2*j:2*j+2]]
    assert len(roots)==4 and A not in roots and B not in roots
    assert all(derivative(j,t) for t in roots)
    points=[]
    for t in roots:
        h=(t-A)*(t-B)*inv(derivative(j,t))%p
        a,b=inv(A-t),inv(B-t)
        points.append([mul(h*w,(1,t,t*t)) for w in (a-b,-a*a,-b*b)])
    out=[]
    for sig in product([1,-1],repeat=4):
        a,b=groups
        # Constant signs give two nonsplit (2,2) fibers. Signs constant
        # within, but opposite between, fibers give allocation (0,4).
        cls=2 if len(set(sig))==1 else int(sig[a[0]]==sig[a[1]] and sig[b[0]]==sig[b[1]])
        out.append((cls,[addrows(sig,rows) for rows in zip(*points)]))
    return out
def rows(i,h):
    E,F=label(i,A)
    G,H=label(h,B)
    N=cross(E,G)
    assert any(N)
    L=[]
    for j in range(3):
        L.append([(delta,sub(a,mul((A-B)*F[j],(1,A,A*A))),
                   sub(b,mul((B-A)*H[j],(1,B,B*B)))) for _,(delta,a,b) in tab[j]])
    for idx in product(range(16),repeat=3):
        r,t,u=zip(*(L[j][idx[j]] for j in range(3)))
        mat=[addrows(N,r)]
        for v,z in [(E,t),(G,u)]:
            mat.extend(sub(z[j],z[0],v[j]*inv(v[0])) for j in (1,2))
        yield idx,mat
def check():
    count=excluded=rank3=0
    for i,h in permutations(range(4),2):
        for idx,mat in rows(i,h):
            count+=1
            types=[tab[j][idx[j]][0] for j in range(3)]
            if types.count(2)>=2 or types.count(1)>=2:
                excluded+=1
                continue
            r=next(row for row in mat if any(row))
            v=next(cross(r,row) for row in mat if any(cross(r,row)))
            assert any(dot(v,row) for row in mat), (i,h,idx)
            rank3+=1
    assert (count,excluded,rank3)==(49152,4224,44928),(count,excluded,rank3)
    print('Modulo',p,'ordered singleton labels and sign patterns',count)
    print('Skipped',excluded,'rank three',rank3)
tab=[interpolation(j) for j in range(3)]
if __name__=='__main__':
    check()
