"""Exact weighted Taylor coefficients of the endpoint form at rational centers."""
import limit
from math import gcd
from pathlib import Path
from functools import lru_cache
from flint import fmpz, fmpq, fmpz_poly, fmpq_poly, fmpz_mat, fmpq_mat, nmod_poly
from endpoint137 import t,r,z,v,X,Y,ring,tests
from corners140 import prepare,CASES
from weighted141 import normalize,ORDERS
import json
T=fmpz_poly([0,1])
P=998244353

def primitive(xs):
    d=gcd(*xs) or 1
    return [x//d for x in xs], d

def parity(order):
    return (-1)**sum(i>j for k,i in enumerate(order) for j in order[k+1:])

def detjet(data, target, length):
    """Coefficients from target on. Track the multipliers of all row changes."""
    size=55
    mult=fmpq(1)
    removed=0
    while True:
        assert len(data[0])>=size*length
        order=sorted(range(size),key=lambda j:max(abs(v).bit_length() for v in data[j][:size]))
        data=[data[j] for j in order]
        mult*=parity(order)
        M=fmpz_mat([row[:size] for row in data])
        if removed==target:
            break
        ker,dim=M.transpose().nullspace()
        assert dim and removed+dim<=target,(removed,dim,target)
        rel=[primitive(row)[0] for row in ker.transpose().tolist()[:dim]]
        piv=[max(i for i,x in enumerate(row) if x) for row in rel]
        assert len(set(piv))==dim
        L=fmpz_mat(rel)
        assert L*M==fmpz_mat(dim,size)
        tails=L*fmpz_mat([row[size:] for row in data])
        for j,h,row in zip(piv,rel,tails.tolist(),strict=True):
            new,d=primitive(row)
            mult*=fmpq(d,h[j])
            data[j]=new+[0]*size
        data=[row[:-size] for row in data]
        removed+=dim
    det=M.det()
    assert det, "sampling point on initial form"
    out=[det]
    if length>1:
        coeff=[fmpz_mat([row[size*k:size*(k+1)] for row in data]) for k in range(length)]
        adj=[(M.inv()*det).numer_denom()[0]]
        eye=fmpz_mat([[int(i==j) for i in range(size)] for j in range(size)])
        assert adj[0]*M==eye*det
        for k in range(1,length):
            parts=[adj[k-j]*coeff[j] for j in range(1,k+1)]
            val=sum(j*sum(a[i,i] for i in range(size)) for j,a in enumerate(parts,1))
            q,rem=divmod(val,k)
            assert not rem
            out.append(q)
            if k+1<length:
                left=q*eye-sum(parts,fmpz_mat(size,size))
                adj.append((left*adj[0])/det)
    return [mult*x for x in out]

def fraction(a):
    return (1,1) if a=='inf' else ((1,int(a[-1])) if type(a)==str else (a,1))

@lru_cache(None)
def originals():
    return list(tests())

@lru_cache(2)
def transformed(a,b,s):
    """Center 1/k is represented by v=(1+w)/k. Record constant row factors."""
    pols=originals()
    if s:
        assert a==b==0
        pols=[(name,f.compose(t,r,z,v+s*z,X,Y)) for name,f in pols]
    fac=1
    for i,c in enumerate([a,b]):
        d=fraction(c)[1]
        if d>1:
            out=[]
            for name,f in pols:
                n=f.degrees()[i+2]
                terms=f.to_dict()
                e=9-max(sum(j[4:]) for j in terms)
                fac*=d**(n*(e+1)*(e+2)//2)
                out.append((name,ring.from_dict({j:h*d**(n-j[2+i]) for j,h in terms.items()})))
            pols=out
    rows,q=prepare(pols,*[None if c=='inf' else fraction(c)[0] for c in (a,b)])
    return rows,q,fac

def chart(a,x):
    if a=='inf':
        return T**0,x
    n,d=fraction(a)
    return n+x,T**0*d

def phi(p,q):
    l=7*p**6-3*p**5*q-13*p**4*q*q+37*p**3*q**3-44*p*p*q**4+28*p*q**5-8*q**6
    return (p*(p+q)*(2*p-q)*(p*p+q*q)*l)**4*p**5*(p*p+q*q)*(2*p-q)

def denominator(a,b,s,A,B,c):
    x,y=T**A,c*T**B+s*T**A
    p,q=chart(a,x)
    u,w=chart(b,y)
    den=phi(p,q)*phi(u,w)*(p*w-q*u)*(p*p-q*q)
    den*=((p*p-q*q)*u-p*p*w)*((u*u-w*w)*p-u*u*q)
    d=next(k for k,h in enumerate(den.coeffs()) if h)
    return d,den

def sample(job,c):
    a,b,s,A,B,m,depth,h=job
    rows,ordinary,constant=transformed(a,b,s)
    layers,q=normalize(rows,ordinary,A,B,h+depth)
    d,den=denominator(a,b,s,A,B,c)
    offset=99*A*(a=='inf')+97*B*(b=='inf')
    target=m+d+offset-q
    data=[[0]*(55*(h+depth)) for _ in range(55)]
    mult=fmpq(fraction(a)[1]**58*fraction(b)[1]**56,constant)
    if b=='inf':
        mult/=c**97
    for row,terms in zip(data,layers):
        lo=min(l for n,l,j,k in terms)
        mult*=fmpq(c)**lo
        for n,l,j,k in terms:
            row[55*n+j]+=k*c**(l-lo)
    det=detjet(data,target,depth)
    result=[]
    for k in range(depth):
        value=mult*det[k]-sum(den[d+j]*result[k-j] for j in range(1,k+1))
        result.append(value/den[d])
    return result
