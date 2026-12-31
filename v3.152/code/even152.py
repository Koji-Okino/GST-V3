"""Exact projected resultants and exceptional number fields for Section 1."""
import limit
from math import prod, lcm
import flint as f
from flint import fmpq_poly as Q, fmpz_poly as Z, fmpz_mpoly_ctx
from deriv152 import derive
ctx = fmpz_mpoly_ctx.get(('r','s','p','x'))

def integral(poly):
    """Replace by a primitive integer multiple, removing no variable factor."""
    den = lcm(*(int(c.denominator) for e,c in poly.terms()))
    out = ctx.from_dict({e:int(c*den) for e,c in poly.terms()})
    assert out and all(out[e] == c*den for e,c in poly.terms())
    return out//out.content()

def coef(a,i,j):
    return ctx.from_dict({e[:i]+(0,)+e[i+1:]:c for e,c in a.terms() if e[i]==j})

def rows(a):
    assert a.degrees()[1] == 0 and a.degrees()[3] == 0
    A = [[0] * (a.degrees()[0] + 1) for _ in range(a.degrees()[2] + 1)]
    for (i, _, k, _), c in a.terms():
        A[k][i] = c
    return [f.fmpz_poly(z) for z in A]

def rema(a, b):
    a = a[:]
    for d in range(len(a) - len(b), -1, -1):
        c = a[-1]
        a = [k * b[-1] for k in a[:-1]]
        for j, k in enumerate(b[:-1]):
            a[d + j] -= c * k
    assert a[-1]
    return a

def divide(a, h):
    q = [j // h for j in a]
    assert all((x == y * h for x, y in zip(a, q)))
    return q

def res(a, b):
    """Eliminate p over Z[r], up to sign. Check every division."""
    if len(a) > len(b):
        a, b = (b, a)
    d = len(b) - len(a) + 1
    b = rema(b, a)
    c = a[-1] ** d
    while len(b) > 1:
        a, b, c = (b, divide(rema(a, b), c), b[-1] ** 2)
    return b[0]

def trim(a):
    while a and (not a[-1]):
        a.pop()
    return a

def inv(a, h):
    g, u, v = a.xgcd(h)
    assert g == 1 and a * u % h == 1
    return u

def monic(a, h):
    a = trim(a)
    if not a:
        return a
    u = inv(a[-1], h)
    return [v * u % h for v in a]

def rem(a, b, h):
    assert b and b[-1] == 1
    a = a[:]
    while len(a) >= len(b):
        i = len(a) - len(b)
        for j, t in enumerate(b[:-1]):
            a[i + j] -= a[-1] * t % h
        a.pop()
    return trim(a)

def gcd(a, b, h):
    """Monic polynomial gcd over Q[r]/(h)."""
    a = monic(a, h)
    b = monic(b, h)
    while b:
        a, b = (b, monic(rem(a, b, h), h))
    return a

def spec(a, h, b):
    v = Q([])
    for c in a[::-1]:
        v = (b * v + Q(c)) % h
    return v

def spp(a, h, b):
    return trim([spec(rows(coef(a, 1, j)), h, b) for j in range(a.degrees()[1] + 1)])

def exception(H,D,B,U,V,q,S):
    h = Q(H)
    a,b = [[Q(t)%h for t in rows(k)] for k in (D,B)]
    pair = gcd(a,b,h)
    assert len(pair)==2 and pair[-1]==1
    p0 = -pair[0]
    u,v,w,c = [spp(g,h,p0) for g in (U,V,S,q)]
    G = gcd(u,v,h)
    T = gcd(G,w,h)
    assert [len(z)-1 for z in (u,v,w,c)]==[5,5,5,6]
    assert len(G)-1=={19:1,82:2}[H.degree()]
    assert len(T)==2 and c and not rem(c,T,h)
    print("Field",H.degree(),"gcd degrees (D,B), (U,V), (U,V,S), (U,V,S,q0):",
          len(pair)-1,len(G)-1,len(T)-1,len(gcd(T,c,h))-1,flush=True)

def primitive(a):
    return a // a.content()

def main():
    A1,A2,B,D,U,V,q,S = map(integral,derive())
    t = Z([0,1])
    a,b,c,d,e,f1,g,h,i,j,k,l,m,n = (
        t,t-1,t+1,t-3,3*t-1,t*t-t+1,3*t*t-2*t+3,t*t+1,5*t*t-6*t+5,
        5*t*t-2*t+1,t*t-t+2,2*t*t-t+1,
        13*t**4-16*t**3+26*t**2-8*t+1,19*t**4-36*t**3+82*t**2-36*t+19)
    assert m == (1-4*t+2*t**2)**2+6*t**2+9*t**4
    assert n == 18*f1**2+t**4+28*t**2+1
    assert all(z.degree()==2 and z.discriminant()<0 and z[2]>0 for z in (f1,g,h,i,j,k,l))
    factors = [a,b,c,d,e,f1,g,h,i,j,k,l,m,n]
    def product(powers):
        return prod(v**j for v,j in zip(factors,powers,strict=True))
    M = rows(D)
    F = [res(M,rows(L)) for L in (A1,A2)]
    assert [v.degree() for v in F] == [2389,2447]
    common = primitive(F[0].gcd(F[1]))
    assert common.degree()==1030
    assert common == product([41,126,249,34,46,189,27,16,16,6,3,2,2,2])
    print("Integer resultants 2389, 2447. Common degree 1030, support excluded.",flush=True)
    z = primitive(res(M,rows(B)))
    divisor = product([3,6,27,4,4,18,4,0,0,0,0,0,0,0])
    remnant,remainder = divmod(z,divisor)
    assert z.degree()==189 and remainder==0
    parts = sorted(remnant.factor()[1],key=lambda pair:pair[0].degree())
    assert [(H.degree(),exp) for H,exp in parts] == [(19,1),(82,1)]
    assert prod(H for H,exp in parts)==remnant
    print("Shared factor: resultant degree 189. Two residual factors of degrees 19, 82.",flush=True)
    for H,_ in parts:
        exception(H,D,B,U,V,q,S)
    print("Both fields force q0=0. No admissible triple survives.")

if __name__ == '__main__':
    main()
