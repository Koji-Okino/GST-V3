"""Exclude a vanishing constant term of either auxiliary cubic.

The rank construction and integer interpolation follow v3.130 affine130.py.
Use z = p/x and w = q/y. Reflection reduces the test to the first endpoint.
"""
import limit

from functools import lru_cache
from math import comb, factorial
from flint import fmpz, fmpz_poly, fmpz_mpoly_ctx

ring = fmpz_mpoly_ctx.get(('t','r','z','v','w'))
t,r,z,v,w = ring.gens()


def exact(f, g):
    h, rem = divmod(f, g)
    assert not rem
    return h


def strip(f, units):
    assert f
    for g in units:
        while not f % g:
            f = exact(f, g)
    return exact(f, f.content())


def det(M, cols):
    @lru_cache(None)
    def minor(c):
        if not c:
            return z**0
        i = len(M)-len(c)
        return sum((-1)**k*M[i][j]*minor(c[:k]+c[k+1:]) for k,j in enumerate(c))
    return minor(tuple(cols))


def generic():
    # Verify the endpoint expansions modulo K0(u,x,p)-K0(v,y,q).
    R = fmpz_mpoly_ctx.get(('T','r','u','v','x','p','y','q'))
    T,r,u,v,x,p,y,q = R.gens()
    k = T-1
    A,B = T-r*u*p,k+r*v*q
    I,L = T*k + r*(T*q-k*x), T*k + r*(T*y-k*p)
    P = exact(L**2*(r*u*u*x-T)+A**2*I*k,r*T)
    Q = exact(I**2*(k+r*v*v*y)-B**2*L*T,r*k)
    a,b,c,d = [exact(F.subs({'T':i}),r) for F in (P-Q,Q) for i in (0,1)]
    h,j = [exact(F.derivative('T').derivative('T').subs({'T':0}),2) for F in (P-Q,Q)]
    K = (1+u*u)*x+(1-2*u)*p
    relation = K-(1+v*v)*y-(1-2*v)*q
    ell = K+p+q-2*x-2*y
    a0,b0,h0,j0 = [F.subs({'r':0}) for F in (a,b,h,j)]
    assert c == x*x*(1-r*v*v*y) and d+b == -y*y*(1-r*u*u*x)
    assert a0 == (u*u-1)*p*p+2*u*(1-u)*p*x-x*x
    assert b0 == (v*v-1)*q*q+2*v*(1-v)*q*y-y*y
    assert not (h0+K)%relation and not (j0+ell-2*x+p)%relation
    G0 = a0*h0*(j0+ell)-h0**2*x**2
    J0 = b0*h0*(j0+2*ell)-h0**2*d.subs({'r':0})
    def factor(s,X,P):
        return K*(X-P)*(s-1)*((s+1)*(X**2+P**2)-(3*s+1)*X*P)
    assert not (G0+factor(u,x,p))%relation
    assert not (J0-factor(v,y,q))%relation
    print('Both constant-term identities verified in the endpoint quotient.')


def tests():
    N = z*z-z+1
    U = -z*z+3*z-1
    J = (1+v*v)+(1-2*v)*w
    K = (U*U+N*N)+(U-2*N)*U*z
    x,p,y,q = U*U*J,z*U*U*J,K,w*K
    common = K*J
    ux=N*U*J
    u2x=N*N*J
    up=ux*z
    assert common == x+u2x+p-2*up == (1+v*v)*y+(1-2*v)*q
    # v3.129 (15)-(16), (20)-(21)
    k = t-1
    alpha, beta = r*up, 1-r*v*q
    A, B = t-alpha, t-beta
    I, L = t*k+r*(x+(q-x)*t), t*k+r*(p+(y-p)*t)
    W, V = r*u2x-t, k+r*v*v*y
    nrow, orow = (k*r*ux,t*(alpha-1),t*k), (-k*beta,t*r*v*y,t*k)
    R, D, E, Z = [], [], [], []
    for n,o in zip(nrow,orow):
        rho = (L*o*W+2*A*B*k*n) % I
        eta = (I*n*V-2*A*B*t*o) % L
        R.append(exact(rho.subs({'t':0}),r*r*x))
        D.append(q*R[-1]-exact(rho.subs({'t':1}),r*r))
        Z.append(-exact(eta.subs({'t':0}),r*r))
        E.append(p*exact(eta.subs({'t':1}),r*r*y)+Z[-1])
    C = [2*(r*ux+beta),2*(alpha-1-r*v*y),r*((x+u2x)-q)-2*beta]
    ab = (N+U)*((N+U)+(U-3*N)*z)*J
    cd = (x+p)*(ux+p-2*up)
    assert cd-p*ab == (ux-3*up)*(x-up)
    F = [cd*a-ab*b for a,b in zip(R,Z)]
    m = F[2].subs({'r':0})
    T = [exact(2*f+m*c,r) for f,c in zip(F,C)]
    M = []
    for row in (D,E,C,T):
        assert all(not f.degrees()[0] and f.degrees()[1] <= 1 for f in row if f)
        M.append([a.subs({'r':0}) for a in row]+[a.derivative('r') for a in row])
    # v3.129 (17)-(19), using direct polynomial quotients.
    P0 = exact(L*L*W+A*A*I*k,r*t)
    Q0 = exact(I*I*V-B*B*L*t,r*k)
    W0 = P0-Q0
    assert W0.degrees()[0] == 2
    a,b,c,d = [exact(p0.subs({'t':i}),r) for p0 in (W0,Q0) for i in (0,1)]
    h,j = [exact(f.derivative('t').derivative('t').subs({'t':0}),2) for f in (W0,Q0)]
    ell = common+p+q-2*x-2*y
    a0,b0,h0,j0 = [l.subs({'r':0}) for l in [a,b,h,j]]
    a1,b1,h1,j1 = [l.derivative('r') for l in [a,b,h,j]]
    assert all(l.degrees()[1] <= 1 for l in (a,b,h,j))
    assert c == x*x*(1-r*v*v*y) and d+b == -y*y*(1-r*u2x)
    assert a0*(2*x-p)+x*x*common == 0 and h0 == -common and j0+ell == 2*x-p
    assert K == (z-2)*(z*z-z-1)*(3*z*z-3*z+1)
    assert U+N == 2*z
    # N and U are nonzero, and K*J is the common value.
    units = [z,z-1,z-2,z*z-z-1,3*z*z-3*z+1,N,U,v]
    V0 = common*j1 - ell*(a0-b0)
    raw = [a1+v*v*y*a0, V0+(2*x-p)*h1,
           x*x*h1-(2*x-p)*a1, V0+(2*x-p)*v*v*y*common,
           det(M,(0,1,2,4)), det(M,(0,1,2,3))]
    forms = [strip(f,units+[J]) for f in raw]
    degrees = [h.degrees()[2:] for h in forms]
    assert degrees == [(5,2,1),(10,6,3),(8,4,2),(6,6,3),(21,4,3),(20,5,4)]
    print('Degrees in (z,v,w) of P_C,Q_C,P_H,Q_H,M4,M3',degrees)
    return forms, units


def interpolate(A,B):
    # Exact resultant in v by integer Lagrange interpolation in z.
    bound = int(A.degrees()[3]*B.degrees()[2]+A.degrees()[2]*B.degrees()[3])
    def unpack(U):
        vals = [fmpz_poly() for _ in range(int(U.degrees()[3])+1)]
        for (_,_,i,j,k),a in U.terms():
            assert k == 0
            vals[int(j)][int(i)] = a
        return vals
    left,right = unpack(A),unpack(B)
    def value(n):
        a,b = [fmpz_poly([f(n) for f in row]) for row in (left,right)]
        assert a.degree()+1 == len(left) and b.degree()+1 == len(right)
        return a.resultant(b)
    vals = [(-1)**(bound-i)*comb(bound,i)*value(i+7) for i in range(bound+1)]
    def tree(i,j):
        if i == j:
            return fmpz_poly([-i-7,1]), fmpz_poly([vals[i]])
        k = (i+j)//2
        l,a = tree(i,k)
        r,b = tree(k+1,j)
        return l*r,l*b+r*a
    numerator = tree(0,bound)[1]
    denom = fmpz(factorial(bound))
    out = numerator//denom
    assert out*denom == numerator and out(bound+8) == value(bound+8)
    print('Sylvester bound',bound,'interpolation points',bound+1,'degree',out.degree())
    return out


def eliminate(case, forms, units):
    if case == "C":
        P,Q = forms[:2]
        degrees = [(25,9),(34,9),(38,11)]
        bounds = (531,617)
        actual = (508,583)
        exponents = (13,56,12,16,12,46,10)
    else:
        assert case == "H"
        P,Q = forms[2:4]
        degrees = [(24,18),(51,18),(59,22)]
        bounds = (1350,1590)
        actual = (1324,1550)
        exponents = (12,39,0,12,0,16,18)
    projected = [strip(P.resultant(T,'w'),units) for T in (Q,*forms[4:])]
    assert [g.degrees()[2:4] for g in projected] == degrees
    print('Case', case, 'degrees in (z,v)',degrees,flush=True)
    (a,b),*others = degrees
    assert tuple(a*d+b*c for c,d in others) == bounds
    R,S = [interpolate(projected[0],p) for p in projected[1:]]
    assert (R.degree(),S.degree()) == actual
    g = R.gcd(S)
    g = exact(g,g.content())
    target = fmpz_poly([1])
    for f,e in zip(units[:-1],exponents,strict=True):
        assert f.degrees()[3:] == (0,0)
        p = fmpz_poly([int(f[0,0,i,0,0]) for i in range(f.degrees()[2]+1)])
        target *= p**e
    assert g in (target,-target) and g.degree() == (249 if case=="C" else 143)
    print('Primitive gcd degree',g.degree(),'unit exponents',exponents,flush=True)


if __name__ == '__main__':
    generic()
    forms,units = tests()
    for case in ('C','H'):
        eliminate(case,forms,units)
    print('Both proportionality cases excluded.')
