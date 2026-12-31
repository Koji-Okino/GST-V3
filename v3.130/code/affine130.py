"""Extra affine row and four exclusions for complex length-three fibers."""
import limit
from functools import lru_cache
from math import comb, factorial
from flint import fmpz, fmpz_poly, fmpz_mpoly_ctx, nmod_poly, nmod_mat

ring = fmpz_mpoly_ctx.get(('t','r','z','v','Y'))
t,r,z,v,Y = ring.gens()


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


def tests(X, P):
    u = z
    K, J = (1+u*u)*X+(1-2*u)*P, (1+v*v)*Y+1-2*v
    x,p,y,q = X*J,P*J,Y*K,K
    common = K*J
    assert common == (1+u*u)*x+(1-2*u)*p == (1+v*v)*y+(1-2*v)*q
    # v3.129 (15)-(16), (20)-(21)
    k = t-1
    alpha, beta = r*u*p, 1-r*v*q
    A, B = t-alpha, t-beta
    I, L = t*k+r*(x+(q-x)*t), t*k+r*(p+(y-p)*t)
    W, V = r*u*u*x-t, k+r*v*v*y
    N, O = (k*r*u*x,t*(alpha-1),t*k), (-k*beta,t*r*v*y,t*k)
    R, D, E, Z = [], [], [], []
    for n,o in zip(N,O):
        rho = (L*o*W+2*A*B*k*n) % I
        eta = (I*n*V-2*A*B*t*o) % L
        R.append(exact(rho.subs({'t':0}),r*r*x))
        D.append(q*R[-1]-exact(rho.subs({'t':1}),r*r))
        Z.append(-exact(eta.subs({'t':0}),r*r))
        E.append(p*exact(eta.subs({'t':1}),r*r*y)+Z[-1])
    C = [2*(r*u*x+beta),2*(alpha-1-r*v*y),r*((1+u*u)*x-q)-2*beta]
    ab = (u+1)*((u+1)*x+(1-3*u)*p)
    cd = (x+p)*(u*x+(1-2*u)*p)
    assert cd-p*ab == u*(x-3*p)*(x-u*p)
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
    Z0 = h*(j+ell)-ell*r*(b-a)
    f = h*(a*d-b*c)-ell*a*b
    g,jj = a*Z0-h*h*c,b*(Z0+ell*h)-h*h*d
    theta = (h.derivative('r')*f-b.derivative('r')*g+a.derivative('r')*jj).subs({'r':0})
    units = [u,v,u-1,v-1,u+1,v+1,u*u+1,v*v+1]
    for f in (K,X,P,X-P,X+P,u*X-P,(u+1)*X+(1-3*u)*P,u*X+(1-2*u)*P):
        assert f
        units.extend(g for g,n in f.factor()[1])
    full = units+[Y,J,Y-1,Y+1,v*Y-1,(v+1)*Y+1-3*v,v*Y+1-2*v]
    cols = ['0123','0124','0125','0134','0234','1234']
    forms = [strip(det(M,map(int,c)),full) for c in cols]+[strip(theta,full)]
    return forms, units


def projection(rows, units):
    n = len(rows)
    mat = []
    for f in rows:
        assert f.degrees()[4] < n
        row = []
        for j in range(n):
            row.append(exact(f.subs({'Y':0}),factorial(j)))
            f = f.derivative('Y')
        mat.append(row)
    return strip(det(mat,range(n)),units)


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


def projected(X,P):
    (f,g,h,i,j,m,s),units = tests(X,P)
    def d(*a):
        return projection(a,units)
    U,V = d(f,g,Y*g,i,m),d(f,g,Y*g,j,m)
    H = U.gcd(V)
    assert U in (H*(3*v*v-3*v+2),-H*(3*v*v-3*v+2))
    assert V in (H*(3*v-1),-H*(3*v-1))
    D,E = d(f,g,Y*g,Y*f,h,s),d(f,g,Y*g,Y*Y*g,h,i)
    W = strip(g.resultant(s,'Y'),units)
    return H,D,E,W


def terminal(H,W,G):
    # Work modulo G(z) in the given prime field. A nonsingular reduction
    # implies a nonsingular rational matrix because lc(G) survives.
    p = 1000003
    assert fmpz(p).is_prime() and G.leading_coefficient() % p != 0
    w = nmod_poly([int(c) for c in G.coeffs()],p)
    m = w.degree()
    def unpack(f):
        a = [nmod_poly([],p) for _ in range(int(f.degrees()[3])+1)]
        for (i0,i1,i,j,k),c in f.terms():
            assert i0 == i1 == k == 0
            a[int(j)][int(i)] = int(c)
        return [v % w for v in a]
    a,b = unpack(H),unpack(W)
    n = len(a)+len(b)-2
    rows = []
    Z = nmod_poly([0,1],p)
    for h in (a,b):
        for j in range(m):
            row = [int(c[k]) for c in h for k in range(m)]
            for i in range(n-len(h)+1):
                rows.append([0]*(i*m)+row+[0]*((n-len(h)-i)*m))
            h = [(c*Z) % w for c in h]
    M = nmod_mat(rows,p)
    assert M.nrows() == M.ncols() == M.rank() == n*m
    return n*m


cases = [(z,z**0),(-z,z**0),(-z**0,z),(3*z**0,z**0)]
Z = fmpz_poly([0,1])
records = [
    ((37,57,54,70),30,1992,1826,Z**109*(Z+1)**5*(Z-1)**189,10),
    ((54,72,73,85),31,2805,2612,Z**114*(Z+1)**96*(Z-1)**3*(Z**2+4*Z-1)**5,18),
    ((46,58,60,73),31,2394,2239,Z**60*(Z+1)**96*(Z-1)**3*(3*Z**2+1)**5*(Z**2+1),15),
    ((23,35,35,43),30,1209,1146,Z**52*(Z+1)**2,8),
]


def verify(i):
    X,P = cases[i]
    dz,dv,da,db,units,m = records[i]
    H,D,E,W = projected(X,P)
    deg = [f.degrees()[2:4] for f in (H,D,E,W)]
    assert deg == list(zip(dz,(17,dv,27,41)))
    print('Case',X,P,'degrees',deg,flush=True)
    a,b = interpolate(H,D),interpolate(H,E)
    assert (a.degree(),b.degree()) == (da,db)
    g = a.gcd(b)
    g = g//g.content()
    w = exact(g,units)
    assert w.degree() == m
    rank = terminal(H,W,w)
    assert rank == 58*m
    print('Primitive gcd degree',g.degree(),'residual degree',m,'full rank',rank,flush=True)


if __name__ == '__main__':
    for i in range(4):
        verify(i)
