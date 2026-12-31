"""Exact polynomial identities for the real reconstruction in Section 2."""
import limit
from itertools import product
from flint import fmpz_mpoly_ctx, fmpz_mat, fmpz_poly

cyclic = ((0, 1, 2), (1, 2, 0), (2, 0, 1))


def heron(d):
    return sum(t*t for t in d) - 2*sum(d[j]*d[k] for i, j, k in cyclic)


def cross(f, g):
    return tuple(f[j]*g[k]-f[k]*g[j] for i, j, k in cyclic)


def coordinates():
    ctx = fmpz_mpoly_ctx.get(('A', 'B', 'C', 'H'))
    x, y, z, h = ctx.gens()
    A = x, y, z
    a = [2*t-h for t in A]
    d = [t*t-h*h for t in a]
    P = [A[j]+A[k]-h for i, j, k in cyclic]
    assert all(2*P[i] == a[j]+a[k] and d[i] == 4*A[i]*(A[i]-h)
               for i, j, k in cyclic)
    s = sum(P)
    p = sum(P[j]*P[k] for i, j, k in cyclic)
    Q = 5*h**2-5*s**2+16*p
    F = 32*p**2+p*Q-100*s*P[0]*P[1]*P[2]
    assert s == sum(a) and Q == s**2-2*sum(t**2 for t in a)+5*h**2
    assert 16*F-3*Q**2 == 25*heron(d)
    assert Q.subs({'A': 0, 'H': 0}) == -4*(y-z)**2
    print('Nonic coordinates: d, Q and the symmetric quartic identity verified.')

    cube = sum(A)**2-2*sum(t*t for t in A)-sum(A)+2
    assert Q.subs({'H': 1}) == 4*cube
    for i in range(3):
        assert cube.derivative(i).derivative(i) == -2
    for point in product((0, 1), repeat=3):
        n = sum(point)
        assert cube(*point, 1) == (n-1)*(n-2) >= 0
    print('Cube test: three second derivatives and eight vertex values verified.')

    # P_1=0 is the substitution A_3=H-A_2.
    sub = (x,y,h-y,h)
    di, dj, dk = [t.compose(*sub) for t in d]
    q = Q.compose(*sub)
    assert P[0].compose(*sub) == 0 and dj == dk and q == -di-4*dj
    thq2 = heron(d).compose(*sub)
    assert thq2 == di*(di-4*dj)
    assert thq2-q**2 == -4*dj*(2*di-q)
    # Here x denotes lambda. Compare 25(theta-1) with 16(lambda-7/4).
    assert (16*x-3)-25 == 4*(4*x-7)
    print('Threshold at P_i=0: both identities and lambda = 7/4 verified.')


def gram():
    ctx = fmpz_mpoly_ctx.get(('x', 'y', 'z', 'a', 'b', 'c'))
    x, y, z, a, b, c = ctx.gens()
    X, T = (x, y, z), (a, b, c)
    S = [u**2*v for u, v in zip(X, T)]
    # B=2 diag(X) G diag(X), avoiding division by variables.
    B = [[2*S[i] if i == j else S[3-i-j]-S[i]-S[j]
          for j in range(3)] for i in range(3)]
    assert all(sum(row) == 0 for row in B)
    for i, j, k in cyclic:
        assert B[j][j]*B[k][k]-B[j][k]**2 == -heron(S)
    # With d_i=4PS_i and Q=c0 P X_1 X_2 X_3, the factor is theta/16.
    assert heron([4*t for t in S]) == 16*heron(S)
    print('Cleared Gram matrix: three row sums and three principal minors verified.')

    f, g = X, T
    m = cross(f, g)
    assert sum(f[i]*m[i] for i in range(3)) == 0
    assert sum(g[i]*m[i] for i in range(3)) == 0
    for i, j, k in cyclic:
        assert 4*f[j]*g[j]*f[k]*g[k]-(f[j]*g[k]+f[k]*g[j])**2 == -m[i]**2
    assert cross((-y,x,0), (0,-y,x)) == (x*x,x*y,y*y)
    assert cross((1,0,0), (0,-y,x)) == (0,-x,-y)
    # The two rows (x,y),(z,a) of N and W=[[b,c],[c,0]].
    assert x*(b*z+2*c*a)+z*(b*x+2*c*y) == 2*(b*x*z+c*(x*a+y*z))
    print('Split factorization: cyclic minors, both syzygy bases and rank-two W verified.')


def ordering():
    ctx = fmpz_mpoly_ctx.get(('t', 'l', 'm', 'u', 'v', 'r', 's'))
    t,l,m,u,v,r,s = ctx.gens()
    det = s*(t-l)*(t-v)-r*(t-m)*(t-u)
    assert det.compose(l,l,m,u,v,r,s) == -r*(l-m)*(l-u)
    assert det.compose(u,l,m,u,v,r,s) == s*(u-l)*(u-v)
    assert det.compose(m,l,m,u,v,r,s) == s*(m-l)*(m-v)
    assert det.derivative(0).derivative(0) == 2*(s-r)
    print('Row determinants: signs at the two left roots, first right root and infinity verified.')

    # Write the leading triples as (l,m,-l-m) and (u,v,-u-v).
    a = (l,m,-l-m)
    b = (u,v,-u-v)
    c1,c2,c3 = (a[i]*b[i] for i in range(3))
    assert c1*t*t+(c1+c2-c3)*t+c2 == (l*t-m)*(u*t-v)
    assert (c1+c2-c3)**2-4*c1*c2 == (l*v-m*u)**2
    assert cross(a,b) == (l*v-m*u,)*3
    print('Leading equation: both roots, discriminant and common normalizing factor verified.')


def example(rank, beta, intervals):
    # Examples of the Gram calculation only. No nonic realization is assumed.
    t = fmpz_poly([0,1])
    alpha = (1,-2,1)
    f = [fmpz_poly([a]) if rank == 2 else a*(t-l)
         for a,(l,m) in zip(alpha,intervals)]
    g = [b*(t-m)*(t-l) if rank == 2 else b*(t-m)
         for b,(l,m) in zip(beta,intervals)]
    T = [f[i]*g[i] for i in range(3)]
    kappa = cross(alpha,beta)[0]
    assert kappa != 0 and cross(alpha,beta) == (kappa,)*3
    X = [p//kappa for p in cross(f,g)]
    assert cross(f,g) == tuple(kappa*p for p in X)
    assert all(p[2] == 1 and p[1]**2 < 4*p[0] for p in X)
    assert fmpz_mat([[p[j] for j in range(3)] for p in X]).rank() == rank
    assert all(X[j].gcd(X[k]) == 1 for i,j,k in cyclic)
    S = [p*p*q for p,q in zip(X,T)]
    assert heron(S) == (kappa*X[0]*X[1]*X[2])**2
    for i,j,k in cyclic:
        assert S[i]-S[j]-S[k] == X[j]*X[k]*(f[j]*g[k]+f[k]*g[j])
    print(f'Gram example of rank {rank}: monic normalization and all three entries verified.')


if __name__ == '__main__':
    coordinates()
    gram()
    ordering()
    example(2, (1,-4,3), ((-12,12),(-6,6),(-2,2)))
    example(3, (3,-4,1), ((0,3),(1,4),(2,5)))
