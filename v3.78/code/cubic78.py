"""Exact regular-point tests for the cubic interpolation in GST v3.78.

The pair factors are Taylor data through order two at a single point.
They satisfy the Pluecker identities through that order. They are not
claimed to come from any global ten-form realization.
"""
import resource
from fractions import Fraction as F
from itertools import combinations, permutations
from math import prod

soft, hard = resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,
                   (min(n for n in (soft, hard, 27_500_000_000) if n >= 0), hard))
if not __debug__:
    raise RuntimeError("Run without -O")

I = (1, 2, 3, 4, 5)
E = tuple(combinations(I, 2))
ORDER = tuple((p, (-1)**sum(p[i] > p[j] for i, j in combinations(range(4), 2)))
              for p in permutations(range(4)))


def det(rows):
    return sum(sign*prod(row[k] for row, k in zip(rows, perm))
               for perm, sign in ORDER)


def mul(a, b):
    """Multiply Taylor polynomials modulo the cube of the parameter."""
    return tuple(sum(a[i]*b[k-i] for i in range(k+1)) for k in range(3))


def data(s):
    # Start from P_ij=u_i u_j(h_j-h_i). Enforce c_1j=c_23=1 by
    # 1/h_2 - 1/h_3 = 1, u_1=1 and u_j=b_1j^2/h_j for j>1.
    h = dict(zip(I, map(F, (0, F(1, 2), 1, -s-1, s+2))))
    b = {e: F((-1)**(s+k)*(s+k), k+1) for k, e in enumerate(E, 1)}
    b[2, 3] = b[1, 2]*b[1, 3]
    u = {1: F(1)}
    u.update({j: b[1, j]**2/h[j] for j in I[1:]})
    U = {i: (u[i], u[i]*(s-i), u[i]*F(i, s+1)) for i in I}
    H = {i: (h[i], h[i]**3+s*i, F(s-i*i, i+1)) for i in I}
    jets, c = {}, {}
    for i, j in E:
        e = (i, j)
        delta = tuple(v-t for t, v in zip(H[i], H[j]))
        P = mul(mul(U[i], U[j]), delta)
        c[e] = P[0]/b[e]**2
        # Determine Taylor coefficients of each formal square root.
        r = P[1]/(2*P[0])
        jets[e] = (b[e], b[e]*r, b[e]*(P[2]/P[0]-r**2)/2)
        assert tuple(c[e]*t for t in mul(jets[e], jets[e])) == P
    assert all(c[1, j] == 1 for j in I[1:]) and c[2, 3] == 1
    return jets, c


def model(s, G, dG):
    b, c = data(s)
    C = prod(c.values())
    B = prod(t[0] for t in b.values())
    Bi = {i: prod(b[e][0] for e in E if i in e) for i in I}
    assert prod(Bi.values()) == B**2
    Q, dQ = {}, {}
    for i, j in E:
        e = (i, j)
        factors = [v for v in E if v == e or (i not in v and j not in v)]
        Q[e] = c[e]*prod(b[v][0] for v in factors)
        dQ[e] = Q[e]*sum(b[v][1]/b[v][0] for v in factors)
        assert Q[e] == B*c[e]*b[e][0]**2/(Bi[i]*Bi[j])
        Q[j, i], dQ[j, i] = -Q[e], -dQ[e]

    kappa, x, dx, uv = {}, {}, {}, {}
    for i in I:
        j, k, l, n = (v for v in I if v != i)
        U = mul(b[j, k], b[l, n])
        V = mul(b[j, l], b[k, n])
        Z = mul(b[j, n], b[k, l])
        beta, gamma, theta = c[j, k]*c[l, n], c[j, l]*c[k, n], c[j, n]*c[k, l]
        assert all(beta*t-gamma*r+theta*v == 0
                   for t, r, v in zip(mul(U, U), mul(V, V), mul(Z, Z)))
        assert U[0]*V[0]*Z[0] == B/Bi[i]
        kappa[i] = prod(c[i, r] if i < r else -c[r, i] for r in I if r != i)
        assert prod(c[e] for e in E if i not in e) == (-1)**(i-1)*C/kappa[i]
        # Evaluate (7) and its derivative using actual second Taylor data.
        scale = (-1)**(i-1)*kappa[i]*beta*gamma/Z[0]
        w = scale*(U[1]*V[0]-U[0]*V[1])
        dw = scale*2*(U[2]*V[0]-U[0]*V[2])-w*Z[1]/Z[0]
        assert w
        x[i] = w/G
        dx[i] = (dw-dG*x[i])/G
        uv[i] = (beta*U[0]**2, gamma*V[0]**2)
    for i, j, k in combinations(I, 3):
        assert Q[i, j]*x[k] == Q[i, k]*x[j]-Q[j, k]*x[i]
        assert sum(dQ[u, v]*x[r]+Q[u, v]*dx[r]
                   for u, v, r in ((i, j, k), (j, k, i), (k, i, j))) == 0

    # Vary the pivot and the freely chosen value and slope of its z entry.
    p = I[s % 5]
    z, dz = {p: F(s-3, s+1)}, {p: F(s+1, 2-s*3)}
    for j in I:
        if j != p:
            z[j] = (z[p]*x[j]-Q[p, j])/x[p]
            dz[j] = (dz[p]*x[j]+z[p]*dx[j]-dQ[p, j]-z[j]*dx[p])/x[p]
    f = {i: -z[i]/x[i] for i in I}
    df = {i: -(dz[i]+f[i]*dx[i])/x[i] for i in I}
    L = {}
    for i, j in E:
        assert z[i]*x[j]-z[j]*x[i] == Q[i, j] == x[i]*x[j]*(f[j]-f[i])
        value = (df[i]-df[j])/(f[i]-f[j])
        assert value == dQ[i, j]/Q[i, j]-dx[i]/x[i]-dx[j]/x[j]
        L[i, j] = L[j, i] = value

    X = prod(x.values())
    a = 2*G*X/(C*B)
    cubics = []
    for i in I:
        rows = [r for r in I if r != i]
        j, k, l, n = rows
        vand = [[1, f[r], f[r]**2, f[r]**3] for r in rows]
        M = prod(f[v]-f[u] for u, v in combinations(rows, 2))
        assert M == det(vand)
        N = det([[1, f[r], f[r]**2, df[r]] for r in rows])
        A1 = (f[k]-f[j])*(f[n]-f[l])
        A2 = (f[l]-f[j])*(f[n]-f[k])
        assert (A1, A2) == tuple(t*Bi[i]*x[i]/X for t in uv[i])
        assert N == A1*A2*(L[j, k]+L[l, n]-L[j, l]-L[k, n])
        row_scale = (-1)**(i-1)*Bi[i]*x[i]**3/kappa[i]
        assert N == 2*G*B*row_scale/X**2
        assert M == C*B**2*row_scale/X**3
        assert N/M == a
        # Cramer's rule, separately for each of the five four-node sets.
        coefs = []
        for col in range(4):
            repl = [v[:col]+[df[r]]+v[col+1:] for r, v in zip(rows, vand)]
            coefs.append(det(repl)/M)
        assert coefs[3] == a
        assert all(sum(coefs[k]*f[r]**k for k in range(4)) == df[r] for r in I)
        cubics.append(tuple(coefs))
    assert len(set(cubics)) == 1
    _, lam, quadratic, _ = cubics[0]
    for i, j in E:
        assert L[i, j] == (a*(f[i]**2+f[i]*f[j]+f[j]**2)
                           + quadratic*(f[i]+f[j])+lam)
    for i, j, k in permutations(I, 3):
        assert (L[i, j]-L[j, k])/(f[i]-f[k]) == a*(f[i]+f[j]+f[k])+quadratic
    for i, j, k, l in permutations(I, 4):
        assert L[i, j]+L[k, l]-L[i, l]-L[k, j] == a*(f[i]-f[k])*(f[j]-f[l])


if __name__ == "__main__":
    for s in range(1, 21):
        model(s, F(1), F(0))
        model(s, F((-1)**s*(s+1), 2*s+1), F(s+2, s+4))
    print("20 regular second-order jets, each with G=1 and a varying nonzero G.")
    print("40 models, 200 signed Wronskian rows, 400 differentiated plane triples.")
    print("200 determinant pairs N_i,M_i, 200 cubic interpolants, 1000 node checks.")
    print("Logarithmic identities: 400 pairs, 2400 ordered triples, 4800 ordered quadruples.")
    print("Taylor data at regular points only. No global input is asserted.")
