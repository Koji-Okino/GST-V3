"""Reconstruct the two v3.163 examples and certify each seven-factor rank."""

import limit
from functools import reduce
from itertools import combinations
from math import prod

import sympy as sp
from sympy.polys.rings import ring


def lifted(splits, mod, p):
    """Six transverse quadrics for each unit of split weight."""
    from flint import nmod_poly, nmod_mat
    pairs = list(combinations(range(5),2))
    P = [nmod_poly([mod(h.get((j,),0)) if (j,) in h else 0
                    for j in range(h.degree()+1)], p) for h in splits[5:]]
    assert all(h.leading_coefficient()==1 for h in P)
    assert sum(h.degree() for h in P)==18
    vecs = [tuple(int(i in e)-int(4 in e) for i in range(4)) for e in pairs]
    rows = []
    for i,(v,pi) in enumerate(zip(vecs,P)):
        if pi.degree()==0:
            continue
        k = next(k for k in range(4) if v[k])
        cols = []
        for j,(u,pj) in enumerate(zip(vecs,P)):
            z = [v[k]*u[h]-v[h]*u[k] for h in range(4) if h!=k]
            coeff = [a*b for h,a in enumerate(z) for b in z[h:]]
            weight = prod(g for l,g in enumerate(P) if l!=i and l!=j)
            assert i==j or pi.gcd(pj).degree()==0
            for m in range(pj.degree()+1):
                r = (weight*nmod_poly([0]*m+[1],p))%pi
                cols.append([a*int(r[d])%p for a in coeff for d in range(pi.degree())])
        rows.extend(map(list,zip(*cols)))
    assert len(rows)==108 and all(len(row)==28 for row in rows)
    rank = nmod_mat(rows,p).rank()
    assert rank==27
    print("Symmetric system 108 by 28 rank",rank)


def classify(case):
    z = sp.Symbol("z")
    poly = (
        21 * z**3 - 41 * z**2 + 47 * z - 19
        if case == "A"
        else 19 * z**3 - 47 * z**2 + 41 * z - 21
    )
    q = sp.Poly(poly, z, domain=sp.QQ)
    assert q.is_irreducible and q.count_roots() == 1
    (((left, right), count),) = q.intervals(eps=sp.Rational(1, 10**120))
    assert count == 1
    L = sp.QQ.alg_field_from_poly(q)
    R, x = ring("x", L)
    r = L.unit
    t = (3 - r) / (1 - 3 * r)
    A, B = r * r - 1, r * r - 6 * r + 1

    def sign(a):
        p = sp.Poly.from_list(
            [sp.Rational(str(c)) for c in a.to_list()], z, domain=sp.QQ
        )
        assert p and p.eval(left) and not p.count_roots(left, right)
        return 1 if p.eval(left) > 0 else -1

    f, g = [], []
    c = (L.one, -r, -L.one / r)
    d = (-t, -L.one / t, L.one)
    if case == "A":
        k = -(189 * r * r - 246 * r + 261) / 8
        l = (7 * r * r - 2 * r - 1) / 8
        N = x * (x - 1)
        for a, b, h in zip(c, (L.one, -t, -L.one / t), (-r, -L.one / r, L.one)):
            p, u = k * a, l * h
            f.append((b - u) + (p - b) * x)
            g.append(p * (b - u) + u * (p - b) * x)
    else:
        a = 99 * r * r - 90 * r + 65
        assert sign(a - 2) == 1
        s = (a + 2) / (a - 2)
        m = -(57 * r * r - 198 * r + 169) / 144
        for b, h in zip(c, d):
            delta = (b - 2 * m * h) / (2 * b * s)
            f.append(x + delta)
            g.append(m * h * x + b * (2 * delta - 1) / 4)
            assert not (g[-1] - b * (1 - 2 * s * x) * f[-1] / 2) % (
                x * x - L.one / (4 * s)
            )
        N = x * x - L.one / (4 * s)
    assert all(u.gcd(v) == R.one for u, v in zip(f, g))
    X = [f[i - 2] * g[i - 1] - f[i - 1] * g[i - 2] for i in range(3)]
    Z = prod(X)
    S = [a * a * b * h for a, b, h in zip(X, f, g)]
    E = 2 * A * sum(S) + B * Z
    P = B * E + A * A * Z
    C = [2 * A * v + A * sum(S) + B * Z for v in S]
    W = [C[0], C[1].exquo(N), C[2].exquo(N)]
    U, V = f[0] * g[0] * f[2], f[1] * g[1] * g[2]
    assert U.degree() == V.degree() == 3

    def inv(a, m):
        u, _, h = a.gcdex(m)
        assert h == R.one
        return u

    K = (P * V * inv(N * V, U) - P * U * inv(N * U, V)) % (U * V)
    assert K.degree() == 3 and (N * K) ** 2 == P**2 - 64 * A**3 * E * U * V
    H = Z * K
    T = [N * W[1] * W[2], W[0] * W[2], W[0] * W[1]]
    F = [(sum(T) - 2 * v + H) / 2 for v in T] + [H, R.zero]
    assert all(v.degree() == 9 for v in F[:4])
    assert all(F[i] * (F[i] - H) == 2 * A * prod(W) * S[i] for i in range(3))
    Q = (
        5 * H**2
        - 5 * sum(y * y for y in T)
        + 6 * sum(u * v for u, v in combinations(T, 2))
    )
    assert Q == 8 * B * Z * prod(W)
    theta = (A / B) ** 2
    assert 2 * sum(v**2 for v in S) - sum(S) ** 2 == Z**2
    assert 5041 * theta**3 + 940 * theta**2 + 8 * theta - 4 == L.zero
    assert sp.Poly(5041 * z**3 + 940 * z**2 + 8 * z - 4, z).is_irreducible
    assert q.discriminant() == -704512

    def gcd(polys):
        return reduce(lambda a, b: a.gcd(b), polys)

    assert gcd(F) == R.one
    products = [(u - v) * (v - h) * (h - u) for u, v, h in combinations(F, 3)]
    assert all(products) and max(v.degree() for v in products) == 27
    D = gcd(products)
    assert D.degree() == 18 and D.gcd(D.diff(x)) == R.one
    splits = [
        gcd(
            F[i] - F[j]
            for i, j in combinations(range(5), 2)
            if (i in pair) == (j in pair)
        )
        for size in (1, 2)
        for pair in combinations(range(5), size)
    ]
    assert "".join(str(v.degree()) for v in splits) == "000002223221220"
    assert prod(splits) == D
    signs = [sign(v.discriminant()) for v in splits if v.degree() >= 2]
    mask = sum(1 << i for i, h in enumerate(signs) if h < 0)
    assert mask == (8 if case == "A" else 0)
    print(
        "Case", case, "degree 18, simple, mask", mask, "rho", 18 - 2 * mask.bit_count()
    )


    from flint import nmod_mat
    centered = [a-sum(F)/5 for a in F]
    p2 = sum(a**2 for a in centered)
    p4 = sum(a**4 for a in centered)
    ratio = ((30*p4-7*p2**2)/24).exquo(D**2)
    assert ratio.degree()==0 and sign(ratio[(0,)])==1
    v = [(pair,h) for pair,h in zip(combinations(range(5),2),splits[5:]) if h.degree()==2]
    assert len(v)==7
    for p in sp.primerange(101,2000):
        for root in range(p):
            if int(q.eval(root)) % p:
                continue
            def mod(a):
                out = 0
                for c in a.to_list():
                    value = sp.Rational(str(c))
                    out = (root*out+int(value.p)*pow(int(value.q), -1, p)) % p
                return out
            rows = []
            try:
                for pair,h in v:
                    assert h[(2,)]==L.one
                    u,v0 = mod(h.get((1,),L.zero)), mod(h.get((0,),L.zero))
                    rem = [(1,0)]
                    while len(rem)<10:
                        i,j = rem[-1]
                        rem.append((-v0*j % p,(i-u*j) % p))
                    for block in [list(pair),sorted(set(range(5))-set(pair))]:
                        for b in block[1:]:
                            for k in range(2):
                                rows.append([(int(i==block[0])-int(i==b))*r0[k] % p
                                             for i in range(4) for r0 in rem])
            except ValueError:
                continue
            assert len(rows)==42 and all(len(row)==40 for row in rows)
            rank = nmod_mat(rows,p).rank()
            if rank==39:
                print("Positive quartic ratio. 42 by 40 rank", rank, "prime",p,"residue",root)
                lifted(splits, mod, p)
                return
    raise AssertionError("No rank witness")


for name in ("A","B"):
    classify(name)
