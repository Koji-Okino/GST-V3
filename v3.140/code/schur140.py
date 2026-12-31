"""Additional rational verification of the lower bounds in (52).
Directly implements GST v3.137 (23)--(34), v3.140 (39),(53),(54).
Schur complement over Q[[t]] computes valuations through order h.
"""

from itertools import combinations, permutations
from math import prod
import limit
from flint import fmpz_mpoly_ctx, fmpq_mat, fmpz_mat

R = fmpz_mpoly_ctx.get(("xi", "r", "u", "v", "X", "Y"))
t, r, u, v, X, Y = R.gens()
INF = "infinity"


def coeff(f, i, d):
    return R.from_dict(
        {e[:i] + (0,) + e[i + 1 :]: c for e, c in f.terms() if e[i] == d}
    )


def det(M):
    n = len(M)
    return sum(
        (-1) ** sum(p[i] > p[j] for i, j in combinations(range(n), 2))
        * prod(M[i][p[i]] for i in range(n))
        for p in permutations(range(n))
    )


def base():
    # Reconstruct 26 polynomials, using the fixed divisors of v3.137 (31)-(32).
    # The operator / on fmpz_mpoly requires an exact quotient.
    x, y = 4 + (2 * u - 1) * X, 4 + (2 * v - 1) * Y
    p, q = 2 * u + 1 + (1 + u**2) * X, 2 * v + 1 + (1 + v**2) * Y
    K = t - 1
    a0, b0 = r * u * p, 1 - r * v * q
    A, B, W, V = t - a0, t - b0, r * u**2 * x - t, K + r * v**2 * y
    I, L = t * K + r * ((1 - t) * x + t * q), t * K + r * ((1 - t) * p + t * y)
    N, O = (K * r * u * x, t * (a0 - 1), t * K), (-K * b0, t * r * v * y, t * K)
    rho = [(L * w * W + 2 * A * B * K * n) % I for n, w in zip(N, O)]
    eta = [(I * n * V - 2 * A * B * t * w) % L for n, w in zip(N, O)]
    R0 = [f.subs({"xi": 0}) / (r**2 * x) for f in rho]
    S = [f.subs({"xi": 1}) / (r**2 * y) for f in eta]
    D = [q * j - f.subs({"xi": 1}) / r**2 for j, f in zip(R0, rho)]
    E = [p * j - f.subs({"xi": 0}) / r**2 for j, f in zip(S, eta)]
    C = [
        2 * (r * u * x + b0),
        2 * (a0 - 1 - r * v * y),
        r * ((1 + u**2) * x - q) - 2 * b0,
    ]
    F = [
        (x + p) * (u * x + (1 - 2 * u) * p) * z
        - (u + 1) * ((u + 1) * x + (1 - 3 * u) * p) * (e - p * s)
        for z, e, s in zip(R0, E, S)
    ]
    T = [(2 * z + coeff(F[-1], 1, 0) * c) / r for z, c in zip(F, C)]
    M = [[coeff(f, 1, k) for k in (0, 1) for f in row] for row in (D, E, C, T)]
    P = (L**2 * W + A**2 * I * K) / (r * t)
    Q = (I**2 * V - B**2 * L * t) / (r * K)
    a, b, c, d = [z.subs({"xi": i}) / r for z in (P - Q, Q) for i in (0, 1)]
    h, j = coeff(P - Q, 0, 2), coeff(Q, 0, 2)
    H = det([D, E, C])
    l = 5 + p + q - 2 * x - 2 * y
    Z = h * (j + l) - l * r * (b - a)
    FF = h * (a * d - b * c) - l * a * b
    G, J = a * Z - h**2 * c, b * (Z + l * h) - h**2 * d
    th = coeff(h, 1, 1) * FF - coeff(b, 1, 1) * G + coeff(a, 1, 1) * J
    yield from (coeff(th, 1, i) for i in range(3))
    for f, i, scale in ((J, 1, 5), (J, 2, 5), (H, 1, 1)):
        yield (
            coeff(G, 1, 0) * coeff(f, 1, i) - coeff(f, 1, 0) * coeff(G, 1, i)
        ) / scale
    for cs, dv in [
        ("0123", 2 * u * v * x),
        ("0124", 2 * u * v * y),
        ("0134", 4 * u**2 * v**2 * x * y),
        ("0235", u * x * q),
        ("1245", v * y * p),
        ("0125", 1),
        ("0135", 2 * u * v * x),
        ("0145", 2 * u * v * y),
        ("0234", 2 * u**2 * v * x),
        ("1234", 2 * u * v**2 * y),
    ]:
        g = det([[row[int(i)] for i in cs] for row in M]) / dv
        yield g
        yield g.compose(t, r, v, u, Y, X)


def phi(x):
    L6 = 7 * x**6 - 3 * x**5 - 13 * x**4 + 37 * x**3 - 44 * x**2 + 28 * x - 8
    return (
        (x * (x + 1) * (2 * x - 1) * (x**2 + 1) * L6) ** 4
        * x**5
        * (x**2 + 1)
        * (2 * x - 1)
    )


B = (
    phi(u)
    * phi(v)
    * (u - v)
    * ((u**2 - 1) * v - u**2)
    * ((v**2 - 1) * u - v**2)
    * (u**2 - 1)
)


def mod_chart(P, a, b):  # use formal homogeneous reversal in chart, then compose
    du, dv = map(int, P.degrees()[2:4])
    if a == INF or b == INF:
        P = R.from_dict(
            {
                (0, 0, du - k if a == INF else k, dv - l if b == INF else l, i, j): c
                for (_, _, k, l, i, j), c in P.terms()
            }
        )
    return (
        P.compose(
            t,
            r,
            u if a == INF else u + a,
            v if b == INF else v + b,
            u**3 * X - 2 * u - u**2 if a == INF else X,
            v**3 * Y - 2 * v - v**2 if b == INF else Y,
        ),
        du if a == INF else 0,
        dv if b == INF else 0,
    )


def monomials(n):
    return [(i, d - i) for d in range(n + 1) for i in range(d + 1)]


degree9 = {ij: k for k, ij in enumerate(monomials(9))}


def penalty(i):
    return (0, 0, 0, 0, 0, 0, 0, 1, 2, 9)[i]


def chart(PS, a, b, h):
    # At either infinity, account separately for each shifted multiplier
    # and each column factor in (54) before taking the row minimum.
    B0, _, _ = mod_chart(B, a, b)
    d = min(k + l for (_, _, k, l, _, _), c in B0.terms())
    bb = [(int(l), int(c)) for (_, _, k, l, _, _), c in B0.terms() if k + l == d]
    q = 0
    rows = 0
    coeffs = []
    for P in PS:
        g, du, dv = mod_chart(P, a, b)
        deg = max(i + j for (_, _, k, l, i, j), c in P.terms())
        pg = [
            (int(k) - du, int(l) - dv, int(i), int(j), int(c))
            for (_, _, k, l, i, j), c in g.terms()
        ]
        for i, j in monomials(9 - int(deg)):
            terms = []
            for k, l, e, f, z in pg:
                if a == INF:
                    k += 3 * i - penalty(e + i)
                if b == INF:
                    l += 3 * j - penalty(f + j)
                terms.append((k + l, l, degree9[e + i, f + j], z))
            low = min(s[0] for s in terms)
            q += low
            for n, l, col, z in terms:
                if n < low + h:
                    coeffs.append((n - low, rows * 55 + col, l, z))
            rows += 1
    assert rows == 55
    return int(d), bb, q, coeffs


def series(cs, slope, h):
    # Clear negative slope powers by one common nonzero factor.
    denpow = max(0, -min(t[2] for t in cs))
    powers = [slope**j for j in range(max(t[2] for t in cs) + denpow + 1)]
    layers = [[0] * 3025 for i in range(h)]
    for i, pos, k, z in cs:
        layers[i][pos] += powers[k + denpow] * z
    return [fmpq_mat(fmpz_mat(55, 55, layer)) for layer in layers]


def pivots(M):
    echelon, rank = M.rref()
    n = M.ncols()
    cols = [next(j for j in range(n) if echelon[i, j]) for i in range(rank)]
    return cols, [j for j in range(n) if j not in cols]


def block(M, I, J):
    return fmpq_mat([[M[i, j] for j in J] for i in I])


def ord_det(M):
    """One Schur elimination per t-adic layer.
    If A(0) invertible and rank A(0) is the rank of M(0),
    D-C(A^-1 B) has zero constant part. Recurse after dividing by t.
    """
    out = []
    while M:
        J, K = pivots(M[0])
        out.append(len(K))
        if not K or len(M) == 1:
            break
        if not J:
            M = M[1:]
            continue
        I, L = pivots(M[0].transpose())
        assert len(I) == len(J)
        A = [block(f, I, J) for f in M]
        C = [block(f, L, J) for f in M]
        Ainv = A[0].inv()
        X = []
        S = []
        for k, f in enumerate(M):
            b = block(f, I, K)
            for j in range(1, k + 1):
                b -= A[j] * X[k - j]
            X.append(Ainv * b)
            d = block(f, L, K)
            for j in range(k + 1):
                d -= C[j] * X[k - j]
            if not k:
                assert not any(d.entries())
            else:
                S.append(d)
        M = S
    return out


rows = [
    (0, 0, 21, 59, 4, 25, 63),
    (1, 1, 2, 10, 2, 4, 12),
    (INF, INF, 1, 133, 11, 111, 47),
    (INF, 1, 2, 83, 8, 80, 62),
    (1, INF, 3, 83, 8, 78, 61),
    (INF, -1, 5, 98, 9, 55, 49),
    (-1, INF, 6, 98, 8, 53, 48),
    (INF, 0, 9, 63, 8, 50, 5),
    (0, INF, 9, 63, 7, 48, 5),
    (0, 1, 9, 0, 4, 11, 2),
    (1, 0, 10, 0, 4, 11, 1),
]


def main():
    PS = list(base())
    assert len(PS) == 26
    assert all(all(i == j == 0 for (i, j, *_), _ in f.terms()) for f in PS)
    print("a b d q h r m, successive nullities, cumulative line count")
    done = 0
    for a, b, d, q, h, r, m in rows:
        dd, bb, qq, cs = chart(PS, a, b, h)
        assert (dd, qq) == (d, q)
        vals = set()
        for c in range(3, m + 3):
            assert sum(z * c**e for e, z in bb)
            ranks = ord_det(series(cs, c, h))
            assert sum(ranks) == r
            vals.add(tuple(ranks))
            assert m == q + r - 99 * (a == INF) - 97 * (b == INF) - d
            done += 1
        print(a, b, d, q, h, r, m, sorted(vals), done, "lines verified", flush=True)
    assert done == 355


if __name__ == "__main__":
    main()
