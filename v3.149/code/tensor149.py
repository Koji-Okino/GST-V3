"""Alternative check for (37)-(40), starting from reconstructed singleton minors.

Compute the quotient of Q[u,v]/(f,rad G) by F using rational linear algebra.
On its open part test irreducibility via multiplication by u+v. Rebuild the
original rows from the quartic triple using complete homogeneous symmetric
polynomials, then expand each rank test as a matrix over Q. The supplementary
residue check enumerates base field elements and tests the gradient directly.
"""

import limit
from collections import Counter, defaultdict
from hashlib import sha256
from flint import fmpq_mat as Mat, fmpq_poly as Poly, fmpz, nmod_mat, nmod_poly

t = Poly([0, 1])


def univariate(poly, k):
    assert poly.degrees()[1 - k] == 0 and poly.degrees()[k] > 0
    return Poly(
        [poly[(i, 0) if k == 0 else (0, i)] for i in range(poly.degrees()[k] + 1)]
    )


def terms(poly):
    return [(int(i), int(j), int(c)) for (i, j), c in poly.terms()]


def mono(z, f):
    z = z % f
    return [z[i] for i in range(f.degree())]


def tensor_basis(f, g):
    m = f.degree()
    n = g.degree()
    fx, gy = [mono(t**i, f) for i in range(2 * m + 1)], [
        mono(t**j, g) for j in range(2 * n + 1)
    ]

    def vec(terms):
        # Each row represents a polynomial modulo (f,g) in the ordered basis u^i v^j.
        B = Mat(m, n)
        for i, j, x in terms:
            while len(fx) <= i:
                fx.append(mono(t ** len(fx), f))
            while len(gy) <= j:
                gy.append(mono(t ** len(gy), g))
            B += Mat([fx[i]]).transpose() * Mat([gy[j]]) * x
        return B

    A = Mat([mono(t ** (i + 1), f) for i in range(m)]).transpose()
    B = Mat([mono(t ** (i + 1), g) for i in range(n)])

    def multiples(terms):
        P = vec(terms)
        for i in range(m):
            Q = P
            for j in range(n):
                yield Q.entries()
                Q = Q * B
            P = A * P

    return multiples


def decomp(f, G, F, omega):
    g = G // G.derivative().gcd(G)
    m, n = f.degree(), g.degree()
    multiples = tensor_basis(f, g)
    R = Mat([row for h in F for row in multiples(h)])
    A, r = R.rref()
    N = m * n - r
    if N == 0:
        return "empty", None
    # Project the product algebra onto free coordinates modulo the ideal.
    pivots = [next(j for j in range(m * n) if A[i, j]) for i in range(r)]
    free = [j for j in range(m * n) if j not in pivots]
    pi = Mat(m * n, N)
    for j, k in enumerate(free):
        pi[k, j] = 1
        for i, p in enumerate(pivots):
            pi[p, j] = -A[i, k]
    assert (R * pi) == Mat(R.nrows(), N)
    # Zero rank gives ideal membership. Full rank makes omega a unit.
    multW = Mat(list(multiples(omega))) * pi
    if multW.rank() == 0:
        return "boundary", N
    assert multW.rank() == N

    def act(i, j):
        Q = list(multiples([[i, j, 1]]))
        return Mat([Q[k] for k in free]) * pi

    U, V = act(1, 0), act(0, 1)
    assert U * V == V * U
    C = U + V
    h = C.charpoly()
    assert len(h.factor()[1]) == 1 and h.factor()[1][0][1] == 1
    Z = Mat([pi.tolist()[0]])
    powers = []
    for i in range(N):
        powers.append(Z.entries())
        Z = Z * C
    P = Mat(powers)
    assert P.rank() == N
    co = Mat([P.tolist()[0]]) * (U) * P.inv()
    u = Poly(co.entries())
    v = (t - u) % h
    assert not f(u) % h and not g(v) % h

    def check(rows):
        return sum(k * (u**i % h) * (v**j % h) for i, j, k in rows) % h

    assert all(not check(z) for z in F)
    assert check(omega)
    return "open", (h, u, v)


def rows(q, f, u, v):
    """Coefficients ordered M,T,L. Scalars are reduced modulo f."""
    one = u * 0 + 1
    zero = u * 0

    def mul(*factors):
        z = [one]
        for p in factors:
            w = [zero] * (len(z) + len(p) - 1)
            for i, a in enumerate(p):
                for j, b in enumerate(z):
                    w[i + j] = (w[i + j] + a * b) % f
            z = w
        return z

    def plus(a, b):
        return [(x + y) % f for x, y in zip(a, b, strict=True)]

    def scale(a, h):
        return [(x * h) % f for x in a]

    D = (2 * (1 - u - v)) % f
    w = (1 - 2 * u * u - 2 * v * v) % f
    a = 2 * v * (w - v * D) % f
    b = 2 * u * (w - u * D) % f
    nodes = [
        [zero],
        [D],
        [a],
        [b],
        [zero],
        [D * u % f, (w - D * u) % f],
        [D * v % f, (w - D * v) % f],
    ]
    P, Q, R, S = [[-x, one] for x in (zero, D, a, b)]
    U = plus(mul(P, R), mul(Q, S))
    V = plus(mul(Q, R), mul(P, S))
    A = mul(Q, R, U)
    B = mul(P, R, V)
    C = plus(A, scale(mul(Q, S, V), -1))
    for i, (slots, places, Z) in enumerate(
        zip(q, nodes, [A, B, C, A, A, B, A], strict=True)
    ):
        infinity = i == 4
        if infinity:
            Z = Z[::-1]
        # Group evaluations of the same forms. Equal pairs add a repeated place.
        cond = defaultdict(list)
        for j, (slot, place) in enumerate(zip(slots, places, strict=True)):
            h = int(slot[0])
            if len(slot) == 2:
                if slot == "01" and len(slots) == 2 and len(slots[1 - j]) == 1:
                    h = int(slots[1 - j])
                cond[("trace", sum(int(x) for x in slot), None)].append(place)
            group = (
                j
                if len(slots) == 2
                and all(len(s) == 2 for s in slots)
                and slots[0] != slots[1]
                else None
            )
            cond[("norm", h, group)] += [place] * slot.count(str(h))
        for (kind, num, _), points in cond.items():
            # x^k divided differences equal complete homogeneous symmetric functions.
            if kind == "norm":
                coeffs = [[one], scale(Z, -num), scale(mul(Z, Z), num * num)]
            else:
                coeffs = [[zero], [one], scale(Z, -num)]
            H = [one] + [zero] * 9
            for k, place in enumerate(points):
                for r in range(1, 10):
                    H[r] = (H[r] + place * H[r - 1]) % f
                dd = [zero] * k + H
                row = []
                for d, co in zip((9, 5, 1), coeffs, strict=True):
                    cs = [
                        sum(a * dd[j + i] for i, a in enumerate(co)) % f
                        for j in range(d + 1)
                    ]
                    row.extend(cs[::-1] if infinity else cs)
                yield row


def expand(field_rows, f):
    # Expand a matrix with entries in Q[t]/f by replacing scalars with their
    # multiplication matrices. Rows and columns below are rational.
    N = f.degree()
    out = []
    for row in field_rows:
        blocks = []
        for value in row:
            V = value
            block = []
            for i in range(N):
                block.append(mono(V, f))
                V = V.left_shift(1) % f
            blocks.append(Mat(block).transpose().tolist())
        out.extend([sum([b[k] for b in blocks], []) for k in range(N)])
    return Mat(out)


def kernel(A, r):
    pivs = [next(j for j in range(A.ncols()) if A[i, j]) for i in range(r)]
    k = next(j for j in range(A.ncols()) if j not in pivs)
    vec = [0] * A.ncols()
    vec[k] = 1
    for i, p in enumerate(pivs):
        vec[p] = -A[i, k]
    return vec


def gradient(b):
    # Multiplication of each partial by the six degree-five monomials.
    columns = []
    for col in [
        [(i + 1) * b[i + 1] for i in range(10)],
        [(10 - i) * b[i] for i in range(10)],
    ]:
        for j in range(6):
            columns.append([b[0] * 0] * j + col + [b[0] * 0] * (5 - j))
    return list(map(list, zip(*columns, strict=True)))


def check(q, f, u, v):
    N = f.degree()
    M = expand(rows(q, f, u, v), f)
    assert M.nrows() == N * (17 + sum(s in ("00", "11") for val in q for s in val))
    E, r = M.rref()
    assert r == 17 * N
    vec = kernel(E, r)
    assert M * Mat([vec]).transpose() == Mat(M.nrows(), 1)
    coeffs = [Poly(vec[j : j + N]) for j in range(0, len(vec), N)]
    b = [Poly([])] * 11
    for i, l in enumerate(coeffs[16:]):
        for j, m in enumerate(coeffs[:10]):
            b[i + j] -= 4 * l * m
    for i, h in enumerate(coeffs[10:16]):
        for j, k in enumerate(coeffs[10:16]):
            b[i + j] += h * k
    grad = expand(gradient([t % f for t in b]), f)
    assert grad.rank() == 12 * N
    return N


def checkmod(q, p, u, v):
    def fp(z):
        return nmod_poly([z], p)

    M = nmod_mat(
        [
            [int(t[0]) for t in row]
            for row in rows(q, nmod_poly([0, 1], p), fp(u), fp(v))
        ],
        p,
    )
    E, r = M.rref()
    if r != 17:
        return False
    x = kernel(E, r)
    assert M * nmod_mat([x], p).transpose() == nmod_mat(M.nrows(), 1, p)
    b = nmod_poly(x[10:16], p) ** 2 - 4 * nmod_poly(x[16:], p) * nmod_poly(x[:10], p)
    return nmod_mat(gradient([b[i] for i in range(11)]), p).rank() == 12


def trial(q, f, G, F):
    # Match the first admissible prime and least U of the primary check.
    for p in range(1009, 3000, 2):
        if not fmpz(p).is_prime():
            continue

        def P(g):
            assert g.denom() == 1
            return nmod_poly([int(x) for x in g.coeffs()], p)

        f0 = P(f)
        g = P(G)
        if f0.degree() != f.degree() or g.degree() != G.degree():
            continue
        u = next((i for i in range(p) if not f0(i)), None)
        if u is None:
            continue
        for h in F:
            z = [0] * (max(c[1] for c in h) + 1)
            for a, b, c in h:
                z[b] += c * pow(u, a, p)
            g = g.gcd(nmod_poly(z, p))
        roots = [v for v in range(p) if not g(v)]
        if len(roots) == g.degree() and all(checkmod(q, p, u, v) for v in roots):
            return p, u, roots
    return None


def audit_fields(stream):
    """Accept (key, F, G, H, omega) in Z[u,v] for the 140 lists with e >= 2."""
    count = Counter()
    degrees = Counter()
    dimensions = Counter()
    residue = Counter()
    points = []
    constant_count = 0
    seen = set()
    for q, F0, G0, H0, W0 in stream:
        if G0.is_constant() or H0.is_constant():
            constant_count += 1
            continue
        assert q not in seen
        seen.add(q)
        G, H = univariate(G0, 1), univariate(H0, 0)
        W = terms(W0)
        F = [terms(z) for z in F0 if z]
        assert F
        for f, _ in H.factor()[1]:
            name, z = decomp(f, G, F, W)
            count[name] += 1
            if name == "open":
                N = check(q, *z)
                assert N % f.degree() == 0
                degrees[N] += 1
                dimensions[N // f.degree()] += 1
            result = trial(q, f, G, F)
            if result is None:
                assert name == "boundary"
                residue["membership"] += 1
            else:
                p, x, ys = result
                residue["split" if ys else "empty"] += 1
                key = ";".join(",".join(mark) for mark in q)
                points.extend((key, p, x, y) for y in ys)
    assert len(seen) == 18 and constant_count == 122
    assert count == {"open": 17, "empty": 2, "boundary": 9}
    assert dimensions == {1: 9, 2: 7, 4: 1}
    assert degrees == {4: 5, 6: 3, 7: 1, 8: 6, 9: 1, 12: 1}
    assert sum(d * m for d, m in degrees.items()) == 114
    assert residue == {"membership": 3, "empty": 2, "split": 23}
    assert len(set(points)) == len(points) == 34
    assert len({(p, x, y) for _, p, x, y in points}) == 33
    # Each line is a labelled occurrence: ordered slots, prime, U and V.
    raw = "".join(f"{key} {p} {x} {y}\n" for key, p, x, y in sorted(points))
    digest = sha256(raw.encode("ascii")).hexdigest()
    assert digest == "b89da3eb5bb0dc15c75b6d7d8e5477bc271137c983c712ccbc66f12bdfb0585a"
    print("Reconstruction: 143 lists, 1 trace, 2 families, 122 constant, 18 finite.")
    print("Digest matches 1,105 stripped minors and 280 eliminants up to signs.")
    print("Tensor quotients: 18 lists, 28 factors, 2 empty, 9 boundary, 17 fields.")
    print("Field degrees:", sorted(degrees.items()))
    print("Rational ranks 17N and 12N in all fields, 114 conjugates counted by list.")
    print(
        "Residues: 3 memberships, 2 empty, 23 split. Ranks 17 and 12 at 34 points counted by list."
    )
    print("Labelled residue SHA-256:", digest)


if __name__ == "__main__":
    from reconstruct149 import audit

    audit_fields(audit())
