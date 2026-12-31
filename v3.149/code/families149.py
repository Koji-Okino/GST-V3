"""Two residual one-parameter families in the singleton calculation."""

from flint import fmpz_mpoly_ctx, fmpz_poly as Z
from projection148 import gradient, discriminant, content, exact
import limit
from flint import fmpq, fmpq_mat

zero = Z([])
one = Z([1])


def clean(g):
    assert g
    while (a := g.gcd(forbidden)).degree() > 0:
        g = exact(g, a)
    return g // g.content()


def minors(matrix):
    # Bareiss elimination with full pivoting when the current column is zero.
    # The last column contains full minors extending one fixed submatrix.
    rows = [list(r) for r in matrix]
    cols = len(rows[0])
    den, history, order = one, [], list(range(cols))
    # Record the exact row subset used for the extending minors.
    pool = list(range(len(rows)))
    selected = []
    for i in range(cols - 1):
        j, h = next((j, h) for h in range(cols - i) for j, r in enumerate(rows) if r[h])
        if h:
            for r in rows + history:
                pos = len(r) - (cols - i)
                r[pos], r[pos + h] = r[pos + h], r[pos]
            order[i], order[i + h] = order[i + h], order[i]
        selected.append(pool.pop(j))
        R = rows.pop(j)
        history.append(R)
        rows = [
            [exact(z * R[0] - t * r[0], den) for t, z in zip(R[1:], r[1:], strict=True)]
            for r in rows
        ]
        den = R[0]
    g = content([r[0] for r in rows])
    if g:
        return clean(g), selected
    # The full minors vanish identically. Form signed cofactors of the chosen rows.
    v = [den]
    for r in history[::-1]:
        v.insert(0, exact(-sum(x * y for x, y in zip(r[1:], v, strict=True)), r[0]))
    v = [v[order.index(i)] for i in range(cols)]
    assert all(not sum(x * y for x, y in zip(v, r, strict=True)) for r in matrix)
    c = content(v)
    assert clean(c).degree() == 0
    return None, [exact(x, c) for x in v]


# Polynomials in x,t. Each quadratic congruence gives two rows.
def rows(q, idx):
    global forbidden
    ring = fmpz_mpoly_ctx.get(("x", "t"))
    x, t = ring.gens()
    D, a, b = (
        (3 + t * 0, 3 * t, 2 * t)
        if idx == 1
        else (5 * t - 1, t * (6 * t - 1), 4 * t * t)
    )
    P, Q, R, S = x, x - D, x - a, x - b
    U, V = P * R + Q * S, Q * R + P * S
    A, B, C = Q * R * U, P * R * V, P * Q * (R**2 - S**2)

    def line(f):
        assert f.degrees()[0] <= 0
        return Z([f[0, j] for j in range(f.degrees()[1] + 1)])

    def part(f, i):
        return line(
            ring.from_dict({(0, j): val for (k, j), val in f.terms() if k == i})
        )

    forbidden = line(D * a * b * (a - D) * (b - D) * (a - b))
    for r in [x, Q, R, S]:
        for g in (U, V):
            forbidden *= line(g.resultant(r, 0))
    forbidden *= line(U.resultant(V, 0))

    def norm(z, h):
        return (
            [x**j for j in range(10)]
            + [-h * z * x**j for j in range(6)]
            + [h * z * z * x**j for j in range(2)]
        )

    def tr(z, s):
        return (
            [0 * x] * 10 + [x**j for j in range(6)] + [-s * z * x**j for j in range(2)]
        )

    out = []

    def take(row, g):
        if g is None:
            out.append([part(r, 5) for r in row])
            return
        deg = g.degrees()[0]
        m = [(r * 2**12) % g for r in row]
        assert all(r.degrees()[0] < deg for r in m)
        for j in range(deg):
            out.append([part(r, j) for r in m])

    for (s,), r, z in zip(q[:5], [x, Q, R, S, None], [A, B, C, A, A]):
        if r is None:
            assert s == "01"
            out.append([zero] * 9 + [one] + [zero] * 8)
        else:
            take(norm(z, int(s[0])), r)
        if len(s) == 2:
            take(tr(z, sum(map(int, s))), r)
        if s == "00":
            take([f.derivative(0) for f in norm(z, 0)], r)
    assert q[5] == ("01", "01")
    take(norm(B, 0), U)
    take(tr(B, 1), U)
    if idx == 1:
        take(norm(A, 0), V)
        take(tr(A, 1), V)
    else:
        assert q[6] == ("01", "1") and not V.compose(t * D, t)
        take(norm(A, 1), V)
        take(tr(A, 1), x - t * D)
    assert len(out) == 18
    return out


def family(q, idx):
    m = rows(q, idx)
    g, w = minors(m)
    assert g is None
    B = discriminant(w)
    c = content(B)
    assert clean(c).degree() == 0
    grad = gradient([exact(x, c) for x in B])
    f, chosen = minors(grad)
    if idx == 1:
        assert f.degree() == 0
    else:
        assert f == Z([-1, 3]) ** 2
        t = fmpq(1, 3)

        def at(z):
            return sum((b * t**i for i, b in enumerate(z.coeffs())), fmpq(0))

        rows_at_t = [[at(z) for z in row] for row in grad]
        assert (
            len(chosen) == 11 and fmpq_mat([rows_at_t[j] for j in chosen]).rank() == 10
        )
        assert fmpq_mat(rows_at_t).rank() == 12
    return f.degree()
