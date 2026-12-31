"""Check the p-integral coefficients and the reductions in (19)-(20).

Use only the saved scalar data, the reduced endpoint table and the rows of
(25)-(26) with retained roots.  Compute inverses by solving multiplication
matrices, and compose the two truncated series by Horner evaluation.
"""
import limit
import json
from functools import lru_cache
from math import comb
from pathlib import Path

from flint import fmpq, fmpq_mat, fmpq_poly, nmod_mat, nmod_poly

P = 998244353
DATA = Path(__file__).resolve().parents[1] / "data"
Z = fmpq_poly([0, 1])
z = nmod_poly([0, 1], P)
INF = 'inf'
# a, b, s, A, B, m, n, counts discarded in successive steps
ROWS = [
    (0, 0, 0, 1, 1, 63, 63, [0, 10]),
    (0, 0, 0, 1, 2, 66, 66, [0, 3]),
    (0, 0, -1, 1, 2, 67, 67, [4]),
    (0, 0, 1, 10, 13, 759, 759, [0]*6 + [10]),
    (0, 0, 1, 3, 4, 231, 231, [0, 0, 6]),
    (0, 0, 1, 2, 3, 163, 163, [0, 0, 8]),
    (0, 0, 1, 3, 5, 254, 254, [0, 0, 0, 6]),
    (0, 0, 1, 4, 7, 343, 343, [0, 0, 4]),
    (0, 0, 1, 1, 2, 88, 88, [4]),
    (0, 0, 1, 2, 5, 181, 181, [2]),
    (0, 0, 1, 1, 3, 92, 92, [2]),
    (INF, INF, 0, 1, 2, 60, 58, [1]),
    (-1, INF, 0, 2, 1, 64, 66, [24]),
    (-1, INF, 0, 1, 3, 56, 57, [1]),
    (1, INF, 0, 1, 1, 61, 62, [5, 1]),
    (INF, '1/3', 0, 1, 1, 3, 3, [1]),
    (1, 1, 0, 1, 1, 12, 12, [0, 1]),
]


def reduce_poly(f):
    """Reject any nonintegral coefficient before reducing."""
    d = int(f.denom())
    assert d % P
    return nmod_poly([int(c) % P for c in f.numer().coeffs()], P) * pow(d, -1, P)


def read_layers():
    records = json.loads((DATA / 'layers143.json').read_bytes())
    table = {}
    total = nonzero = fractional = 0
    denominators = []
    for job, low, high, count, rows in records:
        if not high:
            assert not rows
            continue
        key = tuple(job[:6])
        assert key not in table and len(rows) == job[6]
        table[key] = []
        for row in rows:
            values = [fmpq(c) for c in row]
            for c in values:
                assert int(c.q) % P
                total += 1
                nonzero += int(bool(c))
                fractional += int(c.q != 1)
                if c.q != 1:
                    denominators.append(int(c.q))
            table[key].append(fmpq_poly(values))
    assert len(records) == 33 and len(table) == 23 and sum(map(len, table.values())) == 44
    assert (total, nonzero, fractional) == (1338, 484, 8)
    powers = [217, 220, 222, 224, 227, 229, 229, 230]
    assert sorted(denominators) == [3**k for k in powers]
    print('Saved layers: 23 expansions, 44 polynomials, 1338 coefficients, 484 nonzero.')
    print('All saved denominators are units modulo 998244353 (8 noninteger coefficients).')
    print('The eight denominators are powers of 3 with exponents', *powers)
    return table


def exchange(table, a, b, s, A, B, n, d):
    # In a sheared chart substitute (s*x+w, -s*w) in a monomial x^i w^j.
    # Otherwise the two slots and the weights are simply reversed.
    source = table[(a, b, s, A, B, n) if s else (b, a, 0, B, A, n)]
    assert len(source) == d
    result = [0*Z for _ in range(d)]
    for k, layer in enumerate(source):
        for j, c in enumerate(layer.coeffs()):
            if not c:
                continue
            if s:
                assert B > A and a == b == 0
                i, rem = divmod(n + k - j*B, A)
                assert i >= 0 and not rem
                for r in range(min(i, (d-1-k)//(B-A)) + 1):
                    result[k+r*(B-A)][j+r] += c*comb(i, r)*s**(i-r)*(-s)**j
            else:
                i, rem = divmod(n + k - j*A, B)
                assert i >= 0 and not rem
                result[k][i] = c
    return result


@lru_cache(None)
def chart(a, degree):
    # Coefficients of the powers of (a+x), (1+x)/3, or the reverse chart.
    if a == INF:
        return nmod_mat([[int(i+j == degree) for i in range(degree+1)] for j in range(95)], P)
    u, v = (1, 3) if a == '1/3' else (a, 1)
    return nmod_mat([[comb(i, j)*pow(u, i-j, P)*pow(v, -i, P) % P if i >= j else 0
                      for i in range(degree+1)] for j in range(95)], P)


def residue_layers(mat, s, A, B, m, d):
    assert (m+d)//min(A, B) < 95
    out = [0*z for _ in range(d+1)]
    for e in range((m+d)//min(A, B)+1):
        form = nmod_poly([int(mat[e-j, j]) for j in range(e+1)], P)
        if s:
            form = form(z+s)
        for j, c in enumerate(form.coeffs()):
            k = A*(e-j) + B*j - m
            if k < 0:
                assert not c
            elif k <= d:
                out[k][j] = c
    return out


def remove(g, variable, ordinary):
    assert g
    for a in ([0, 1, -1] if ordinary else [0]):
        while g(a) == 0:
            g, remainder = divmod(g, variable-a)
            assert not remainder
    return g


def inverse(derivative, H):
    d = H.degree()
    columns = [(derivative * Z**j % H) for j in range(d)]
    mat = fmpq_mat([[col[i] for col in columns] for i in range(d)])
    det = mat.det()
    assert int(det.p) % P and int(det.q) % P
    coeff = mat.solve(fmpq_mat([[int(i == 0)] for i in range(d)]))
    inv = fmpq_poly([coeff[i, 0] for i in range(d)])
    assert derivative*inv % H == 1
    return inv


def evaluate(layers, series, mod):
    """Compose up to len(series)-1 in the quotient by mod."""
    n = len(series)
    out = [0*mod for _ in range(n)]
    for k in range(n):
        value = [0*mod for _ in range(n-k)]
        for c in reversed(layers[k].coeffs()):
            for j in reversed(range(n-k)):
                value[j] = sum((value[j-i]*series[i] for i in range(j+1)), 0*mod) % mod
            value[0] += c
        for j, term in enumerate(value):
            out[k+j] = (out[k+j]+term) % mod
    return out


def correction(first, second, series, inv, modulus):
    series = series + [0*modulus]
    pre = evaluate(first, series, modulus)
    assert not any(pre[:-1])
    series[-1] = -pre[-1]*inv % modulus
    assert not any(evaluate(first, series, modulus))
    obs = evaluate(second, series, modulus)
    assert not any(obs[:-1])
    return series, pre[-1], obs[-1]


def check_row(f, g, F, G, ordinary, expected):
    d = len(expected)
    assert list(map(reduce_poly, f)) == F[:d] and list(map(reduce_poly, g)) == G[:d]
    H = remove(f[0].gcd(g[0]), Z, ordinary)
    h = remove(F[0].gcd(G[0]), z, ordinary)
    assert h.degree() == sum(expected) and h.gcd(h.derivative()) == 1
    if h.gcd(F[0].derivative()) != 1:
        f, g, F, G = g, f, G, F
    series = [Z]
    for k, discard in enumerate(expected, 1):
        assert H.leading_coefficient() == 1 and reduce_poly(H) == h
        inv = inverse(f[0].derivative(), H)
        u, uinv, _ = F[0].derivative().xgcd(h)
        assert u == 1 and reduce_poly(inv) == uinv % h
        bar, before, obs = correction(F, G, list(map(reduce_poly, series)), uinv, h)
        new = h.gcd(obs)
        assert h.degree() - new.degree() == discard
        if k == d:
            # The last layers occur only in the reduced table. The exact inverse
            # above is integral, so the final residue obstruction suffices.
            assert new == 1
        else:
            series, exact_before, exact_obs = correction(f, g, series, inv, H)
            assert reduce_poly(exact_before) == before and reduce_poly(exact_obs) == obs
            assert list(map(reduce_poly, series)) == bar
            H, h = H.gcd(exact_obs), new
            assert h.degree() > 0 and reduce_poly(H) == h
            series = [term % H for term in series]


def main():
    table = read_layers()
    coeff = nmod_mat(json.loads((DATA / 'F139.json').read_bytes()), P)
    used = set()
    for a, b, s, A, B, m, n, counts in ROWS:
        d = len(counts)
        f = table[a, b, s, A, B, m]
        used.add((a, b, s, A, B, m))
        if not s:
            used.add((b, a, s, B, A, n))
        g = exchange(table, a, b, s, A, B, n, d)
        X = chart(a, 322)*coeff*chart(b, 326).transpose()
        Y = chart(a, 326)*coeff.transpose()*chart(b, 322).transpose()
        F = residue_layers(X, s, A, B, m, d)
        G = residue_layers(Y, s, A, B, n, d)
        check_row(f, g, F, G, a == b == s == 0 and A == B, counts)
    assert used == set(table)
    assert len(ROWS) == 17 and sum(len(row[-1]) for row in ROWS) == 36
    print('17 rows, 36 exact derivative inverses, 19 exact intermediate steps.')
    print('All gcd reductions agree. All 17 final gcds equal one in the residue field.')


if __name__ == '__main__':
    main()
