"""Seven projected marks at pair centers. All polynomial divisions are exact."""
import limit
from projection148 import choices
from collections import Counter
from flint import fmpz_poly as Z
from functools import lru_cache
# x denotes k in the paper. z and o denote zero and one.
x, z, o = (Z([0, 1]), Z([]), Z([1]))
r = x * x + 8
s = 8 * x * x + 1
forbid = x * (1 - x * x) * r * s

# Four components in the basis 1,R,S,RS with R^2=r and S^2=s.
def vec(a):
    return (a, z, z, z)

def add(A, B):
    return tuple((a + b for a, b in zip(A, B)))

def neg(A):
    return tuple((-a for a in A))

def scale(A, k):
    return tuple((a * k for a in A))

def mul(A, B):
    a, b, c, d = A
    e, f, g, h = B
    if not b and (not c) and (not d):
        return scale(B, a)
    if not f and (not g) and (not h):
        return scale(A, e)
    return (a * e + r * b * f + s * (c * g + r * d * h), a * f + b * e + s * (c * h + d * g), a * g + c * e + r * (b * h + d * f), a * h + d * e + b * g + c * f)

# Product of the three other conjugates and norm.
def inv(A):
    a, b, c, d = A
    E = a * a + r * b * b - s * (c * c + r * d * d)
    F = 2 * (a * b - s * c * d)
    B, N = (mul((E, -F, z, z), (a, b, -c, -d)), E * E - r * F * F)
    assert mul(A, B) == vec(N)
    return (B, N)

def norm(A):
    return inv(A)[1]

def exact(a, b):
    q, r0 = divmod(a, b)
    assert not r0
    return q

def div(A, invB):
    B, k = invB
    return tuple((exact(a, k) for a in mul(A, B)))

def strip(a):
    assert a
    while (h := a.gcd(forbid)).degree() > 0:
        a = exact(a, h)
    return a
O = vec(o)
Z0 = vec(z)

def basis(X, Y, N, dX):
    m = [O]
    n = [O]
    for i in range(N):
        m.append(mul(m[-1], X))
        n.append(mul(n[-1], Y))
    A = [mul(m[i], n[N - i]) for i in range(N + 1)]
    B = [scale(mul(m[i - 1], n[N - i]), i) if i else Z0 for i in range(N + 1)] if dX else [scale(mul(m[i], n[N - i - 1]), N - i) if N - i else Z0 for i in range(N + 1)]
    return (A, B)

@lru_cache(None)
def at(i, sign):
    R = [(vec(o), (3 * o, o, z, z)), (vec(o), (3 * o, -o, z, z)), (vec(o), (-3 * x, z, o, z)), (vec(o), (-3 * x, z, -o, z)), (vec(z), vec(o)), (vec(o), vec(z))] + [(vec(o), vec(a)) for a in (x - 1, -x - 1, x + 1, 1 - x)]
    X, Y = R[i]
    X2 = mul(X, X)
    Y2 = mul(Y, Y)
    XY = mul(X, Y)
    u = scale(add(add(scale(X2, 1 - x * x), Y2), scale(XY, -6)), x)
    v = add(add(scale(X2, 1 - x * x), neg(Y2)), scale(XY, -6 * x))
    w = scale(XY, 8 * x)

    def conic(a):
        return mul(add(scale(a, 2), w), add(a, w))
    assert conic(u) == scale(conic(v), x * x)
    uv = mul(u, v)
    F = (add(uv, mul(v, w)), add(uv, mul(u, w)), scale(uv, -1))
    q = [(1, 0, 0)] * 2 + [(0, 1, 0)] * 2 + [(1, 1, -1)] * 2 + [(0, 0, 1), (0, 1, 1), (1, 0, 1), (1, 1, 1)]
    t = F[q[i].index(1)]
    assert any(t) and tuple((scale(t, c) for c in q[i])) == F, (i, F)
    if i == 6:
        t = scale(t, sign)
    a, b, c = q[i]
    original = (a, b, sign * c) if a or b else (0, 0, 1)
    assert F[:2] + (scale(F[2], sign),) == tuple((scale(t, j) for j in original))
    return (t, tuple((basis(X, Y, N, i == 4) for N in (9, 5, 1))))

@lru_cache(None)
def rows(i, label, sign):
    t, ((M, M1), (T, T1), (L, L1)) = at(i, sign)
    h = int(label[0])
    b = mul(t, t)

    def eq(U, V, W):
        return U + [neg(mul(t, j)) for j in V] + [mul(b, j) for j in W] if h else U + [Z0] * 8
    out = [eq(M, T, L)]
    if len(label) == 2:
        out.append([Z0] * 10 + T + [scale(mul(t, j), -sum(map(int, label))) for j in L])
        if label[0] == label[1]:
            out.append(eq(M1, T1, L1))
    return out

# Fraction-free elimination. The last column gives the extending minors.
def minors(A):
    den = inv(O)
    n = len(A[0])
    for j in range(n - 1):
        k, l = next(((k, l) for l in range(n - j) for k, p in enumerate(A) if any(p[l])))
        if l:
            for p in A:
                p[0], p[l] = (p[l], p[0])
        p = A.pop(k)
        A = [[div(add(mul(p[0], a), neg(mul(q[0], b))), den) for a, b in zip(q[1:], p[1:])] for q in A]
        den = inv(p[0])
    return [q[0] for q in A]

def residual(A):
    g = z
    for D in minors(A):
        if any(D):
            g = g.gcd(strip(norm(D)))
    return g

def excluded(c, m):
    """Predicate for a surviving v3.148 choice. The verifier below checks every case."""
    return len(c) == 2 and len(m) == 7

def labels(m, h, p):
    sign, = (-q[2] for q in m if q[:2] == (1, 1) and m[q] == 2)
    out = []
    for a, b, c in ((1, 0, 0), (0, 1, 0), (1, 1, -1), (0, 0, 1), (0, 1, 1), (1, 0, 1), (1, 1, 1)):
        q = (a, b, sign * c) if a or b else (0, 0, 1)
        words = [('00', '01', '11')[j] for j in p[q]]
        for i in (0, 1):
            n = h[q].get(i, 0) - sum((w.count(str(i)) for w in words))
            assert n >= 0
            words += [str(i)] * n
        assert len(words) == m[q] == (2 if (a, b, c) in ((1, 0, 0), (0, 1, 0), (1, 1, -1)) else 1)
        out += words
    assert out[4:6] == (['00', '0'] if sign == 1 else ['11', '1'])
    assert sum(map(len, out)) == 17
    return (sign, tuple(out))

def check(sign, words):
    A = [row[:] for i, w in enumerate(words) for row in rows(i, w, sign)]
    assert len(A) == 17 + sum((w in ('00', '11') for w in words))
    assert all((len(row) == 18 for row in A))
    count = len(A)
    assert residual(A).degree() == 0
    return count

def main():
    old, new, counts = (Counter(), Counter(), Counter())
    reflections = set()
    for word, c, m, h, p, status in choices():
        if len(c) != 2:
            continue
        assert len(m) >= 7
        if status == "linear":
            reflections.add((word,c))
        old[word, c] += 1
        if excluded(c, m):
            assert sum(m.values()) == 10 and status == 'free'
            sign, words = labels(m, h, p)
            counts[sign, check(sign, words)] += 1
        else:
            new[word, c] += 1
    assert len(reflections) == 5 and reflections <= set(new)
    assert counts == {(-1,20):2, (-1,21):4, (1,19):1, (1,20):1, (1,21):4}
    assert (len(old), sum(old.values())) == (65, 70)
    assert sum(counts.values()) == 12 and len(new) == 54 and (sum(new.values()) == 58)
    assert sum((old[key] for key in old.keys() - new.keys())) == 12
    print('Constant reduced norm gcds by sign and row count:', sorted(counts.items()))
    print('Pair choices 70 to 58 and centers 65 to 54.')
if __name__ == '__main__':
    main()
