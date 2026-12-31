"""Polynomial operations over an arbitrary coefficient ring."""
import limit
from itertools import combinations

def plus(f, g):
    return [(f[i] if i < len(f) else 0) + (g[i] if i < len(g) else 0) for i in range(max(len(f), len(g)))]

def mul(*args):
    r = [1]
    for f in args:
        s = [0] * (len(r) + len(f) - 1)
        for i, m in enumerate(r):
            for j, n in enumerate(f):
                s[i + j] += m * n
        r = s
    return r

def sub(f, g):
    return plus(f, [-c for c in g])

def minor(M, N):
    V = {(): 1}
    for k in range(N):
        W = {}
        for ids in combinations(range(len(M)), k + 1):
            W[ids] = sum(((-1) ** (k - j) * M[i][k] * V[ids[:j] + ids[j + 1:]] for j, i in enumerate(ids)))
        V = W
    return list(V.values())

def rem(f, x, y, z):
    """Remainder scaled by z**(len(f)-2), with z the leading coefficient."""
    a, b = f[-2:]
    r = z
    for k in f[-3::-1]:
        a, b = (k * r - x * b, a * z - y * b)
        r = r * z
    return (a, b)

def inputs(u, v, x, p, q, endpoint=True):
    """Return the four ordered minors (g, unused, f, h) and, if requested, E.
 L and Z below are D times the original L and Z. Lists start with the constant.
 """
    D = 1 + v * v
    Y = (1 + u * u) * x + (1 - 2 * u) * p - (1 - 2 * v) * q
    a = u * p
    b = 1 - v * q
    I = [x, q - x - 1, 1]
    L = [p * D, Y - p * D - D, D]
    A = [-a, 1]
    B = [-b, 1]
    G = [0, 1]
    K = [-1, 1]
    W = [u * u * x, -1]
    Z = [v * v * Y - D, D]
    TX = plus(mul(L, L, W), mul([D * D], A, A, I, K))
    UX = sub(mul(I, I, Z), mul(B, B, L, G))
    assert not TX[0] and (not TX[5]) and (not sum(UX)) and (not UX[5])
    T = TX[1:5]
    U1 = [-sum(UX[:j + 1]) for j in range(4)]
    assert not (T[3] - D*U1[3])
    V = [0] + sub(T, mul([D], U1))[:3]
    F = minor(list(zip(T, U1, V)), 3)
    if not endpoint:
        return F
    A1 = mul([2 * D], A, B, K)
    A2 = mul(L, W)
    B1 = mul(I, Z)
    B2 = mul([-2 * D], A, B, G)
    C1 = mul(B, L)
    C2 = mul([D], A, I)

    def rows(n, o):
        h = plus(mul(A1, n), mul(A2, o))
        k = plus(mul(B1, n), mul(B2, o))
        l = plus(mul(C1, n), mul(C2, o))
        return [*rem(h, *I), *rem(k + [0] * (6 - len(k)), *L), l[0]]
    cols = [rows(n, o) for n, o in [([0, 1], [0]), ([1], [0]), ([0], [0, 1]), ([0], [1]), ([0, 0, 1], [0, 0, 1])]]
    E = minor(list(zip(*cols)), 5)
    return F + E[:1]
