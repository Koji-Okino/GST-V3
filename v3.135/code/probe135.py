"""Independent specialization at tw = 97. Only the Python standard library and limit.py.

Evaluate each relation at z = -1, 1 and seven R values. Recover the
determinant by removing the evaluation determinants. No integer coefficient
tables or polynomial factorization routines are used.
"""

import limit
from math import isqrt, prod

p = 1_000_003


def inv(a):
    return pow(a, -1, p)


def determinant(rows):
    a = [list(r) for r in rows]
    n = len(a)
    assert n == 14 and all(len(r) == n for r in a)
    det = 1
    for j in range(n):
        k = next((i for i in range(j, n) if a[i][j]), None)
        if k is None:
            return 0
        if k != j:
            a[j], a[k] = a[k], a[j]
            det = -det
        det = det * a[j][j] % p
        c = inv(a[j][j])
        for i in range(j + 1, n):
            b = a[i][j] * c % p
            for k in range(j + 1, n):
                a[i][k] = (a[i][k] - b * a[j][k]) % p
    return det


def columns(t, w, R, P, Q):
    T, W = t - 1, w - 1
    J, K = T * T, W * W
    D = (P + R * Q) % p

    def values(z):
        S = (Q + P * z) % p
        C = P * Q * (2 - t + (2 - w) * z) % p
        U = (C - P * S + t * T * D) % p
        V = (C - Q * S + w * W * z * D) % p
        a = (U + J * ((1 + t) * D - C)) % p
        b = (V + K * ((1 + w) * z * D - C)) % p
        F = a * a - 4 * t * t * D * J * U
        G = b * b - 4 * w * w * D * K * z * V
        H = K * z * R * U - J * V
        L = K * z * (2 * U - w * a) + J * (2 * V - t * b)
        L += J * K * (2 * (t + w) * z * D - S * (P + Q * z))
        return tuple(v % p for v in (F, G, H, L))

    zero, minus, plus = map(values, (0, -1, 1))
    second = tuple((m + a - 2 * b) * inv(2) % p for m, a, b in zip(minus, plus, zero))
    F, G, H, L = range(4)
    for z, vals in ((-1, minus), (1, plus)):

        def base(x, y):
            # B_0 = (X(0) Y(z) - Y(0) X(z))/z at z = +/-1.
            return z * (zero[x] * vals[y] - zero[y] * vals[x])

        def top(x, y):
            return vals[x] * second[y] - vals[y] * second[x]

        column = []
        for entry, den, count in (
            (base(H, L), Q * J * K, 3),
            (top(H, L), P * J * K, 3),
            (base(F, H), J, 1),
            (top(F, H), T * P, 1),
            (base(F, L), J, 1),
            (top(F, L), T * P, 2),
            (base(G, H), W * Q, 1),
            (base(G, L), W * Q, 2),
        ):
            value = entry * inv(den) % p
            for _ in range(count):
                column.append(value)
                value = value * R % p
        yield column


def quotient(t, w):
    t, w = t % p, w % p
    s, d = (t + w) % p, t * w % p
    q = d - 2
    nodes, neg, pos = [], [], []
    for R in range(1, 10):
        P, Q = (R - t * q) % p, (1 - R * w * q) % p
        if not P * Q:
            continue
        u, v = columns(t, w, R, P, Q)
        nodes.append(R)
        neg.append(u)
        pos.append(v)
        if len(nodes) == 7:
            break
    # The evaluation matrix has blocks [V, V] and [-V, V].
    vand = prod(b - a for b in nodes for a in nodes if a < b)
    det = determinant(zip(*(neg + pos))) * inv(2**7 * vand**2) % p
    phi = -q * (s**3 - 3 * d * s - 4 * s * s + 8 * d + 4 * s) - 2 * (d - 2 * s + 4)
    den = d**2 * (t - 1) ** 16 * (w - 1) ** 13 * (d - 1) ** 18
    den *= q**2 * (d * d - 3 * d + 1) ** 14 * phi**2
    return det * inv(den) % p


# Polynomial arithmetic over F_p in ascending degree. The zero polynomial is [].
def trim(a):
    while a and not a[-1]:
        a.pop()
    return a


def mul(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] += x * y
    return trim([v % p for v in c])


def remainder(a, b):
    r = a[:]
    c = inv(b[-1])
    while len(r) >= len(b):
        shift = len(r) - len(b)
        q = r[-1] * c % p
        for j, v in enumerate(b):
            r[j + shift] = (r[j + shift] - q * v) % p
        trim(r)
    return r


def frobenius(a, modulus):
    out = [1]
    for bit in bin(p)[2:]:
        out = remainder(mul(out, out), modulus)
        if bit == "1":
            out = remainder(mul(out, a), modulus)
    return out


def evaluate(a, x):
    y = 0
    for v in reversed(a):
        y = (x * y + v) % p
    return y


def recover():
    # The symmetric quotient has s-degree at most 60 even using just
    # bidegree (61,56) of B. Use 61 nodes, then six further checks.
    a, basis = [0] * 61, [1]
    seen = set()
    for t in range(3, 70):
        w = 97 * inv(t) % p
        x = (t + w) % p
        assert x not in seen
        seen.add(x)
        y = (quotient(t, w) - quotient(w, t)) * inv(t - w) % p
        if len(seen) <= 61:
            c = (y - evaluate(a, x)) * inv(evaluate(basis, x)) % p
            for j, v in enumerate(basis):
                a[j] = (a[j] + c * v) % p
            basis = mul(basis, [-x, 1])
        else:
            assert evaluate(a, x) == y
    return trim(a)


def main():
    assert all(p % i for i in range(2, isqrt(p) + 1))
    for t, w, expected in (
        (-5, -11, 394473),
        (166, 160, 957203),
        (17, -9, 347119),
        (6, 67, 160112),
    ):
        value = quotient(t, w)
        assert value == expected
        print(f"B({t},{w}) mod {p} = {value}")
    f = recover()
    assert len(f) == 36 and f[-1] == 784226
    print("Product 97, 61 interpolation nodes and 6 extra nodes.")
    print("Degree 35, leading coefficient 784226 before primitive normalization.")
    g = [0, 1]
    for i in range(1, 36):
        g = frobenius(g, f)
        if i in (5, 7):
            a, b = f, g + [0] * max(0, 2 - len(g))
            b[1] = (b[1] - 1) % p
            trim(b)
            while b:
                a, b = b, remainder(a, b)
            assert len(a) == 1
    assert g == [0, 1]
    print("Frobenius gcds at 5 and 7 are constant. Power 35 fixes s. Irreducible.")


if __name__ == "__main__":
    main()
