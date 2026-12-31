"""Dense verification of the G-chart certificate by formal series."""
import limit
from fractions import Fraction
from itertools import combinations, combinations_with_replacement as multisets
from math import prod
from dense135 import rows, spaces, sgn, unique
from square136 import indices, data


def dense(w, d):
    letters = w.upper()
    assert letters.count(d) == 1 and d in "FHIJLNO"
    hidden = [c for c in "FHIJLNO" if c not in letters]
    n = len(w) - 1
    k = letters.index("G")
    q = (k + 1) % len(w)
    # Take lifts (1,j), with coordinate X=num/den increasing after
    # each pole. These rational values encode order and signs only.
    num = [sgn(k - q) * (j - q) for j in range(len(w))]
    den = [k - j for j in range(len(w))]
    value = {j: Fraction(num[j], den[j]) for j in range(len(w)) if j != k}
    order = sorted(value, key=value.get)
    assert order[0] == q and value[q] == 0
    case = [1 if c.isupper() else -1 for c in w]
    lead = case[k] * sgn(num[k])
    keys, x1, x2, x3 = spaces(n + len(hidden) + 3, len(hidden))
    zero = 0 * x1[0]
    x = dict(zip(order + hidden, [zero] + x1[:-4], strict=True))
    p = dict(zip(hidden, x2[-len(hidden) - 4 : -4], strict=True))
    gaps = [x[j] - x[i] for i, j in zip(order, order[1:])]
    strict = [list(gaps), [4 * p[c] - x[c] * x[c] for c in hidden], []]
    equal = [[], [], []]

    def put(f, eq=False):
        (equal if eq else strict)[f.weight - 1].append(f.primitive())

    def total(xs):
        return sum(xs, zero)

    contrasts = list(rows())
    assert len(contrasts) == 165
    for v, blocks, e in contrasts:
        b = blocks["G"]
        W = sum((a*y for a,y in zip(v,x1[-4:])),zero)
        visible = [i for i in order if blocks[letters[i]]]
        invisible = [i for i in order if not blocks[letters[i]]
                     for _ in range(2 if letters[i] == d else 1)]
        pairs = [c for c in hidden if not blocks[c]]
        assert e + len(invisible) + 2 * len(pairs) + (0 if b else 1) == 9
        assert visible
        signs = []
        for i in visible:
            divisor = prod(sgn(value[i] - value[j]) for j in invisible)
            signs.append(lead * case[i] * sgn(den[i] * blocks[letters[i]]) * divisor)
        if b:
            signs = [(-1) ** e] + [sgn(b) * a for a in signs] + [1]
            visible = [None] + visible + [None]
        intervals = [
            (visible[j], visible[j + 1])
            for j in range(len(signs) - 1)
            if signs[j] * signs[j + 1] < 0
        ]
        g = len(intervals)
        assert g <= e
        if (b and e > 3 and g < e) or (not b and e > 2 and g < e - 1):
            continue

        # (1-s*y+p*y^2)^(-1) acting on a series by the recursion
        # new_i = old_i + s*new_(i-1) - p*new_(i-2).
        I, J, K = zero, 0 * x2[0], 0 * x3[0]
        for j in invisible + pairs:
            s = x[j]
            P = p.get(j, 0 * x2[0])
            I = I + s
            J = J + s * I - P
            K = K + s * J - P * I
        U = sum((a * y for a, y in zip(v, x2[-4:])), 0 * x2[0])
        V = sum((a * y for a, y in zip(v, x3)), 0 * x3[0])
        if not b:
            # The reversed invisible product has inverse 1 + I t + J t^2 + ...
            top = -1*W
            mid = U - I*W
            low = I*U - V - J*W
            if e == 0:
                put(-1*mid, True)
            if e < 2:
                put(low, True)
            if e in (1,2):
                for i,a in zip(visible,signs):
                    f = x[i]*top + mid
                    put(a*(f if e == 1 else x[i]*f + low))
            s = signs[-1]
            left = total(x[i] for i,j in intervals)
            right = total(x[j] for i,j in intervals)
            if g == e:
                put(s*top)
                assert e <= 1
                if e:
                    put(-s*(mid + left*top))
                    put(s*(mid + right*top))
            elif g == e-1:
                put(s*(mid + (right + x[visible[0]])*top))
                put(s*(mid + (left + x[visible[-1]])*top))
            continue

        a = abs(b)
        z = sgn(b)*W - a*I
        P = sgn(b)*(U - I*W) + a*J
        R = sgn(b)*(V - I*U + J*W) - a*K
        for degree, coeff in enumerate([z, P, R], 1):
            if degree > e:
                put(coeff, True)
        if e in (2, 3):
            for i, s in zip(visible[1:-1], signs[1:-1]):
                poly = a * (x[i] * x[i]) - z * x[i] + P
                put(s * poly if e == 2 else s * (poly * x[i] - R))
        if g != e or e == 0:
            continue
        if e >= 2:
            spread = (e - 1) * (z * z) - (2 * e * a) * P
            put(spread)
            for (_, i), (j, _) in combinations(intervals, 2):
                distance = a * (x[j] - x[i])
                spread = spread - distance * distance
            put(spread)
        for side in (0, 1):
            labels = [ij[side] for ij in intervals]
            if None in labels:
                continue
            ends = [x[i] for i in labels]
            shift = z - a * total(ends)
            put((-1) ** side * shift)
            if e >= 2:
                residual = P
                for f, y in combinations(ends, 2):
                    residual = residual - a * (f * y)
                for f in ends[:-1] if side == 0 else ends[1:]:
                    residual = residual - f * shift
                put(residual)

    S, Q, D = map(unique, strict)
    L, E, F = map(unique, equal)
    D.extend(f * g for f in S for g in Q)
    D.extend((f * g) * h for f, g, h in multisets(S, 3))
    F.extend(f * g for f in L for g in x2)
    F.extend(f * g for f in E for g in x1)
    return keys, unique(D), unique(F)


if __name__ == '__main__':
    r,w,d,pole,cert = data('simple136')
    assert (r,w,d,pole) == (5,'AlGkImBi','L',2)
    keys,S,E = dense(w,d)
    assert len(keys) == 819
    from simple136 import build
    A,B = build(w,d,pole)
    for dense_rows,sparse in [(S,A),(E,B)]:
        for f,g in zip(dense_rows,sparse,strict=True):
            assert {k:t for k,t in zip(keys,f.vector) if t} == g
    counts = indices(cert,len(S),len(E),0)
    total = [0]*len(keys)
    rows = S+E
    for i,t in cert:
        for j,y in enumerate(rows[i].vector):
            total[j] += t*y
    assert not any(total)
    for j,y in enumerate(rows[cert[0][0]].vector):
        total[j] += y
    assert any(total)
    print('All',len(S),'strict tests and',len(E),'equalities match.')
    print('Weights',*counts[:2], 'coordinates',len(keys),'all zero. Unit change detected.')
