"""Simple-pole chart at G, with the finite double root L counted twice.

The 15 variables of weight one are the six free marks, sums of the
five hidden pairs in F,H,J,N,O order, and four degree-eight parameters.
The cubic columns are followed by the equalities with zero-based indices.
"""
import limit
from itertools import combinations, combinations_with_replacement, pairwise
from collections import Counter
from cubic135 import (rows, quadratic, add, mul, sq, scl, sub, unit,
                      normalize, uniq, sgn)
from square136 import indices, data


def start(w, d, k):
    pole = w[k].upper()
    seq = w[k + 1 :] + w[:k].swapcase()
    n = len(seq)
    hidden = [a for a in quadratic if a not in w.upper()]
    assert w == "AlGkImBi" and d == "L" and k == 2
    assert seq == "kImBiaL" and pole == "G"
    m = n + len(hidden)
    cnt = m + 3
    x = [{}] + [unit(i) for i in range(1, cnt + 1)]
    p = {c: unit(30 + i) for i, c in enumerate(hidden)}
    seq2 = seq.upper()
    st = [sub(x[j], x[j - 1]) for j in range(1, n)]
    eq = []
    Q = [sub(scl(4, p[c]), sq(x[n + i])) for i, c in enumerate(hidden)]
    E = []
    D = []
    F = []

    def put(arr, poly):
        arr.append(normalize(poly))

    for v, b, e in rows:
        h = b[pole]
        a = abs(h)
        l = sgn(h)
        VS = [i for i, c in enumerate(seq.upper()) if b[c]]
        IV = [i for i, c in enumerate(seq.upper()) if not b[c]]
        # L is a double root in the finite chart.
        IV.extend(j for j in list(IV) if seq2[j] == d)
        assert VS
        IH = [n + i for i, c in enumerate(hidden) if not b[c]]
        sign = {
            i: sgn(b[seq[i].upper()])
            * (-1) ** (seq[i].islower() + sum(j > i for j in IV) + w[k].isupper())
            for i in VS
        }
        assert len(IV) + 2 * len(IH) == 9 - e - int(not h)
        if h:
            sign = {i: l * v for i, v in sign.items()}
            sign[-1] = (-1) ** e
            sign[n] = 1
        ids = [-1] + VS + [n] if h else VS
        gg = [(i, j) for i, j in pairwise(ids) if sign[i] != sign[j]]
        assert len(gg) <= e
        if h and e > 3 and len(gg) < e:
            continue
        if not h and e > 2 and len(gg) < e - 1:
            continue
        T = add(*(x[j] for j in IV + IH))
        H2 = add(
            *(mul(x[i], x[j]) for i, j in combinations(IV + IH, 2)),
            *(p[hidden[i - n]] for i in IH),
        )
        U = add(*(scl(c, unit(40 + i)) for i, c in enumerate(v[:4])))
        V = add(*(scl(c, unit(50 + i)) for i, c in enumerate(v[:4])))
        W = add(*(scl(c,x[m+i]) for i,c in enumerate(v[:4])))
        if not h:
            # Leading three coefficients in degrees e, e-1, e-2.
            # Here L denotes the leading coefficient, not a split.
            L = scl(-1,W)
            Z = sub(mul(T,W),U)
            P = scl(-1,add(mul(T,Z),V,mul(H2,L)))
            if not e:
                put(E, Z)
            if e < 2:
                put(F,P)
            for i in VS:
                if e == 1:
                    put(Q, scl(sign[i], sub(mul(L,x[i]), Z)))
                if e == 2:
                    value = add(mul(sub(mul(L, x[i]), Z), x[i]), P)
                    put(D, scl(sign[i], value))
            last = sign[VS[-1]]
            if len(gg) == e:
                put(st, scl(last, L))
                assert e <= 1  # In this chart no invisible row with g=e has e>=2.
                for j in (0, 1):
                    S = add(*(x[t[j]] for t in gg))
                    if e:
                        put(Q, scl(last * (-1) ** j, sub(Z, mul(L, S))))
            if len(gg) == e - 1:
                for j, t in [(1, VS[0]), (0, VS[-1])]:
                    put(Q, scl(last, sub(mul(L, add(x[t], *(x[u[j]] for u in gg))), Z)))
            continue
        # z, P and R are the first three residual sums scaled by |h|.
        z = sub(scl(l, W), scl(a, T))
        P = sub(scl(l, U), add(scl(a, H2), mul(T, z)))
        H3 = add(
            *(mul(x[i], x[j], x[t]) for i, j, t in combinations(IV + IH, 3)),
            *(mul(p[hidden[i - n]], sub(T, x[i])) for i in IH),
        )
        R = sub(scl(l, V), add(scl(a, H3), mul(H2, z), mul(T, P)))
        if not e:
            put(eq, z)
        if e < 2:
            put(E, P)
        if e < 3:
            put(F, R)
        if e == 2:
            for i in VS:
                put(Q, scl(sign[i], add(mul(x[i], sub(scl(a, x[i]), z)), P)))
        if e == 3:
            for i in VS:
                put(
                    D,
                    scl(
                        sign[i],
                        sub(mul(x[i], add(mul(x[i], sub(scl(a, x[i]), z)), P)), R),
                    ),
                )
        if len(gg) != e or not e:
            continue
        if e >= 2:
            var = sub(scl(e - 1, sq(z)), scl(2 * e * a, P))
            put(Q, var)
            put(
                Q,
                sub(
                    var,
                    scl(
                        a * a,
                        add(
                            *(
                                sq(sub(x[j], x[i]))
                                for (_, i), (j, _) in combinations(gg, 2)
                            )
                        ),
                    ),
                ),
            )
        for j in (0, 1):
            if any(not 0 <= q[j] < n for q in gg):
                continue
            ends = [x[q[j]] for q in gg]
            S = add(*ends)
            put(st, scl((-1) ** j, sub(z, scl(a, S))))
            if e >= 2:
                E2 = add(*(mul(f, g) for f, g in combinations(ends, 2)))
                put(
                    Q,
                    sub(
                        sub(P, scl(a, E2)),
                        mul(sub(S, ends[-1 if not j else 0]), sub(z, scl(a, S))),
                    ),
                )
    return [uniq(Z) for Z in (st, eq, Q, E, D, F)], cnt, len(hidden)


def build(w, d, k):
    (st, eq, Q, E, D, F), cnt, h = start(w, d, k)
    x = [unit(i) for i in range(1, cnt + 1)]
    x2 = [mul(f, g) for f, g in combinations_with_replacement(x, 2)] + [
        unit(i) for i in (*range(30, 30 + h), *range(40, 44))
    ]
    D.extend(mul(f, g) for f in st for g in Q)
    D.extend(mul(f, g, h) for f, g, h in combinations_with_replacement(st, 3))
    F.extend(mul(f, g) for f in eq for g in x2)
    F.extend(mul(f, g) for f in E for g in x)
    return uniq(D), uniq(F)

def main():
    r,w,d,k,cert = data('simple136')
    assert (r,w,d,k) == (5,'AlGkImBi','L',2)
    initial = data('orders135')
    removed = [rec[:3] for rec in data('square136')]
    last = [row for row in initial if row not in removed and len(row[1]) == 8]
    assert last == [[r,w,d]]
    assert data('orders136') == [row for row in initial if len(row[1]) == 6]
    tests,n,h = start(w,d,k)
    assert n == 15 and h == 5
    print('Base tests A1 B1 A2 B2 A3 B3', *map(len,tests))
    S,E = build(w,d,k)
    assert len(S) == 1932 and len(E) == 683
    counts = indices(cert,len(S),len(E),0)
    assert counts == [262,557,0]
    total = Counter()
    for j,v in cert:
        f = (S+E)[j]
        assert f
        total.update(scl(v,f))
    assert not any(total.values())
    total.update(S[cert[0][0]])
    assert any(total.values())
    print(r,w,d,'pole G, finite kImBiaL, rows',len(S),len(E))
    print('Weights',*counts[:2],'sum zero, first unit change detected.')
    print('Remaining 12 six-mark orders and no eight-mark orders.')


if __name__ == '__main__':
    main()
