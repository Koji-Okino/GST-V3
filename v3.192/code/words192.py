"""Exact characteristic-zero examples for Sections 2 and 3.

These are ranks at explicit rational points. The checks impose no tail
relations and do not prove the general claims about monic polynomials.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))

from collections import defaultdict
from math import gcd, prod
from flint import fmpq as Q, fmpq_mat as Mat, fmpq_poly as Poly

q, m = 127, 89
T = Poly([0, 1])


def motion(F, p):
    """Equation (5), before specializing. Keys are (T-degree, moment indices)."""
    out = defaultdict(int)

    def add(a, t, parts):
        if a and 1 not in parts:
            assert t >= 0
            out[t, tuple(sorted(i for i in parts if i))] += a

    for (t, parts), a in F.items():
        add(a*(t+p+1), t+p, parts)
        add(-a*t, t-1, parts+(p+1,))
        for i in range(p+1):
            add(a*q, t+p-i, parts+(i,))
        for i, j in enumerate(parts):
            rest = parts[:i]+parts[i+1:]
            add(a*j, t, rest+(j+p,))
            add(-a*j, t, rest+(j-1, p+1))
    return {k: v for k, v in out.items() if v}


def all_words(P, bound):
    # A word is written in operator order, i.e. the rightmost letter acts first.
    words = [{(): P}]
    for cost in range(1, bound+1):
        words.append({(p,)+w: motion(F, p)
                      for p in (1, 2) if p <= cost
                      for w, F in words[cost-p].items()})
    return words


def witt(words):
    """Check (17) on P in the free moment symbols, without node evaluation."""
    target = defaultdict(int)
    for word, coeff in [('1112', 1), ('1121', -3), ('1211', 3), ('2111', -1),
                        ('212', -12), ('221', 6), ('122', 6)]:
        for key, a in words[5][tuple(map(int, word))].items():
            target[key] += coeff*a
    # All lower words with moment multipliers of complementary weight.
    rows = []
    for extra in [(2,), (3,), (4,), (2, 2), (5,), (2, 3)]:
        for F in words[5-sum(extra)].values():
            rows.append({(t, tuple(sorted(parts+extra))): a
                         for (t, parts), a in F.items()})
    keys = sorted(set(target).union(*rows))
    matrix = [[row.get(k, 0) for k in keys] for row in rows+[target]]
    assert Mat(matrix[:-1]).rank() == Mat(matrix).rank()


def linear_terms(n, P, words):
    """Check (21) in free moments. Pivot corrections cannot affect these entries."""
    L = q+n+2
    b = {r: r*P.get((n-r,(r,)), 0) for r in range(2,n+3)}
    b[1] = -n
    v = {r: b[r]-2*b[r-1]+b[r-2] for r in range(3,n+3)}
    for r in range(3,n+3):
        idx = n+2-r, (r,)
        assert (L*words[2][(2,)].get(idx,0)-words[2][(1,1)].get(idx,0)
                == (L+1-r)*v[r])
    for r in range(4,n+3):
        idx = n+3-r, (r,)
        cube = words[3][(1,1,1)].get(idx,0)
        assert (L*words[3][(1,2)].get(idx,0)-cube
                == (L+2-r)*((L+1-r)*v[r]+(r-1)*v[r-1]))
        assert ((L+1)*words[3][(2,1)].get(idx,0)-cube
                == (L+2-r)*((L-r)*v[r]+(r-2)*v[r-1]))


def configurations(n):
    e = n+2
    assert e < m < q and gcd(e, m) == 1
    assert all((q-j*m) % e for j in range(1+q//m))
    yield 'simple', [Q(1,e)]*e, min(n, 2)
    yield 'merged', [Q(2,e)]+[Q(1,e)]*n, 1
    weights = [Q(1, m if i % 2 == 0 else e) for i in range(n)]
    yield 'weighted', [1-sum(weights)]+weights, 1
    # A rational instance of the two formal nodes, independent of e.
    yield 'two', [Q(11,13), Q(2,13)], n


def check(n, label, words, name, weights, initial):
    s = len(weights)
    assert sum(weights) == 1 and all(b > 0 for b in weights)
    if name in ('weighted', 'merged'):
        assert s == n+1 and weights[0] > max(weights[1:])
        assert weights[0]*q > 1 and q+n+1 >= n*n
        assert all((b*q).denominator != 1 for b in weights[1:])
    raw = [0]+[4**i for i in range(s-1)]
    center = sum(x*b for x,b in zip(raw, weights))
    z = [x-center for x in raw]
    y = [sum(x**i*b for x,b in zip(z, weights)) for i in range(n+max(len(words),s+2))]
    assert y[0] == 1 and y[1] == 0

    def evaluate(F):
        c = [Q(0)]*(1+max(t for t, parts in F))
        for (t, parts), a in F.items():
            c[t] += a*prod(y[j] for j in parts)
        return Poly(c)

    H = prod(T-x for x in z)
    Xi = sum(q*b*(H//(T-x)) for x,b in zip(z, weights))

    def J(B):
        return (H*B).derivative()+Xi*B

    pivots = [evaluate(layer[(1,)*i]) for i, layer in enumerate(words)]
    P = pivots[0]
    assert P.degree() == n and P[n] == 1 and P.gcd(H).degree() == 0
    # Leading Laurent series normalized by T^q. Use the logarithmic derivative.
    C = [Q(1)]
    for k in range(1,q+n+2):
        # Equate coefficients in H S' = Xi S, with S = T^q sum C[k] T^(-k).
        C.append(sum(((q-k+i)*H[s-i]-(Xi[s-i-1] if i<s else 0))*C[k-i]
                     for i in range(1,min(k,s)+1))/k)
    assert sum(P[i]*C[q+1+i] for i in range(n+1)) != 0

    def reduced(f, basis, size):
        while f.degree() >= size:
            r = f.degree()
            g = basis[r-size]
            assert g.degree() == r
            f = f-(f[r]/g[r])*g
        return [f[j] for j in range(size)]

    exact = [J(T**k) for k in range(n)]
    cycle = [reduced(f, exact, s-1) for f in pivots[:s-1]]
    assert Mat(cycle).rank() == s-1
    # Equation (15) for three velocities H*T^a.
    for a in range(3):
        v = H*T**a
        assert J(P*T**a) == sum(v[p+1]*evaluate(motion(words[0][()], p))
                                for p in range(v.degree()))
    costs = [l+1+max(0,l-initial) for l in range(1,n+1)]
    rows, ranks = [], [0,0]
    for cost in range(2,costs[-1]+1):
        if ranks[-1] < n:
            assert cost < len(words)
            rows.extend(reduced(evaluate(F), pivots, n)
                        for w,F in words[cost].items() if 2 in w)
            ranks.append(Mat(rows).rank())
        else:
            ranks.append(n)
    assert ranks[2] == 1 and all(ranks[c] >= l for l,c in enumerate(costs,1))
    if name == 'simple' and n >= 2:
        assert ranks[3] >= 2
    if name == 'two':
        beta = weights[1]
        x = T+beta
        for j,f in enumerate(pivots[:-1]):
            assert pivots[j+1] == (x*(x-1)*f.derivative()
                                   + ((n+j)*(1-2*beta)+(q+2)*T)*f)
    print(n, label, name, s, len(cycle), initial,
          ','.join(str(ranks[c]) for c in costs))


def main():
    print('m',m,'q',q,'e=n+2')
    print('n P nodes s cyclic_rank initial ranks_at_c_l')
    count = 0
    for n in range(1,7):
        examples = [('power', {(n, ()): 1})]
        if n > 1:
            P = {(n, ()): 1, **{(n-i, (i,)): (-1)**i*(i+1) for i in range(2,n+1)}}
            if n >= 4:
                P[n-4, (2,2)] = -3
            examples.append(('sum', P))
        for label, P in examples:
            # Each sample attains full rank by n+1. Later ranks then stay n.
            words = all_words(P, max(5,n+1))
            witt(words)
            linear_terms(n, P, words)
            for args in configurations(n):
                check(n, label, words, *args)
                count += 1
    assert count == 44
    print('44 rational tests and 11 formal degree-five checks passed.')


if __name__ == '__main__':
    main()
