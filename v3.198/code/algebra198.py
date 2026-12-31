"""Exact tests for centered lowering, the filtration, and its sharp depth.

Parts of a tuple denote shifted M_l in the moment recursion. In the centered
basis a part of size one is x and every larger part is y_l. Matrices use
integers throughout, representing the top functional multiplied by r!.
"""
from collections import Counter
from functools import cache
from math import comb, factorial, gcd
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))
from flint import fmpz_mat


def order(t):
    return tuple(sorted(t))


@cache
def parts(n, lo=1):
    if n == 0:
        return ((),)
    return tuple((l,) + p for l in range(lo, n+1) for p in parts(n-l, l))


def compact(p):
    return tuple((t, c) for t, c in p.items() if c)


def verify(e, m, i, j):
    N, s = e*m, e+m
    t = N-s+1
    r, k = e*i+m*j, (i+1)*(j+1)
    q = t-1-r
    assert gcd(e, m) == 1 and m < q and 3 <= e < m
    # Complementary moments for shifted means, before normalizing by r!.
    @cache
    def moment(p):
        if not p:
            return 1
        h, b = p[-1]-1, p[:-1]
        if not h:
            return (r-sum(b))*moment(b)
        z = (N+r-h*s)*moment(order(b+(h,)))
        for a in range(1, h):
            z += N*moment(order(b+(a, h-a)))
        for l, v in enumerate(b):
            z -= v*moment(order(b[:l]+b[l+1:]+(h+v,)))
        return z

    @cache
    def shifted(p):
        if not p or p[-1] == 1:
            return ((p, 1),)
        l = p[-1]
        z = Counter()
        for b, c in shifted(p[:-1]):
            for a in range(l+1):
                v = b + (1,)*(l-a) + ((a,) if a else ())
                z[order(v)] += c*comb(l, a)*(-1)**(l-a)
        return compact(z)

    @cache
    def top(p):
        assert sum(p) == r
        return sum(c*moment(v) for v, c in shifted(p))

    assert top((1,)*r) == factorial(r)

    @cache
    def raw(p):
        # Lower in the original free shifted coordinates [v3.197, (5)].
        z = Counter()
        for n, a in enumerate(p):
            b = p[:n]+p[n+1:]
            if a == 1:
                z[b] += r
            else:
                z[order(b+(a-1,))] += a*(N+r-(a-1)*s)
                for l in range(1, a-1):
                    z[order(b+(l, a-1-l))] += a*N
            for h, l in enumerate(b):
                z[order(b[:h]+b[h+1:]+(a+l-1,))] -= a*l
        return compact(z)

    @cache
    def split(p):
        # D in centered coordinates. Index 0 is the unit, index 1 is y_1=0.
        z = Counter()
        def add(c, rest, x, *ys):
            if 1 not in ys:
                z[order(rest+(1,)*x+tuple(v for v in ys if v))] += c
        power = p.count(1)
        if power:
            z[p[1:]] += power*(r-2*(sum(p)-power)-power+1)
        for n in range(power, len(p)):
            l, b = p[n], p[:n]+p[n+1:]
            for x in (0, 1):
                for a in range(l-x):
                    add(l*N, b, x, a, l-1-x-a)
            add(-l*(N+(l-1)*(s-2)), b, 0, l-1)
            add(-l*(l-1)*(s-1), b, 1, l-2)
            for h in range(n, len(b)):
                a, c = b[h], b[:h]+b[h+1:]
                v = -2*a*l
                add(v, c, 0, a+l-1)
                add(-v, c, 0, a, l-1)
                add(-v, c, 0, a-1, l)
                add(v, c, 1, a+l-2)
                add(-v, c, 1, a-1, l-1)
        return compact(z)

    @cache
    def comm(p):
        # The first-order centered expression for Z.
        power = p.count(1)
        z = Counter({(1,)+p: 2*t-4*(sum(p)-power)})
        if power:
            z[order((2,)+p[1:])] -= 4*power
        for n in range(power, len(p)):
            l, b = p[n], p[:n]+p[n+1:]
            z[order(b+(l+1,))] -= 4*l
            if l > 2:
                z[order(b+(2, l-1))] += 4*l
        return compact(z)

    def compose(f, g, p):
        z = Counter()
        for b, c in g(p):
            for v, u in f(b):
                z[v] += c*u
        return dict(compact(z))

    @cache
    def iterate(f, a, p):
        if not a:
            return ((p, 1),)
        z = Counter()
        for b, c in f(p):
            for v, u in iterate(f, a-1, b):
                z[v] += c*u
        return compact(z)

    def evaluate(f, a, p, b):
        return sum(v*top(order(u+b)) for u, v in iterate(f, a, p))

    def rank(rows):
        return fmpz_mat(rows).rank() if rows else 0

    monomials = flags = strict = powers = resonances = 0
    depth=[]
    for w in range(r+1):
        cols = parts(w)
        for p in cols:
            assert compose(raw, shifted, p) == compose(shifted, split, p)
            z = Counter(dict(split(order(p+(2,)))))
            for b, c in split(p):
                z[order(b+(2,))] -= c
            assert dict(compact(z)) == dict(comm(p))
            monomials += 1

        u = r-w
        joint = [[top(order(p+b)) for p in cols] for b in parts(u)]
        direct, words, scalar, simple, lower, alone = [], [], [], [], [], []
        prev = 0
        for a in range(min(k-1, u)+1):
            resonant = a > 0 and 2*(u-a) == t
            resonances += int(resonant)
            start = len(simple)
            for b in parts(u-a, 2):
                direct.append([top((1,)*a+order(p+b)) for p in cols])
                scalar.append([evaluate(comm, a, order(p+b), ()) for p in cols])
                simple.append([evaluate(comm, a, p, b) for p in cols])
                lower.append([evaluate(split, a, order(p+b), (2,)*a) for p in cols])
            if u*2 <= t:
                for b in parts(u+a, 2):
                    alone.append([evaluate(split, a, p, b) for p in cols])
            # One more lowering on centered multiples, with all tests of
            # the preceding flag. The remaining words were tested earlier.
            if a == 0:
                words.extend(direct)
            else:
                h = a-1  # Earlier h were already included.
                for v in range(u+2-h):
                    for c in parts(v, 2):
                        for b in parts(u+1-h-v, 2):
                            words.append([evaluate(split, 1, order(p+c),
                                                   (1,)*h+b) for p in cols])
            dim = rank(direct)
            if w<k and len(depth)==w:
                leading = [int(p==(1,)*w) for p in cols]
                if rank(direct+[leading])==dim:
                    depth.append(a)
            if resonant:
                assert rank(simple) == prev
                simple[start:] = scalar[start:]
            candidates = [words, scalar, simple, lower]
            if u*2 <= t:
                candidates.append(alone)
                powers += 1
            for matrix in candidates:
                assert rank(matrix) == rank(matrix+direct) == dim
            if a and u == a:
                assert dim == prev+1
                strict += 1
            prev = dim
            flags += 1
        assert rank(joint) == rank(joint+direct) == prev
    assert strict == k-1
    assert len(depth)==k and depth==sorted(depth) and depth[0]==0
    print("Depths",e,m,i,j,depth)
    if (e, m, i, j) == (5, 6, 1, 1):
        b = (2,)*5
        assert dict(comm(b)) == {(2, 2, 2, 2, 3): -40}
        # The leading term drops out in Zb, whereas b Z(1) has an x term.
        assert top((1,)+b) == 1034035200
        assert evaluate(comm, 1, b, ()) == -40*top((1,)+b)
        print("Resonance w=0 a=1, r! L(x y_2^5), r! L(Z y_2^5):",
              top((1,)+b), evaluate(comm, 1, b, ()))
    for f in (moment, shifted, top, raw, split, comm, iterate):
        f.cache_clear()
    return monomials, flags, strict, powers, resonances


if __name__ == "__main__":
    cases = ((3, 17, 4, 0), (4, 11, 4, 0), (4, 5, 0, 0), (4, 7, 2, 0), (5, 6, 0, 2),
             (5, 6, 1, 1), (5, 7, 1, 1), (5, 7, 3, 0), (5, 8, 2, 1))
    print("e m i j | split and commutator, flags, strict levels, pure D, resonances")
    totals = []
    for values in cases:
        counts = verify(*values)
        totals.append(counts)
        print(*values, "|", *counts)
    sums = tuple(map(sum, zip(*totals)))

    print("Totals:", *sums)
