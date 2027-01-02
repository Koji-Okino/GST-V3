"""Exact ranks for the recovery grids, height four and deficit two.

This finite calculation works directly in the monomials of P_k. It uses
no affine slice, continued evaluation, test words or elimination rules.
All ranks are over Q via integer matrices, with no modular rank inference.
"""
from collections import defaultdict
from fractions import Fraction
from math import gcd, lcm
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))
from flint import fmpz_mat


def coefficients(H, M, k):
    """Build powers of e_2 z^2 + ... + e_H z^H by repeated multiplication.

    Monomials use sorted tuples of parts. In each weight j, clear the
    binomial denominators and remove the integer content of g_j. This is
    a nonzero rescaling of each row whose coefficient index is j.
    """
    polys = [dict() for _ in range(k+1)]
    power = {(): 1}
    factor = Fraction(1)
    for length in range(k//2+1):
        newer = defaultdict(int)
        for m, coefficient in power.items():
            w = sum(m)
            polys[w][m] = factor * coefficient
            for i in range(2, min(H, k-w)+1):
                newer[tuple(sorted(m+(i,)))] += coefficient
        power = newer
        factor *= Fraction(M-H*length, H*(length+1))
    for poly in polys:
        scale = lcm(*(f.denominator for f in poly.values()))
        vals = {m: f.numerator*(scale//f.denominator) for m, f in poly.items()}
        content = gcd(*vals.values())
        for m in poly:
            poly[m] = vals[m]//content
    return polys


def grid(H, M):
    a = M//2
    k = 2*M+5
    T = k-M-1
    ps = [p for p in range(2, a) if (M-p-1)*H-2*M > max(H, M)]
    assert ps and H >= 5 and gcd(H, M) == 1 and M == 2*a
    polys = coefficients(H, M, k)
    columns = {d: i for i, d in enumerate(polys[k])}
    dim = len(columns)
    Q = (2,)*(a-1)+(3, 3)
    rows = {}
    high = [[] for _ in range(a+3)]
    by_length = [[] for _ in range(a+3)]
    for w, group in enumerate(polys):
        for m in group:
            s = len(m)
            if s > a+2:
                continue
            row = [0]*dim
            for d, c in polys[k-w].items():
                row[columns[tuple(sorted(m+d))]] = c
            rows[m] = row
            by_length[s].append(m)
            if w <= T:
                high[s].append(m)
    assert Q in high[a+1] and k-sum(Q) == M+1
    cache = {}

    def rank(mon):
        key = frozenset(mon)
        if key not in cache:
            cache[key] = fmpz_mat([rows[m] for m in sorted(key)]).rank() if key else 0
        return cache[key]

    # Count all multipliers separately by their weights and lengths.
    table = [[0]*(T+1) for _ in range(a+3)]
    table[0][0] = 1
    for i in range(2, H+1):
        for w in range(i, T+1):
            for s in range(1, a+3):
                table[s][w] += table[s-1][w-i]
    r = []
    rho = []
    B = []
    Y = []
    Z = []
    shorter = set()
    for s in range(a+3):
        N = sum(table[s])
        E = sum(table[s-1][:max(0, T-H+2)]) if s else 0
        assert N == len(high[s]) > 0
        r.append(N-E)
        B.append(sum(r))
        rho.append(rank(shorter.union(high[s]))-rank(shorter))
        Y.append(shorter.union(by_length[s]))
        Z.append(set().union(*high[:s+1]))
        shorter = Y[-1]
        assert rank(shorter) == sum(d.count(3)//2 + sum(i >= 4 for i in d) <= s
                                    for d in columns)

    assert rho[:a+1] == r[:a+1]
    assert rho[a+1:] == [1, 0] and r[a+1:] == [3+int(H >= 7), 1]
    base = Y[a-1] | Z[a]
    assert rank(base)-rank(Y[a-1]) == r[a]
    assert rank(Y[a] | {Q}) == rank(Y[a])
    jump = rank(base | {Q})-rank(base)
    assert jump == int(H >= 7)
    if H == 5:
        assert rank(Z[a] | {Q}) == rank(Z[a])

    S = Z[-1]
    assert rank(S) == B[-1]-3
    checks = recovered = 0
    for p in ps:
        old = rank(Y[p])
        start = old
        for s in range(p+1, a+3):
            new = rank(Y[p] | Z[s])
            lam = new-old-rho[s]
            assert lam == int(s == a+1 and H >= 7)
            old = new
            recovered += lam
            checks += 1
        intersection = start+rank(S)-old
        assert intersection == rank(Z[p]) == B[p]
        assert old-start == sum(rho[p+1:])+jump == rank(S)-B[p]
        if (p, H, M) == (4, 7, 10):
            assert (dim, rank(S), start, intersection, old) == (127, 81, 108, 68, 121)
    print(H, M, k, max(ps), dim, rank(S), r[a], *rho[a:], jump, len(ps), checks, recovered)
    return dim, len(rho), len(ps), checks, recovered, jump


def sample():
    """All admissible pairs in the printed box and dimension bound."""
    for H in range(5, 22, 2):
        for M in range(6, 19, 2):
            if gcd(M, H) > 1 or (M-3)*H-2*M <= max(H, M):
                continue
            series = [1]+[0]*(2*M+5)
            for i in range(2, H+1):
                for j in range(i, len(series)):
                    series[j] += series[j-i]
            if series[-1] <= 220:
                yield H, M


def new_checks():
    """Direct ranks for height four and the last three branches of (46)."""
    def setup(H, M, k):
        g = coefficients(H, M, k)
        position = {m: i for i, m in enumerate(g[k])}
        T = k-M-1
        mon = [m for group in g for m in group]

        def rank(seq):
            rows = []
            for m in seq:
                v = [0]*len(position)
                for d, a in g[k-sum(m)].items():
                    v[position[tuple(sorted(m+d))]] = a
                rows.append(v)
            return fmpz_mat(rows).rank() if rows else 0

        def B(s):
            return (sum(len(m) <= s and sum(m) <= T for m in mon)
                    - sum(len(m) < s and sum(m) <= T-H+1 for m in mon))
        return mon, T, rank, B, len(position)

    print("Height 4: M r first_k last_k layers sum_rho")
    for M, r in ((13, 2), (17, 3), (21, 4)):
        assert M % 2 and M > 4*(r+1)
        count = total = 0
        for k in range(M+1, M+4*r+5):
            mon, T, rank, B, _ = setup(4, M, k)
            for s in range(r+1):
                prev = [m for m in mon if len(m) < s]
                layer = [m for m in mon if len(m) == s and sum(m) <= T]
                rho = rank(prev+layer)-rank(prev)
                assert rho == B(s)-B(s-1)
                assert rank(m for m in mon if len(m) <= s and sum(m) <= T) == B(s)
                count += 1
                total += rho
        print(M, r, M+1, M+4*r+4, count, total)

    print("Deficit two: p H M k dim_P dim_S dim_Y rank_sum B correction")
    for p, H, expected in ((5, 17, 2), (6, 11, 4), (6, 13, 3)):
        M, k = 2*p-2, 4*p+8
        assert gcd(M, H) == 1 and (M-p-1)*H-2*M > max(M, H)
        mon, T, rank, B, dim = setup(H, M, k)
        S = rank(m for m in mon if sum(m) <= T)
        Y = rank(m for m in mon if len(m) <= p)
        joint = rank(m for m in mon if sum(m) <= T or len(m) <= p)
        correction = S+Y-joint-B(p)
        assert joint == dim and correction == expected
        print(p, H, M, k, dim, S, Y, joint, B(p), correction)


if __name__ == "__main__":
    print("Original rows over Q, M=2a, k=2M+5, all admissible p from 2 to p_max")
    print("5 <= H <= 21, 6 <= M <= 18, dim P_k <= 220")
    print("H M k p_max columns dim_S r_a rho_a rho_a+1 rho_a+2 Q_jump p_count gains sum_lambda")
    pairs = list(sample())
    data = [grid(H, M) for H, M in pairs]
    print("Totals: grids columns length_ranks intersections gains sum_lambda Q_jumps")
    print(len(pairs), *map(sum, zip(*data)))
    new_checks()
