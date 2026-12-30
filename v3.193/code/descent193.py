"""Exact tests for the sharp decrease under two-generator enlargement.

No prior files or third-party modules are needed. Every positive common
gap with at least one finite minimum is below N**2 for these pairs.
For two infinite minima only the interval 1..N**2 is tested.
"""
from runpy import run_path
from pathlib import Path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from itertools import product
from math import gcd

N = 24


def table(e, m):
    # Direct membership by forward addition. A missing key is a nongap.
    hit = {0}
    for q in range(1, N*N+1):
        if q-e in hit or q-m in hit:
            hit.add(q)
    out = {q: None for q in range(1, N*N+1) if q not in hit}
    for A in range(1, m):
        for B in range(1, e):
            q = e*m - A*e - B*m
            if q in out:
                if out[q] is None or A*B < out[q][0]:
                    out[q] = (A*B, min(A, B))
                elif A*B == out[q][0]:
                    out[q] = (A*B, max(out[q][1], min(A, B)))
    # Independently recover the minimum from the reduced coprime pair.
    g = gcd(e, m)
    a, b = e//g, m//g
    for q, k in out.items():
        if q % g:
            assert k is None
        else:
            Q = q//g
            A = (-Q * pow(a, -1, b)) % b
            B = (a*b - A*a - Q)//b
            assert 0 < A < b and 0 < B < a
            assert k[0] == A*B + (g-1)*min(a*A, b*B)
    return out


def main():
    tabs = {(e, m): table(e, m) for m in range(3, N+1) for e in range(2, m)}
    pairs = finite = high = equal = both_inf = to_finite = 0
    for ((e, m), old), ((E, M), new) in product(tabs.items(), repeat=2):
        if e in new or m in new or (E not in old and M not in old):
            continue
        pairs += 1
        for q, K in new.items():
            k = old[q]
            if k is None:
                both_inf += K is None
                to_finite += K is not None
                continue
            assert K is not None and E <= e and M <= m
            assert k[0]-K[0] >= k[1]*(q//m + 1)
            finite += 1
            high += q > m
            equal += k[0]-K[0] == k[1]*(q//m + 1)
    print('generator bound, gap cutoff, proper inclusions', N, N*N, pairs)
    print('finite, above m, equality', finite, high, equal)
    print('infinite to finite, both infinite', to_finite, both_inf)
    count = 0
    for t in range(1, 32):
        for s in range(1, 101):
            E = max(s, t)+1
            M = 2*t*E+1
            q = s*M-2*t*E
            k, K = t*(2*E-s), 2*t*(E-s)
            assert gcd(2*E, M) == 1 and q > 0 and t == min(t, 2*E-s)
            assert q == 2*E*M-2*t*E-(2*E-s)*M == E*M-2*t*E-(E-s)*M
            assert k-K == t*(q//M+1) == t*s
            count += 1
    print('sharp family', count)


if __name__ == '__main__':
    main()
