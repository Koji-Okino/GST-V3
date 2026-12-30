"""Pure complement reduction at h=6. All ranks are exact over finite fields."""
from collections import Counter
from functools import cache
from math import factorial, gcd, prod
from pathlib import Path
import sys
if (src := Path(__file__).resolve().parent / "limit.py").is_file():
    sys.path.insert(0, str(src.parent))
    import limit
from flint import nmod_mat


def reduction(h):
    n = h - 1
    for e in range(n + 2, 5*n):
        for m in range(e + 1, 2*(e+n-2) + 1):
            if gcd(e, m) != 1:
                continue
            for H, M in [(e, m), (m, e)]:
                for p in range(n, min(M-2, e+n-1)):
                    d = M - p
                    q = H*(d-1) - M
                    if q <= m or H >= n + 2*((p+d-2)//(d-1)):
                        continue
                    w = q + h
                    if 3*(w-m) <= w <= 2*e:
                        continue
                    yield e, m, q, H, p


def by_gap(h):
    """Second enumeration by q. The least nonnegative residue identifies gaps."""
    n = h - 1
    for e in range(n + 2, 5*n):
        for m in range(e + 1, 2*(e+n-2) + 1):
            if gcd(e, m) != 1:
                continue
            a = pow(m, -1, e)
            f = e*m - e - m
            for q in range(m+1, f):
                if q >= (a*q % e)*m:
                    continue
                r = f - q
                for H, M in [(e, m), (m, e)]:
                    p, rem = divmod(r, H)
                    if rem or not n <= p <= e+n-2:
                        continue
                    if p <= ((H-n)//2)*(M-p-1):
                        continue
                    if q+h > 2*e or 2*(q+h) > 3*m:
                        yield e, m, q, H, p


@cache
def parts(w, e):
    if w == 0:
        return [()]
    return [b+(j,) for j in range(3, min(w, e)+1) for b in parts(w-j, j)]


def ranks(e, m, q, prime, alternate):
    w = q+6
    rows = {v: k for k, v in enumerate(parts(w, e))}
    cols = [(u, h, v) for u, end in ((m, e-1), (q, 6))
            for h in range(1, end+1) for v in parts(w-u-h, e)]
    indices = {c: j for j, c in enumerate(cols)}
    assert cols[-1] == (q, 6, ())
    pairs = [(a, b, v) for a in range(1, e) for b in range(a+1, e)
             for v in parts(w-2*m-a-b, e)]
    A = nmod_mat(len(rows), len(cols), prime)
    B = nmod_mat(len(cols), len(pairs), prime)

    @cache
    def terms(u, h):
        alpha = u * pow(e, -1, prime) % prime
        if not alternate:
            return [(v, prod(alpha-j for j in range(len(v))) *
                     pow(prod(factorial(n) for n in Counter(v).values()), -1, prime)
                     % prime) for v in parts(u+h, e)]
        return [(v, series(u)[u+h][v]) for v in parts(u+h, e)]

    @cache
    def series(u):
        """Logarithmic derivative recurrence for the specialized power."""
        a = u * pow(e, -1, prime) % prime
        series = [{(): 1}]
        for l in range(1, w+1):
            layer = Counter()
            for j in range(3, min(l, e)+1):
                scale = ((1+a)*j-l) * pow(l, -1, prime) % prime
                for v, c in series[l-j].items():
                    layer[tuple(sorted(v+(j,)))] += scale*c
            series.append({v: c % prime for v, c in layer.items()})
        return series

    for j, (u, h, v) in enumerate(cols):
        for t, c in terms(u, h):
            A[rows[tuple(sorted(t+v))], j] = c
    for j, (a, b, v) in enumerate(pairs):
        for s, t, sign in [(a, b, 1), (b, a, -1)]:
            for z, c in terms(m, t):
                B[indices[m, s, tuple(sorted(v+z))], j] = sign*c % prime
    ra, rb = A.rank(), B.rank()
    assert ra + rb == len(cols)
    return len(rows), len(cols), len(pairs), ra, rb


def main():
    cases = sorted(reduction(6))
    assert cases == sorted(by_gap(6)) and len(set(cases)) == len(cases) == 62
    assert sum(H == e for e, m, q, H, p in cases) == 57
    print('e m q H p rows columns pairs rank_A rank_B')
    for e, m, q, H, p in cases:
        dims = ranks(e, m, q, 1000000007, False)
        assert dims == ranks(e, m, q, 1000000009, True)
        print(e, m, q, H, p, *dims)


if __name__ == "__main__":
    main()
