"""Finite rank checks on the long ideal in raw and centered coordinates.

Use the generating function of elementary coefficients directly. The
elementary coefficients of the p unit positions are independent variables.
For the centered check eliminate the first such variable by imposing
total mean zero. Clear denominators by row and take exact integer ranks.
No Jack polynomials, infinitesimal operators or propagation are used.
"""
from collections import Counter
from functools import cache
from math import gcd, lcm, prod
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))

from flint import fmpq as Q, fmpq_mpoly_ctx, fmpz_mat


def parts(n, cap):
    if not n:
        yield ()
    for i in range(min(n, cap), 0, -1):
        for rest in parts(n-i, i):
            yield (i,) + rest


def predictions(p, M, top):
    # U_p counts partitions of length <= p with no part of size one.
    # Shift by M+1 and sum once for J^0, then again for J.
    centered, raw = [], []
    for k in range(top+1):
        n = k-M-1
        u = sum(len(lam) <= p and 1 not in lam for lam in parts(n, n)) if n >= 0 else 0
        centered.append(u + (centered[-1] if centered else 0))
        raw.append(centered[-1] + (raw[-1] if raw else 0))
    return raw, centered


def factors(q, x, top):
    # Coefficients of (1+x*z)^q.
    out = [x**0]
    for i in range(1, top+1):
        out.append(out[-1]*x*(q-i+1)/i)
    return out


def rank(rows):
    if not rows:
        return 0
    vectors = []
    keys = set()
    for f in rows:
        coeffs = f.to_dict()
        keys.update(coeffs)
        denominator = lcm(*(int(c.denominator) for c in coeffs.values()))
        vectors.append({mon: int(c.numerator)*(denominator//int(c.denominator))
                        for mon, c in coeffs.items()})
    if not keys:
        return 0
    cols = sorted(keys)
    matrix = fmpz_mat([[v.get(m, 0) for m in cols] for v in vectors])
    # The Gram matrix has the same rank over Q by positive definiteness.
    return (matrix*matrix.transpose()).rank()


def evaluate(p, M, a, top, stats):
    b = M-p-a
    ctx = fmpq_mpoly_ctx.get(tuple('u%d' % i for i in range(1, p+1))+('s', 't'))
    *units, s, t = ctx.gens()
    A, B = factors(a, s, top), factors(b, t, top)
    both = [sum(A[i]*B[k-i] for i in range(k+1)) for k in range(top+1)]
    results = []
    for centered in (False, True):
        coeffs = [ctx.constant(1), *units]
        if centered:
            coeffs[1] = -a*s-b*t
        e = [sum(coeffs[j]*both[k-j] for j in range(min(p, k)+1))
             for k in range(top+1)]
        assert bool(e[1]) != centered

        @cache
        def value(lam):
            return e[lam[0]]*value(lam[1:]) if lam else e[0]

        ranks = []
        for k in range(top+1):
            rows = [value(lam) for lam in parts(k, k) if lam and lam[0] > M
                    and (not centered or 1 not in lam)]
            ranks.append(rank(rows))
            stats["rows"] += len(rows)
        value.cache_clear()
        results.append(ranks)
    raw, centered = results
    assert [r-s for r, s in zip(raw, [0]+raw)] == centered
    return raw, centered


def filtered(a):
    """Recover the delta filtration of the degree-15 image using (39)."""
    ctx = fmpq_mpoly_ctx.get(('y1', 'y2', 'y3', 't', 'delta'))
    # The y variables below are elementary symmetric functions of the
    # three relative positions. In particular y3 equals P in Section 5.
    y1, y2, y3, t, delta = ctx.gens()
    Y = [ctx.constant(1), y1, y2, y3]
    shift = factors(a, delta, 15)
    E = [ctx.constant(0) for _ in range(16)]
    for j in range(4):
        for r in range(16-j):
            for l, v in enumerate(factors(6-j-r, t, 15-j-r)):
                E[j+r+l] += Y[j]*shift[r]*v
    rows = [prod(E[j] for j in lam) for lam in parts(15, 15) if lam[0] > 6]
    assert len(rows) == 66
    # Successive increases of the rank after truncating modulo delta^(K+1)
    # are the dimensions of the corresponding leading spaces.
    dims, last = [], 0
    for K in range(3, 10):
        trunc = [ctx.from_dict({m: v for m, v in f.to_dict().items() if m[-1] <= K})
                 for f in rows]
        current = rank(trunc)
        dims.append(current-last)
        last = current
    assert last == rank(rows) and dims[0] == 0
    # With K=9 and total degree 15 the allowed leading space is the
    # span of delta^9 P^2. Test that term only modulo delta^10.
    assert rank(trunc+[delta**9*y3**2]) == 66
    assert dims[1:] == [41, 11, 7, 4, 2, int(a == Q(6, 13))]
    print("Degree 15 c="+str(a)+" leading dimensions K=4..9", *dims[1:])


if __name__ == "__main__":
    stats = Counter()
    for p, M, a, H in ((3, 6, Q(6, 13), 13), (3, 7, Q(7, 8), 8),
                       (3, 6, Q(26, 7), None)):
        if H:
            assert gcd(M, H) == 1 and a == Q(M, H)
            assert (M-p-1)*H-2*M > max(M, H)
        else:
            assert M-p-a < 0
        top = 2*M+3
        raw, centered = evaluate(p, M, a, top, stats)
        assert (raw, centered) == predictions(p, M, top)
        stats["weights"] += top+1
        stats["raw"] += sum(raw)
        stats["centered"] += sum(centered)
        print("p M a b", p, M, a, M-p-a, "weights 0 to", top)
        print("Raw ranks", *raw)
        print("Centered ranks", *centered)
    print("Weights per model", stats["weights"], "product rows", stats["rows"])
    print("Raw pivots", stats["raw"], "centered pivots", stats["centered"])
    expected, reduced = predictions(3, 6, 11)
    control, centered = evaluate(3, 6, Q(3, 2), 11, Counter())
    assert control[-1] < expected[-1] and centered[-1] < reduced[-1]
    print("Equal split at weight 11: raw and centered", control[-1], centered[-1],
          "below", expected[-1], reduced[-1])
    # The sharpness example is separate from the 50 weights above.
    # Verify the source dimensions directly, then recompute the images
    # using elementary functions with two independent special positions.
    raw_bound, centered_bound = predictions(3, 6, 15)
    for k in range(16):
        source = [lam for lam in parts(k, k) if lam and lam[0] > 6]
        assert len(source) == raw_bound[k]
        assert sum(1 not in lam for lam in source) == centered_bound[k]
    assert raw_bound[-1] == 66 and centered_bound[-1] == 21
    for a in (Q(4, 3), Q(5, 3)):
        raw, centered = evaluate(3, 6, a, 15, Counter())
        assert raw == raw_bound[:-1]+[65] and centered == centered_bound[:-1]+[20]
        print("p=3 M=6 c="+str(a)+": equality through degree 14, degree 15 raw 65/66 centered 20/21")
    for a in (Q(4, 3), Q(5, 3), Q(6, 13)):
        filtered(a)
    print("PASS")
