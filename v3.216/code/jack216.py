"""Finite rational checks of the Jack argument, independent of Pieri construction.

Construct monic Jack polynomials by orthogonalizing monomial symmetric
functions in the power-sum inner product. Multiply elementary functions
by counting marked variables and differentiate power sums directly.
All coordinates are over Q. No inference to untested weights is made.
"""
from collections import Counter
from functools import cache
from itertools import product
from math import comb, factorial, gcd, prod
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))
from flint import fmpq, fmpq_mat


def parts(n, cap):
    if not n:
        yield ()
    for h in range(1, min(n, cap) + 1):
        for tail in parts(n - h, h):
            yield (h,) + tail


@cache
def basis(n):
    # Ascending lexicographic order refines dominance from small to large.
    return tuple(parts(n, n))


@cache
def power(lam):
    """Monomial coordinates of p_lam, by multiplying one power sum."""
    if not lam:
        return {(): 1}
    h = lam[0]
    out = Counter()
    for mu, coeff in power(lam[1:]).items():
        for a in sorted(set(mu) | {0}):
            new = list(mu)
            if a:
                new.remove(a)
            new.append(a + h)
            out[tuple(sorted(new, reverse=True))] += coeff * new.count(a + h)
    return dict(out)


def choices(lam):
    """Split off a multiset of parts. Multiplicities are returned separately."""
    counts = Counter(lam)
    for picked in product(*(range(n + 1) for n in counts.values())):
        take = dict(zip(counts, picked))
        rest = tuple(x for x, n in counts.items() for _ in range(n - take[x]))
        yield take, rest


def hook_ratio(alpha, lam, i, j):
    """Leg and arm for zero-based box (i,j)."""
    arm = lam[i] - j - 1
    leg = sum(x > j for x in lam[i + 1:])
    return (alpha * arm + leg + 1) / (alpha * (arm + 1) + leg)


def boxes(lam):
    return ((i, j) for i, n in enumerate(lam) for j in range(n))


def pieri(alpha, lam, mu):
    """Coefficient of P_lam in e_r P_mu, r = |lam|-|mu|."""
    if len(mu) > len(lam):
        return 0
    digits = mu + (0,) * (len(lam) - len(mu))
    if any(a - b not in (0, 1) for a, b in zip(lam, digits)):
        return 0
    columns = {a - 1 for a, b in zip(lam, digits) if a != b}
    return prod(hook_ratio(alpha, lam, i, j) / hook_ratio(alpha, mu, i, j)
                for i, j in boxes(mu) if j in columns and lam[i] == mu[i])


def jack(n, alpha):
    shapes = basis(n)
    change = fmpq_mat([[power(lam).get(mu, 0) for mu in shapes] for lam in shapes])
    scale = [alpha**len(lam) * prod(a**q * factorial(q)
                                    for a, q in Counter(lam).items()) for lam in shapes]
    monomials = change.inv().tolist()  # rows in power-sum coordinates
    polynomials, dual, paired = [], [], []
    for lam, row in zip(shapes, monomials):
        v = row[:]
        for q, u in zip(dual, paired):
            a = sum(x * y for x, y in zip(row, u))
            if a:
                v = [x - a * y for x, y in zip(v, q)]
        w = [x * y for x, y in zip(v, scale)]
        norm = sum(x * y for x, y in zip(v, w))
        assert norm * prod(hook_ratio(alpha, lam, i, j) for i, j in boxes(lam)) == 1
        polynomials.append(v)
        paired.append(w)
        dual.append([x / norm for x in v])
    mono = fmpq_mat(polynomials) * change
    for k, lam in enumerate(shapes):
        assert mono[k, k] == 1
        for j, mu in enumerate(shapes):
            if mono[k, j]:
                assert all(sum(mu[:i]) <= sum(lam[:i]) for i in range(1, len(mu) + 1))
    return mono, fmpq_mat(dual), fmpq_mat(paired).transpose(), fmpq_mat(dual) * change


def check_pieri(n, alpha, data, stats):
    dest = basis(n)
    operators = [None] + [fmpq_mat(len(basis(n - r)), len(dest)) for r in range(1, n + 1)]
    for j, lam in enumerate(dest):
        for take, rest in choices(lam):
            r = sum(take.values())
            if not r:
                continue
            mu = tuple(sorted(rest + tuple(x - 1 for x, a in take.items()
                                           if x > 1 for _ in range(a)), reverse=True))
            i = basis(n - r).index(mu)
            operators[r][i, j] += prod(comb(lam.count(x), a) for x, a in take.items())
    for r in range(1, n + 1):
        actual = data[n - r][0] * operators[r]
        expected = fmpq_mat([[pieri(alpha, lam, mu) for lam in dest] for mu in basis(n - r)])
        assert actual == expected * data[n][0]
        stats['pieri'] += actual.nrows()
        if n == 4 and r == 2:
            expected[0, 0] += 1
            assert actual != expected * data[n][0]
            stats['controls'] += 1


def raw(n, p, b, data, stats):
    """Direct substitution of the alphabet X plus a point of mass b."""
    keys = [(r, mu) for r in range(n + 1) for mu in basis(n - r) if len(mu) <= p]
    where = {key: i for i, key in enumerate(keys)}
    evaluation = fmpq_mat(len(basis(n)), len(keys))
    for i, lam in enumerate(basis(n)):
        for take, rest in choices(lam):
            if len(rest) > p:
                continue
            r = sum(x * a for x, a in take.items())
            weight = prod((b - i for i in range(sum(take.values()))), start=fmpq(1))
            evaluation[i, where[r, rest]] += weight / prod(factorial(a) for a in take.values())
    actual = data[n][3] * evaluation
    count = 0
    for i, lam in enumerate(basis(n)):
        outside = len(lam) > p and lam[p] > 1
        indices = [j for j in range(len(keys)) if actual[i, j]]
        if outside:
            assert not indices
            stats['outside'] += 1
        else:
            assert indices
            r = max(0, len(lam) - p)
            assert keys[indices[0]][0] == r
            shape = lam[:p]
            lead = (-1)**r * pieri(-b, lam, shape)
            row = basis(n-r).index(shape)
            assert lead and actual[i, where[r, shape]]
            for mu in basis(n-r):
                if len(mu) <= p:
                    assert actual[i, where[r, mu]] == lead * data[n-r][3][row, basis(n-r).index(mu)]
            count += 1
    assert actual.rank() == count
    stats['raw'] += count


def translation(n, mass, data):
    source, target = basis(n), basis(n - 1)
    mat = fmpq_mat(len(source), len(target))
    for i, lam in enumerate(source):
        for a, q in Counter(lam).items():
            new = list(lam)
            new.remove(a)
            if a > 1:
                new.append(a - 1)
            mu = tuple(sorted(new, reverse=True))
            mat[i, target.index(mu)] += q * (a if a > 1 else mass)
    # Derivative of Q in power sums, paired with the smaller P's.
    return data[n][1] * mat * data[n - 1][2]


def check_lower(n, mass, alpha, data, stats):
    actual = translation(n, mass, data)
    expected = fmpq_mat(len(basis(n)), len(basis(n - 1)))
    for k, lam in enumerate(basis(n)):
        for i, j in boxes(lam):
            if j + 1 != lam[i] or (i + 1 < len(lam) and lam[i + 1] > j):
                continue
            mu = tuple(x - (a == i) for a, x in enumerate(lam) if x > (a == i))
            expected[k, basis(n - 1).index(mu)] = (mass + alpha * j - i) * pieri(alpha, lam, mu) / alpha
            if i == mass and j == 0:
                stats['boundary'] += 1
    assert actual == expected
    stats['lower'] += actual.nrows()
    if n == mass + 1:
        assert actual[0, 0] == 0 and translation(n, mass + 1, data)[0, 0] != 0
        stats['controls'] += 1
    return actual


def check_shift(n, mass, p, alpha, data, down, stats):
    for ell in range(mass + 1, n):
        degree = n - ell
        lower = translation(degree, ell, data)

        def ratio(nu):
            return prod((mass + alpha * (j + 1) - i) / (ell + alpha * j - i)
                        for i, j in boxes(nu))

        def strip(lam):
            return tuple(a - 1 for a in lam if a > 1)

        targets = [(j, strip(mu)) for j, mu in enumerate(basis(n - 1)) if len(mu) == ell]
        for i, lam in enumerate(basis(n)):
            if len(lam) != ell:
                continue
            nu = strip(lam)
            a = basis(degree).index(nu)
            factor = ratio(nu)
            assert factor
            stats['shift'] += 1
            if len(nu) > p:
                stats['long_outside'] += 1
            for j, rho in targets:
                b = basis(degree - 1).index(rho)
                left = down[i, j] * ratio(rho)
                right = factor * lower[a, b]
                assert left == right
                if right and len(nu) > p and not stats['shift_control']:
                    assert left != (factor + 1) * lower[a, b]
                    stats['shift_control'] += 1
                    stats['controls'] += 1


def example(M, p, H, top):
    b = M - p - fmpq(M, H)
    alpha = -b
    assert gcd(M, H) == 1 and (M - p - 1) * H - 2 * M > max(M, H)
    stats = Counter()
    data = [jack(n, alpha) for n in range(top + 1)]
    for n in range(top + 1):
        raw(n, p, b, data, stats)
        if n:
            check_pieri(n, alpha, data, stats)
            down = check_lower(n, M, alpha, data, stats)
            check_shift(n, M, p, alpha, data, down, stats)
    assert stats['controls'] == 3 and stats['long_outside'] and stats['boundary']
    print("Jack checks over Q: p M H", p, M, H, "alpha", alpha, "weights 0..%d" % top)
    print("Pieri products", stats['pieri'], "translation rows", stats['lower'],
          "boundary zeros", stats['boundary'])
    print("Raw pivots", stats['raw'], "outside-hook zeros", stats['outside'])
    print("Shifted rows", stats['shift'], "including outside-hook", stats['long_outside'])
    print("Detected changes to Pieri, total mass and shift:", stats['controls'])


if __name__ == "__main__":
    example(6, 3, 13, 13)
    example(7, 3, 8, 13)
    print("PASS")
