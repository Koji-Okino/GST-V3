"""Exact finite checks for the folded interpolation and the block tests.

All ranks are over Q, using integer matrices. Samples are finite checks of
the arguments, not a replacement for the interpolation proof.
"""
from itertools import product
from math import factorial, gcd, prod
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Run without -O or -OO.")
limit = Path(__file__).resolve().with_name("limit.py")
if limit.is_file():
    run_path(str(limit))

from flint import fmpz_mat


def fall(x, n, step=1):
    """step**n times the falling factorial (x/step)_n."""
    return prod(x-step*i for i in range(n))


def ordinary(n, u):
    for b in range(u % 2, u-1, 2):
        for y in range(b+1):
            x = b-y
            if y+x//2 <= n:
                yield x, y


def folded(n, t, u):
    # Realize a formal four-coordinate slice, also when n=0.
    M = 2*n+u-t-1
    H = next(h for h in range(5, M+6) if gcd(M, h) == 1)
    k = 4*n+u
    e = min(t+(u-t) % 2, 2*n+u % 2)
    r = min(n, e)
    assert e % 2 == u % 2 and e <= u-2
    # Store J = d_2-n+r in units of 1/(2H).
    scale = 2*H
    offset = 4*M + H*(2*n+2*r-k)
    samples = list(ordinary(n, u))
    nodes = [(x, offset+H*(y-x)) for x, y in samples]
    assert all(j % H for x, j in nodes)
    zeros = [(x, scale*z) for x in range(2*r-e)
             for z in range(r+1) if 2*z+x < 2*r-e]
    # On these nodes every allowed term (J)_(r-i-j) (X)_i (Y)_j
    # vanishes already in one of the first two factors.
    indices = [(i, j) for i in range(r+1) for j in range(r-i+1)
               if i+2*j <= e]
    assert all(x < i or a//scale < r-i-j
               for x, a in zeros for i, j in indices)
    powers = [(i, j) for i in range(r+1) for j in range(r-i+1)]
    rows = [[x**i * a**j for i, j in powers] for x, a in nodes+zeros]
    assert fmpz_mat(rows).rank() == len(powers)
    # Verify the prescribed peeling order, including e=2n+1.
    lines = []
    if e > n:
        lines = sorted(range(max(e % 2, 2*n-e), e+1, 2),
                       key=lambda b: abs(2*b-2*n-1))
        assert len(lines) == min(e-n+1, n+1)
        for i, b in enumerate(lines):
            assert sum(x+y == b for x, y in samples) == n+1-i
    # Select only the lines needed in the vertical interpolation.
    bound = e if e <= n else 2*n-e-2
    deg = r-len(lines)
    for x in range(deg+1):
        count = sum(i == x and i+j <= bound for i, j in samples)
        count += sum(i == x for i, a in zeros)
        assert count == deg+1-x
    return len(samples), len(zeros), len(lines), len(powers)


def exponents(h, s, t):
    if t < 0:
        return
    if h == 2:
        yield (s,)
        return
    for a in range(min(s, t//(h-2))+1):
        for m in exponents(h-1, s-a, t-(h-2)*a):
            yield m+(a,)


def anchors(h, s, t):
    if h == 5:
        yield ()
        return
    for a in range(min(s, t//(h-3))+1):
        for m in anchors(h-1, s-a, t-(h-3)*a):
            yield m+(a,)


def values(d, cols, scale):
    cache = []
    for x in d:
        row = [1]
        for i in range(max(col[len(cache)] for col in cols)):
            row.append(row[-1]*(x-i*scale))
        cache.append(row)
    return [prod(f[a] for f, a in zip(cache, col)) for col in cols]


def test_word(H, M, s, k, high, X, Y, cols):
    """Compare all split subsets with continuation in exceptional bits."""
    q, f = divmod(X, 2)
    special = [((h,), (2, h-2)) for h in high]
    special += [((5,), (2, 3))]*Y + [((3, 3), (2, 2, 2))]*q
    L = len(special)
    a, rem = divmod(k-sum(high)-4*(s-len(high))-Y-2*q-3*f, 2)
    assert not rem and a >= 0 and L <= s
    pole = M-H*(q+f+a)
    assert pole % H
    # Direct signed sum, clearing the product of all pole denominators.
    weight = [(-1)**j * prod(pole-H*i for i in range(s+1) if i != j)
              for j in range(s+1)]
    direct = [0]*len(cols)
    low = [0]*s
    for bits in product((0, 1), repeat=s):
        d = [a, f]+[0]*(H-3)
        for bit, block in zip(bits, special+[((4,), (2, 2))]*(s-L)):
            for i in block[bit]:
                d[i-2] += 1
        j = sum(bits)
        assert sum(i*b for i, b in enumerate(d, 2)) == k
        assert M+H*(s-sum(d)) == pole-H*j
        for i, z in enumerate(values(d, cols, 1)):
            direct[i] += weight[j]*z
        linear = sum(i*i*b for i, b in enumerate(d, 2))
        for i in range(s):
            low[i] += (-1)**j * linear**i
    assert not any(low)
    # Continue the conditional probabilities to j = pole/H. All
    # coordinates are scaled by H, including the two ordinary ones.
    continued = [0]*len(cols)
    for bits in product((0, 1), repeat=L):
        ell = sum(bits)
        d = [H*a+2*(pole-H*ell), H*f, H*(s-L+ell)-pole]+[0]*(H-4)
        for bit, block in zip(bits, special):
            for i in block[bit]:
                d[i-2] += H
        assert sum(d) == M+H*s and sum(i*b for i, b in enumerate(d, 2)) == H*k
        w = fall(pole, ell, H)*fall(H*s-pole, L-ell, H)
        for i, z in enumerate(values(d, cols, H)):
            continued[i] += w*z
    assert [z*H**L for z in direct] == [
        (-1)**s*factorial(s-L)*z for z in continued]
    return direct, bool(high), bool(q), bool(high and q), 2**s, 2**L


def words(H, s, t):
    M = next(m for m in range(2*s+1, 2*s+2*H+1)
             if gcd(m, H) == 1 and (m-3)*H-2*m > max(m, H))
    k = M+1+2*s+t
    cols = list(exponents(H, s, t))
    rels = list(exponents(H, s-1, t-H+3))
    rows = []
    stats = [0]*5
    for a in anchors(H, s, t):
        high = [i for i, l in enumerate(a, 6) for _ in range(l)]
        n = s-len(high)
        u = k-sum(high)-4*n
        budget = t-sum(i-3 for i in high)
        assert u-budget == M+1-2*s+len(high) >= 2
        for X, Y in ordinary(n, u):
            row, *counts = test_word(H, M, s, k, high, X, Y, cols)
            rows.append(row)
            stats = [x+y for x, y in zip(stats, counts)]
    A = fmpz_mat(rows)
    index = {m:i for i, m in enumerate(cols)}
    relations = []
    for m in rels:
        coeffs = [0]*len(cols)
        left = k-sum(i*b for i, b in enumerate(m, 2))
        for i in range(2, H+1):
            b = list(m)
            b[i-2] += 1
            c = (M+H)*i-H*left
            if c:
                coeffs[index[tuple(b)]] = c
        relations.append(coeffs)
    if relations:
        E = fmpz_mat(relations)
        assert E.rank() == len(rels) and not A*E.transpose()
    rank = A.rank()
    assert rank+len(rels) == len(cols)
    return (len(rows), len(rows)*len(cols), *stats, len(cols), len(rels), rank)


def totals(data):
    return [len(data)]+[sum(column) for column in zip(*data)]


if __name__ == "__main__":
    print("Folded grids: n=0..8, t=0..2n+3, u=t+2,t+3")
    print("slices ordinary automatic removed_lines rank")
    grids = []
    lines_by_n = []
    for n in range(9):
        subtotal = 0
        for gap in (2, 3):
            batch = [folded(n,t,t+gap) for t in range(2*n+4)]
            count = sum(z[2] for z in batch)
            # Count initial b-lines only. Vertical X-lines are excluded.
            expected = n*(n+3)//2+(gap+1)*(n+1) if n else 2
            assert count == expected
            grids.extend(batch)
            subtotal += count
        lines_by_n.append(subtotal)
    assert sum(lines_by_n) == 4+sum(n*n+10*n+7 for n in range(1,9)) == 624
    print(*totals(grids))
    print("Initial b-lines by n=0..8", *lines_by_n)
    print("Continued tests: s=4..6, t=0..8, least admissible M>2s at p=2")
    print("H layers words entries high double both subsets patterns symbols Euler rank")
    all_layers = []
    for H in range(5, 9):
        layers = [words(H, s, t) for s in range(4, 7) for t in range(9)]
        print(H, *totals(layers))
        all_layers += layers
    print("Total", *totals(all_layers))
