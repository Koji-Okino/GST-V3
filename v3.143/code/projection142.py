"""Project the two binary forms modulo p and check the whole multiplicity partition.

Each transform evaluates at w_k=3 omega^k. The output is recovered by
the inverse transform followed by undoing the powers of 3. All transform
products are strictly below 2^63. The input is the coefficient table of
v3.139, rebuilt by bivariate139.py in the v3.141 distribution.
"""
import limit
import os
os.environ['OPENBLAS_NUM_THREADS'] = '1'
from pathlib import Path
from hashlib import sha256
import json
import numpy as np
from flint import fmpz, nmod_poly

P, N, C = 998244353, 1 << 18, 3
M, L = 326, 322
BOUND = M**2 + L**2
assert fmpz(P).is_prime() and BOUND == 209960 < N
assert P**2 < 2**63
OMEGA = pow(C, (P-1)//N, P)
assert pow(OMEGA, N, P) == 1 and pow(OMEGA, N//2, P) == P-1
TABLE = Path(__file__).resolve().parents[1]/'data'/'F139.json'
DIGEST = '1b17019c017c7e4a640ac3af0653867e949243ba864f24d885b9d576454bb41c'


def powers(base, n):
    a = [1]
    for _ in range(1, n):
        a.append(a[-1]*base % P)
    return np.asarray(a, dtype=np.int64)


def stages():
    rev = np.zeros(N, dtype=np.int64)
    idx = np.arange(N, dtype=np.int64)
    for _ in range(18):
        rev = 2*rev + (idx & 1)
        idx >>= 1
    return rev, [powers(pow(OMEGA, N//(2*s), P), s) for s in (1<<i for i in range(18))]


REVERSE, TWIDDLES = stages()


def transform(values, inverse=False):
    """One polynomial per row. Inversion reverses the nonzero frequencies."""
    if inverse:
        values = values[:, (-np.arange(N)) % N]
    arr = np.ascontiguousarray(values[:, REVERSE])
    for roots in TWIDDLES:
        s = len(roots)
        block = arr.reshape(-1, 2*s)
        left, right = block[:, :s], block[:, s:]
        prod = right*roots % P
        right[:] = (left-prod) % P
        left[:] = (left+prod) % P
    if inverse:
        arr = arr*pow(N, -1, P) % P
    return arr


def evaluate(table):
    out = np.empty((N, table.shape[0]), dtype=np.uint32)
    width = table.shape[1]
    scale = powers(C, width)
    for i in range(0, len(table), 8):
        part = table[i:i+8]
        work = np.zeros((len(part), N), dtype=np.int64)
        work[:, :width] = part*scale % P
        out[:, i:i+len(part)] = transform(work).T
    return out


def projected():
    assert sha256(TABLE.read_bytes()).hexdigest() == DIGEST
    raw = json.loads(TABLE.read_bytes())
    table = np.asarray(raw, dtype=np.int64)
    assert table.shape == (L+1, M+1) and table.min() >= 0 and table.max() < P
    a = evaluate(table)
    b = evaluate(table.T)
    vals = np.empty((1, N), dtype=np.int64)
    for k, (x, y) in enumerate(zip(a, b, strict=True)):
        f, g = nmod_poly(x.tolist(), P), nmod_poly(y.tolist(), P)
        assert f.degree() == L and g.degree() == M
        vals[0, k] = int(f.resultant(g))
    coeff = transform(vals, True)[0]*powers(pow(C, -1, P), N) % P
    assert not np.any(coeff[BOUND+1:])
    res = nmod_poly(coeff[:BOUND+1].tolist(), P)
    z = nmod_poly([0, 1], P)
    diag = 0*z
    for row in raw[::-1]:
        diag = z*diag + nmod_poly(row, P)
    assert (res.degree(), diag.degree()) == (200739, 601)
    # Independent direct specializations away from the interpolation set.
    for c in (2, 5, 7, 11):
        assert pow(c*pow(C, -1, P) % P, N, P) != 1
        f, g = [nmod_poly([int(nmod_poly(row.tolist(), P)(c)) for row in grid], P)
                for grid in (table, table.T)]
        assert (f.degree(), g.degree()) == (L, M)
        assert f(c) == g(c) == diag(c) and f.resultant(g) == res(c)
    print('Grid', N, 'slice degrees', L, M, 'additional nodes', 4)
    print('Affine degrees of the resultant and diagonal:', res.degree(), diag.degree())
    q, rem = divmod(res, diag)
    assert not rem and q.degree() == 200138
    return q


def partition(q):
    z = nmod_poly([0, 1], P)
    base = z**4730 * (z-1)**4075 * (z+1)**2660
    q2, rem = divmod(q, base)
    assert not rem and q2.degree() == 188792-119
    h, rem = divmod(q2, z**127 * (z-1)**16 * (z+1)**32)
    assert not rem and h.degree() == 188498
    assert all(h(k) != 0 for k in (0, 1, P-1))
    assert int(h[0]) == 824871094 and int(h[h.degree()]) == 890412021
    print('Orders of Q at 0, 1, -1, infinity:', 4857, 4091, 2692, 9174)
    print('Orders of Q2 at 0, 1, -1, infinity:', 127, 16, 32, 119)
    print('Remaining degree, constant and leading residues:', h.degree(), int(h[0]), int(h[h.degree()]))
    i = pow(3, (P-1)//4, P)
    assert i == 911660635 and i*i % P == P-1
    assert pow(5, (P-1)//2, P) == P-1
    # Over the quadratic extension the last factor has two distinct roots.
    factors = [(z+2, 4), (z-pow(3, -1, P), 10), (z-i, 20), (z+i, 20),
               (z-pow(2, -1, P), 49), (z*z-z-1, 57)]
    expected = z**0
    for a, m in factors:
        expected *= a**(m-1)
    assert h.degree() < P and h.gcd(h.derivative()) == expected and expected.degree() == 210
    print('Other roots with multiplicities: -2 (4), 1/3 (10), +/-i (20 each), 1/2 (49), golden roots (57 each).')
    print('Derivative gcd degree:', expected.degree())
    slots = sorted([127, 16, 32, 119] + [m for f, m in factors for _ in range(f.degree())], reverse=True)
    assert slots == [127, 119, 57, 57, 49, 32, 20, 20, 16, 10, 4]
    assert 188792-sum(slots) == 188281
    print('Projective multiplicities:', *slots, 'and 188281 simple roots.')
    print('j, fixed endpoint, ordered pairs (projection bounds)')
    for j in range(1, 12):
        d = j*j
        count = 188792 if j == 1 else sum(x//d for x in slots)
        print(j, max(slots)//d, 2*(count//2))


if __name__ == '__main__':
    partition(projected())
