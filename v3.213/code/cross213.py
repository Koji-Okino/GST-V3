"""Finite rational checks of the saved symbolic certificates.

Enumerate partitions by largest part. Sum (27) on the two branches
of each individual block, combining equal partitions. This file imports
no matrix or counting routines from the other studies. The selected
minors and their factorizations come from the three proof transcripts.
"""
from runpy import run_path
from pathlib import Path
BASE = Path(__file__).resolve().parents[1]
run_path(str(BASE / 'code/limit.py'))
from collections import Counter
from math import factorial as fac, comb, gcd, prod
from fractions import Fraction as F
from functools import lru_cache
from flint import fmpz_mat
import json
import re
import sympy as sp


def parts(u, h):
    if not u:
        yield ()
    for largest in range(1, min(h, u) + 1):
        for a in parts(u - largest, largest):
            yield (a + (largest,))


def cols(t, n, h):
    return [(j, tuple((i + 2 for i in a))) for j in range(1 + t // 2) for w in range(1 + t - 2 * j) for a in sorted(parts(w, h - 2)) if len(a) <= n + j]


def tests(u, n, h, strict=False):
    """Use the extra v in the length bound only in the restricted lists."""
    ans = []
    for v in range(1 + u // 4):
        for threes in range(2):
            for twos in range(1 + u // 2):
                x = u - 4 * v - 3 * threes - 2 * twos
                for d in range(1 + x // 2):
                    for a in parts(x - 2 * d, h - 4):
                        if d + len(a) + int(strict) * v <= n:
                            ans.append((x, d, a, v, twos, threes))
    return sorted(ans)


def weights(n, test):
    _, d, a, v, t, q = test
    blocks = [((3, 3), (2, 2, 2))] * d + [((4 + b,), (2, b + 2)) for b in a] + [((4,), (2, 2))] * (n - d - len(a))
    points = {tuple(sorted((2,) * t + (3,) * q + (4,) * v)): 1}
    for z, w in blocks:
        updated = Counter()
        for x, val in points.items():
            updated[tuple(sorted(x + z))] += val
            updated[tuple(sorted(x + w))] -= val
        points = updated
    return points


def falling(z, b):
    assert b >= 0
    return prod((z - i for i in range(b)))


def matrix(n, M, H, u, t, cap=None, strict=False, normalized=False, height=None):
    """H enters c=M/H. The formal grid can use a separate height cap."""
    cc = cols(t, cap or n, height or H)
    J = t // 2
    mm = [Counter((2,) * (n + j - len(a)) + a) for j, a in cc]
    tt = tests(u, n, height or H, strict)
    A = []
    # A common multiple of the denominators in (27).
    scale = prod((M - r * H for r in range(n + u + 1)))
    c = F(M, H)

    @lru_cache(None)
    def sums(key):
        D = Counter(key)
        vals = []
        rr = len(key) - n
        for b, (j, _) in zip(mm, cc):
            if b <= D:
                assert 0 <= rr - j <= rr <= n + u
                inv, rem = divmod(scale, prod((M - H * i for i in range(rr - j, rr + 1))))
                assert rem == 0
                v = inv * H ** (j + 1) * prod((comb(D[g], a) * fac(a) for g, a in b.items()))
                vals.append(v)
            else:
                vals.append(0)
        return vals
    for row in tt:
        _, d, a, v, q, z = row
        current = [0] * len(cc)
        for key, sign in weights(n, row).items():
            assert sum(key) == 4 * n + u
            for i, w in enumerate(sums(key)):
                current[i] += sign * w
        # Undo the common scale and normalize as in (30) for the
        # relation and the minors. Fixed ranks need no normalization.
        if normalized:
            x = c - d - v - q - z
            r = falling(x, n + 1) / ((-1) ** n * fac(n)) * falling(n, d + len(a)) * falling(x + J, J) * falling(2 * c - n + J, J) * falling(2 * c, u) / falling(2 * c, n)
            current = [r * fac(j) * val / scale for (j, _), val in zip(cc, current)]
        A.append(current)
    return A


def fixed():
    checks = 0
    for line in (BASE / 'results/strict213.log').read_text(encoding='utf8').splitlines():
        if line.endswith(' mod'):
            delta, eta, n, H, r = map(int, line.split()[:5])
            z = matrix(n, 2 * n - eta, H, delta - 2 * eta, 8, strict=True)
            expect = {(3, 7): 44, (4, 5): 22}.get((n, H), r)
            assert fmpz_mat(z).rank() == expect
            if expect != r:
                full = matrix(n, 2 * n - eta, H, delta - 2 * eta, 8)
                assert len(full) - len(z) == (5 if n == 3 else 1)
                assert fmpz_mat(full).rank() == r
            checks += 1
    assert checks == 43
    print('Fixed ranks above boundary', checks)
    for line in (BASE / 'results/top213.log').read_text(encoding='utf8').splitlines():
        if line.startswith('Case ') and '*' not in line:
            _, n, H, _, rows, columns, _, r = line.split()
            n, H, rows, columns, r = map(int, (n, H, rows, columns, r))
            z = matrix(n, 2 * n - 2, H, 8, 9)
            assert len(z) == rows and len(z[0]) == columns and (fmpz_mat(z).rank() == r)
            checks += 1
    for n, H, M, r in [(6, 10, 9, 97), (6, 11, 9, 98), (7, 9, 11, 95), (7, 10, 11, 99), (7, 11, 10, 100), (5, 11, 8, 57), (6, 11, 10, 59)]:
        u = 7 if M == 2 * n - 2 else 8
        z = matrix(n, M, H, u, 8 if u == 7 else 10)
        assert len(z) == r and fmpz_mat(z).rank() == r
        checks += 1
    assert checks == 55
    print('All fixed ranks over Q', checks)


def exchange():
    lines = (BASE / 'results/sign213.log').read_text(encoding='utf8').splitlines()
    records = []
    w = cols(10, 8, 12)
    assert w[85:87] == [(0, (3, 5, 7)), (0, (3, 6, 6))]
    print('columns 85-86', w[85:87], flush=True)
    for i, line in enumerate(lines):
        if line.startswith('Minor u8 Hcap12 N*'):
            chosen = list(map(int, line.split('chosen ')[1].split()))
            scalar = int(lines[i + 1].split()[1])
            factors = parse_factors(lines[i + 1])
            records.append((chosen, scalar, factors))
    assert len(records) == 2 and all((len(r[0]) == 102 for r in records))
    assert [(a, b) for a, b in zip(records[0][0], records[1][0]) if a != b] == [(85, 86)]
    for n, m, h in [(8, 13, 17), (9, 14, 19), (10, 17, 23)]:
        a = matrix(n, m, h, 8, 10, cap=8, normalized=True)
        assert len(a) == 102 and len(a[0]) == 250
        b = [[z * h ** 18 for z in row] for row in a]
        assert all((z.denominator == 1 for row in b for z in row))
        for chosen, scalar, factors in records:
            det = fmpz_mat([[int(row[i]) for i in chosen] for row in b]).det()
            other = scalar * prod((F(sum((int(coef) * n ** s * F(m, h) ** t for (s, t), coef in pol.terms()))) ** r for pol, r in factors)) * h ** (18 * 102)
            assert other.denominator == 1 and int(det) == other.numerator and det
        print('both determinants by direct subsets, equal to logs', n, m, h, flush=True)
    Q, R = [max(z[-1], key=lambda qr: qr[0].degree(y))[0] for z in records]
    res = sp.Poly(sp.resultant(Q.as_expr(), R.as_expr(), y), N)
    assert res.degree() == 65 and set((v for v in sp.ground_roots(res) if v.is_integer)) == {-2, 1, 3, 4}
    assert (Q.degree(N), Q.degree(y), R.degree(N), R.degree(y)) == (8, 9, 6, 8)
    print('Resultant degree', res.degree(), 'integer roots', -2, 1, 3, 4)


def relation():
    V = json.loads((BASE / 'code/relation213.json').read_text(encoding='utf8'))
    assert len(V) == 102
    for n, m, h in [(9, 16, 19), (10, 18, 23), (11, 20, 29)]:
        assert m == 2 * n - 2 and gcd(m, h) == 1 and ((m - n) * h - 2 * m > max(m, h))
        a = matrix(n, m, h, 8, 9, normalized=True)
        assert len(a) == 102 and len(a[0]) == 170
        vs = [sum((val * n ** i * F(m, h) ** j for i, j, val in row)) for row in V]
        assert sum((bool(z) for z in vs)) == 90
        assert all((sum((w * b for w, b in zip(vs, col))) == 0 for col in zip(*a)))
        assert all(((z * h ** 18).denominator == 1 for row in a for z in row))
        assert fmpz_mat([[int(z * h ** 18) for z in row] for row in a]).rank() == 101
        print('relation and rank direct', n, m, h, flush=True)
N, y = sp.symbols('N y')


def parse_factors(line):
    """Read products of integer polynomials in N,y as data."""
    out = []
    tag, scalar, tail = line.split(maxsplit=2)
    assert tag == 'det' and int(scalar) != 0
    while tail:
        chunk = re.match('\\(([^()]+)\\)\\^(\\d+)(?: |$)', tail)
        assert chunk and int(chunk[2]) > 0
        tail = tail[chunk.end():]
        terms = {}
        expr = chunk[1].replace(' ', '')
        while expr:
            term = re.match('([+-]?)(\\d+|N(?:\\^\\d+)?|y(?:\\^\\d+)?)(?:\\*([Ny](?:\\^\\d+)?))?(?:\\*([Ny](?:\\^\\d+)?))?(?=[+-]|$)', expr)
            assert term
            expr = expr[term.end():]
            coef = -1 if term[1] == '-' else 1
            powers = {'N': 0, 'y': 0}
            for atom in term.groups()[1:]:
                if not atom:
                    continue
                if atom.isdigit():
                    coef *= int(atom)
                else:
                    powers[atom[0]] += int(atom[2:] or 1)
            key = (powers['N'], powers['y'])
            assert key not in terms
            terms[key] = coef
        out.append((sp.Poly.from_dict(terms, N, y, domain=sp.ZZ), int(chunk[2])))
    return out


def detcheck(n, m, h, u, t, vhc, cc, rr, line, D, cap=None, strict=False):
    a = matrix(n, m, h, u, t, cap=cap, strict=strict, normalized=True, height=vhc)
    b = [[a[i][j] * h ** 18 for j in cc] for i in rr]
    assert all((z.denominator == 1 for row in b for z in row))
    det = fmpz_mat([[int(v) for v in row] for row in b]).det()
    scalar = int(line.split()[1])
    factors = parse_factors(line)
    assert 0 <= D <= 18 and len(cc) == len(rr)
    # A fixed-height transcript already includes h**D per entry.
    other = scalar * h ** ((18 - D) * len(cc))
    for poly, multiplicity in factors:
        v = sum((int(z) * n ** s * F(m, h) ** t1 for (s, t1), z in poly.terms()))
        other *= v ** multiplicity
    assert int(det) == other and det, (n, m, h, u, t, det == other, int(det) == 0)
    print('N M H u t grid_height order D factors', n, m, h, u, t, vhc, len(rr), D, len(factors))
    return len(factors)


def spec(one, two, eta):
    n = 9 if one == '*' else int(one)
    h = 37 if two == '*' else int(two)
    # Starred coordinates are free. These are evaluations of polynomials.
    while gcd(2 * n - eta, h) != 1:
        assert one == '*'
        n += 1
    return (n, 2 * n - eta, h)
count = total = 0


def check_top():
    global count, total
    file = (BASE / 'results/top213.log').read_text(encoding='utf8').splitlines()
    for i, line in enumerate(file):
        if not line.startswith('Case ') or '*' not in line:
            continue
        _, nn, hh, _, _, _, _, r = line.split()
        n, m, h = spec(nn, hh, 2)
        vhc = min(h, 12)
        c0 = cols(9, 9, 12)
        t0 = tests(8, 9, 12)
        c1 = cols(9, n, vhc)
        t1 = tests(8, n, vhc)
        rr = [t1.index(t0[int(k)]) for k in file[i + 1].split()[3:]]
        cc = [c1.index(c0[int(k)]) for k in file[i + 2].split()[3:]]
        total += detcheck(n, m, h, 8, 9, vhc, cc, rr, file[i + 3], 16 if hh != '*' else 0)
        count += 1


def check_strict():
    global count, total
    file = (BASE / 'results/strict213.log').read_text(encoding='utf8').splitlines()
    for i, line in enumerate(file):
        if ' rows ' not in line or ' cols ' not in line:
            continue
        init, ls = line.split(' rows ')
        d, e, nn, hh, target = init.split()
        e = int(e)
        u = int(d) - 2 * e
        n, m, h = spec(nn, hh, e)
        rs, ls = ls.split(' cols ')
        cs, D = ls.split(' scale_exp ')
        rr = list(map(int, rs.split()))
        cc = list(map(int, cs.split()))
        total += detcheck(n, m, h, u, 8, min(h, u + 4), cc, rr, file[i + 1], int(D), strict=True)
        count += 1


def check_sign():
    global count, total
    file = (BASE / 'results/sign213.log').read_text(encoding='utf8').splitlines()
    for i, line in enumerate(file):
        if not line.startswith('Minor '):
            continue
        desc, ls = line.split(' rows ')
        u = int(desc.split()[1][1])
        if 'M=2N-2' in desc:
            n, m, h, vhc, cap = (9, 16, 11, 11, 7)
        else:
            nn = desc.split()[3][1:]
            vhc = int(desc.split()[2][4:])
            n = 9 if nn == '*' else int(nn)
            m, h = (2 * n - 3, 37)
            cap = min(n, 8)
        init, cs = ls.split(' chosen ')
        D = int(init.split()[-1])
        rr = list(range(int(init.split()[0])))
        cc = list(map(int, cs.split()))
        total += detcheck(n, m, h, u, 2 * u - 6, vhc, cc, rr, file[i + 1], D, cap=cap)
        count += 1
if __name__ == '__main__':
    fixed()
    relation()
    exchange()
    check_top()
    assert (count, total) == (8, 281)
    check_strict()
    assert (count, total) == (32, 1109)
    check_sign()
    assert (count, total) == (63, 2162)
    print('Minors checked at one rational point each', count, 'factor count', total)
