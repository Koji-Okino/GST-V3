"""Exact lower-range certificates and the first positive term at deficit three.

All printed column positions are zero-based in the local scols list.
At u=7 free N uses the full list before the cap at N=7. Its only
out-of-range column there is not selected. The specialized H=11 minor
takes N=7 as its cap throughout, also for N>7. At u=8 the cap is 8.
"""
from collections import Counter
from functools import cache
from itertools import combinations
from math import gcd, prod
from pathlib import Path
from runpy import run_path

old = run_path(str(Path(__file__).resolve().with_name("bands212.py")))
(N, y, tests, scols, row, modular, piv, specialize, simpledet, linear_roots,
 fmpz_mat) = (old[k] for k in ("N", "y", "tests", "scols", "row", "modular", "piv",
                               "specialize", "simpledet", "linear_roots", "fmpz_mat"))


def cert(label, mat, cols, n, h=None, shift=0, cap=7, exchange=False):
    """Exact determinant with two extra evaluations. The modulus chooses indices."""
    model = modular(mat, n, h, shift)
    chosen = piv(model)
    if exchange:
        assert cols[85:87] == [(0, (3, 5, 7)), (0, (3, 6, 6))]
        assert 85 in chosen and 86 not in chosen
        chosen = [86 if i == 85 else i for i in chosen]
    assert len(chosen) == len(mat)
    assert all(len(cols[i][1]) <= (n or cap)+cols[i][0] for i in chosen)
    degree = max(int(r[i].degrees()[1]) for i in chosen for r in mat) if h else 0
    C = [[specialize(r[i], n, h, shift, degree) for i in chosen] for r in mat]
    a, factors = simpledet(C)
    assert a and factors
    for b, c in ((31, 17), (47, 29)):
        assert fmpz_mat([[z(b, c) for z in r] for r in C]).det() == a*prod(
            f(b, c)**k for f, k in factors)
    print("Minor", label, "rows", len(mat), "cols", len(cols),
          "scale_exp", degree, "chosen", *chosen)
    print("det", a, " ".join("("+str(f)+")^"+str(k) for f, k in factors), flush=True)
    return [f for f, _ in factors]


def free_factors(fs, h, exceptional):
    """Check the short list of possible rational-root-theorem exceptions."""
    for f in fs:
        j = int(f.degrees()[1])
        if not j:
            assert all(x.denominator != 1 or x < 7 for x in linear_roots(f, 0))
            continue
        leading = [(int(d), int(a)) for (d, i), a in f.to_dict().items() if i == j]
        assert len(leading) == 1 and leading[0][0] == 0
        lc = abs(leading[0][1])
        heights = [h] if h < 11 else range(11, lc+1)
        for H in heights:
            if lc % H:
                continue
            if any(f == 2*N-H*y+b for b in (-1, 0, 1, 2)):
                continue
            if H == 8:
                assert j == 4 and lc == 16
                assert all(int(a) % 4 == 0 for (_, i), a in f.to_dict().items() if i == 3)
                # 8^4 f(N,M/8) is 16 modulo 32 for odd M.
            elif H == 14:
                assert f == 3*N**2-12*N*y-10*N+14*y**2+19*y+7
                # c<N/7 gives f>9N^2/7-10N+7=(N-7)(9N-7)/7.
            else:
                assert H == 11 and f == 2*N-11*y-2
                # Checked below on the line M=2N-2, H=11.
            exceptional.append((H, j))


def fixed_factors(fs, h, n, cap=11, strict=False):
    failures = set()
    for f in fs:
        for c in linear_roots(f, 1):
            if c <= 0:
                continue
            for M in range(n+2, 2*n-1-int(strict)):
                H = M/c
                if H.denominator != 1 or min(H, cap) != h:
                    continue
                H = int(H)
                if gcd(H, M) == 1 and (M-n)*H-2*M > max(H, M):
                    failures.add((n, M, H))
    return failures


def free_eight(fs, h):
    """Exclude factors on M<=2N-3. For H>=12 return the one possible exception."""
    extra = []
    G = N**2-8*N*y-4*N+16*y**2+13*y+3
    F = 4*N**2-20*N*y-12*N+24*y**2+29*y+8
    for f in fs:
        j = int(f.degrees()[1])
        if not j:
            assert all(x.denominator != 1 or x < 8 for x in linear_roots(f, 0))
            continue
        leading = [(int(d), int(a)) for (d, i), a in f.to_dict().items() if i == j]
        assert len(leading) == 1 and leading[0][0] == 0
        lc = abs(leading[0][1])
        if h < 12:
            if lc % h or any(f == 2*N-h*y+b for b in range(-2, 4)):
                continue
            assert h == 8
            if f == G:
                continue  # 8 G(N,M/8) odd
            assert j == 6 and lc == 336
            assert all(int(a) % 8 == 0 for (_, i), a in f.to_dict().items() if i == 5)
            # 8^6 f(N,M/8) == 16 mod 32.
        elif lc >= 12 and f != G and f != F:
            assert (j, lc) in ((9, 70992), (8, 74592))
            extra.append(f)
        # F>0 for 0<y<N/6. G requires H=16 and is positive for 0<y<N/8.
    assert len(extra) == int(h == 12)
    return extra


def lower_eight():
    """u=8 at strict deficit, with t=10 and N>=5."""
    u, t = 8, 10
    fullcols = scols(t, 12, 8)
    fulltests = tests(u, 12, 8)
    full = [row(test, fullcols, u) for test in fulltests]
    assert (len(full), len(fullcols)) == (102, 250)
    fixed = []
    total = 0
    pair = []
    for h in range(7, 13):
        for n in (None, 5, 6, 7):
            cols = scols(t, h, n or 8)
            indices = [fullcols.index(col) for col in cols]
            mat = [[full[fulltests.index(test)][i] for i in indices]
                   for test in tests(u, h, n or 8)]
            if n and h < 12:
                for M in range(n+2, 2*n-2):
                    if gcd(M, h) != 1 or (M-n)*h-2*M <= max(M, h):
                        continue
                    r = modular(mat, n, h, 2*n-M).rank()
                    assert r == len(mat)
                    fixed.append((n, h, M, r))
                continue
            for swap in range(1+int(n is None and h == 12)):
                label = "u8 Hcap%d N%s" % (h, n or "*")
                fs = cert(label+(" alternate" if swap else ""), mat, cols, n,
                          cap=8, exchange=swap)
                total += len(fs)
                if n:
                    assert not fixed_factors(fs, h, n, cap=12, strict=True)
                else:
                    pair.extend(free_eight(fs, h))

    assert total == 451
    assert sorted(fixed) == [(6, 10, 9, 97), (6, 11, 9, 98), (7, 9, 11, 95),
                             (7, 10, 11, 99), (7, 11, 10, 100)]
    assert [tuple(f.degrees()) for f in pair] == [(8, 9), (6, 8)]
    resultant = pair[0].resultant(pair[1], "y")
    assert resultant and resultant.degrees()[0] == 65
    roots = sorted(int(a) for a in linear_roots(resultant, 0) if a.denominator == 1)
    assert roots == [-2, 1, 3, 4]
    print("u8 exceptional resultant", resultant)
    print("u8 integer resultant roots", *roots)
    print("u8 fixed N H M rank mod 10009", sorted(fixed))
    print("u8 minors 10 factors", total, "fixed ranks", len(fixed))


def lower():
    u, t = 7, 8
    fullcols = scols(t, 11)
    fulltests = tests(u, 11)
    full = [row(test, fullcols, u) for test in fulltests]

    def submatrix(h, cap):
        cols = scols(t, h, cap)
        indices = [fullcols.index(col) for col in cols]
        mat = [[full[fulltests.index(test)][i] for i in indices]
               for test in tests(u, h, cap)]
        return mat, cols

    count = 0
    failures = set()
    exceptional = []
    for h in range(7, 12):
        for n in (None, 4, 5, 6):
            mat, cols = submatrix(h, n or 999)
            fs = cert("u7 Hcap%d N%s" % (h, n or "*"), mat, cols, n)
            count += len(fs)
            if n is None:
                free_factors(fs, h, exceptional)
            else:
                bad = fixed_factors(fs, h, n)
                for b, M, H in sorted(bad):
                    assert H == 11 and b == n and M == 2*n-2
                    r = modular(mat, n, H, 2).rank()
                    assert r == len(mat)
                    print("Fallback N M H rank mod 10009", n, M, H, r)
                failures.update(bad)
    assert count == 571
    assert sorted(exceptional) == [(8, 4), (11, 1), (14, 2)]
    assert failures == {(5, 8, 11), (6, 10, 11)}
    print("u7 main minors 20 factors", count, "fixed ranks", len(failures))

    mat, cols = submatrix(11, 7)
    fs = cert("u7 H11 M=2N-2 N>=7", mat, cols, None, 11, 2)
    roots = {int(a) for f in fs for a in linear_roots(f, 0)
             if a.denominator == 1 and a >= 7}
    assert len(fs) == 31 and roots == {12} and gcd(2*12-2, 11) > 1
    print("u7 specialized factors", len(fs), "only integral root N>=7 is 12")
    lower_eight()
    print("Total 31 symbolic minors, 1053 factors, 62 determinant evaluations, 7 fixed ranks")


@cache
def coefficient(p, H, d, u):
    """Direct series count for Delta, assuming surjectivity in the specified weight."""
    M = 2*p-d
    k = 4*(p+1)+u
    A = [1]+[0]*k
    for i in range(2, H+1):
        for j in range(i, k+1):
            A[j] += A[j-i]
    for i in range(1, H):
        for j in range(k, M+i-1, -1):
            A[j] -= A[j-M-i]

    def counted(parts):
        table = [[0]*(k+1) for _ in range(p+1)]
        table[0][0] = 1
        for i in parts:
            for r in range(1, p+1):
                for j in range(i, k+1):
                    table[r][j] += table[r-1][j-i]
        return table

    multipliers = counted(range(2, H+1))
    B = sum(sum(z[:max(k-M, 0)]) for z in multipliers)
    B -= sum(sum(z[:max(k-M-H+1, 0)]) for z in multipliers[:-1])
    marked = counted([6, *range(4, H+1)])
    phi = sum(sum(z)-z[k-1] for z in marked)
    return phi-B-A[k]


@cache
def diffcount(p, H, d, u):
    """Alternative count retaining triple shifts, with marked pairs of threes."""
    n = p+1
    k = 4*n+u
    M = 2*p-d
    t = k-M-1-2*n
    assert k < 4*M+10

    @cache
    def dim(w, top):
        if w <= 0 or top < 2:
            return int(w == 0)
        return dim(w, top-1)+dim(w-top, top)

    shifts = sum((-1)**(r+1)*dim(k-r*M-sum(I), H)
                 for r in (2, 3) for I in combinations(range(1, H), r))
    missing = len(tests(u, H, n)) if u >= 0 else 0
    return (len(scols(t, H, n))-len(scols(t-H+3, H, n-1))
            +shifts-missing)


def table(p, H):
    if p == 6:
        return 11, 11
    if p == 7:
        return (9, 3) if H == 12 else (10, [10, 7, 6, 5, 4][min(H, 17)-13])
    if p == 8:
        if H <= 14:
            return 9, [11, 7, 5, 2, 1][H-10]
        return 10, [9, 8, 7][min(H, 17)-15]
    if H == 7:
        return 7, 2
    if H <= 9:
        return 8, [4, 1][H-8]
    if H <= 15:
        return 9, [12, 8, 6, 3, 2, 1][H-10]
    return 10, 10+int(H == 16)-int(p == 9)


def counts():
    # The representatives may be formal. No coprimality test is used for counting.
    ntests = cases = 0
    for p in range(6, 12):
        for H in range({6: 19, 7: 12, 8: 10}.get(p, 7), 20):
            stop = 8 if p == 6 else 7
            vals = []
            for u in range(-7, stop+1):
                a = coefficient(p, H, 3, u)
                assert a == diffcount(p, H, 3, u)
                ntests += 1
                vals.append(a)
            term = next((i-4, a) for i, a in enumerate(vals) if a > 0)
            assert term == table(p, H), (p, H, vals)
            print("Deficit3 p H first_offset coefficient vector", p, H, *term, *vals)
            cases += 1
    print("Deficit3 clipped cases", cases, "coefficient comparisons", ntests)
    verified = 0
    for p in range(3, 8):
        for H in (7, 9, 11, 13):
            I = [0]+list(range(2, p+1))
            plus = sum(i+j+2*r == 6 for i in I for j in I if i <= j
                       for r in range((H-5)//2))
            minus = sum(i+j+2*r == 7 for i in I for j in I if i < j
                        for r in range((H-3)//2))
            a = coefficient(p, H, 0, 7)
            assert a == diffcount(p, H, 0, 7) == plus+minus, (p, H, a)
            verified += 1
    print("Seventh boundary coefficient identities", verified)


if __name__ == "__main__":
    assert all(10009 % i for i in range(2, 101))
    counts()
    lower()
