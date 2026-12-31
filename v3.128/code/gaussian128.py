"""Recover the two Gaussian minors by interpolation and integer CRT.

Run from an extracted distribution with a C++17 compiler (CXX or c++).
All generated files are confined to a temporary directory.
"""
import limit
import os
from pathlib import Path
import subprocess
import tempfile
from flint import fmpz, fmpz_poly, nmod_mat, nmod_poly
from isotropic128 import matrix, minor, bounds, stored, check_gcd


def primes(H):
    p, product = (1 << 28)-3, 1
    while product <= 2*H:
        if fmpz(p).is_prime():
            b = pow(2, (p-1)//4, p)
            assert p % 8 == 5 and b*b % p == p-1
            product *= p
            yield p, b
        p -= 8


def write_matrix(file, A, L, H):
    entries = []
    for i, row in enumerate(A):
        for j, (s, t) in enumerate(row):
            if s or t:
                coeff = s.coeffs()+t.coeffs()
                assert max(abs(int(c)) for c in coeff) < 2**20
                entries.append([i, j, s.degree(), t.degree(), *coeff])
    with file.open('w', encoding='ascii') as out:
        print(len(A), L, H.bit_length(), len(entries), file=out)
        for entry in entries:
            print(*entry, file=out)


def interpolate(ys, p, L):
    assert len(ys) == L+2 and all(0 <= y < p for y in ys) and L+1 < p
    weights = []
    choose = fact = 1
    for i in range(L+1):
        weights.append((-1)**(L-i)*choose*ys[i] % p)
        choose = choose*(L-i)*pow(i+1, -1, p) % p
        fact = fact*max(i, 1) % p

    def tree(lo, hi):
        if lo == hi:
            return nmod_poly([-lo, 1], p), nmod_poly([weights[lo]], p)
        mid = (lo+hi)//2
        left, s = tree(lo, mid)
        right, t = tree(mid+1, hi)
        return left*right, left*t+right*s

    h = tree(0, L)[1]*pow(fact, -1, p)
    assert h(L+1) == ys[-1]
    return h


def determinant(A, v, b, p):
    return int(nmod_mat([[int((s(v)+b*t(v)) % p) for s, t in row] for row in A], p).det())


def recover(i, A, exe, file):
    L, H = bounds(A)
    assert (L, H.bit_length()) == [(1393, 1640), (1534, 1789)][i]
    write_matrix(file, A, L, H)
    fields = list(primes(H))
    assert len(fields) == [59, 64][i]
    inputs = ''.join('%d %d\n' % pair for pair in fields).encode('ascii')
    lines = subprocess.check_output([str(exe), str(file)], input=inputs).splitlines()
    assert len(lines) == 2*len(fields)
    re, im = [0]*(L+1), [0]*(L+1)
    M = 1
    for j, (p, b) in enumerate(fields):
        U, V = [interpolate(list(map(int, line.split())), p, L)
                for line in lines[2*j:2*j+2]]
        # A second determinant implementation on a fresh node for each root.
        assert int(U(-11)) == determinant(A, -11, b, p)
        assert int(V(-11)) == determinant(A, -11, p-b, p)
        real = (U+V)*pow(2, -1, p)
        imag = (U-V)*pow(2*b, -1, p)
        inv = pow(M, -1, p)
        for arr, f in [(re, real), (im, imag)]:
            for k, value in enumerate(arr):
                arr[k] += M*((int(f[k])-value)*inv % p)
        M *= p
    assert M > 2*H
    result = []
    for arr in [re, im]:
        coeff = [a-M if 2*a > M else a for a in arr]
        assert all(abs(c) <= H for c in coeff)
        result.append(fmpz_poly(coeff))
    assert tuple(result) == stored(i)
    print('Minor', i, 'bound', L, 'primes', len(fields), 'product bits', M.bit_length())
    print('Both roots verified at extra nodes', L+1, 'and -11. Both arrays recovered.')


if __name__ == '__main__':
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/('gaussian.exe' if os.name == 'nt' else 'gaussian')
        source = Path(__file__).resolve().with_suffix('.cpp')
        subprocess.run([os.environ.get('CXX', 'c++'), '-std=c++17', '-O3',
                        str(source), '-o', str(exe)], check=True)
        M = matrix()
        for i in range(2):
            recover(i, minor(M, i), exe, Path(tmp)/'matrix.dat')
        check_gcd()
