"""Integer determinant reconstruction via interpolation and CRT."""
import limit
import os
from pathlib import Path
import subprocess
import tempfile
from flint import fmpz, fmpz_poly, nmod_mat, nmod_poly
from rotation129 import matrix, minor, bounds, stored

def primes(H):
    p, product = (1 << 28)-1, 1
    while product <= 2*H:
        if fmpz(p).is_prime():
            product *= p
            yield p
        p -= 2

def write_matrix(file, A, L, H):
    entries = []
    for i, row in enumerate(A):
        for j, f in enumerate(row):
            if f:
                assert max(abs(int(c)) for c in f.coeffs()) < 2**34
                entries.append([i, j, f.degree(), *f.coeffs()])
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


def recover(i, A, exe, file):
    L,H = bounds(A)
    fields=list(primes(H))
    print('Minor',i,'degree bound',L,'height bits',H.bit_length(),'primes',len(fields),flush=True)
    write_matrix(file,A,L,H)
    inputs=''.join('%d\n'%p for p in fields).encode('ascii')
    lines=subprocess.check_output([str(exe),str(file)],input=inputs).splitlines()
    assert len(lines)==len(fields)
    arr,M=[0]*(L+1),1
    for p,line in zip(fields,lines):
        f=interpolate(list(map(int,line.split())),p,L)
        assert int(f(-11))==int(nmod_mat([[int(s(-11)%p) for s in row] for row in A],p).det())
        inv=pow(M,-1,p)
        for k,value in enumerate(arr):
            arr[k]+=M*((int(f[k])-value)*inv%p)
        M*=p
    assert M>2*H
    coeff=[a-M if 2*a>M else a for a in arr]
    assert all(abs(c)<=H for c in coeff)
    poly=fmpz_poly(coeff)
    assert poly==stored(i)
    print('Product bits',M.bit_length(),'degree',poly.degree(),'extra nodes',L+1,-11,flush=True)

if __name__ == '__main__':
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/('full.exe' if os.name == 'nt' else 'full')
        source = Path(__file__).resolve().with_suffix('.cpp')
        subprocess.run([os.environ.get('CXX', 'c++'), '-std=c++17', '-O3',
                        str(source), '-o', str(exe)], check=True)
        M = matrix()
        for i in range(2):
            recover(i, minor(M, i), exe, Path(tmp)/'matrix.dat')

