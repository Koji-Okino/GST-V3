"""The determinants in (22) from the two roots 1,t over Q[c]."""
from pathlib import Path
from runpy import run_path
from functools import cache
from math import comb

run_path(str(Path(__file__).resolve().with_name("limit.py")))
from flint import fmpq_poly as Poly, fmpq

c = Poly([0,1])


@cache
def binom(k):
    # Coefficient of z^k in (1-z)^c.
    return Poly([1]) if not k else binom(k-1)*(k-1-c)/k


def B(k):
    return [binom(j)*binom(k-j) for j in range(k+1)]


def determinant(a):
    # d_1=-(1+t), d_2=t. The coefficients of t^0,...,t^a distinguish
    # weight 2a by a triangular basis change with diagonal ones.
    def mul(A, B):
        R = [Poly([]) for _ in range(min(a+1, len(A)+len(B)-1))]
        for i, u in enumerate(A[:len(R)]):
            for j, v in enumerate(B[:len(R)-i]):
                R[i+j] += u*v
        return R

    # X_2 and X_3 are -a/2 and -a/3 times the centered power means.
    y = c/a
    X2 = [-(y-y*y)*a/2, y*y*a, -(y-y*y)*a/2]
    z = -a*(y-3*y*y+2*y**3)/3
    w = a*(y*y-2*y**3)
    R = mul(B(3), [z,w,w,z])
    for _ in range(a-3):
        R = mul(R, X2)
    rows = []
    for k in (a-1, a-2):
        for i in range(1+k//2):
            d = k-2*i
            mon = [0]*i + [(-1)**d*comb(d,r) for r in range(d+1)]
            rows.append(mul(B(2*a-k), mon))
    rows.append(R)
    assert len(rows) == a+1 and all(len(r) == a+1 for r in rows)

    @cache
    def minor(cols):
        if not cols:
            return Poly([1])
        r = len(cols)-1
        return sum((-1)**(r+j)*rows[r][k]*minor(cols[:j]+cols[j+1:])
                   for j,k in enumerate(cols))
    return minor(tuple(range(a+1)))


if __name__ == '__main__':
    logs = Path(__file__).resolve().parents[1]/'results'/'pure188.log'
    for a, degree, line in zip(range(5,9), (31,42,54,68),
                               logs.read_text('ascii').splitlines(), strict=True):
        D = determinant(a)
        assert D.degree() == degree
        roots = sorted(-f[0]/f[1] for f, _ in D.factor()[1] if f.degree() == 1)
        assert [r for r in roots if 0 < r < 1] == [fmpq(1,2)]
        result = f'a {a} degree {degree} rational roots ' + ' '.join(map(str, roots))
        assert result + ' admissible b []' == line
        print(result)
