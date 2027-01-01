"""Alternate exact test for (20)-(24), with the full integration interval.

Work first on free raw moments. Apply the translation derivation repeatedly,
check the resulting primitive there, then substitute the actual four nodes.
All six determinant identities are checked by fraction-free elimination.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))

from math import factorial
from flint import fmpz_mpoly_ctx

FREE = fmpz_mpoly_ctx.get(("c", "M", "T1", "T2", "T3", "T4", "T5"))
C, N, t1, t2, t3, t4, t5 = FREE.gens()
T = (N, t1, t2, t3, t4, t5)
RAW = fmpz_mpoly_ctx.get(("c", "d", "X", "h"))
c, d, X, h = RAW.gens()
M = c + d + 2
L = M - 1
OUT = fmpz_mpoly_ctx.get(("c", "d"))
a, b = OUT.gens()
m = a + b + 2
scale = factorial(9)  # multiply every primitive also by M^9


def delta(f):
    return sum(i * T[i-1] * f.derivative(i+1) for i in range(1, 6))


def primitive(f, n):
    # Integral from -T1/M to 0 of sum_r delta^r(f)*s^r/r!.
    out = 0
    diff = f
    for j in range(1, n+2):
        out += (-1)**(j-1) * (scale // factorial(j)) * N**(9-j) * t1**j * diff
        diff = delta(diff)
    assert not diff and delta(out) == scale * N**9 * f
    return out


def substitute(f, moments):
    return f.compose(c, M, *moments, ctx=RAW)


def determinant(rows):
    prev = a**0
    sign = 1
    for k in range(len(rows)-1):
        i = next(i for i in range(k, len(rows)) if rows[i][k])
        if k != i:
            rows[i], rows[k] = rows[k], rows[i]
            sign = -sign
        p = rows[k][k]
        for i in range(k+1, len(rows)):
            for j in range(k+1, len(rows)):
                value = rows[i][j]*p - rows[i][k]*rows[k][j]
                rows[i][j], remainder = divmod(value, prev)
                assert not remainder
        prev = p
    return sign * rows[-1][-1]


def project(f, degree, columns):
    coeffs = {j: {} for j in columns}
    for (i, j, k, l), val in f.terms():
        if l == degree and k in coeffs:
            coeffs[k][i, j] = val
    return [OUT.from_dict(coeffs[k]) for k in columns]


def main():
    relation = (t1**5 + t1**3*t2*(-2*C-4) + t1**2*t3*(6*C+2)
                + t1*t2**2*(C*C+C+3) - t1*t4*(C*C+7*C)
                - t2*t3*(2*C*C+2) + t5*2*C*(C+1))
    branches = [[X**i + mass*h**i for i in range(1,6)] for mass in (c, c**0)]
    assert all(not substitute(relation, branch) for branch in branches)
    B = {7: primitive(relation*t1, 6), 8: primitive(relation*t1**2, 7),
         9: primitive(relation*(t1**3 - 3*t1*t2 + 2*t3), 8)}
    B[10] = (2*(N*N*t3-3*N*t1*t2+2*t1**3)*B[7]
             - (N-2)*(N*t2-t1**2)*B[8])
    for f in B.values():
        df = delta(f)
        assert all(not substitute(df, branch) for branch in branches)
    print("Free-moment primitives 3/3 and branch derivative identities 8/8")

    w, v = L*X, L
    Y = X + c
    u = h + Y
    raw = [u**i + w**i + c*v**i for i in range(1,6)]
    I = {j: (w-Y)**j + c*(v-Y)**j + d*(-Y)**j for j in range(1,8)}
    assert not I[1]
    columns = {5: [0,2,3], 7: [0,2,3,4,5]}
    bases = {5: [I[2]*I[3], I[5]],
             7: [I[2]**2*I[3], I[3]*I[4], I[2]*I[5], I[7]]}
    A = (a-3)*(a-2)*(2*a-1)*(b+1)
    Bstar = A*(a-1)**2*(a-b)*(b-1)*(5*a-b-1)*a**5*b**3*(m-1)**24
    U = a*(m+20) - 19*m + 40
    V = a*b*(m*m-17*m-12) + 2*m*(m-1)*(m-2)
    R = -A*a**3*b*(a-1)*m*(3*a-b-1)*(m-1)**10
    targets = {(7,5): (3,R), (8,5): (3,2*R), (9,5): (1,0), (10,5): (1,0),
               (9,7): (5,Bstar*a*(m-2)*(m-3)*U), (10,7): (3,-2*Bstar*m**2*V)}
    values = {k: substitute(f, raw) for k, f in B.items()}
    for (k, l), (multiple, target) in targets.items():
        rows = [project(f, 0, columns[l]) for f in bases[l]]
        rows.append(project(values[k], k-l, columns[l]))
        assert multiple*determinant(rows) == target*scale*m**9
    print("Full-interval transverse determinant identities 6/6 over Z[c,d]")


if __name__ == "__main__":
    main()
