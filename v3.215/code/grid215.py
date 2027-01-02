"""An integer interpolation proof of (51)-(54) and the ten zero borders.

The formal input basis is u^i b^j times the symbol numbered h (0=C,1=H).
Each individual operation has entries at most linear in p,m. No fractions.
For the univariate check the seven columns have degrees at most four,
the two targets at most two. The 6-by-6 test has degree at most twelve.
For the bivariate test there are six columns of degree at most two
and six of degree at most one. The displayed right sides satisfy the
same degree bounds. A grid with one more point per variable suffices.
"""
from collections import defaultdict
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from flint import fmpz_mat


def basis(n):
    return [(s-j, j, h) for s in range(n+1) for j in range(s+1) for h in (0, 1)]


C, H = basis(0)
R = [
    (5791401, 4461996, 1179904, 137984),
    (10260612, 7387056, 1808352, 172288),
    (7038180, 4377840, 877760, 58880),
    (2445408, 1210848, 172928, 6144),
    (458928, 159360, 12032, 0),
    (44352, 8064, 0, 0),
    (1728, 0, 0, 0),
]


def add(*terms):
    out = defaultdict(int)
    for a, x, y, vec in terms:
        for (i, j, h), value in vec.items():
            out[i+x, j+y, h] += value*a
    return {key: v for key, v in out.items() if v}


def column(m, p, offset, v, letters):
    for op in letters:
        w = 5+offset
        out = defaultdict(int)
        for (i, j, h), value in v.items():
            def emit(a, x=0, y=0, k=h):
                if a:
                    out[i+x, j+y, k] += value*a

            if op == "F":
                emit(2)
                emit(4, 1)
                emit(-2, 0, 1)
            elif op == "L":
                r = offset % 2
                emit(r, 1)
                emit(-w, 0, r)
                emit(i, -1, r)
                emit(2*j, 1, r-1)
                emit(h, 0, r, 0)
            else:
                assert op == "T" and offset % 2 == 0
                emit(2*w+4*(i+2*j+2*m))
                emit(6*w-16*p, 0, 1)
                emit(-12*i, -1, 1)
                emit(-24*j, 1)
                if h:
                    emit(8*p-12, 0, 1, 0)
                    emit(-4*(2*p-2*m+1), 1, 0, 0)
                    emit(8*(p-m+1))
                    emit(-8*p, 1)
                else:
                    emit(8*p, 1)
                    emit(-8*p, 0, 0, 1)
        v = {key: a for key, a in out.items() if a}
        offset += 1 if op == "L" else 2
    return v


def det(cols, rows):
    return int(fmpz_mat([[v.get(key, 0) for v in cols] for key in rows]).det())


def single(p):
    cols = [column(0, p, 0, {C: 1, H: 5}, word)
            for word in ("LLLL", "TLL", "FLL", "LLT", "TT", "FT", "LLF")]
    rows = [basis(2)[i-1] for i in (1, 2, 4, 5, 6, 8, 10)]
    assert det(cols, rows) == 154893312000000*(p+1)*(4*p+5)**2*(4*p+11)
    c, h = {C: 1}, {H: 1}
    for m in (0, 1):
        gap = add((1, 0, 0, h), (-1, 1, 0, c))
        c, h = (add((p, 0, 0, gap)),
                add((p, 1, 0, h), (-p, 0, 1, c), (m-p, 0, 0, gap)))
    assert all(set(v) <= set(basis(2)) for v in cols+[c, h])
    for key in basis(2):
        if key not in rows:
            for target in (c, h):
                assert det(cols+[target], rows+[key]) == 0
    cols = [column(2, p, 4, {key: 1}, op)
            for key in basis(0) for op in ("LL", "T", "F")]
    assert all(set(v) <= set(basis(1)) for v in cols)
    assert det(cols, basis(1)) == 41472*(36*p**2-792*p-2035)


def double(m, p):
    cols = [column(m, p, 2*m+2, {key: 1}, op)
            for key in basis(1) for op in ("LL", "T")]
    assert all(set(v) <= set(basis(2)) for v in cols)
    r = sum(a*m**i*p**k for i, row in enumerate(R) for k, a in enumerate(row))
    assert det(cols, basis(2)) == -256*(2*m+7)**6*(6*m+7)*(2*m+4*p+11)*r


if __name__ == "__main__":
    for p in range(31):
        single(p)
    print("31 points: pivot, ten bordered minors, transition at offset 6")
    assert len([a for row in R for a in row if a > 0]) == 22
    assert all(a >= 0 for row in R for a in row)
    for m in range(19):
        for p in range(19):
            double(m, p)
    print("19 by 19 grid: order 12, degree bound 18, 22 positive coefficients")
    print("PASS exact integer interpolation, 733 determinant evaluations")
