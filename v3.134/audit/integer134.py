"""Optional exact calculation of both projections in (33) and their gcd.

The proof in the paper only needs one integer projection. This check
shares the symmetric inputs and the interpolation routine with pair134.
It also checks each resultant against an explicit Sylvester determinant
at a negative integer outside the grids.
"""
from contextlib import redirect_stdout
from hashlib import sha256
from multiprocessing import get_context
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "code"))
import pair134 as p
from flint import fmpz, fmpz_poly, fmpz_mat


def block(task):
    a, b, data = task
    tables = [[fmpz_poly(row) for row in cols] for cols in data]
    results = []
    for x in range(a, b):
        A, B, C = [fmpz_poly([c(x) for c in tab]) for tab in tables]
        assert (A.degree(), B.degree(), C.degree()) == (53, 54, 53)
        results.append((int(A.resultant(B)), int(A.resultant(C)) if x <= 7693 else 0))
    return results


def inputs():
    with redirect_stdout(sys.stderr):
        A, B, C = p.symmetric_equations()
    assert A.total_degree()*54 + B.total_degree()*53 - 53*54 == 7784
    assert A.total_degree()*53 + C.total_degree()*53 - 53*53 == 7685
    tables = [p.table(T) for T in [A, B, C]]
    return [[[int(n) for n in vec.coeffs()] for vec in tab] for tab in tables]


def samples(data):
    # Use one additional value for each projection, at 7792 and 7693.
    tasks = [(a, min(a+96, 7793), data) for a in range(7, 7793, 96)]
    results = []
    with get_context("spawn").Pool(4) as pool:
        for i, block0 in enumerate(pool.imap(block, tasks, chunksize=1)):
            results.extend(block0)
            if i % 8 == 0:
                print("Grid points evaluated", len(results), file=sys.stderr, flush=True)
    return results


def sylvester(f, g):
    # Coefficients in descending order in each shifted row.
    rows = []
    for poly, count in [(f, g.degree()), (g, f.degree())]:
        coeffs = list(reversed(poly.coeffs()))
        for j in range(count):
            rows.append([0]*j + coeffs + [0]*(count-j-1))
    return fmpz_mat(rows).det()


def digest(poly):
    h = sha256()
    for c in poly.coeffs():
        h.update((str(c)+"\n").encode("ascii"))
    return h.hexdigest()


def verify(data, results):
    assert len(results) == 7786
    U = p.interpolate([fmpz(a) for a,b in results[:-1]])
    V = p.interpolate([fmpz(b) for a,b in results[:7686]])
    assert U(7792) == results[-1][0] and V(7693) == results[7686][1]
    assert (U.degree(), V.degree()) == (7418, 7397)
    A, B, C = [fmpz_poly([fmpz_poly(c)(-7) for c in tab]) for tab in data]
    assert (A.degree(), B.degree(), C.degree()) == (53,54,53)
    assert U(-7) == sylvester(A,B) and V(-7) == sylvester(A,C)
    print("Integer degrees U, V:", U.degree(), V.degree())
    print("Extra grid values at 7792, 7693 and two Sylvester determinants at -7 agree.")
    G0 = p.factor_product()
    D1 = fmpz_poly([-4,1])
    expected = p.exact(G0, D1)
    D = U.gcd(V)
    assert D.degree() == 1175 and p.exact(D, D.content()) == expected
    assert p.exact(U, expected)(4) != 0
    B0 = p.exact(V,G0)
    assert B0.degree() == 6221
    print("Primitive gcd over Z equals G0/(d-4), degree", D.degree())
    print("G0 divides V. Divisor and quotient degrees", G0.degree(), B0.degree())
    print("U SHA-256", digest(U))
    print("V SHA-256", digest(V))


if __name__ == "__main__":
    data = inputs()
    verify(data, samples(data))
