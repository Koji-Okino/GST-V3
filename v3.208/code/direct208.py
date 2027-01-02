"""Check the unreduced determinants of (46) over one prime field.

The input matrices share the construction in determinants.py. This check
uses no extracted factors, Smith bounds, or integer interpolation.
"""
from pathlib import Path
from runpy import run_path
from hashlib import sha256

run_path(str(Path(__file__).with_name("limit.py")))
from flint import nmod_mat, nmod_poly

PRIME = 1_000_000_007


def direct(matrix, bound):
    """Recover the determinant by direct evaluation and Lagrange interpolation."""
    n = len(matrix)
    assert n > 0 and all(len(row) == n for row in matrix)
    degrees = [max(z.degree() for z in col) for col in zip(*matrix)]
    assert min(degrees) >= 0 and sum(degrees) == bound
    # One row per entry. Batch evaluation keeps the temporary arrays small.
    length = 1 + max(degrees)
    entries = nmod_mat([[int(z[i]) % PRIME for i in range(length)]
                        for row in matrix for z in row], PRIME).transpose()
    points = range(12, 12 + bound + 1)
    assert points[-1] < PRIME
    values = []
    for start in range(0, len(points), 24):
        block = points[start:start + 24]
        powers = nmod_mat([[pow(t, j, PRIME) for j in range(length)]
                           for t in block], PRIME)
        data = (powers * entries).entries()
        for i in range(len(block)):
            mat = nmod_mat(n, n, data[i*n*n:(i+1)*n*n], PRIME)
            values.append(int(mat.det()))

    x = nmod_poly([0, 1], PRIME)
    product = nmod_poly([1], PRIME)
    for t in points:
        product *= x - t
    derivative = product.derivative()
    restored = nmod_poly([], PRIME)
    for t, value in zip(points, values, strict=True):
        basis, rem = divmod(product, x - t)
        assert not rem
        factor = value * pow(int(derivative(t)), -1, PRIME) % PRIME
        restored += basis * factor
    assert restored and restored.degree() <= bound
    assert all(restored(t) == v for t, v in zip(points, values, strict=True))
    return list(map(int, restored))


def verify(matrix, polynomial, bound):
    """Compare every coefficient, including any zero leading residues."""
    coefficients = direct(matrix, bound)
    assert len(coefficients) <= polynomial.degree() + 1 <= bound + 1
    coefficients.extend([0] * (polynomial.degree() + 1 - len(coefficients)))
    assert coefficients == [int(z) % PRIME for z in polynomial]
    data = ",".join(map(str, coefficients)).encode("ascii")
    return sha256(data).hexdigest()
