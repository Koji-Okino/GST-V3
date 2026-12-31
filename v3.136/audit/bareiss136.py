"""Check both factorizations (24) on negative t grids over Z[w].

Adapt the fraction-free determinant routine of the v3.135 audit.
Use (16)-(18) from one135. Construct rows by (21) and the right
sides of (24) from C,E,Y directly, without bivariate interpolation.
"""
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "code"))
import one135 as source
from flint import fmpz_poly


def specialize(terms, powers):
    """Substitute only the first ratio, returning a polynomial in w."""
    data = [0] * (1 + max((j for i, j, c in terms), default=-1))
    for i, j, c in terms:
        data[j] += c * powers[i]
    return fmpz_poly(data)


def determinant(matrix):
    """Bareiss elimination in Z[w] with row pivoting and exact divisions."""
    n = len(matrix)
    assert n == 14 and all(len(row) == n for row in matrix)
    sign, divisor = 1, fmpz_poly([1])
    for k in range(n - 1):
        pivot = next((i for i in range(k, n) if matrix[i][k]), None)
        if pivot is None:
            return fmpz_poly()
        if pivot != k:
            matrix[k], matrix[pivot] = matrix[pivot], matrix[k]
            sign = -sign
        row = matrix[k]
        for target in matrix[k + 1 :]:
            for j in range(k + 1, n):
                numerator = row[k] * target[j] - target[k] * row[j]
                target[j], rem = divmod(numerator, divisor)
                assert not rem
        divisor = row[k]
    return sign * matrix[-1][-1]


def bez(X, Y, side, divisor):
    z = source.z
    def get_coeffs(f):
        lo,mid,hi = [f.subs({0:j}) for j in (-1,0,1)]
        linear, rem = divmod(hi-lo, 2)
        assert not rem
        quad = hi-mid-linear
        assert f == mid+linear*z+quad*z*z
        return linear,quad
    x1, x2 = get_coeffs(X)
    y1, y2 = get_coeffs(Y)
    b1 = X*y2 - Y*x2
    b0 = X*y1 - Y*x1 + z*b1
    row, rem = divmod((b0, b1)[side], divisor)
    assert not rem and row.degrees()[0] <= 1 and row.degrees()[1] <= 6
    return row


def matrices():
    from one135 import R, t, w, J, K, P, Q, F, G, H, L
    rows = []
    for x, y, side, divisor, count in [
        (H,L,0,Q*J*K,3), (H,L,1,P*J*K,3),
        (F,H,0,J,1), (F,H,1,(t-1)*P,1),
        (F,L,0,J,1), (F,L,1,(t-1)*P,2),
        (G,H,0,(w-1)*Q,1), (G,L,0,(w-1)*Q,2)
    ]:
        row = bez(x,y,side,divisor)
        rows.extend(row*R**j for j in range(count))
    changed = rows.copy()
    changed[8] = bez(G,H,1,R*K)
    assert changed[8].degrees() == (1,6,12,15)
    return rows, changed


def row_data(f):
    row = [[] for _ in range(14)]
    for (i,j,k,l), c in f.terms():
        assert i <= 1 and j <= 6
        row[int(7*i+j)].append((int(k),int(l),c))
    return row


def curve(triples, x):
    # Substitute d=x*w and s=x+w, using Horner's rule in s.
    coeff = [fmpz_poly() for _ in range(1+max(i for i,j,c in triples))]
    for i,j,c in triples:
        coeff[i][j] += c*x**j
    y = fmpz_poly()
    for f in reversed(coeff):
        y = y*fmpz_poly([x,1])+f
    return y


def main():
    folder = Path(__file__).resolve().parents[1]/'data'
    curves = [json.loads((folder/(n+'.json')).read_text('ascii')) for n in 'CEY']
    W = fmpz_poly([0,1])
    first, second = matrices()
    for index, matrix, expected, e in [(1,first,(158,152),16),(2,second,(154,154),13)]:
        bounds = tuple(sum(int(f.degrees()[k]) for f in matrix) for k in (2,3))
        assert bounds == expected
        degC, degE, degY = [max(i+j for i,j,c in f) for f in curves]
        rhs = max(degC+1,degE) if index==1 else degY
        assert 2+e+18+2+28+8+rhs <= bounds[0]
        rows = [row_data(f) for f in matrix]
        maxpower = max(int(f.degrees()[2]) for f in matrix)
        for x in range(-2,-bounds[0]-3,-1):
            powers = [x**k for k in range(1+maxpower)]
            det = determinant([[specialize(f,powers) for f in row] for row in rows])
            d,s = x*W,x+W
            phi = (2-d)*(s**3-3*d*s-4*s**2+8*d+4*s)-2*(d-2*s+4)
            scale = x*x*W**2*(x-1)**e*(W-1)**13*(d-1)**18*(d-2)**2*(d*d-3*d+1)**14*phi**2
            if index == 1:
                twice = curve(curves[1],x)+(x-W)*curve(curves[0],x)
                assert 2*det == scale*twice, (index,x)
            else:
                assert det == scale*curve(curves[2],x), (index,x)
        print("D%d: t = -2 through %d, %d identities in Z[w], bounds %s." %
              (index,-bounds[0]-2,bounds[0]+1,bounds),flush=True)
    print("Both determinant identities hold in Z[t,w].")


if __name__ == "__main__":
    main()
