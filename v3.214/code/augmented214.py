"""A first derivative in the raw moment model at zero and nonzero epsilon."""
from fractions import Fraction
from math import comb, prod
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Run without -O or -OO.")
if Path(__file__).with_name('limit.py').exists():
    run_path(str(Path(__file__).with_name('limit.py').resolve()))

from flint import fmpz_mat, fmpq_mat, fmpz_mpoly_ctx, nmod_mat


def partitions(total, least=2):
    if total == 0:
        yield ()
    for j in range(least, total + 1):
        for tail in partitions(total-j, j):
            yield (j,) + tail


def moments(p, k, H):
    # Set M=2p and epsilon=H/M, allowing H=0. Use the elementary
    # symmetric functions in the unit nodes together with v.
    M = 2*p
    ctx = fmpz_mpoly_ctx.get(tuple(['v'] + ['a'+str(i) for i in range(1,p+1)]))
    v, *a = ctx.gens()
    powers = [ctx.constant(p)]
    raw = [ctx.constant(M)]
    for j in range(1,k+1):
        # Newton sums for the p unit nodes.
        s = sum((-1)**(i-1) * a[i-1] * (powers[j-i] if i < j else j)
                for i in range(1,min(j,p)+1))
        powers.append(s)
        raw.append(M**j*s + M*H**(j-1)*v**j)

    # Center at (a_1+v)/M. Each moment is multiplied by M**j,
    # a fixed integer scale independent of the mass variable mu.
    shift = [(-a[0]-v)**i for i in range(k+1)]
    P = [sum(comb(j,r)*shift[j-r]*raw[r] for r in range(j+1)) for j in range(k+1)]
    assert not P[1]
    # At x_i=1 and v=0, the unscaled moment before differentiation is
    # p*(1-p/mu)**j+(mu-p)*(-p/mu)**j. Differentiate, then set mu=M.
    point = (0,) + tuple(comb(p,i) for i in range(1,p+1))
    value = [z(*point) for z in P]
    assert value == [p**(j+1)*(1+(-1)**j) for j in range(k+1)]
    derivative = [p**j*((-1)**j + (j if j%2 else 0)) for j in range(k+1)]
    return P, value, derivative


def pivots(a):
    b,r = a.rref()
    j = 0
    for i in range(r):
        while not b[i,j]:
            j += 1
        yield j
        j += 1


def exact_ranks(rows,derivative):
    # A modular nonsingular minor gives a lower bound. Recover both
    # relations over Q and check every coefficient over Z.
    prime = 65521
    a = nmod_mat([[int(x)%prime for x in row] for row in rows],prime)
    cols = list(pivots(a))
    b = nmod_mat([[int(a[i,j]) for i in range(len(rows))] for j in cols],prime)
    basis = list(pivots(b))
    missing = [i for i in range(len(rows)) if i not in basis]
    assert len(missing) == 2 and len(cols) == len(basis)
    assert nmod_mat([[int(a[i,j]) for j in cols] for i in basis],prime).rank() == len(cols)
    left = fmpq_mat([[rows[i][j] for i in basis] for j in cols])
    right = fmpq_mat([[rows[i][j] for i in missing] for j in cols])
    u,den = left.solve(right,algorithm="dixon").numer_denom()
    ker = fmpz_mat(2,len(rows))
    for h,i in enumerate(missing):
        ker[h,i] = den
        for r,idx in enumerate(basis):
            ker[h,idx] = -u[r,h]
    assert den != 0 and (ker*fmpz_mat(rows)).is_zero()
    assert not (ker*fmpz_mat(len(rows),1,derivative)).is_zero()
    return len(cols),len(cols)+1


def check(p,H):
    k = 4*p+5
    P, value, derivative = moments(p,k,H)
    products = list(partitions(k))
    rows, index, derivative_column = [], {}, []
    for q in products:
        coeffs = prod(P[j] for j in q).to_dict()
        for m in coeffs:
            index.setdefault(m,len(index))
        rows.append(coeffs)
        derivative_column.append(sum(derivative[j]*prod(value[i] for i in q[:b]+q[b+1:])
                                     for b,j in enumerate(q)))
    matrix = [[r.get(m,0) for m in index] for r in rows]
    del rows
    rank, augmented = exact_ranks(matrix,derivative_column)
    print("p epsilon weight products columns rank augmented",
          p,Fraction(H,2*p),k,len(products),len(index),rank,augmented,flush=True)
    assert rank == len(products)-2 and augmented == rank+1


if __name__ == "__main__":
    for p in (3,4,5):
        for H in (0,4*p+7):
            check(p,H)
