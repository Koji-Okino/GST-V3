"""Polynomial certificates for the centered moment ranks in Section 8.

Compare each fraction-free determinant with its stated product up to sign.
A second calculation uses the binomial transform of the raw moments,
four-variable multiplication and subset expansion of the determinant.
All polynomials have integer coefficients.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from math import comb, prod
from flint import fmpz_mpoly_ctx


def products(a,b):
    c = 1-a-b
    D = a*b*c
    E = (1-a)*(1-b)
    L = (a-b)*(1-a-2*b)*(1-2*a-b)
    R2 = (1-2*a)*(1-2*b)
    W = a+b
    P = c*(W-9*a*b)+a*b
    return {
        4:D*E*(a-b), 5:D*E*(a-b)*R2,
        6:2*D**3*E*L*(a-2*b),
        7:D**3*E*L*(2*a-b)*R2*(1-3*a)*(1-4*a),
        8:2*D**6*E**2*L**2*W*(a-3*b),
        9:D**7*E**2*L**3*W*R2*(2*a-7*b)*(1-2*W),
        10:4*D**10*E**3*L**3*W**2*(a-4*b)*P,
    }


R = fmpz_mpoly_ctx.get(('a', 'b'))
a, b = R.gens()
o = b ** 0
c = 1 - a - b

def parts(k, i=2):
    if k == 0:
        yield ()
    for j in range(i, k + 1):
        for z in parts(k - j, j):
            yield ((j,) + z)

def power(j):
    return [comb(j, t) * (a * (1 - a) ** t * (-b) ** (j - t) + b * (-a) ** t * (1 - b) ** (j - t) + c * (-a) ** t * (-b) ** (j - t)) for t in range(j + 1)]

def row(part):
    x = [o]
    for j in part:
        y = power(j)
        r = [o * 0 for k in range(len(x) + j)]
        for v, w in enumerate(x):
            for l, t in enumerate(y):
                r[v + l] = r[v + l] + w * t
        x = r
    return x

def det(rows):
    A = [list(r) for r in rows]
    d = o
    for j in range(len(A) - 1):
        if not A[j][j]:
            lk = next((i for i in range(j + 1, len(A)) if A[i][j]), None)
            if lk is None:
                return 0 * o
            A[j], A[lk] = (A[lk], [-x for x in A[j]])
        for t in range(j + 1, len(A)):
            for k in range(j + 1, len(A)):
                num = A[t][k] * A[j][j] - A[t][j] * A[j][k]
                A[t][k] = num / d
                assert A[t][k] * d == num
        d = A[j][j]
    return A[-1][-1]


def alternate(partitions, cols):
    A,B,u,v = fmpz_mpoly_ctx.get(('a','b','u','v')).gens()
    X = A*u+B*v
    raw = [1]+[A*u**j+B*v**j for j in range(1,11)]
    moments = [sum(comb(j,h)*(-X)**(j-h)*raw[h] for h in range(j+1))
               for j in range(11)]
    values = {0:o}
    for part in partitions:
        poly = prod(moments[i] for i in part).to_dict()
        row2 = [R.from_dict({(h,l):z for (h,l,t,w),z in poly.items() if t==r})
                for r in cols]
        nxt = {}
        for mask,coef in values.items():
            for i,entry in enumerate(row2):
                if mask & (1<<i):
                    continue
                m = mask | (1<<i)
                sign = (-1)**((mask>>i).bit_count())
                nxt[m] = nxt.get(m,0)+sign*coef*entry
        values = nxt
    return values[(1<<len(cols))-1]


for k in range(4,11):
    choices = list(parts(k))
    cols = [0,*range(2,k-2),k]
    if k == 5:
        cols = [0,5]
    if k == 7:
        cols = [0,4,5,7]
    ii = list(range(len(cols))) if k!=10 else [0,1,2,3,4,5,7,9]
    selected = [choices[j] for j in ii]
    matrix = [[r[t] for t in cols] for r in map(row,selected)]
    actual = det(matrix)
    expect = products(a,b)[k]
    assert actual and actual == alternate(selected,cols)
    assert actual == expect or actual == -expect
    print(k, 'rows', ii, 'columns', cols, 'sign', 1 if actual == expect else -1)
print("Seven polynomial determinants agree by both methods.")


def grid_check():
    """Signed check of (51) using only integer determinants.

    For raw moment r_j, use p_j = r_j - sum_{h<j} binom(j,h) X^(j-h) p_h.
    Induction bounds deg_(a,b) p_j by j. An order-d minor in weight k
    has total degree <= d*k. Check the same bound on the target products.
    For degree <= N, evaluation at all (a,b) >= 0 with a+b <= N is injective.
    Indeed the basis binom(a,i) binom(b,j), i+j <= N, has unit triangular
    evaluation matrix in total-degree order. These points are algebraic
    interpolation nodes, not additional semigroup cases.
    """
    from flint import fmpz_mat, fmpz_poly
    # Coefficients in u at v=1 recover the entire homogeneous row.
    columns = {4:[0,4], 5:[0,5], 6:[0,2,3,6], 7:[0,4,5,7],
               8:[0,2,3,4,5,8], 9:[0,2,3,4,5,6,9], 10:[0,2,3,4,5,6,7,10]}
    orders = {k:k*len(ts) for k,ts in columns.items()}
    signs = {4:-1, 5:-1, 6:-1, 7:-1, 8:-1, 9:1, 10:-1}
    table = {}
    for k,ts in columns.items():
        assert max(sum(m) for m in products(a,b)[k].monoms()) <= orders[k]
        rows = list(parts(k))
        indices = [0,1,2,3,4,5,7,9] if k == 10 else range(len(ts))
        table[k] = [rows[i] for i in indices]
    count = dict.fromkeys(table,0)
    u = fmpz_poly([0,1])
    for total in range(max(orders.values()) + 1):
        for A in range(total+1):
            B = total-A
            X = A*u+B
            powers = [X**i for i in range(11)]
            centered = [fmpz_poly([1])]
            for j in range(1,11):
                raw = A*u**j+B
                centered.append(raw-sum(comb(j,h)*powers[j-h]*centered[h] for h in range(j)))
            assert centered[1] == 0
            target = products(A,B)
            for k,rows in table.items():
                if total > orders[k]:
                    continue
                polys = [prod(centered[h] for h in row) for row in rows]
                mat = fmpz_mat([[p[t] for t in columns[k]] for p in polys])
                assert mat.det() == signs[k]*target[k], (k,A,B)
                count[k] += 1
    assert count == {k:comb(N+2,2) for k,N in orders.items()}
    print("Signed grid checks by weight 4..10",*count.values(),"total",sum(count.values()))


def boundary_check():
    """Cubic independence on page 27 and the exceptional substitution (54)."""
    import sympy as sp
    a,b = sp.symbols("a b")
    assert sp.cancel(3*b-(2*b-a)*3*b/(1-a)-3*b*(1-2*b)/(1-a)) == 0
    v = 4*(1-a)/5
    X = a+v/4
    def term(j):
        return prod(4*a-h for h in range(j))/sp.factorial(j)
    def raw(j):
        return (-1)**j*(term(j)+v*term(j-1))
    assert sp.expand(raw(5)) == 0
    val = (raw(7)-2*X*raw(6)+X**2*raw(5))/term(4)
    assert sp.cancel(val-8*(a-1)*(4*a+1)*(8*a-3)/875) == 0
    print("Cubic diagonal coefficient and equation (54) verified symbolically.")


grid_check()
boundary_check()
