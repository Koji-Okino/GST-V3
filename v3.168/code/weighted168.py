"""Integer equations for the final type III case and a full rank certificate."""
import limit
from functools import lru_cache
import flint as f

ctx = f.fmpz_mpoly_ctx.get(("a", "b", "c", "d", "x"))
a, b, c, d, x = ctx.gens()
T = 1+x
Q = 1+a*x+b*x**2+c*x**3+d*x**4
R = x*Q


def der(F):
    return F.derivative(4)


def cf(P, k):
    """Coefficient of x^k as a polynomial in the same ring."""
    return ctx.from_dict({z[:4]+(0,): v for z, v in P.to_dict().items() if z[4] == k})


def degree(P):
    assert P.degrees()[4] == 0
    return max(sum((i+1)*h for i, h in enumerate(z)) for z in P.to_dict())


J = 34*Q-x*der(Q)
N = 3*T*(der(J)*R-J*der(R))+3*J*R+2*J*(J*T-30*R)
assert cf(N, 0) == 2210 and N.degrees()[4] == 8

# Square root recursion (28), retaining the last four equations.
D = 4420
s = [x*0+1]
eq = []
for k in range(1, 9):
    convolution = sum(s[i]*s[k-i] for i in range(1, k) if i <= 4 and k-i <= 4)
    v = cf(N, k)*pow(D, 2*k-2)-2210*convolution
    if k <= 4:
        s.append(v)
    else:
        eq.append(v.primitive()[1])


def op(V):
    """The operator of (30)."""
    B = R*V
    A = 15*B+T*(J*V-3*der(B))
    return 6*der(A)-30*(J*V-3*der(B))-15*J*V


L = [op(x**k) for k in range(11)]
assert max(h.degrees()[4] for h in L) == 13
V = [x*0+1]
for j in range(14):
    w = sum(cf(L[i], j)*V[i] for i in range(len(V)))
    if j < 10:
        k = j+1
        e = 6*k*(31-3*k)
        assert cf(L[k], j) == e and all(not cf(h, j) for h in L[k+1:])
        # Clear the scalar denominator for the entire partial solution.
        V = [e*v for v in V]+[-w]
    else:
        eq.append(w.primitive()[1])
assert list(map(degree, eq)) == [5, 6, 7, 8, 11, 12, 13, 14]
print("Eight integer equations of weights", *map(degree, eq))


@lru_cache(None)
def keys(m):
    """All exponents of weight at most m, including the constant."""
    return [(i, j, k, l)
            for l in range(m//4+1)
            for k in range((m-4*l)//3+1)
            for j in range((m-4*l-3*k)//2+1)
            for i in range(m-4*l-3*k-2*j+1)]


def matrix(m, p=10007):
    basis = keys(m)
    index = {k: i for i, k in enumerate(basis)}
    rows = sum(len(keys(m-degree(g))) for g in eq)
    M = f.nmod_mat(rows, len(basis), p)
    row = 0
    for g in eq:
        terms = g.to_dict()
        for A, B, C, D in keys(m-degree(g)):
            for (i, j, k, l, _), v in terms.items():
                M[row, index[i+A, j+B, k+C, l+D]] = int(v) % p
            row += 1
    assert row == rows and basis[0] == (0, 0, 0, 0)
    return M


assert f.fmpz(10007).is_prime()
M = matrix(18)
assert (M.nrows(), M.ncols(), M.rank()) == (659, 515, 515)
print("Weight 18: 659 by 515, rank 515 modulo 10007. Last row III excluded.")
