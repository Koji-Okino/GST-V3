"""One-order-earlier tests over Q[s]/s^m, for freely chosen incidence directions.

Run with incidence.py and limit.py from the accompanying distribution.
All series start at order zero. The three matrix tests lift kernel vectors
with their free coordinates fixed. This is equivalent to testing the next
minors, via elimination using a maximal minor invertible at s=0.
"""
import limit
from sympy import Matrix, zeros
from incidence import Incidence, t, pol, readpoly, coeffs, vec, dot, rank, trial

ZERO = pol(0)


def divide(num, den):
    """Division in the variable t by a series of monic, fixed-degree divisors."""
    assert den[0].is_monic and all(a.degree() < den[0].degree() for a in den[1:])
    quot, rem = [], []
    for k, a in enumerate(num):
        v = a - sum((den[h]*quot[k-h] for h in range(1, k+1)), ZERO)
        q, r = v.div(den[0])
        quot.append(q)
        rem.append(r)
    return quot, rem


def mul(a, b):
    assert len(a) == len(b)
    return [sum((a[h]*b[k-h] for h in range(k+1)), ZERO) for k in range(len(a))]


def moving_matrices(obj, jets, sextic):
    """Reconstruct the incidence matrix and the split matrices from the jet."""
    m = len(jets) + 1
    forms = [obj.F] + [vec(v, 9) for v in jets]
    A = [zeros(54, 52) for _ in range(m)]
    M = {d: [zeros(38, 4*(d+1)) for _ in range(m)] for d in ([8, 6] if sextic else [8])}
    row, top = 0, 0
    for name, c, direction, i, _, col in obj.blocks:
        n = c.degree()
        den = [c] + [ZERO if col is None else readpoly(v[col:col+n]) for v in jets]
        square = mul(den, den)
        for power in range(9):
            unit = [pol(t**power)] + [ZERO]*(m-1)
            rem = divide(unit, square)[1]
            for d, mats in M.items():
                if power <= d:
                    for k, mat in enumerate(mats):
                        r = Matrix(coeffs(rem[k], 2*n))
                        for j, a in enumerate(direction):
                            if a:
                                mat[top:top+2*n, j*(d+1)+power] = a*r
        top += 2*n
        powers = [divide([pol(t**p)] + [ZERO]*(m-1), den)[1] for p in range(9)]
        for j in range(4):
            if j == i:
                continue
            T, rem = divide([f[j]-f[i]*direction[j] for f in forms], den)
            assert all(a.is_zero for a in rem)
            for power, remainders in enumerate(powers):
                for k, r in enumerate(remainders):
                    column = Matrix(coeffs(r, n))
                    A[k][row:row+n, 9*j+power] = column
                    A[k][row:row+n, 9*i+power] = -direction[j]*column
            if col is not None:
                for power in range(n):
                    rem = divide([q*pol(t**power) for q in T], den)[1]
                    for k, r in enumerate(rem):
                        A[k][row:row+n, col+power] = -Matrix(coeffs(r, n))
            row += n
    assert row == 54 and top == 36 and A[0] == obj.A
    for d, mats in M.items():
        for h in range(2):
            for j, a in enumerate(obj.inf):
                mats[0][36+h, j*(d+1)+d-h] = a
        assert mats[0] == obj.matrix(d)
    return A, M


class Pivot:
    """Fixed nonsingular block, computed over Q."""
    def __init__(self, A):
        self.A = A
        self.cols = list(A.to_DM().rref()[1])
        self.rows = list(A.T.to_DM().rref()[1])
        self.inv = A[self.rows, self.cols].inv(method='DM')

    def solve(self, b):
        x = zeros(self.A.cols, b.cols)
        y = self.inv*b[self.rows, :]
        for j, c in enumerate(self.cols):
            x[c, :] = y[j, :]
        return x, self.A*x == b

    def kernel_jets(self, mats):
        """Test all base kernel vectors at once, one more coefficient per step."""
        assert self.A == mats[0]
        free = [i for i in range(self.A.cols) if i not in self.cols]
        base = zeros(self.A.cols, len(free))
        for j, c in enumerate(free):
            base[c, j] = 1
        x, ok = self.solve(-self.A*base)
        assert ok
        lifts = [base+x]
        for k in range(1, len(mats)):
            rhs = -sum((mats[h]*lifts[k-h] for h in range(1, k+1)),
                       zeros(self.A.rows, len(free)))
            x, ok = self.solve(rhs)
            if not ok:
                break
            lifts.append(x)
        return lifts


def direct_jets(obj, bound):
    """Solve for successive ordinary coefficients with one fixed free coordinate."""
    v, = obj.tangents
    block = Pivot(obj.A)
    j, = set(range(52)).difference(block.cols)
    jets = [v/v[j]]
    for m in range(2, bound+1):
        forms = [obj.F] + [vec(u, 9) for u in jets] + [[ZERO]*4]
        residual = []
        for _, c, e, i, _, col in obj.blocks:
            n = c.degree()
            den = [c] + [ZERO if col is None else readpoly(u[col:col+n]) for u in jets] + [ZERO]
            for h in range(4):
                if h == i:
                    continue
                rem = divide([f[h]-f[i]*e[h] for f in forms], den)[1]
                assert all(x.is_zero for x in rem[:-1])
                residual.extend(coeffs(rem[-1], n))
        u, ok = block.solve(-Matrix(residual))
        if not ok:
            return jets, m
        jets.append(u)
    raise AssertionError("Increase the test range")


def cofactors(F, G, X):
    mat = Matrix([[p.as_expr() for p in row] for row in (F, G, X)])
    return [pol((-1)**j*mat[:, [h for h in range(4) if h != j]].det())
            for j in range(4)]


def determinant(obj, v, second=None):
    F, X = obj.F, vec(v, 9)
    dF = [p.diff() for p in F]
    W = cofactors(F, dF, X)
    if second is not None:
        # Only used when the constant term of the cofactor row vanishes.
        assert all(p.is_zero for p in W)
        W = [p+2*q for p, q in zip(cofactors(F, [a.diff() for a in X], X),
                                   cofactors(F, dF, vec(second, 9)))]
    W = [p.exquo(obj.P) for p in W]
    assert all(p.degree() <= 6 for p in W)
    assert obj.matrix(6)*Matrix([x for p in W for x in coeffs(p, 7)]) == zeros(38, 1)
    return any(not p.is_zero for p in W)


def test(name, forms, double, expected):
    nodes = ([(0, 2)]+[(i, 1) for i in range(1, 17)] if double else
             [(i, 1) for i in range(1, 19)])
    blocks = [(str(i), (t-i)**n, [pol(p).eval(i) for p in forms], i in (1, 2))
              for i, n in nodes]
    obj = Incidence(forms, blocks)
    a, b = rank(obj.A), rank(obj.M)
    assert (a, b) == expected[:2]
    if a != 51:
        assert expected[2] is None
        print(name, int(double), a, b, '-', '-', '-', '-', '-')
        return
    jets, first = direct_jets(obj, 6)
    assert first == expected[2] == trial(obj, 6)
    nonzero = determinant(obj, jets[0])
    assert nonzero == expected[3]
    sextic = rank(obj.matrix(6)) == 27
    assert sextic == (len(expected) == 5)
    if sextic:
        assert jets[0][-1] == 1 and all(j[-1] == 0 for j in jets[1:])
    A, M = moving_matrices(obj, jets, sextic)
    jumps = []
    for mat in [A, M[8]] + ([M[6]] if sextic else []):
        lifts = Pivot(mat[0]).kernel_jets(mat)
        target = expected[4] if len(jumps) == 2 else first-1
        assert len(lifts) == target
        jumps.append(len(lifts))
    if nonzero and first > 2:
        R, S = (vec(lift[:, 0], 7) for lift in lifts[:2])
        Q, tests = obj.three(jets[0], R)
        assert not any(tests)
        assert dot(S, vec(jets[0], 9)) == -2*Q
        assert dot(R, vec(jets[1], 9)) == Q
        assert not Q.is_zero
        print('Nonzero remainder degree', Q.degree(), 'and SX = -2Q, RY = Q.')
    if sextic and not nonzero:
        assert determinant(obj, jets[0], jets[1])
        print('The first nonzero coefficient of the determinant row has order one.')
    if not sextic:
        jumps.append('-')
    print(name, int(double), a, b, int(nonzero), first, *jumps, flush=True)


def main():
    print('Artificial examples only. Jump = first nonzero coefficient of a next minor.')
    print('name double rankA rankM8 nonzeroW first_failure jumpA jumpM8 jumpM6')
    b = t**5+2
    test('balanced', [1, t, t**8, t**9], False, (52, 34, None))
    f = [1, t**2, t**8, t**9+t**3]
    test('one-cusp', f, False, (51, 33, 2, False))
    test('one-cusp', f, True, (52, 34, None))
    test('two-orders', [1, t**3, t**8+t**4, t**9], False, (50, 32, None))
    test('plane', [b, b*(t+t**3), b*t**4, t**9], False, (51, 33, 2, True, 1))
    for name, f, failures in [
        ('higher-contact', [1, t**2, t**8+t**5, t**9], [3, 2]),
        ('even-contact', [1, t**2, t**8+t**4, t**9], [5, 4])]:
        for double, m in enumerate(failures):
            test(name, f, bool(double), (51, 33, m, False))
    u = [t**4, t**3*(t+1)+t*(t+1)**3, (t+1)**4+t*(t+1)**3]
    b = t*(t+1)*(2*(t+1)**3+2*t**2*(t+1)+t**3)
    test('curvature', [b*p for p in u]+[t**9+2], False, (51, 33, 3, True, 2))
    u[2] = (t+1)**4
    b = t*(t+1)**2*(t**2+(t+1)**2)
    test('ramified', [b*p for p in u]+[t**9+2], False, (51, 33, 4, False, 2))
    print('Eleven base rank checks. Eight nullity-one comparisons including three sextic tests.')
    print('Ramified example: the sextic test would stop one order too early.')


if __name__ == '__main__':
    main()
