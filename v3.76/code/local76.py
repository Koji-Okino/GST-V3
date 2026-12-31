"""Exact local models for GST v3.76. No global sextic input is inferred."""
from itertools import combinations
from math import prod
import resource

soft, hard = resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,
                   (min(n for n in (soft, hard, 27_500_000_000) if n >= 0), hard))
if not __debug__:
    raise RuntimeError("Run without -O")

from sympy import ZZ, ring

R, z = ring("z", ZZ)
I = (1, 2, 3, 4, 5)
E = tuple(combinations(I, 2))


def order(p):
    return min((m[0] for m in p), default=float("inf"))


def model(edge, r):
    # At z=0 the two classes approach the coordinate axes.
    h = z**r
    other = tuple(i for i in I if i not in edge)
    V = {i: (R.one, i*h) if i in edge else (i*h, R.one) for i in I}
    Q = {(i, j): a*d - b*c for i, (a, b) in V.items()
         for j, (c, d) in V.items()}
    for i, j in E:
        assert order(Q[i, j]) == (r if (i in edge) == (j in edge) else 0)

    # Clear denominators in sum_j Q_ij t_j / prod_{k != j} Q_jk = 0.
    # This is the kernel condition from GST v3.75, Section 6. No choice
    # of global input polynomials or constant normalization is required.
    weights = {j: (-1)**(j-1) * prod(Q[e] for e in E if j not in e) for j in I}
    D = prod(Q[e] for e in E)
    assert all(weights[j]*prod(Q[j, k] for k in I if k != j) == D for j in I)

    def kernel(t, i):
        return sum(Q[i, j]*weights[j]*t[j] for j in I)

    def linear(t, i, j, k):
        return Q[i, k]**2*t[j] - Q[j, k]**2*t[i]

    tests = [(i, j, k) for group, opposite in ((edge, other), (other, edge))
             for i, j in combinations(group, 2) for k in opposite]
    assert len(tests) == 9 and tests[0][:2] == edge

    # q(X,Y) = u X^2 + 2 (p/h) XY + v Y^2. Here B=h locally.
    # l=0 gives a full pole, 0<l<r a partial pole, l=r a regular
    # rank-two form. The final case is (2X+3Y)^2.
    for l in range(r+2):
        if l <= r:
            u, p, v = 2+z, z**l, 3+z**2
        else:
            u, p, v = 4*R.one, 6*h, 9*R.one
        t = {}
        for i, (a, b) in V.items():
            assert a*b == i*h
            t[i] = u*a*a + 2*p*i + v*b*b
            assert h*t[i] == h*(u*a*a + v*b*b) + 2*p*a*b
        assert all(not kernel(t, i) for i in I)

        delta = 4*(p*p - h*h*u*v)
        if l <= r:
            assert order(delta) == 2*l
        else:
            assert not delta
        for i, j, k in combinations(I, 3):
            a, b, c = Q[i, k], Q[j, k], Q[i, j]
            N = (a*a*t[j] + b*b*t[i] - c*c*t[k])**2 - 4*a*a*b*b*t[i]*t[j]
            assert h*h*N == delta*(a*b*c)**2

        orders = [order(linear(t, *test)) for test in tests]
        # The first residual uses the distinguished pair and one pivot.
        # Every same-class pair and every opposite-class pivot must agree.
        assert [min(r, n) for n in orders] == [min(r, l)]*len(tests)
        assert (orders[0] >= r) == all(n >= r for n in orders) == (order(delta) >= 2*r)

    # Negative control. Break the syzygy at one outside label. The
    # distinguished pair still passes while another class test fails.
    t[other[0]] += 1
    assert kernel(t, edge[0])
    assert all(order(linear(t, *a)) >= r for a in tests[:3])
    assert any(order(linear(t, *a)) < r for a in tests[3:])


if __name__ == "__main__":
    cases = partial = controls = 0
    for e in E:
        for r in range(1, 7):
            model(e, r)
            cases += r+2
            partial += r-1
            controls += 1
    print(f"Local models: {cases}, all ten pairs, multiplicities 1 through 6.")
    print(f"Full poles {controls}, partial poles {partial}, regular rank two {controls}, rank one {controls}.")
    print(f"Kernel rows {5*cases}, discriminant identities {10*cases}, linear residuals {9*cases}.")
    print(f"Broken-syzygy controls {controls}. No global sextic example is asserted.")
