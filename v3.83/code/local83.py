"""Check exact orders at t=0 on sample polynomial jets over the rationals.

Two nodes tend to 3 and three to -1.  All differences within either
class have order r.  The quartic uses all five derivatives.  For A and b
we interpolate just the pair and the first two outside nodes.  We test
the outside expression for W as written, without assuming that the fifth
derivative fits this cubic or that the jets come from a global family.
"""
from math import inf, prod
from rebuild import ROOT  # Importing rebuild sets the memory limit.
from sympy import QQ
from sympy.polys.fields import field

if not __debug__:
    raise RuntimeError("Run without -O")

F, t = field("t", QQ)


def order(x):
    """Return the valuation of a rational function at zero."""
    return min(x.numer)[0] - min(x.denom)[0] if x else inf


def check(r):
    f = [3 + t + t**r * a for a in (2, -3)]
    f += [-1 + 2*t + t**r * a for a in (1+t, 3, 5+t)]

    def weights(n):
        return [x.diff(t) / prod(x-y for y in f[:n] if y != x) for x in f[:n]]

    for i in range(5):
        for j in range(i):
            assert order(f[i]-f[j]) == (r if (i < 2) == (j < 2) else 0)
    q = weights(5)
    assert all(order(x) >= -r for x in q[:2])
    assert order(sum(q[2:])) >= -r
    assert order(sum(q)) == -r  # These jets attain the bound.

    c = weights(4)
    A = sum(c)
    b = sum(w*(x-sum(f[:4])) for w, x in zip(c, f))
    K = [A*(x-sum(f))/2 - 2*b/3 for x in f]
    assert order(A - 2*r/(16*t)) >= 0
    assert all(order(x-r/(4*t)) >= 0 for x in K[:2])
    assert all(order(x) >= 0 for x in K[2:])
    k, l = K[2:4]
    delta = k-l
    assert all(order(x) == r-1 for x in (delta, k-K[4], l-K[4]))
    terms = (A*k.diff(t), -k*A*delta.diff(t)/delta,
             k*l*(4*(k+l)-3*sum(K)))
    assert min(map(order, terms)) >= -min(r, 2)
    assert order(sum(terms)) == -min(r, 2)
    print(f"r={r}  quartic={order(sum(q))}  outside difference={order(delta)}"
          f"  W expression={order(sum(terms))}")


if __name__ == "__main__":
    print("Orders at zero for six local samples using a four-node cubic.")
    for r in range(1, 7):
        check(r)
    print("All local order bounds passed.")
