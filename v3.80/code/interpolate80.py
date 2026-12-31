"""GST v3.80. Test the nonzero-scalar obstruction for any six pairs.

Linux or WSL, Python 3.10+. Use exact rational data in x=X/Y with all ten
input sextic degrees preserved. Both dictionaries have increasing integer
pairs as keys. Supply the constants from the constant test. weighted77
sets the soft address-space limit to at most 27,500,000,000 bytes.
"""
from weighted77 import E, V, x, pol, validate, qforms, kappa
from pair80 import _edges, _wronskian
from math import prod

if not __debug__:
    raise RuntimeError("Run without -O")

__all__ = ["x", "interpolate80"]


def _first(b, omitted, w, q):
    """Solve 2 z_1 w_k = Q_1k modulo each omitted factor by polynomial CRT."""
    z, modulus = pol(0), pol(1)
    for e in omitted:
        k = next(k for k in V if (1 in e) != (k in e))
        factor = b[e]
        # The new representative is z + modulus * correction.
        inverse = (2*w[k]*modulus).invert(factor)
        correction = ((q[1, k]-2*w[k]*z)*inverse).rem(factor)
        z += modulus*correction
        modulus *= factor
    if z.degree() >= modulus.degree():
        raise ArithmeticError("unexpected CRT degree")
    return z


def _square(z1, w1, d):
    """Lift the square of z_1/w_1 from degree <24 to degree at most 8."""
    h = ((z1*w1.invert(d)).rem(d)**2).rem(d)
    return None if h.is_zero or h.degree() > 8 else h


def _interpolate(b, constants, edges, w, q):
    """Internal computation for validated inputs with prescribed w and Q."""
    omitted = tuple(e for e in E if e not in edges)
    d = prod(b[e] for e in omitted)
    if any(d.gcd(w[i]).degree() != 0 for i in V):
        return None
    z = {1: _first(b, omitted, w, q)}
    if z[1].degree() > 14:
        return None
    for k in V[1:]:
        z[k], rest = (z[1]*w[k]-q[1, k]).div(w[1])
        # When w_1 vanishes at infinity, exact affine division alone
        # does not ensure divisibility in homogeneous degree 24.
        if not rest.is_zero or z[k].degree() > 14:
            return None
    if any(z[i]*w[j]-z[j]*w[i] != q[i, j] for i, j in E):
        return None
    h = _square(z[1], w[1], d)
    if h is None:
        return None
    s = {}
    for i in V:
        t, rest = (z[i]**2-h*w[i]**2).div(d)
        if not rest.is_zero or t.degree() > 4:
            return None
        s[i] = t.mul_ground(1/kappa(constants, i))
    if all(f.is_zero for f in s.values()):
        raise ArithmeticError("the normalized scalar requires a nonzero syzygy")
    return z, h, s


def interpolate80(b, constants, selected):
    """Return (z, H, s) if the nonzero-scalar branch occurs, else None.

    Homogenize the five z entries to degree 14, H to degree 8 and the
    five s entries to degree 4. A result certifies a raw false positive.
    This test alone does not address the zero-scalar branch. For an
    omitted triangle with a pendant edge it covers every false positive.
    """
    edges = _edges(selected, (6,))
    _, b, constants = validate((2,)*5, b, constants)
    w = {i: _wronskian(b, constants, i) for i in V}
    return _interpolate(b, constants, edges, w, qforms(b, constants))


def _checks():
    from itertools import combinations
    from sympy import Rational

    # Independent synthetic CRT residues for every choice. For all cross
    # indices k the residue is prescribed by q[1,k] = 2*w[k]*target.
    b = {e: pol(x**6-2**n*x**4-1) for n, e in enumerate(E)}
    w = {i: pol((x+i+2)**10) for i in V}
    target = pol(x**14+2*x**7-3)
    q = {(1, k): 2*w[k]*target for k in V[1:]}
    total = special = 0
    for omitted in combinations(E, 4):
        assert _first(b, omitted, w, q) == target
        degrees = sorted(sum(i in e for e in omitted) for i in V)
        special += degrees == [0, 1, 2, 2, 3]
        total += 1
    assert (total, special) == (210, 60)
    print("CRT recovery: 210 selections, including 60 omitted triangles with a pendant edge.")

    # On a four-cycle put P_i equal to the product of incident factors
    # and N_i to the product of the other two. With H=1 use
    # z_i+w_i=P_i, z_i-w_i=N_i. The isolated label has z=w=1.
    # The synthetic minors are defined by z and w, independently of b.
    constants = {e: Rational(n+2, n+1) for n, e in enumerate(E)}
    positive = negative = 0
    for isolate in V:
        a, c, f, g = [j for j in V if j != isolate]
        omitted = ((a, c), (c, f), (f, g), (a, g))
        edges = tuple(e for e in E if e not in omitted)
        d = prod(b[e] for e in omitted)
        z, w = {isolate: pol(1)}, {isolate: pol(1)}
        for i in V:
            if i == isolate:
                continue
            p = prod(b[e] for e in omitted if i in e)
            n = prod(b[e] for e in omitted if i not in e)
            z[i], w[i] = (p+n).mul_ground(Rational(1, 2)), (p-n).mul_ground(Rational(1, 2))
            assert w[i].degree() == 10 and z[i]**2-w[i]**2 == d
        q = {(i, j): z[i]*w[j]-z[j]*w[i] for i, j in E}
        result = _interpolate(b, constants, edges, w, q)
        assert result is not None
        got, h, s = result
        assert got == z and h == pol(1)
        assert all(s[i].mul_ground(kappa(constants, i)) == pol(int(i != isolate)) for i in V)
        positive += 1

        def reject(w0, q0):
            nonlocal negative
            assert _interpolate(b, constants, edges, w0, q0) is None
            negative += 1

        reject({**w, 5: b[omitted[0]]}, q)  # nonunit at an omitted factor
        reject(w, {**q, (2, 3): q[2, 3]+pol(1)})  # incompatible minor
        reject(w, {**q, (1, 2): q[1, 2]+d})  # affine or infinity division
        high = {(1, k): 2*w[k]*x**15 for k in V[1:]}
        reject(w, {**q, **high})  # CRT degree 15
        assert _square(pol(x**4), pol(1), d) == pol(x**8)
        assert _square(pol(x**5), pol(1), d) is None
    assert (positive, negative) == (5, 20)
    print("Five synthetic reconstructions, including w_1 with all ten zeros at infinity.")
    print("20 rejection controls. Five square lifts of degree 8 and five rejected at degree 10.")

    for selection in (None, E[:5], E[:5]+E[:1], E[:6]):
        try:
            interpolate80(b, constants, selection)
        except ValueError:
            pass
        else:
            raise AssertionError("invalid selection or input accepted")
    print("Four selection or input controls.")
    print("Synthetic CRT and determinant data only. No global sextic example is asserted.")


if __name__ == "__main__":
    _checks()
