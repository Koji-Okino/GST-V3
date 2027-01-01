"""Exact direct checks of the local series at atoms, over Q.

Treat every 2 <= s <= n <= 9 with 1 <= r <= n, h = ceil(sr/n) <= 5,
and h(r) < h(i)+h(r-i) for every 0 < i < r. Here l = nh-sr.
Z is monic of degree r, with z1 allowed. V is monic of degree h,
with v1 zero. The equations are Z | Z'V and Z^s | V^n.

Use lexicographic order with T first, so ordinary monic univariate
division agrees with multivariate division by the same polynomial.
Compute both remainders without using the predicted series.
Eliminate variables by equations linear in a variable with nonzero
scalar coefficient. In every weight, take the rank of all monomial
multiples of the remaining equations. Once D consecutive weights vanish,
where D is the largest variable weight, every higher monomial vanishes.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from collections import defaultdict
from functools import cache
from math import comb, lcm
from flint import fmpq_mpoly_ctx, fmpz_mat, fmpz_poly


def inputs():
    for n in range(2, 10):
        for s in range(2, n+1):
            h = [((s*i+n-1)//n) for i in range(n+1)]
            for r in range(1, n+1):
                if h[r] <= 5 and all(h[r] < h[i]+h[r-i] for i in range(1,r)):
                    yield n,s,r,h[r],n*h[r]-s*r


def coefficients(poly):
    terms = defaultdict(dict)
    for m,c in poly.to_dict().items():
        terms[int(m[0])][(0, *m[1:])] = c
    return [poly.context().from_dict(terms[i]) for i in sorted(terms,reverse=True)]


def equations(n,s,r,h):
    names = ["T"] + ["z"+str(i) for i in range(1,r+1)]
    names += ["v"+str(i) for i in range(2,h+1)]
    ctx = fmpq_mpoly_ctx.get(tuple(names), ordering="lex")
    x = ctx.gens()
    t = x[0]
    Z = t**r + sum(x[i]*t**(r-i) for i in range(1,r+1))
    V = t**h + sum(x[r+i-1]*t**(h-i) for i in range(2,h+1))
    rules = coefficients((Z.derivative(0)*V) % Z)
    rules += coefficients((V**n) % (Z**s))
    weights = [0, *range(1,r+1), *range(2,h+1)]
    left = list(range(1,len(x)))
    for i in left.copy():
        # Homogeneity and positive weights forbid any other term involving x[i].
        mon = tuple(int(j==i) for j in range(len(x)))
        for f in rules:
            a = f.to_dict().get(mon)
            if a:
                image = list(x)
                image[i] = x[i] - f/a
                assert all(m[i]==0 for m in image[i].monoms())
                rules = [g.compose(*image) for g in rules]
                rules = [g for g in rules if g]
                left.remove(i)
                break
    wts = tuple(weights[i] for i in left)
    gens = []
    for f in rules:
        assert all(not m[i] for i in range(len(x)) if i not in left for m in f.monoms())
        terms = {tuple(int(m[i]) for i in left): c for m,c in f.to_dict().items()}
        d, = {sum(i*j for i,j in zip(m,wts)) for m in terms}
        scale = lcm(*(int(c.denominator) for c in terms.values()))
        gens.append((d,{m:(scale*c).numerator for m,c in terms.items()}))
    return wts, gens


def hilbert(wts,gens):
    if not wts:
        # Every variable was eliminated. The constant term is the full series.
        assert not gens
        return fmpz_poly([1]), 0
    @cache
    def mons(d,i=0):
        if i == len(wts):
            return ((),) if not d else ()
        return tuple((j,*m) for j in range(d//wts[i]+1)
                     for m in mons(d-j*wts[i],i+1))
    values = []
    w = last = 0
    while w <= last+max(wts):
        cols = {m:i for i,m in enumerate(mons(w))}
        rows = [(p,b) for d,p in gens if d<=w for b in mons(w-d)]
        A = fmpz_mat(len(rows),len(cols))
        for i,(p,b) in enumerate(rows):
            for m,c in p.items():
                A[i,cols[tuple(a+v for a,v in zip(m,b))]] = c
        values.append(len(cols)-A.rank())
        if values[-1]:
            last = w
        w += 1
    return fmpz_poly(values),len(values)


def check(n,s,r,h,l):
    C, steps = hilbert(*equations(n,s,r,h))
    x = fmpz_poly([0,1])
    lhs, rhs = C, fmpz_poly([1])
    for i in range(1,h):
        lhs *= (1-x**i)*(1-x**(i+1))
        rhs *= (1-x**(r+i))*(1-x**(l+i))
    assert lhs == rhs
    assert C.degree() == (h-1)*(r+l-1) and C[C.degree()] == 1
    assert h*C(1) == comb(r+h-1,h-1)*comb(l+h-1,h-1)
    print(n,s,r,h,l,steps,C(1),C.degree(),"C",*C,flush=True)
    return steps,C.degree()+1


if __name__ == "__main__":
    print("n s r h l matrix_weights length top C coefficients_from_zero")
    tests = [check(*a) for a in inputs()]
    print("cases, matrix weights, coefficients",len(tests),*map(sum,zip(*tests)))


def check_single_atom():
    """Verify page 6 from (7). The coefficient of T^2 in Y is -t."""
    import sympy as sp
    T, B, v, w, t = sp.symbols("T B v w t")
    Y = T**3 - t*T**2 + v*T + w
    F = T**2 + B
    rules = []
    for num, den in [(F * Y.diff(T), Y), (F**5, Y**3)]:
        rules.extend(sp.Poly(sp.rem(num, den, T), T).all_coeffs())
    basis = sp.groebner(rules, B, w, v, t, order="lex", domain=sp.QQ)
    assert list(basis) == [B + 9*t**2, w - 31*t**3/3, v + 13*t**2, t**4]
    # Compare the differential system after triangular elimination.
    Y = Y.subs({w: 31*t**3/3, v: -13*t**2})
    F = T**2 - 9*t**2
    L, C = 3*T + t, T + 3*t
    assert sp.expand(F*Y.diff(T)-L*Y) == 320*t**4/3
    assert sp.expand(F*C.diff(T)-(5*F.diff(T)-3*L)*C) == 0
    print("Single atom (M,H,s,n)=(3,2,3,5): centered ideal gives Q[t]/(t^4)")


if __name__ == "__main__":
    check_single_atom()
