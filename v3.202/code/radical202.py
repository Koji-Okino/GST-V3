"""Exact radical and nilpotence checks for a constant indeterminate A.

    python -m pip install sympy==1.14.0
    python -B code/radical202.py

Work over Q. Translation kills z1, which then splits off as a free
variable. This preserves the coefficient ideals as both monic remainders
translate. The coefficient of T^(M-1) in Z'g modulo Z eliminates the
constant coefficient of g with pivot M. Compute the actual ideal I from
the surviving tangent equations and (g+AZ)^n modulo Z^s.

For each proposed component, eliminate the coefficients of the grouped
monic factors and the free multiplier. The graph ring is polynomial:
centering is a single nonzero linear equation on the factor coefficients,
the other Z and g coefficients are determined, and A is free. The last
g coefficient agrees automatically since the factorization makes Z'g
divisible by Z. Thus the kernels are prime. Test incomparability, then
form their intersection J using (rP+(1-r)Q) contracted back to P cap Q.

Check I contained in J and compute the first positive k with J^k inside I.
The two inclusions certify J = radical(I) and k is the nilpotence index of
the entire nilradical, with index 1 for zero. No truncation by weight.
"""
from functools import lru_cache
from math import prod
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))
from sympy import QQ, diff, expand, groebner, rem, symbols
from sympy.polys.rings import ring

t, A, r = symbols("t A r")


def partitions(m, hi):
    if m == 0:
        yield ()
    for i in range(min(m, hi), 0, -1):
        for tail in partitions(m-i, i):
            yield (i,) + tail


@lru_cache(None)
def centered(m):
    z = symbols(f"z2:{m+1}")
    g = symbols(f"g1:{m+1}")
    Z = t**m + sum(z[i-2]*t**(m-i) for i in range(2, m+1))
    G = sum(g[i-1]*t**(m-i) for i in range(1, m+1))
    last = expand(rem(diff(Z, t)*G, Z, t)).coeff(t, m-1)
    assert last.coeff(g[-1]) == m
    G = G.subs(g[-1], g[-1]-last/m)
    F = expand(rem(diff(Z, t)*G, Z, t))
    assert F.coeff(t, m-1) == 0
    variables = tuple(reversed(g[:-1])) + tuple(reversed(z))
    return Z, G, variables, tuple(F.coeff(t, i) for i in range(m-1))


def eliminate(eqs, extra, variables):
    basis = groebner(eqs, *extra, *variables, order="lex", domain=QQ)
    return tuple(p.as_expr() for p in basis.polys
                 if not p.as_expr().free_symbols.intersection(extra))


@lru_cache(None)
def kernel(m, lam, hs):
    Z, G, variables, _ = centered(m)
    if lam[0] == 1:
        return variables[:m-1]  # g vanishes identically
    factors, extra = {}, []
    for k in sorted(set(lam)):
        deg = lam.count(k)
        var = symbols(f"p{k}_1:{deg+1}")
        factors[k] = t**deg + sum(v*t**(deg-1-i) for i, v in enumerate(var))
        extra.extend(var)
    deg = m-sum(hs)
    coeffs = symbols(f"h1:{deg+1}")
    H = sum(v*t**(deg-1-i) for i, v in enumerate(coeffs))
    B = prod(factors[k]**k for k in factors)
    C = prod(factors[k]**hs[lam.index(k)] for k in factors)
    eqs = [p.coeff(t, i) for p in (expand(B-Z), expand(C*H-G)) for i in range(m)]
    return eliminate(eqs, tuple(extra)+coeffs, variables)


@lru_cache(None)
def intersect(X, Y, variables):
    return eliminate([r*a for a in X]+[(1-r)*a for a in Y], (r,), variables)


def remainder_equations(m, s, n, Z, G, variables):
    # T is first in lex order, so reduction by monic Z^s is monic division.
    R = ring((t, *variables, A), QQ, order="lex")[0]
    W, V = R.from_expr(Z)**s, R.from_expr(G+A*Z)
    p = R.one
    for _ in range(n):
        p = (p*V).rem([W])
    rows = [{} for _ in range(m*s)]
    for key, value in p.items():
        rows[key[0]][(0,)+key[1:]] = value
    return [R.from_dict(row).as_expr() for row in rows]


def nil_index(I, J, variables):
    R = ring((*variables, A), QQ, order="grevlex")[0]
    gb = [R.from_dict(p.rep.to_dict()) for p in I.polys]
    generators = [R.from_dict(p.rep.to_dict()).rem(gb) for p in J.polys]
    generators = [a for a in generators if a]
    # All products, in nondecreasing index order. Keep the last index
    # when merging equal normal forms to preserve all possible extensions.
    level = {(R.one, 0)}
    for k in range(1, 51):
        level = {(b, i) for a, j in level for i in range(j, len(generators))
                 if (b := (a*generators[i]).rem(gb))}
        if not level:
            return k
    raise AssertionError("No certificate within 50 powers")


def check(m, s, n):
    Z, G, variables, tangent = centered(m)

    def h(k):
        return (s*k+n-1)//n

    atoms = [k for k in range(1, m+1)
             if all(h(k) < h(i)+h(k-i) for i in range(1, k))]
    parts = [lam for lam in partitions(m, m) if set(lam) <= set(atoms)]
    primes = []
    for lam in reversed(parts):
        P = kernel(m, lam, tuple(map(h, lam)))
        basis = groebner(P, *variables, order="lex", domain=QQ)
        for Q, other in primes:
            assert any(other.reduce(a)[1] != 0 for a in P)
            assert any(basis.reduce(a)[1] != 0 for a in Q)
        gens = intersect(gens, P, variables) if primes else P
        primes.append((P, basis))
    J = groebner(gens, *variables, A, order="grevlex", domain=QQ)
    eqs = list(tangent) + remainder_equations(m, s, n, Z, G, variables)
    assert all(J.reduce(e)[1] == 0 for e in eqs if e)
    I = groebner(eqs, *variables, A, order="grevlex", domain=QQ)
    k = nil_index(I, J, variables)
    assert (k == 1) == (I == J) == (m*s <= n)
    print(m, s, n, len(parts), len(I), len(J), k)
    return k


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    cases = [(m, s, n) for m in (2, 3) for s in (2, 3)
             for n in range(s, s*m+1)]
    cases += [(4, 2, n) for n in range(2, 7)] + [(4, 3, 3)]
    print("M s n components basis_I basis_radical nil_index")
    indices = [check(*case) for case in cases]
    print("cases reduced maximum", len(indices), indices.count(1), max(indices))


if __name__ == "__main__":
    main()
