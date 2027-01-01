"""Optional exact verification over Q for M=4 and n=2,3,4.

    python -m pip install sympy==1.14.0
    python -B code/components201.py

Replacing T by T-z1/4 centers Z. Retaining z1 as a free variable makes
this change invertible on both coefficients and component parameters.
Each monic P_r translates with Z and h translates with g. Translation
preserves the two divisibility conditions and their coefficient ideals
because the monic remainders also translate. With z1=0 the T^3 coefficient
of Z'g modulo Z determines g4. Use a,b,c for z2,z3,z4 and u,v,w for
g1,g2,g3. The centered ambient ring now has six variables.

For a partition, the equations below describe the graph of (10) after
centering. In 211 and 31 the repeated linear factor is T+x. The linear
conditions on the remaining factors and the leading g coefficients are
solved by substitution. Each graph ring is polynomial in the three free
parameters listed in the input. Thus its elimination ideal is prime.
In both cases x is integral by Z(-x)=0 and rational over the image
field by v=-xu in 211 and 3b=4ax in 31. For the other partitions no
additional variable is needed. Hence the component maps are finite and
birational, with normal polynomial sources.

The ideal intersection uses (rI+(1-r)J) intersected with the ambient
ring. The last comparisons use both inclusions via reduced bases, with
no Hilbert series assumption. Equality with an irredundant intersection
of primes certifies the components, reducedness and injection into the
product of graph rings in these cases. This is a finite calculation.

For the depth test set the weight parameter of (9) to zero. Set a+v, b+w,
c+u^4 to zero. Finiteness of this quotient makes the centered ring a
finite graded module over the algebra on the three displayed forms of
weights 2,3,4. Each graph is finite over it and has dimension three, so
the forms are algebraically independent on each graph. The rank of the
centered ring is the sum of the ranks of the polynomial component
rings. After passing to the fraction field the reduced algebra is the
product of its component fields and normalization is birational. Each
graph rank is the degree ratio 24/product of free variable weights, by
comparing the leading poles of Hilbert series. The quotient length is
the number of generators by graded Nakayama. When this equals the rank
the surjection from the graded free module has zero kernel. A rank-zero
submodule of a free module over a domain is zero. Thus each ring is
free over these parameters and Cohen-Macaulay. Adjoining the original
translation variable preserves this conclusion.
"""
from itertools import product
from math import prod
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from sympy import QQ, diff, expand, groebner, rem, symbols

a, b, c, u, v, w, x, t, r, d = symbols("a b c u v w x t r d")
variables = (w, v, u, c, b, a)
Z = t**4 + a*t**2 + b*t + c
G = u*t**3 + v*t**2 + w*t + d
g4 = (2*a*v + 3*b*u)/4
assert expand(rem(diff(Z, t)*G, Z, t)).coeff(t, 3) == 4*(d-g4)
g = G.subs(d, g4)


def relations(p):
    remainder = expand(rem(p, Z, t))
    return [remainder.coeff(t, i) for i in range(4)]


def eliminate(polynomials, y):
    basis = groebner(polynomials, y, *variables, order="lex", domain=QQ)
    return [p.as_expr() for p in basis.polys if p.degree(y) == 0]


def intersection(A, B):
    return eliminate([r*p for p in A] + [(1-r)*p for p in B], r)


def canonical(equations):
    return groebner(equations, *variables, order="grevlex", domain=QQ)


def kernel(name, free, f, h):
    differences = [expand(f-Z).coeff(t, i) for i in range(4)]
    differences += [expand(h-g).coeff(t, i) for i in range(4)]
    assert len(free) == 3 and (f.free_symbols | h.free_symbols) <= {*free, t}
    # Each coordinate outside free is given as a polynomial in free.
    dependent = tuple(y for y in variables if y not in free)
    graph = groebner(differences, *dependent, *free, order="lex", domain=QQ)
    assert len(graph) == len(dependent)
    for poly, y in zip(graph.polys, dependent):
        assert (poly.as_expr()-y).free_symbols <= set(free)
    if x in free:
        assert graph.reduce(Z.subs(t, -x))[1] == 0
        eq = v+x*u if name == "211" else 3*b-4*a*x
        assert graph.reduce(eq)[1] == 0
    return eliminate(differences, x)


profiles = [
    ("1111", (a,b,c), Z, 0*t),
    ("211", (a,x,u), (t+x)**2*(t**2-2*x*t+a+3*x*x),
     u*(t+x)*(t**2-2*x*t+a+3*x*x)),
    ("22", (a,u,v), (t**2+a/2)**2, (u*t+v)*(t**2+a/2)),
    ("31", (x,u,v), (t+x)**3*(t-3*x), (u*t+v+2*x*u)*(t+x)*(t-3*x)),
    ("4", (u,v,w), t**4, (u*t*t+v*t+w)*t),
]


def parameter_length(equations):
    specialized = [e.subs({v: -a, w: -b, c: -u**4}) for e in equations]
    C = groebner(specialized, u, a, b, domain=QQ, order="grevlex")
    assert C.is_zero_dimensional
    leading = [p.LM(order=C.order).exponents for p in C.polys]
    bounds = [min(m[i] for m in leading if m[i] == sum(m)) for i in range(3)]
    return sum(not any(all(j >= k for j, k in zip(m, l)) for l in leading)
               for m in product(*(range(top) for top in bounds)))


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    primes = []
    weights = {a: 2, b: 3, c: 4, u: 1, v: 2, w: 3, x: 1}
    rank = 0
    for name, free, f, h in profiles:
        J = kernel(name, free, f, h)
        factor = prod(weights[y] for y in free)
        assert 24 % factor == 0
        rank += 24 // factor
        C = canonical(J)
        for P, CP in primes:
            assert any(CP.reduce(poly)[1] != 0 for poly in J)
            assert any(C.reduce(poly)[1] != 0 for poly in P)
        I = intersection(I, J) if primes else J
        primes.append((J, C))
        if name in ("22", "31", "4"):
            n = int(name[0])
            equations = relations(diff(Z, t)*g) + relations(g**n)
            for P, CP in primes:
                assert all(CP.reduce(poly)[1] == 0 for poly in equations if poly)
            A = canonical(equations)
            B = canonical(I)
            assert A == B
            length = parameter_length(equations)
            assert rank == length == {2: 19, 3: 31, 4: 35}[n]
            print("M n primes basis rank length", 4, n, len(primes), len(A),
                  rank, length, "OK")


if __name__ == "__main__":
    main()
