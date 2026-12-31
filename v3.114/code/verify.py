"""Verify polynomial identities for the five normalized reductions over QQ."""
from sympy import Poly, expand, prod

def verify(row, eq, variables, target):
    assert row["variables"] == list(map(str,variables))
    den = row["denominator"]
    assert type(den) is int and den > 0
    coeff = [0] * len(eq)
    seen = set()
    degree = [Poly(g, *variables).total_degree() for g in eq]
    products = []
    for j,m,c in row["multipliers"]:
        assert type(j) is int and 0 <= j < len(eq)
        assert type(c) is int and c
        assert len(m) == len(variables) and all(type(k) is int and k >= 0 for k in m)
        assert (j,tuple(m)) not in seen
        seen.add((j,tuple(m)))
        coeff[j] += c*prod(x**k for x,k in zip(variables,m))
        products.append(degree[j]+sum(m))
    assert max(products) == row["degree"]
    assert expand(sum(v*g for v,g in zip(coeff,eq)) - den*target) == 0
    return len(products), max(products), max(abs(c) for _,_,c in row["multipliers"])
