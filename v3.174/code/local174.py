"""Exact lengths for the local example of orders 6, 8 and 9."""
import limit
from itertools import product
import sympy as s

# x lists the coefficients of T^4,...,T^0 in order of increasing weight.
x = s.symbols('a2:7')


def coefficient(m, k):
    """Return [T^(-k)] W^(m/6) by the multinomial expansion."""
    result = 0
    for indices in product(*(range((m+k)//w+1) for w in range(2, 7))):
        if sum(w*i for w, i in enumerate(indices, 2)) != m+k:
            continue
        j = sum(indices)
        result += (s.binomial(s.Rational(m, 6), j)*s.factorial(j)
                   * s.prod(a**i/s.factorial(i) for a, i in zip(x, indices)))
    return result


def colength(polys):
    basis = s.groebner(polys, *reversed(x), order='grevlex', domain=s.QQ)
    assert basis.is_zero_dimensional
    leading = [f.LM(order=basis.order).exponents for f in basis.polys]
    # Enumerate the finite complement of the initial monomial ideal.
    found = set()
    queue = [(0,)*5]
    while queue:
        t = queue.pop()
        if t in found or any(all(i >= j for i, j in zip(t, r)) for r in leading):
            continue
        found.add(t)
        for i in range(5):
            queue.append(t[:i]+(t[i]+1,)+t[i+1:])
    return len(found)


data = {(m, k): coefficient(m, k) for m in (8, 9) for k in range(1, 6)}
selected = [(8, 1), (8, 2), (8, 3), (8, 4), (9, 1)]
bound = colength([data[p] for p in selected])
pure = colength(list(data.values()))
assert bound == s.prod(sum(p) for p in selected)/s.factorial(6) == 165
assert pure == 73
print(f"e=6, orders 8 and 9: parameter ideal {bound}, pure monomials {pure}")
# For the pure monomials, each list in (41) contains just one exponent.
q=8+9
assert s.gcd(6,q)==1
def length_factor(q):
    return s.prod(q+i for i in range(1,6))/s.factorial(6)
assert length_factor(q)==4389
assert length_factor(7)<bound<length_factor(8)
print(f"Pure powers: q={q}, corollary L(6,17)={length_factor(q)}. Comparison factor {bound}.")
