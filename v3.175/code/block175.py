"""Exact lengths for the local example of orders 6, 8 and 9."""
from pathlib import Path
from runpy import run_path

# Use the adjacent file even with Python safe-path mode enabled.
run_path(str(Path(__file__).resolve().with_name("limit.py")))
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

for (m, k), f in data.items():
    assert s.expand(sum(w*a*s.diff(f,a) for w,a in enumerate(x,2))-(m+k)*f) == 0
values = list(data.values())
L = colength(values)
M = colength([a*f for a in x for f in values])
assert (L, M, M-L) == (73, 83, len(values))
print("Euler weights: 10/10. Lengths", L, M, "minimal generators", M-L)

# A formal coefficient of 6 W Z' - m W' Z at T^(5-k).
# A term a_(6-w) T^(6-w) is paired with C_(k-w) T^(w-k).
k, w, m = s.symbols("k w m")
multiplier = 6*(w-k) - m*(6-w)
assert s.expand(multiplier.subs(w, 0) + 6*(k+m)) == 0
assert multiplier.subs({w: 6, k: 6}) == 0


def multinomial(m, weight):
    """The coefficient at T^(m-weight), as a sparse polynomial."""
    def terms(pos, left, powers, denominator):
        if pos == 7:
            if not left:
                j = sum(powers)
                yield powers, s.binomial(s.Rational(m,6),j)*s.factorial(j)/denominator
            return
        for i in range(left//pos+1):
            yield from terms(pos+1, left-i*pos, powers+(i,), denominator*s.factorial(i))
    return dict(terms(2, weight, (), 1))


# Check the entire finite range allowed by [2], apart from the first five
# classes already checked by the length computation. The proof for all k
# uses the multiplier above and does not rely on a sample of coefficients.
for m in (8, 9):
    coeff = {k: multinomial(m,m+k) for k in range(1,30)}
    for k in range(1,6):
        assert coeff[k] == s.Poly(data[m,k],*x,domain=s.QQ).as_dict()
    for k in range(6,30):
        total = {}
        for w in range(2,7):
            scale = 6*(w-k) - m*(6-w)
            if not scale:
                continue
            assert k-w >= 1
            for powers,c0 in coeff[k-w].items():
                powers = list(powers)
                powers[w-2] += 1
                exponent = tuple(powers)
                total[exponent] = total.get(exponent,0)+scale*c0
        assert {u:v for u,v in total.items() if v} == {
            u:6*(k+m)*v for u,v in coeff[k].items()}
print("Laurent recurrence: 48/48 at indices 6 through 29. Both index-five classes survive.")
