"""Exact tests of the first coefficient classes and semigroup gaps."""
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))
from functools import lru_cache
from math import gcd
import sympy as s


def first_classes(e):
    # Multiply out A_0(z)^r directly, tracking the sorted list of indices
    # of each monomial. Only powers of z below e are needed in (43).
    @lru_cache(None)
    def terms(r, degree):
        if r == 0:
            return {():1} if degree==0 else {}
        result = {}
        for j in range(min(e-2,degree)+1):
            for mon,coef in terms(r-1,degree-j).items():
                key = tuple(sorted(mon+(j,)))
                result[key] = result.get(key,0)+coef
        return result

    cases = 0
    for m in range(e+1,3*e):
        if m%e == 0:
            continue
        for k in range(1,e):
            r = (m+k+e-1)//e
            D = e*r-m-k
            assert s.binomial(s.Rational(m,e),r)!=0
            normalized = terms(r,D)
            assert normalized
            cols = []
            for j in range(2,e-1):
                if e-j>k-1:
                    continue
                fixed = {tuple(sorted(mon+(j,))):coef
                         for mon,coef in terms(r-1,D-j).items()}
                assert fixed.keys() <= normalized.keys()
                # Put r*lambda_j in front of the j-th vector in (44).
                column = [r*fixed.get(mon,0) for mon in normalized]
                assert column==[mon.count(j)*v for mon,v in normalized.items()]
                cols.append(s.Matrix(column))
            matrix = s.zeros(len(normalized),0)
            for col in cols:
                matrix = matrix.row_join(col)
            target = s.Matrix(list(normalized.values()))
            assert matrix.row_join(target).rank()==matrix.rank()+1
            cases += 1
    return cases


triples = sum(first_classes(e) for e in range(2,9))
assert triples==280
print(f"Normalized coefficient and rank checks (43)-(44): {triples}.")


def check(e, m):
    # a[j] multiplies T**j. The binomial expansion is taken at infinity.
    a = s.symbols(f"a0:{e-1}")

    @lru_cache(None)
    def coefficient(q, k):
        def terms(j, left, count, value):
            if j == e-1:
                return value if left == 0 else 0
            total = 0
            for i in range(left//(e-j)+1):
                total += terms(j+1, left-i*(e-j), count+i, value)
                value *= a[j]*s.Rational(q-e*(count+i), e*(i+1))
            return total
        return terms(0, q+k, 0, s.Integer(1))

    generators = [coefficient(m, i) for i in range(1, e)]
    basis = s.groebner(generators, *a, order="grevlex", domain=s.QQ)
    assert basis.is_zero_dimensional

    def normal(poly):
        return basis.reduce(s.expand(poly))[1]

    f = e*m-e-m
    gaps = [q for q in range(1, f+1)
            if all((q-j*m) % e for j in range(q//m+1))]
    assert len(gaps) == (e-1)*(m-1)//2 and gaps[-1] == f
    assert all(normal(coefficient(q, 1)) != 0 for q in gaps)
    assert normal(coefficient(m+e, 1)) == 0

    # The opposite diagonal of R and the adjugate of M supply the sign.
    jac = s.Matrix(generators).jacobian(a).det(method="berkowitz")
    sign = (-1)**(e*(e-1)//2 + e-1)
    assert normal(s.Rational(e, m)**(e-1)*jac - sign*coefficient(f, 1)) == 0
    return len(gaps)


counts = [check(e, m) for e in range(2, 6) for m in range(e+1, e+6)
          if gcd(e, m) == 1]
print(f"Coprime pairs: {len(counts)}. Nonzero gap classes: {sum(counts)}.")
print(f"Semigroup members checked: {len(counts)}. Signed Jacobians: {len(counts)}.")
