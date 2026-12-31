"""Exclude a length-three fiber if I(t)=L(1-t). Requires cubics122.py."""
import limit
import sympy as sp
from cubics122 import u, v, x, y, p, q, a, b, h, F, G, J, r, relation

S, P = sp.symbols("S P")
sub = {x: 2, y: 2, p: u + v, q: u + v}
assert sp.expand(relation.xreplace(sub)) == 0
theta = h.coeff(r, 1)*F - b.coeff(r, 1)*G + a.coeff(r, 1)*J
theta = sp.Poly(theta.xreplace(sub), r, u, v, domain=sp.QQ)
assert theta.degree(r) == 2
forms = []
for i in range(3):
    f = sp.Poly(theta.as_expr().coeff(r, i), u, v, domain=sp.QQ)
    f = f.exquo(sp.Poly((u + v - 2)**2, u, v, domain=sp.QQ))
    g, rem, _ = sp.symmetrize(f.as_expr(), u, v, formal=True, symbols=iter([S, P]))
    assert not rem and sp.expand(g.subs({S: u+v, P: u*v})) == f.as_expr()
    forms.append(g)
basis = sp.groebner(forms, P, S, order="lex", domain=sp.QQ)
last = S**3*(S-2)*(S-1)*(S**2-4*S+8)*(S**2-2*S-4)**5
assert len(basis) == 3 and basis[-1] == sp.expand(last)
unit = S*(S-2)*(S**2-4*P)
assert basis.reduce(unit**4)[1] == 0
print("I(t) = L(1-t): exact divisions and three symmetric forms verified.")
print("Last lexicographic polynomial:", sp.factor(basis[-1]))
print("The fourth power of S*(S-2)*(S^2-4P) reduces to zero.")
