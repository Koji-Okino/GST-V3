"""Integral support and the two local bounds at infinity."""
import limit
from sympy import ZZ
from sympy.polys.rings import ring
from forms import inputs

R, u, v, x, p, q = ring('u,v,x,p,q', ZZ)
g, _, f, h = inputs(u, v, x, p, q, endpoint=False)
for name, poly, degree, count in [('f', f, 23, 3800), ('g', g, 25, 5483),
                                   ('h', h, 23, 4876)]:
    assert max(map(sum, poly)) == degree and len(poly) == count
    print(name, 'degree', degree, 'terms', len(poly))
    if name == 'h':
        continue
    deficits = [[min(degree-sum(m) for m in poly if m[i] == j)
                 for j in range(2)] for i in range(2)]
    print('Minimum deficits for u^0,u^1 and v^0,v^1:', deficits)
    assert all(m[0] >= 2 or degree-sum(m) >= 3-m[0] for m in poly)
    assert all(m[1] >= 2 or degree-sum(m) >= 4 for m in poly)
print('Both homogenized ideal containments hold over the integers.')
g0, _, f0, h0, e0 = inputs(-1, -1, 3, 1, 1)
assert (f0, g0, h0, e0) == (576, -39168, -1152, 55050240)
assert 3*e0 == 2**13*2880*7
print('Section 3 example (f,g,h,E):', f0,g0,h0,e0)
