"""Check the quadratic-row obstruction in the plane of the quintic and its derivative."""
import limit
import sympy as sp

t, a, b = sp.symbols("t alpha beta")
m0, m1, m2, n0, n1, n2 = sp.symbols("m0:3 n0:3")
m, n = m0 + m1*t + m2*t**2, n0 + n1*t + n2*t**2
r = sp.Matrix([[1+a*t, t**2, t**3, t**4*(b+t)]])
A, B = (3*t*m-2*n)/t**3, (n-t*m)/t**2
v = A*r+B*r.diff(t)
p = 3*t*m-2*n+a*t*(2*t*m-n)
q = t*((2*b+3*t)*n-t*(b+2*t)*m)
assert all(sp.cancel(x-y) == 0 for x, y in zip(v, (p/t**3, m, n, q)))
assert sp.degree(p, t) <= 5 and sp.degree(q, t) <= 5
eq = [sp.expand(p).coeff(t,j) for j in (0,1,2)]
eq += [sp.expand(q).coeff(t,j) for j in (5,4,3)]
sol = {m1: -3*a*m0/10, m2: 0, n0: 0, n1: 3*m0/2, n2: -a*m0/5}
assert sp.solve(eq[:5], tuple(sol), dict=True) == [sol]
assert sp.expand(eq[5].subs(sol)-(25-a*b)*m0/10) == 0
M, rhs = sp.linear_eq_to_matrix(eq, (m0,m1,m2,n0,n1,n2))
assert rhs.is_zero_matrix and sp.cancel(M.det()/(25-a*b)) in (4,-4)
print("Quintic row: both end entries, six constraints and factor 25-alpha*beta verified.")
