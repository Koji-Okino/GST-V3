"""Exact polynomial checks for GST v3.87, with the labels numbered 0 to 4."""
from rebuild import ROOT  # impose the address-space limit before loading SymPy
from itertools import combinations, permutations
from sympy import (Matrix, Poly, Rational as Q, diff, discriminant, expand,
                   solve, symbols)

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

Z = symbols('Z1:6')
A = tuple(range(5))
pairs = tuple(combinations(A, 2))
center = sum(Z)/5
p2, p4 = (sum((x-center)**s for x in Z) for s in (2,4))
phi = expand((30*p4-7*p2**2)/8)


def K(i, j):
    J = [a for a in A if a not in (i,j)]
    return expand(Q(5,4)*(Z[i]-Z[j])**2
                  + Q(3,4)*(Z[i]+Z[j]-Q(2,3)*sum(Z[a] for a in J))**2
                  - Q(2,3)*sum((Z[a]-Z[b])**2 for a,b in combinations(J,2)))


def grad(Y):
    return tuple(diff(Y,z) for z in Z)


def zero(Y):
    assert expand(Y) == 0, Y


all_K = {(i,j): K(i,j) for i,j in pairs}
pair_grad = grad(phi)
zero(sum(pair_grad))
npoints = 0
for i,j in pairs:
    k = all_K[i,j]
    g = expand(k**2-4*phi)
    zero(sum(grad(k)))
    dk, dg = grad(k), grad(g)
    for split in (*pairs, *((a,) for a in A)):
        point = dict(zip(Z, (int(a in split) for a in A)))
        def at(terms):
            return tuple(t.xreplace(point) for t in terms)
        if len(split) == 2:
            expected = (3,0,9) if split == (i,j) else (0,0,0)
            assert at(pair_grad) == (0,)*5
        elif split[0] in (i,j):
            expected = (2,1,0)
            assert at(dk) == at(pair_grad) == tuple(4 if a in split else -1 for a in A)
        else:
            expected = (-1,1,-3)
        assert at((k,phi,g)) == expected
        if expected[2] == 0:
            assert at(dg) == (0,)*5
        npoints += 1
    J = [a for a in A if a not in (i,j)]
    L = [(Z[i]-Z[a])*(Z[j]-Z[a]) for a in J]
    for c in range(3):
        x, y, z = L[c:]+L[:c]
        zero(-g/3-((y+z-x)**2-4*y*z))
print(f"(6)-(7)  Translation invariance, {npoints} indicator evaluations and required gradients.")
print("(9)      All 10 choices of pair and 3 choices of distinguished complement label.")

for a,i,j,h,l in permutations(A):
    zero(all_K[tuple(sorted((a,i)))]-all_K[tuple(sorted((a,j)))]
         -3*(Z[i]-Z[j])*(Z[i]+Z[j]-Z[h]-Z[l]))
balanced = Matrix([[1,1,-1,-1],[1,-1,1,-1],[1,-1,-1,1]])
assert balanced.rank() == 3 and balanced*Matrix([1,1,1,1]) == Matrix.zeros(3,1)
x,y,z,w = symbols("x y z w")
zero((x-z-y+w)+(x-w-y+z)-2*(x-y))
print("(8),(13) All 120 permutations, rank of balanced sums, and cancellation.")

t,p,q,a,b,c,u,w = symbols("t p q a b c u w")
f = t**2+p*t+q
V = t**3+a*t**2+b*t+c
H = Poly(V**2-f**2*(t**2-1),t)
sol, = solve([H.nth(j) for j in (5,4,3)],(a,b,c),dict=True)
U = expand(V.subs(sol))
zero(U-(t*f-(t+p)/2))
E = expand(U**2-f**2*(t**2-1))
zero(E-((q+Q(1,4))*t**2+p*(q+Q(1,2))*t+q**2+p**2/4))
zero(discriminant(E,t)-q**2*(p**2-4*q-1))
for expr in (f,U):
    zero(expr.subs({q:0,t:-p}))
print("(20)-(22) Monic cubic, quadratic remainder, discriminant and the q=0 obstruction.")

params = {p:-u-w,q:u*w}
for expr, left, right in ((U,w/2,u/2),(E,w**2/4,u**2/4),
                          (diff(E,t),w*(-u*(w-u)-Q(1,2)),u*(w*(w-u)-Q(1,2)))):
    for endpoint, expected in ((u,left),(w,right)):
        zero(expr.subs(params).subs(t,endpoint)-expected)
zero(-u*(w-u)+w*(w-u)-(w-u)**2)
print("(23)-(24) Both endpoint values of U, E and E', and the sum of the two bounds.")
# Treat E as a binary quadratic even if its affine degree drops.
J = Poly(E.subs(params), t)
X, Y = u+w*x, 1+x
projective = expand(4*sum(J.nth(r)*X**r*Y**(2-r) for r in range(3)))
zero(projective-(u**2*x**2-2*u*w*(2*(w-u)**2-1)*x+w**2))
zero(discriminant(projective,x)-16*u**2*w**2*(w-u)**2*((w-u)**2-1))
zero(projective.subs(x,-1)-4*(u-w)**2*J.nth(2))
# Equality in the spacing bound gives a double root. Test a double
# root at infinity and a single root at infinity with exact coefficients.
zero(projective.subs(w,u+1)-(u*x-(u+1))**2)
zero(projective.subs({u:-Q(1,2),w:Q(1,2)})-(x+1)**2/4)
example = projective.subs({u:-1,w:Q(1,4)})
zero(example.subs(x,-1))
assert diff(example,x).subs(x,-1) != 0
print("Section 7 Projective substitution, discriminant, double roots and roots at infinity.")
for a,b,c,d in permutations(Z,4):
    zero((a-b)*(c-d)-(a-c)*(b-d)+(a-d)*(b-c))
print("(37)      All 120 ordered choices of four labels.")
