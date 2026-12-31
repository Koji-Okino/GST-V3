"""The three zero levels of the ten-mark grid. All computations over Q."""
import limit
import sympy as s


def canon(f):
    return s.cancel(s.together(f))


t, p, q, r, w, u, m, z = s.symbols("t p q r w u m z")
P = t**2 - r*t + p
Q = t**2 - (r-1)*t + q
R = t**2 + w*t + u
B = s.resultant(P,Q,t)
H = 2*p*(r-3) - 2*q*r + r*(r-1)


def numerator(f, g, h):
    """Sum and divided difference of f/g at the two roots, times norm(g)."""
    a, b = s.Poly(s.rem(f,h,t),t).all_coeffs()
    c, d = s.Poly(s.rem(g,h,t),t).all_coeffs()
    x, y = -h.coeff(t,1), h.subs(t,0)
    assert s.expand(c*c*y+c*d*x+d*d-B) == 0
    return s.expand(2*a*c*y+x*(a*d+b*c)+2*b*d), s.expand(a*d-b*c)


T, A = numerator(t*R,Q,P)
V, D = numerator((t-1)*R,P,Q)
M, b = s.linear_eq_to_matrix([T,V],w,u)
assert s.expand(M.det()-B*H) == 0
# Adjugate identities, including the case H=0.
W,U = [s.exquo(f,B) for f in M.adjugate()*b]
for g,h in [(A,2*p*(r-3)),(D,-2*r*Q.subs(t,1))]:
    g0 = g.subs({w:0,u:0})
    assert s.expand(g - g0 - w*g.coeff(w) - u*g.coeff(u)) == 0
    assert s.expand(H*g0 + W*g.coeff(w) + U*g.coeff(u) - B*h) == 0
print("Two sums and two divided differences verified.")

E = (r-2*m)*(r-m)*(r-3)
I = r*(r-1-2*m)*(r-2-m)
C = P.subs(t,m)
J = Q.subs(t,m)
assert s.expand(H*m**2+W*m+U+6*C*J-C*I+J*E) == 0
c = (z*I-E)/6
d = c/z
pq = {p:c+m*(r-m),q:d+m*(r-1-m)}
delta = m*z/(m-1)
e = -delta*q/(m*(1-delta))
S = t**2 - (r-m)*t + e
assert canon((t*P-delta*(t-1)*Q-(1-delta)*(t-m)*S).subs(pq)) == 0

def disc(f):
    return s.discriminant(f,t)


f = delta**2*Q.subs(t,1)**2*r**2*disc(Q) - p**2*(r-3)**2*disc(P)
g = p**2*(r-3*m)**2*disc(P)-(1-delta)**2*S.subs(t,m)**2*r**2*disc(S)
F = canon(18*z*(m-1)**2*f.subs(pq)/(r**2*(r-3)**2*c))
G = canon(-18*(m-1)**2*(m*z-m+1)*g.subs(pq)/(m*r**2*(r-3*m)**2*P.subs(t,1).subs(pq)))
assert [s.Poly(v,z,m,r).degree_list() for v in (F,G)] == [(3,6,4)]*2
l = 2*r-3*m
assert s.expand(F-G+18*(m-1)*z*pq[q]*(z*(l-3)-l)) == 0
a,b,c = -r/3,1-r/3,m-r/3
s1,s2,s3 = a+b+c,a*b+b*c+c*a,a*b*c
assert canon((l-3)**3*F.subs(z,l/(l-3))-729*s1*s2*s3+216*s2**3+729*s3**2) == 0
print("Two cubics verified. Their difference fixes the ratio. Symmetric sextic verified.")

# Arbitrary affine scale after centering the roots of each cubic.
a,b,c = s.symbols("a b c")
h = b-a
s1,s2,s3 = a+b+c,a*b+b*c+c*a,a*b*c
sextic = 27*s1*s2*s3-8*s2**3-27*s3**2
lam = s3/s2
v = s2/lam**2
pa = s3/(2*(b+c))
pb = s3/(2*(a+c))
assert canon(pa-lam*a**2/(2*(a-lam))) == 0
aff = {r:-3*a/h,m:(c-a)/h,z:(a+c)/(b+c)}
assert canon(h**2*pq[p].subs(aff)-2*a*a-pa) == 0
assert canon(h**2*pq[q].subs(aff)-a*a-a*b-pb) == 0
assert canon(delta.subs(aff)-(a*a-c*c)/(b*b-c*c)) == 0
aff.update({p:(2*a*a+pa)/h**2,q:(a*a+a*b+pb)/h**2})
h0 = 3*a*b*h*s2/((a+c)*(b+c))
assert canon(h**3*H.subs(aff)-h0) == 0
assert canon(h**4*W.subs(aff)/h0 - 2*a+c-3*lam/2) == 0
k2 = 9*a**2*(2*b*b+pb)**2*(b*b-4*pb)/h0**2
assert canon(h**2*(Q.subs(t,1)**2*r**2*disc(Q)/H**2).subs(aff)-k2) == 0
w2 = k2/(b*b-c*c)**2
num = s.together(16*lam**2*w2*v*(v-27)-729).as_numer_denom()[0]
assert s.rem(num,sextic,a,b,c) == 0
print("Centered formulas for X, Y, Z and the common squared scale verified.")
