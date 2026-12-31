"""Exclude 2xy=pq when h is constant and the scale fiber has length three."""
import limit
import sympy as s

u,v,t=s.symbols('u v t')
Z=2*u**2-4*u*t+3*t
z=Z/(t-1)
y=t*z/2
K=1+y-(t+z)/2
A=(u**2-1)*t**2+2*u*(1-u)*t-1
B=(v**2-1)*z**2+2*v*(1-v)*z*y-y**2
G=(1+v**2)*y+(1-2*v)*z-K
E=A+B+2*((u**2+v**2)*y-(u+v)*t*z+t*y+z)
C=v**2*y+u**2*(2*A+1)
D=(u**2*y+v**2*(2*B+y**2))/z
assert s.cancel(K-((1+u**2)+(1-2*u)*t))==0
def clear(poly,scale):
    return s.Poly(s.cancel(poly*scale),v,u,t,domain=s.ZZ)
g,e,c,d=(clear(poly,mul) for poly,mul in (
    (G,2*(t-1)),(E,4*(t-1)**2),(C,2*(t-1)),(D,4*(t-1))))
def strip(poly,factor):
    return g.resultant(poly).exquo(s.Poly(factor,u,t,domain=s.ZZ)).primitive()[1]
P,Q,W=strip(e,Z**2),strip(c,t*Z**2),strip(d,Z**2)
B1,B2=[s.Poly(P.resultant(T),t,domain=s.QQ) for T in (Q,W)]
assert (B1.degree(),B2.degree())==(136,160)
assert B1.gcd(B2).monic()==s.Poly((t-1)**16,t,domain=s.QQ)
print('Constant h, 2xy=pq: degrees 136 160, monic gcd (t-1)^16.')
