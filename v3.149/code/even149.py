"""Exact checks for the negative-sign identities in Section 1."""
import limit
import sympy as s
x,y,z,h,u,q,t=s.symbols('x y z h u q t')
a,b,c=[i**2-h**2 for i in [x,y,z]]
Q=(x+y+z)**2-2*(x*x+y*y+z*z)+5*h*h
D=(a-b-c)**2-4*b*c
F=(D-Q**2)/4
def check(e):
    assert s.expand(e)==0
check(Q.subs(z,-y)+a+4*b)
check((D-Q**2+4*b*(2*a-Q)).subs(z,-y))
check(Q.subs(z,x+y+u)-(4*x*y+5*h*h-u*u))
check((F+(3*h*h+x*x+5*x*y+y*y)*Q).subs(z,x+y+u)
      -(x+y)*u*(u*u+h*h+2*x*y)-8*h**4-6*h*h*(x*x+y*y)
      -28*h*h*x*y-4*x*y*(x*x+4*x*y+y*y))
check(F.subs(y,-h)-(x-h)*(z-h)*((x-z)**2-4*h*h))
check(Q.subs(y,-h)-4*h*h+2*h*(x+z)+(x-z)**2)
check((q*t+(q+q*t)/2)**2-((q+q*t)/2)**2-q*q*t*(2*t+1))
print('Root identities, the positive expansion, the plane section and the common ratio verified.')
