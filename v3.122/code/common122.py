"""Exclude length three when the common endpoint value is zero and ell != 0."""
from cubics122 import *
import matrix120
xv=(2*u-1)/(1+u**2)
yv=(2*v-1)/(1+v**2)
def num(f):
    return s.cancel(f.xreplace({x:xv,y:yv,p:1,q:1})).as_numer_denom()[0]
a0,b0,a1,b1,c1,d1=cf(a,0),cf(b,0),cf(a,1),cf(b,1),cf(c,1),cf(d,1)
gold=u**2-u-1
circle=u**2-2*u+2
other=u**2-u+1
assert s.expand(num(a0)-gold*circle*other)==0
assert s.expand(d+b-y**2*(r*u**2*x-1))==0
forms=[b0*(b1+u**2*x*b0),a1*d1-b1*c1]
for f in forms:
    h=s.cancel(f.xreplace({x:xv,y:q*yv,p:1}))
    assert s.expand(h-q**(4 if f==forms[0] else 3)*h.subs(q,1))==0
for z,expected in [(other,[1]),(gold,[v**2-2*u*v+u+1,gold]),(circle,[v**2-2*v+2,circle])]:
    gb=list(s.groebner([z]+[num(g) for g in forms],v,u,domain=s.QQ))
    assert gb==expected
    print('Factor',z,'basis',gb)
# The golden branch has v=u, x=u-1, y=q(u-1), p=1.
def red(f):
    return s.expand(s.rem(f.xreplace({x:u-1,y:q*(u-1),p:1,v:u}),gold,u))
R,S,D,E,C=[s.Matrix([[red(j.as_expr()) for j in row]]) for row in
           (matrix120.R,matrix120.S,matrix120.D,matrix120.E,matrix120.C)]
rows=[]
for trip in [(D,C,R),(E,C,S),(D,C,S),(D,E,C)]:
    w=red(s.Matrix.vstack(*trip).det())
    rows.append([w.coeff(r,i) for i in range(5)])
M=s.Matrix(rows)
z=s.Symbol('z')
eq=[gold,q*z-1]
for indices,columns in [([0,1,2],[0,1,2]),([0,1,2],[0,2,3]),([0,2,3],[0,1,2])]:
    eq.append(red(M[indices,columns].det()))
gb=list(s.groebner(eq,z,q,u,domain=s.QQ))
print('Golden branch basis',gb)
assert gb==[1]
