"""Specialize the remainder equations and compute all eight rows over ZZ."""
import limit
import sympy as sy
t,r,w=sy.symbols('t r w')
I=t**2-t+r
a,b=r*w,1-r*w
A,B=t-a,t-b
g=w**2*r-w+1
Nvec=(-(1-t)*r*w,t*(a-1),t*(t-1))
Ovec=((1-t)*b,t*r*w,t*(t-1))
def coeffs(n, o):
    first=sy.rem(I*o*(r*w*w-t)+2*A*B*(t-1)*n,I,t)
    second=sy.rem(I*n*(t-1+r*w*w)-2*A*B*t*o,I,t)
    j,k=[first.subs(t,i) for i in (0,1)]
    l,m=[second.subs(t,i) for i in (0,1)]
    return [sy.cancel(s/r**2) for s in (j,m,j-k,m-l)]
R,S,D,E=map(sy.Matrix,zip(*(coeffs(n,o) for n,o in zip(Nvec,Ovec))))
C=sy.Matrix([2,-2,r*(w*w+2*w)-2])
for row in (R,S,D,E):
    print([sy.factor(j) for j in row])
    assert all(sy.rem(f,g,r)==0 for f in row)
def det(*rows):return sy.Matrix.hstack(*rows).det()
h=det(D,E,C)
rows=[det(D,C,R),-det(E,C,S),det(D,C,S),-det(E,C,R),r*h,h,det(D,E,R),det(D,E,S)]
Q=[sy.div(f,g*g,r,w,domain='ZZ') for f in rows]
assert all(not rem and sy.degree(f,r)<=2 for f,rem in Q)
B=sy.Matrix([[f.coeff(r,i) for i in range(3)] for f,rem in Q])
det156=sy.factor(B[[0,4,5],:].det())
print('rows 1,5,6 determinant, ascending',det156)
assert det156==128*w**6*(w+2)**2
print('specialization',B.subs(w,-2))
assert B.subs(w,-2).rank()==2
