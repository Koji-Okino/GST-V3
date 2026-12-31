"""Polynomial identities used in the lift. No geometric existence assumptions."""
from runpy import run_path
from pathlib import Path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
import sympy as s

l1,m1,l2,m2,p,q,a,b=s.symbols("l1 m1 l2 m2 p q a b")
C=m1*l2-m2*l1
B=p*l1-q*l2
A=p*m1-q*m2
assert s.expand(m2*B-l2*A+C*p)==0
assert s.expand(m1*B-l1*A+C*q)==0
print("The two row differences and their signs agree.")
r0,r1,r2,t0,t1,t2=s.symbols("r0 r1 r2 t0 t1 t2")
R=s.Matrix([r0,r1,r2])
S=s.Matrix([t0,t1,t2])
def syl(R,S):
    x,y,z=R
    u,v,w=S
    return s.Matrix([[x,0,u,0],[y,x,v,u],[z,y,w,v],[0,z,0,w]])
b0,b1,a0,a1=s.symbols("b0 b1 a0 a1")
W=syl(R,S)
U=syl(b0*R+b1*S,a0*R+a1*S)
change=s.kronecker_product(s.Matrix([[b0,a0],[b1,a1]]),s.eye(2))
assert U==s.expand(W*change)
assert s.expand(change.det()-(b0*a1-b1*a0)**2)==0
D=W.det(method='berkowitz').expand()
assert D!=0 and (W.adjugate()*W).expand()==s.eye(4)*D
print("Sylvester adjugate and squared determinant multiplier verified.")
x,y=s.symbols("x y")
for i,j,k in [([1,0,0],[0,-y,x],[0,-x,-y]),([-y,x,0],[0,-y,x],[x**2,x*y,y**2])]:
    assert s.Matrix(i).cross(s.Matrix(j))==s.Matrix(k)
print("Both polynomial bases have the stated normals up to sign.")
# Exchanges in (15). Negate one projective row to restore the
# determinant C. The scalar septic for that row is negated too.
H,G,c,f=s.symbols("H G c f")
def lhs(l,m,H,G,B,A):
    return m*H-l*G-c*f*(m*B-l*A)
def oriented(rows):
    (l,m),(u,v)=rows
    return m*u-v*l
rows=[(l1,m1),(l2,m2)]
assert oriented([(-l2,-m2),rows[0]])==C
assert oriented([(-m1,-l1),(m2,l2)])==C
for l,m in rows:
    base=lhs(l,m,H,G,b,a)
    assert s.expand(lhs(m,l,G,H,a,b)+base)==0
    assert s.expand(lhs(-l,-m,H,G,b,a)+base)==0
    dr,dw,U=s.symbols("dr dw U")
    trans=lhs(l,m,H-dr*b*C*U,G-dw*a*C*U,b,a)
    assert s.expand(trans-base-C*U*(dw*l*a-dr*m*b))==0
print("Orientation and translation in (15)-(17) verified.")

# Over any commutative ring, sharing a parameter linear factor
# forces the Sylvester determinant to vanish, without specialization.
r,s0,t,u,v,w=s.symbols("r s0 t u v w")
def mult(i,j):
    return s.Matrix([r*i,r*j+s0*i,s0*j])
common=syl(mult(t,u),mult(v,w))
assert common.det(method="berkowitz").expand()==0
print("Common linear factor: universal Sylvester identity over Z.")
