"""Check recursive degrees and all numerical coefficients in Section 6."""
import limit
from fractions import Fraction
from diagonal_family import degrees,orders
from four_planes import plane_lengths
old_mass=6+sum(d*r for d,r in zip(degrees,orders,strict=True))+6
mass=old_mass+sum(plane_lengths)
assert old_mass==42 and mass==52
print('Degree times length at the second cubic cut:',old_mass,'+',sum(plane_lengths),'=',mass)
u=24*2**4
v=u*3-4
s=v*3-4-mass
t=s*3-12-4*3
B=t*3
assert (u,v,s,t,B)==(384,1148,3388,10140,30420)
assert B+mass*9==30888 and B+sum(plane_lengths)*9==30510
print('Degree bounds after the quadrics and successive cubic cuts:',u,v,s,t,B)
for name,coeff,target in [('tangent',(1,Fraction(7,2),Fraction(7,2)),106470),
                         ('level one',(1,2,2),91260),('finite',(1,Fraction(9,2),6),136890),
                         ('other double',(1,10,10),304200)]:
    # Use weights 1, 3, 6 on the three nonnegative quantities.
    cap=3*B*max(Fraction(k,w) for k,w in zip(coeff,(1,3,6)))
    assert cap==target
    print(name,cap)
assert B==30420 and 3*B+1==91261
print('Infinity and exceptional bases',B,'arc order',3*B,'modulus exponent',3*B+1)
