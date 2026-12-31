"""Intersection bounds, primitive pairs and projective coefficient lifts."""
import limit
from math import gcd,isqrt
b3=2*(8*117-4)-52-12-28
b2=3*b3-12-4-16-2*(2+2+4+16+16)-2*(5+6+4)
B=3*b2-2*(3+37+37)-(32+42+7)
L=3*B-2*(28+28)-(47+60)
m=L//2
assert (b3,b2,B,3*B,L,m,45992-L)==(1772,5174,15287,45861,45642,22821,350)
print('b3 b2 B 3B L quotient change:',b3,b2,B,3*B,L,m,45992-L)
bound=[2*(L//(2*2**j)) for j in range(3)]
assert bound==[45642,22820,11410]
print('Real counts by rank 16,15,14:',*bound)
def primitive(h):
    return sum(gcd(a,b)==1 for a in range(-h,h+1) for b in range(-h,h+1))//2
assert primitive(136)==22536<=m<primitive(137)==23080
assert m**2==520798041
print('Primitive pairs at 136,137 and grid bound:',primitive(136),primitive(137),m**2)
p=2603990239
H=70204690
assert all(p%i for i in range(2,isqrt(p)+1))
assert p>5*m*m and H<p and H**6<=p**5<(H+1)**6
print('Excluded parameters at most',5*m*m,'prime',p,'height',H)
print('Trial division through',isqrt(p),'and strict integer box inequality passed.')

# Recover the endpoint coordinates in (46). Here r is absorbed into the values.
from sympy import symbols, expand
c, d, z, e, k, g = symbols('c d z e k g')
m0 = k + d*e/2 + c*z
fstar = (5*g + (1+2*c)*e)/4
u, v = c+d, c-d
x, y, pp, q = z+e, z-e, m0+fstar, m0-fstar
difference = (1+u**2)*x+(1-2*u)*pp-(1+v**2)*y-(1-2*v)*q
assert expand(2*difference - (5*e-8*d*k+5*(1-2*c)*g)) == 0
assert expand(difference.subs(e,8*d*k/5-(1-2*c)*g)) == 0
print('Endpoint recovery after (46) verified symbolically.')
