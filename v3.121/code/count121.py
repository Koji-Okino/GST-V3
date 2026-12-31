"""Degree, rank, orbit, coefficient bounds and necessary tests."""
import limit
from math import gcd, comb
b3=2*(8*117-4)-52-12-28
b2=3*b3-12-4-16-2*(2+2+4+16+16)-2*(5+6+4)
B=3*b2-2*(3+37+37)
L=3*B-2*(28+28)
m=L//2
assert (b3,b2,B,3*B,L,m,46262-L)==(1772,5174,15368,46104,45992,22996,270)
print('b3 b2 B 3B L quotient change:',b3,b2,B,3*B,L,m,46262-L)
bound=[2*(L//(2*2**j)) for j in range(3)]
assert bound==[45992,22996,11498]
print('Real counts by rank 16,15,14:',*bound)
def primitive(h):
    return sum(gcd(a,b)==1 for a in range(-h,h+1) for b in range(-h,h+1))//2
assert primitive(136)==22536<=m<primitive(137)==23080
assert m**2==528816016
print('Primitive pairs at 136,137 and grid bound:',primitive(136),primitive(137),m**2)
assert comb(8,4)*comb(5,4)==350 and comb(8,5)==56
print('Minor counts 350 and 56.')
