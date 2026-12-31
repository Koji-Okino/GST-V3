"""Degree arithmetic, trial division and the short lift bound."""
from math import isqrt,gcd
import limit
a=2*(8*117-4)-52-12-28
b=3*a-12-4-16-80-30
B=3*b-154-81
L=3*B-112-107
extra=1+2+2+2*(32+8+6)
m=(L-extra)//2
assert (a,b,B,L,extra,2*m,m)==(1772,5174,15287,45642,97,45544,22772)
p=518564029
H=18295122
assert p>m*m and all(p%k for k in range(2,isqrt(p)+1))
assert H**6<=p**5<(H+1)**6 and H<p
print('Four degrees',a,b,B,L,'affine removal',extra)
print('Length and rank bounds',2*m,m,2*(m//4))
print('Hyperplanes',m*m,'prime',p,'trial division through',isqrt(p),'height',H)
print('Gaps',p**5-H**6,(H+1)**6-p**5)
