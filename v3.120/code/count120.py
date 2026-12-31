"""Successive intersection budgets, even rank counts and orbit bounds."""
import limit
from math import gcd
def directions(h):
    return sum(gcd(a,b)==1 and (a>0 or a==0 and b>0)
               for a in range(h+1) for b in range(-h,h+1))
b3=2*(8*117-4)-52-12-28
b2=3*b3-12-4-16-2*(2+2+4+16+16)
B=3*b2-2*(3+37+37)
total=3*B-2*(28+28)
pairs=total//2
gain=46854-total
assert [b3,b2,B,total,pairs]==[1772,5204,15458,46262,23131]
assert gain==9*2+3*154+112==592
byrank=[2*(total//(2*w)) for w in (1,2,4)]
assert byrank==[46262,23130,11564]
assert directions(137)==23080<pairs<directions(138)==23256
assert pairs**2==535043161
print('Successive degrees:',b3,b2,B,total,'quotient:',pairs,'gain:',gain)
print('Rank 16/15/14:',byrank)
print('Heights 137, 138:',directions(137),directions(138),'coefficient bound:',pairs**2)
