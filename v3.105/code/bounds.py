"""Count removed degree and check maxima of the linear bounds."""
import limit
from fractions import Fraction as F
base=(24*2**4*3-4)*3**3
assert base==30996
costs=(2*2*9,12*3,4*3*3)
B=base-sum(costs)
assert costs==(36,36,36) and B==30888
print('Former degree',base,'removed',costs,'new degree',B)
# I+3S+6T <= 3B and I,S,T >= 0. Linear forms attain maxima at vertices.
def bound(s,t):
    return max(i+s*x+t*y for i,x,y in ((0,0,0),(3*B,0,0),(0,B,0),(0,0,F(B,2))))
assert bound(F(7,2),F(7,2))==108108
assert bound(2,2)==3*B==92664
assert bound(F(9,2),6)==138996
assert bound(10,10)==10*B==308880
assert 3*B+1==92665
print('Tangent 108108, level one 92664, infinity 30888.')
print('Conditional total 138996, other doubles 308880, arc modulus 92665.')
