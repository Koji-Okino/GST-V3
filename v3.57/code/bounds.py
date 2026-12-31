"""Exact arithmetic for the inequalities in Sections 2 and 4."""
from fractions import Fraction as Q
import resource
soft,hard=resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,(min(v for v in (soft,hard,27500000000) if v>=0),hard))
if not __debug__: raise SystemExit('Enable assertions')
def eta(n): return sum(Q((-1)**(i-1),i**3) for i in range(1,n+1))
assert Q(9,10)<eta(10)<eta(17)<Q(9017,10000)
assert 4*27<121 and 11*(Q(1,27)+Q(1,36))<Q(9,10)
s=Q(1,125)+Q(1,100)
for a,b,C,m3 in [(2,Q(9,4),5,Q(4,9)),(Q(9,4),Q(5,2),6,Q(2,3)),(Q(5,2),3,8,Q(2,3))]:
    assert C*C*(1-Q(b,5))**3>4
    upper=1+m3+C*b*s
    assert upper<Q(9,10)*a
    print('interval',a,b,'upper',upper,'lower line',Q(9,10)*a)
assert Q(5,3)+Q(2,5)+Q(2,7)+Q(3,16)<Q(27,10)
assert Q(5,3)+Q(6,5)+Q(3,20)<Q(36,10)
L=2*sum(Q(1,(2*j+1)*3**(2*j+1)) for j in range(5))
assert L>Q(69314,100000)
J=2*Q(69314,100000)-Q(5,6)+Q(5,12)**2-Q(5,12)**4/6
assert J>Q(7215,10000)>Q(7,10)
assert Q(5,4)*J>Q(9017,10000)
assert sum(Q(7,10)**i/__import__('math').factorial(i) for i in range(5))>2
print('Jensen lower bound',J)
print('PASS')
