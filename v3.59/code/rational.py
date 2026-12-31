"""Exact checks for the example and the limiting profile. Standard library only."""
import resource
from fractions import Fraction as Q
from math import factorial, prod
soft, hard=resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,(min(v for v in (soft,hard,27_500_000_000) if v>=0),hard))
if not __debug__:
    raise SystemExit("Enable assertions")

e=Q(1,10**7)
a=[0,Q(1)]
for k in range(1,6):
    a.append(a[-1]*Q(2*k-1,2))
assert 3*(1-Q(1,16))-2-Q(1,16)==Q(3,4)
for k,b in enumerate([24,-50,35,-10],1):
    bound=abs(b)*a[5]/(Q(3,4)*a[k])*e**(5-k)
    assert bound<Q(5,10**6)
    print("deficit upper",k,bound)
assert sum(a[1:5])<5 and Q(3,4)*a[4]>1 and Q(3,4)*a[5]>4 and a[6]<30
assert Q(25,10**6)<min(Q(1,6**4),Q(4,6**5))
u=Q(9,2)
R=Q(30,4)*e*u**5+Q(7*factorial(7),4)*e**2*u**6
assert R<Q(15,10000)
print("error majorant",R)
for j in range(1,5):
    vals=[]
    for sign in [-1,1]:
        x=j+Q(sign,1000)
        val=prod(x-k for k in range(1,5))
        assert val==x**4-10*x**3+35*x**2-50*x+24
        assert Q(19,10000)<abs(val)
        vals.append(val)
    assert vals[0]*vals[1]<0
    print("bracket",j,*vals)

def alpha_sign(x):
    # exp(x^2/2)*(1-x*W(x)). Both series tails are nonnegative.
    q=x*x/2
    assert 0<q<1
    p=Q(1)
    exp_part=int_part=Q(0)
    for k in range(32):
        exp_part+=p
        int_part+=p/(2*k+1)
        p*=q/(k+1)
    tail=p/(1-q/33)
    lo=exp_part-x*x*(int_part+tail)
    hi=exp_part+tail-x*x*int_part
    assert lo>0 or hi<0
    return 1 if lo>0 else -1

lower=Q(1306929727719281,10**15)
upper=lower+Q(1,10**15)
assert alpha_sign(lower)>0 and alpha_sign(upper)<0
assert Q(76515208032270,10**14)<1/upper<1/lower<Q(76515208032272,10**14)
print("alpha",lower,upper)
print("PASS")
