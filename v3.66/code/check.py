"""Exact identities, exhaustive arithmetic and two certificates."""
import resource
soft,hard=resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,(min(v for v in (soft,hard,27500000000) if v>=0),hard))
if not __debug__:raise SystemExit("Enable assertions")
from itertools import combinations
from math import gcd,prod
import sympy as s
import runpy
from pathlib import Path
def Q(T):
    a,b,c,d=(sum(prod(u) for u in combinations(T,j)) for j in range(1,5))
    return a**4-5*a*a*b+4*b*b+6*a*c-15*d
T=s.symbols('a b c d e')
def moment(k):return sum((x-sum(T)/5)**k for x in T)
assert s.expand(8*Q(T)-30*moment(4)+7*moment(2)**2)==0
x,y,z,u,_=T
R=s.expand(Q((0,u*y,u*z,1,1+u*x)))
assert R.coeff(u,0)==R.coeff(u,1)==0 and R.coeff(u,2)==3*x*x+y*y-y*z+z*z
assert Q((0,0,0,0,1))==1
print('Quartic identities passed.')
count=common=0
least=10**30
ties=[]
for h in range(4,51):
    for a,b,c in combinations(range(1,h),3):
        if gcd(a,b,c,h)!=1:continue
        count+=1
        T=(0,a,b,c,h)
        V=prod(j-i for i,j in combinations(T,2))
        G=gcd(*((j-i)*(k-i)*(k-j) for i,j,k in combinations(T,3)))
        q=Q(T)
        n,r=divmod(V*q,G**6)
        assert r==0 and n>0 and n%12==0
        assert V*q*10**18<=44437013044947*h**14
        common=gcd(common,n)
        if n<least:least=n;ties=[]
        if n==least:ties.append(T)
        if T in [(0,1,3,4,6),(0,1,5,6,10)]:print(T,'G Q V quotient:',G,q,V,n)
print('Primitive sets through span 50:',count)
print('Common divisor, minimum and ties:',common,least,ties)
assert common==12 and least==60
for name in ['rank','maximum']:
    runpy.run_path(str(Path(__file__).with_name(name+'.py')))
print('All checks passed.')
