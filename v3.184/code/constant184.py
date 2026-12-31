"""Leading coefficient of (24) from (32) and two finite Laguerre integrals."""
from pathlib import Path
from runpy import run_path
import sys
here = Path(__file__).resolve().parent
run_path(str(here / "limit.py"))
from collections import Counter
from functools import cache
from itertools import combinations
from math import comb, prod, factorial
from fractions import Fraction as Q
from flint import fmpz_mat
sys.path.insert(0, str(here))
from gram184 import moment, partitions

def leading(z):
    # Nonnegative unit walks by the reflection principle.
    gamma = [0 if i%2 else comb(i,i//2)//(1+i//2) for i in range(21)]
    @cache
    def H(p):
        if not p:
            return 1
        i, rest = p[-1], p[:-1]
        x = 0
        if i>=2:
            x -= (i-1)*z*gamma[i-2]*H(rest)
        for j in range(1,i-1):
            x += 2*gamma[i-2-j]*H(tuple(sorted(rest+(j,))))
        for d,l in enumerate(rest):
            x -= l*gamma[l+i-2]*H(rest[:d]+rest[d+1:])
        return x
    ps=[]
    c=1
    for n in range(11):
        for p in partitions(n):
            ps.append(p)
            c*=prod((-d)**u*factorial(u) for d,u in Counter(p).items())
        gram=fmpz_mat([[H(tuple(sorted(p+q))) for p in ps] for q in ps])
        assert gram.det()==c
    H.cache_clear()
    print("Leading Gram determinants at z =",z,"verified for n = 0 to 10, final size",len(ps))

def laguerre(h,theta,c):
    # Integrate symmetric polynomials on the whole positive orthant.
    # With integer theta and c this uses only expansion and factorials.
    delta = Counter({(0,)*h:1})
    for a,b in combinations(range(h),2):
        for _ in range(2*theta):
            nxt=Counter()
            for p,coeff in delta.items():
                for j,sgn in [(a,1),(b,-1)]:
                    nxt[p[:j]+(p[j]+1,)+p[j+1:]] += sgn*coeff
            delta=nxt
    @cache
    def expand(p,mon):
        if not p:
            return prod(factorial(x+c-1) for x in mon)
        return sum(expand(p[1:],tuple(sorted(mon[:j]+(mon[j]+p[0],)+mon[j+1:])))
                   for j in range(h))
    den = sum(coef * prod(factorial(x+c-1) for x in mon)
              for mon,coef in delta.items())
    assert den>0
    # t^2=-1/theta. Divide by (-1)^weight t^(weight-length).
    x,y,z=-h*theta,-c-(h-1)*theta,1-theta
    total=0
    for w in range(11):
        for p in partitions(w):
            value=Q(sum(coef*expand(p,tuple(sorted(mon))) for mon,coef in delta.items()),den)
            predicted=0
            for (i,j,k),coef in moment(p).to_dict().items():
                i,j,k=map(int,(i,j,k))
                shift=i+j+k-w+len(p)
                assert shift%2==0
                predicted+=int(coef)*x**i*y**j*z**k*Q(-1,theta)**(shift//2)*(-1)**w
            assert value==predicted, (p,value,predicted)
            total+=1
    print("Laguerre integral at h theta c =",h,theta,c,"matches",total,"moments")
    expand.cache_clear()

if __name__=="__main__":
    for z in [0,3]:
        leading(z)
    for args in [(2,1,2),(3,2,3)]:
        laguerre(*args)
