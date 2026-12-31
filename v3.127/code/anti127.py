"""Opposite parameters. z,s,w in direction126 denote X,s,Z, then X,d,Z."""
import limit
import direction126 as D
from direction126 import z as X, s, w as Z, r, R, coeff
from flint import fmpz_poly
import json
from pathlib import Path
data = Path(__file__).resolve().parents[1]/'data'

def opposite(key):
    assert key == 'anti'
    return s,-s,X+2*s,1+s*s+(1+2*s)*Z,X-2*s,1+s*s+(1-2*s)*Z

def build_tests():
    inherited = D.directions
    try:
        D.directions = opposite
        return D.construct('anti')
    finally:
        D.directions = inherited

u,v,x,p,y,q = opposite('anti')
K = (1+u*u)*x+(1-2*u)*p
assert K == (1+v*v)*y+(1-2*v)*q and x-y == 4*s and p-q == 4*s*Z
ell = K+p+q-2*x-2*y
target = D.compress((K*(x-p)*(y-q))**2*ell)
assert target.compose(X,s*s,Z,r) == (K*(x-p)*(y-q))**2*ell
K0 = D.compress(K)
assert K0 == (1+s)*(1+X)+(1-4*s)*Z
tests = build_tests()
divisors = [1,1,s,s,s,s*s,s,s,s*s,K0,K0,s*K0]
V = []
for i,(t,b) in enumerate(zip(tests,divisors)):
    f = D.compress(t)
    assert f.compose(X,s*s,Z,r)*s**(i//6) == t
    w,rem = divmod(f,b+0*X)
    assert w and not rem and w.degrees()[3]==0
    V.append(w)

def degree(t):
    return int(max(i+j for i,k,j,_ in t.monoms()))

degrees = [degree(t) for t in V]
assert degrees == [7,8,9,9,10,11,9,10,11,8,9,10] and degree(target)==7

def mon(n):
    return [(i,j) for i in range(n+1) for j in range(n+1-i)]

def table(polys,n=12):
    C=mon(n)
    col={m:i for i,m in enumerate(C)}
    rows=[]
    for v in polys:
        terms={}
        for (i,k,j,e),c in v.to_dict().items():
            assert not e
            pos=(int(i),int(j))
            terms.setdefault(pos,fmpz_poly())[int(k)]=c
        for a,b in mon(n-degree(v)):
            row=[fmpz_poly()]*len(C)
            for (i,j),t in terms.items():
                row[col[i+a,j+b]]=t
            rows.append(row)
    return rows

M=table(V)
assert (len(M),len(M[0]))==(115,91)
choices=[(range(84),sorted(set(range(91))-{0,1,2,3,4,13,14})),
         (sorted(set(range(30,115))-{46}),range(84))]
def minor(i):
    I,J=choices[i]
    assert len(I)==len(J)==84
    return [[M[t][j] for j in J] for t in I]

def evaluate(t,x,num,den):
    # d becomes s^2. Clear a power of the denominator in Z.
    u=t.compose(x,s**2,Z,r)
    m=int(u.degrees()[2])
    return sum((coeff(u,j,2)*num**j*den**(m-j) for j in range(m+1)),R.constant(0))

def check_jets():
    for f in V:
        assert not evaluate(f,s**2+2,1,1)
        for sign in (1,-1):
            for g in [f,f.derivative(0),f.derivative(2)]:
                assert not evaluate(g,-sign*2*s,-1-s*s,1+sign*2*s)
    print('All 12 parity and division tests, 12 single values and 72 double-point conditions verified.')
    print('Total degrees:', *degrees)
    print('Matrix 115 x 91, two minors of order 84.')

factors=[[-1,4],[1,1],[4,0,1],[-9,1],[1,1,1],[1,-3,1],[-7,29,-60,5,1]]
def stored(i):
    a=json.loads((data/('minor%d.json'%i)).read_text(encoding='ascii'))
    assert all(type(x) is int for x in a)
    g=fmpz_poly(a)
    assert g.degree()+1==len(a)
    return g

def check_gcd():
    a,b=map(stored,[0,1])
    assert (a.degree(),b.degree())==(622,681)
    d=fmpz_poly([0,1])
    t=d**125*(d-1)**4
    for f,m in zip(factors,[26,3,8,1,11,14,1]):
        t *= fmpz_poly(f)**m
    g=a.gcd(b)
    assert g.degree()==229 and g==g.content()*t
    print('Archived minors: degrees 622 and 681. All nine gcd factors verified with multiplicity, degree 229.')

if __name__=='__main__':
    check_jets()
    check_gcd()
