"""Recompute the two projections in a second characteristic.

Use the integer tables only. The nodes start at 100, specified independently
of the integer interpolation. Use forward differences instead of a product
tree and the resultant in the prime field.
"""
import limit
from pathlib import Path
import json
from flint import nmod_poly, fmpz
data=Path(__file__).resolve().parents[1]/'data'
def read(n):
    return json.loads((data/(n+'.json')).read_text('ascii'))
p=1000003
assert fmpz(p).is_prime()
def pol(a):return nmod_poly([int(x)%p for x in a],p)
X=pol([0,1])
def coefficients(name):
    triples=read(name)
    a=max(i for i,j,c in triples)
    w=[pol([]) for _ in range(a+1)]
    for i,j,c in triples:
        w[i][j]=c%p
    return w
C,E,Y=[coefficients(n) for n in 'CEY']

def projection(f,g,n):
    def value(i):
        a,b=(pol([c(i) for c in cols]) for cols in (f,g))
        assert a.degree()==len(f)-1 and b.degree()==len(g)-1
        return int(a.resultant(b))
    start=100
    v=[value(i) for i in range(start,start+n+1)]
    q,term=pol([]),pol([1])
    for j in range(n+1):
        q+=term*v[0]
        term=term*(X-(start+j))*pow(j+1,-1,p)
        v=[(b-a)%p for a,b in zip(v,v[1:])]
    for i in (11,77,97):
        assert int(q(i))==value(i)
    return q
u,v=projection(C,E,3035),projection(C,Y,2950)
assert (u.degree(),v.degree())==(2791,2814)
g=u.gcd(v)
m4=pol([5,-26,45,-24,4])
m6=pol([31,-209,480,-449,208,-57,9])
h=pol(read('H131'))
z=X**14*(X-1)**284*(X-2)**41*(X*X-3*X+1)**117
e=(X-3)**4*(2*X-3)**2*(X*X-X+1)**3*(X*X-X-1)**2*m4*m6
f=z*e*h
assert g==f*pow(int(f.leading_coefficient()),-1,p)
print('Forward differences modulo 1000003. Projection degrees 2791 and 2814.')
print('Gcd equals the monic reduction of Z0 E0 Psi, degree',g.degree())
