"""Exact integer resultants by cofactor interpolation on negative arguments.

Use the data tables directly. In addition to the interpolation, compare
four further values with explicit integer Sylvester determinants.
"""
import hashlib
import json
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
import limit
from flint import fmpz_poly as Poly, fmpz, nmod_poly, fmpz_mat

data = ROOT / "data"

def read(name):
    return json.loads((data / (name + '.json')).read_text('ascii'))

def digest(poly):
    return hashlib.sha256(''.join(str(c)+'\n' for c in poly).encode('ascii')).hexdigest()

def columns(name):
    triples = read(name)
    assert len(triples) == len({(i,j) for i,j,c in triples})
    polys = [Poly() for i in range(1 + max(i for i,j,c in triples))]
    for i,j,c in triples:
        polys[i][j] = c
    return polys

def degree_bound(A,B):
    # Use the total degree bound from (28).
    a,b = len(A)-1,len(B)-1
    def dh(C,h):
        return max(P.degree()+h*i for i,P in enumerate(C) if P)
    return b*dh(A,1) + a*dh(B,1) - a*b

def pol_at(A,x):
    a = Poly([f(x) for f in A])
    assert a.degree()==len(A)-1
    return a

def newton_negative(vals):
    # For x=-1,-2,... the i-th Newton coefficient is (-1)^i Delta^i(vals)[0]/i!
    # so all divisions must be exact when the output has integer coefficients.
    v = list(vals)
    coeff = []
    fact = fmpz(1)
    while v:
        q,r=divmod(v[0],fact)
        assert r==0
        coeff.append(q)
        fact *= len(coeff)
        v = [a-b for a,b in zip(v,v[1:])]
    answer = Poly()
    for i in range(len(coeff)-1,-1,-1):
        answer = answer*Poly([i+1,1]) + coeff[i]
    return answer

d = Poly([0,1])
Z = d**14*(d-1)**284*(d-2)**41*(d*d-3*d+1)**117
M4 = Poly([5,-26,45,-24,4])
M6 = Poly([31,-209,480,-449,208,-57,9])
E0 = (d-3)**4*(2*d-3)**2*(d*d-d+1)**3*(d*d-d-1)**2*M4*M6
Psi = Poly(read('H131'))
D = Z*E0*Psi
assert [p.degree() for p in (Z,E0,Psi,D)]==[573,26,131,730]
assert D.content()==1 and D.leading_coefficient()>0
print('Primitive positive D, degrees 573 + 26 + 131 = 730.',flush=True)
C = columns('C')

def project(name,expected_degree,expected_digest):
    B = columns(name)
    bound = degree_bound(C,B)
    print(name, 'bound',bound,'points',bound+1,'on d = -1,...,',-(bound+1),flush=True)
    nodes = range(-1,-bound-2,-1)
    samples = []
    for x in nodes:
        a,b = pol_at(C,x),pol_at(B,x)
        div = D(x)
        assert div
        q,r = divmod(a.resultant(b),div)
        assert r==0
        samples.append(q)
        if x%500==0:
            print(name, -x, 'integer values',file=sys.stderr,flush=True)
    cutoff = bound-D.degree()+1
    h = newton_negative(samples[:cutoff])
    assert h.degree() <= bound-D.degree()
    # Evaluate again at every node including the 730 reserved nodes.
    # Thus D*h=Res on bound+1 points and identically over Z.
    assert all(h(x)==v for x,v in zip(nodes,samples))
    U = D*h
    print(name, 'cofactor degree',h.degree(), 'matched',len(nodes), 'degree',U.degree(), 'digest',digest(U),flush=True)
    assert U.degree()==expected_degree and digest(U)==expected_digest
    for x in (-3048,4096):
        a,b = pol_at(C,x),pol_at(B,x)
        rows = []
        for f, count in ((a,b.degree()),(b,a.degree())):
            descending = f.coeffs()[::-1]
            rows.extend([0]*i+descending+[0]*(count-1-i) for i in range(count))
        determinant = fmpz_mat(rows).det()
        assert determinant == a.resultant(b) == U(x)
        print('Sylvester determinant',name, 'd =',x,'size',len(rows),'bits',determinant.bit_length())
    return h

h1=project('E',2791,'839ea8de1a7e4077a38e0ce77243d11dabbe6432dac2a8cf2bbded2c9d4296e0')
h2=project('Y',2814,'629b0583bf7281f36143631e848e00ea81c2f778badc85b13c411f05cea61936')
p=1000000007
assert fmpz(p).is_prime()
def reduce_mod(h):
    q=nmod_poly([int(c%p) for c in h],p)
    assert q.degree()==h.degree()
    return q
r1,r2 = map(reduce_mod,(h1,h2))
assert r1.gcd(r2).degree()==0
print('Cofactor degrees preserved modulo',p,'and gcd = 1. Thus primitive integer gcd = D.')
print('PASS')
