"""Check the identities with independent X, and the odd boundary progression."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from base import x,Poly,gaussian
from strip207 import proposal
import sympy as s
z,X=s.symbols('z X')
A=z**8+z**10+z**12-z**17-z**20+z**21
B=z**15-sum(z**k for k in range(7,12))
D=z**7+z**9
N=A+X*B+X**2*D
assert s.cancel(N-(z**8+z**10)*((1-X/z)*(1-X)+z**4*(1-X/z)*(1-z**2)+z**8*(1-z)*(1-z**2)))==0
V=z**16*(1+z+2*z**2+z**3+2*z**4+z**5+z**6)-X*z**11*(1+z**2+2*z**3+2*z**4+z**5+2*z**6)
a=(16,18,18,20,20,22,17,19,21)
b=(11,13,15,15,17,17,14,14,16)
assert s.expand(V-sum(z**i-X*z**j for i,j in zip(a,b)))==0
assert (N+(1-z)*V).subs({z:-1,X:1})==12
for H in range(4,151):
    v=proposal(H)
    assert v(1)==H*(H+1) and v.degree()==max(18,2*H+6)
    assert v[v.degree()]==(3 if H==6 else 1)
    if H>=13 and H%2:
        e=Poly([])
        for i,j in zip(a,b):
            assert H+j>i and (H+j-i)%2==0
            e+=sum(x**n for n in range(i,H+j,2))
        assert e(1)==3*(3*H-13)//2
        assert e*(1-x**2)==sum(x**i-x**(H+j) for i,j in zip(a,b))
print('N and V identities over Z[z,X] verified, nine positive intervals')
print('H from 4 to 150, with parity tests for odd H from 13 through 149')
print('Even H boundary control at -1: 12')
