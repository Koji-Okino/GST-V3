"""Necessary scale polynomials in five variables. No division by a value at a root."""
import limit
from sympy.polys.rings import ring
from sympy import ZZ,QQ,Poly,symbols
from functools import lru_cache
from pathlib import Path
import sys
R,t,u,v,x,y,p,q=ring('t,u,v,x,y,p,q',ZZ)
a,b=u*p,1-v*q
A,B,K=t-a,t-b,t-1
I=t*K+(1-t)*x+t*q
L=t*K+(1-t)*p+t*y
W=x*u*u-t
C=(1-t)*(-2*A*B*K*x*u+b*L*W)
P=t*(-2*A*B*K*(1-a)+v*y*L*W)
U=t*K*(2*A*B*K+L*W)
def det(F,H):
    def red(G):
        rr=G%I
        assert rr.degree(t)<2
        return rr.evaluate(t,0),rr.evaluate(t,1)
    i,j=red(F)
    k,l=red(H)
    return i*l-j*k
D,E,F=det(C,P),det(U,P),det(C,U)
u,v,x,y,p,q=D.ring.gens
a,b=u*p,1-v*q
Z=2*(u*x+b)*E-2*(v*y+1-a)*F+(q-x+2*b-u*u*x)*D
V,c,d,z,k,g=ring('c,d,z,k,g',ZZ)
e=8*d*k-5*(1-2*c)*g
f=2*d*k*(1+2*c)+5*(1+c*c)*g
m=10*k+d*e+10*c*z
# The last four entries are ten times the endpoints.
R1=(c+d,c-d,10*z+2*e,10*z-2*e,m+2*f,m-2*f)
@lru_cache(None)
def power(i,n):return R1[i]**n
def expand(P):
    A=V.zero
    for powers,C in P.items():
        h=V.one
        for i,j in enumerate(powers):h*=power(i,j)
        assert sum(powers[2:])<=8
        A+=C*10**(8-sum(powers[2:]))*h
    return A.primitive()[1]
def poly(H,values):
    u,v,a,b,c=values
    row=[0]*5
    for (i,j,l,m,n),w in H.items():
        row[l+m+n-3]+=int(w)*u**i*v**j*a**l*b**m*c**n
    return Poly.from_list(row[::-1],gens=symbols('r'),domain=ZZ)
def main():
    assert sys.argv[1:] in ([],['--write'])
    for L0,h0,den,ex in zip(('D','E','F','Z'),(D,E,F,Z),(x,x,x*q,x),
               [(6596,24,3,6),(5207,23,3,6),(2982,20,2,5),(13067,28,3,7)]):
        H=expand(h0.exquo(den))
        ds={sum(s[2:]) for s in H}
        info=len(H),max(sum(m) for m in H),min(ds),max(ds)
        assert info==ex and ds==set(range(info[2],info[3]+1))
        print(L0,'terms, total degree, low and high scale degrees:',*info)
    assert sum((j+n)%2 for i,j,l,m,n in H)==6475
    target=Path(__file__).resolve().parents[1]/'data'/'scale.tsv'
    txt='c\td\tz\tk\tg\tcoefficient\n'+''.join('\t'.join(map(str,(*a,b)))+'\n' for a,b in sorted(H.items()))
    if sys.argv[1:]:target.write_bytes(txt.encode())
    assert target.read_bytes()==txt.encode()
    f=poly(H,(2,1,3,4,5))
    g=poly(H,(2,-1,3,4,-5))
    trial=[[int(n%101) for n in reversed(p.all_coeffs())] for p in (f,g)]
    assert trial==[[63,70,53,91,30],[26,86,28,18,75]] and f.resultant(g)%101==58
    assert f.degree()==g.degree()==4 and f.gcd(g).degree()==0
    print('Trial at (2,1,3,4,5), ascending, mod 101:',trial,'resultant mod 101:',58)
    print('gcd degree',f.gcd(g).degree(),'resultant',f.resultant(g))
if __name__=='__main__': main()
