"""Integer resultants via consecutive nodes and a binary product tree."""
from records136 import curves, polynomial, table
from flint import fmpz_poly,fmpz
from one135 import exact
from math import factorial, comb
from hashlib import sha256
import sys
def interp(values,start):
    N=len(values)-1
    Z=fmpz_poly
    def tree(i,j):
        if i==j:
            return Z([-i-start,1]),Z([(-1)**(N-i)*comb(N,i)*values[i]])
        k=(i+j)//2
        l,a=tree(i,k)
        r,b=tree(k+1,j)
        return l*r,l*b+r*a
    return exact(tree(0,N)[1],fmpz(factorial(N)))
def project(f,g):
    a,b=[int(Y.degrees()[2]) for Y in (f,g)]
    n=a*g.total_degree()+b*f.total_degree()-a*b
    print('projection',a,b,n)
    x,y=table(f),table(g)
    def value(i):
        A,B=[fmpz_poly([c(i) for c in Y]) for Y in (x,y)]
        assert (A.degree(),B.degree())==(a,b)
        return A.resultant(B)
    data=[]
    for i in range(7,n+8):
        if (i-7)%250==0:print(i-7,'/',n,file=sys.stderr,flush=True)
        data.append(value(i))
    ans=interp(data,7)
    assert ans(n+8)==value(n+8)
    return ans

def digest(f):
    return sha256(''.join(str(x)+'\n' for x in f.coeffs()).encode('ascii')).hexdigest()

def check(u,v):
    print('Degrees',u.degree(),v.degree())
    assert (u.degree(),v.degree()) == (2791,2814)
    for f in (u,v):
        print('Coefficient digest',digest(f))
    d=fmpz_poly([0,1])
    M4=4*d**4-24*d**3+45*d**2-26*d+5
    M6=9*d**6-57*d**5+208*d**4-449*d**3+480*d**2-209*d+31
    Z=d**14*(d-1)**284*(d-2)**41*(d*d-3*d+1)**117
    E=(d-3)**4*(2*d-3)**2*(d*d-d+1)**3*(d*d-d-1)**2*M4*M6
    h=polynomial()
    g=u.gcd(v)
    assert (Z.degree(),E.degree(),h.degree(),g.degree()) == (573,26,131,730)
    assert exact(g,g.content()) == Z*E*h
    print('Primitive gcd degree',g.degree(),'partition',Z.degree(),E.degree(),h.degree())
    print('Degree-131 factor digest',digest(h))

if __name__ == '__main__':
    c,e,y=curves()
    check(project(c,e),project(c,y))
