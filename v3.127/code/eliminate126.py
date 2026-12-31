"""Certificate for the chart p+q=2, u=v=z."""
import limit
from functools import lru_cache
from flint import fmpz_poly, fmpz
from direction126 import coeff, construct, strip, z, s as D, w

def det(matrix):
    @lru_cache(None)
    def minor(cols):
        if not cols: return 1
        i=len(cols)-1
        return sum((-1)**(i+j)*matrix[i][col]*minor(cols[:j]+cols[j+1:])
                   for j,col in enumerate(cols))
    return minor(tuple(range(len(matrix))))

def compute():
    T=construct('main')
    assert [int(t.degrees()[1]) for t in T]==[3,4,4,4,5,5,4,4,5,3,4,4]
    K=(1+z*z)*w+1-2*z
    factors=z*(z-1)*(2*z-1)*(z*z+1)*K*(K+2-4*w)*(z*z-z-1)*(z*z-z+1)*(z*z-2*z+2)
    common=[T[0],D*T[0],T[9]]
    polys=[]
    for i,j in [(1,2),(1,6),(3,6)]:
        equations=common+[T[i],T[j]]
        raw=det([[coeff(p,k,1) for k in range(5)] for p in equations])
        poly=strip(raw,factors)
        assert poly.degrees()[1]==0 and poly.degrees()[3]==0
        print('Added rows',i,j,'degrees',int(poly.degrees()[0]),int(poly.degrees()[2]))
        polys.append(poly)
    return polys

def interpolate(a,b):
    """Resultant in w. Lagrange interpolation uses the Sylvester degree bound."""
    def convert(M):
        L=[[0]*(int(M.degrees()[0])+1) for _ in range(int(M.degrees()[2])+1)]
        for m,n in M.to_dict().items():
            L[int(m[2])][int(m[0])]=n
        return [fmpz_poly(t) for t in L]
    A,B=convert(a),convert(b)
    m,n=len(A)-1,len(B)-1
    N=int(m*b.degrees()[0]+n*a.degrees()[0])
    def value(i):
        x=fmpz_poly([f(i) for f in A])
        y=fmpz_poly([f(i) for f in B])
        assert x.degree()==m and y.degree()==n
        return x.resultant(y)
    vals=[]
    factorial=fmpz(1)
    choose=fmpz(1)
    for i in range(N+1):
        vals.append((-1)**(N-i)*choose*value(i+2))
        factorial*=max(i,1)
        choose=choose*(N-i)//(i+1)
    def tree(lo,hi):
        if lo==hi:
            return fmpz_poly([-(lo+2),1]),fmpz_poly([vals[lo]])
        mid=(lo+hi)//2
        L,S=tree(lo,mid)
        Q,T=tree(mid+1,hi)
        return L*Q,S*Q+L*T
    num=tree(0,N)[1]
    out=num//factorial
    assert factorial*out==num
    for i in (-11,N+3):assert out(i)==value(i)
    print('Bound',N,'samples',N+1,'degree',out.degree())
    return out

if __name__=='__main__':
    A,B,C=compute()
    P,Q=interpolate(A,B),interpolate(A,C)
    assert (P.degree(),Q.degree())==(1517,1640)
    t=fmpz_poly([0,1])
    expected=(t**154*(t+1)*(t+2)**2*(t*t-2*t-2)**2*(t-3)**23*(t-1)**33
              *(t*t-2*t+2)**63*(t*t-t+1)**73*(t*t-t-1)**102)
    g=P.gcd(Q)
    assert g.degree()==693 and g==expected*g.leading_coefficient()
    print('Monic gcd verified. Degree 693, all nine factors with their multiplicities.')
