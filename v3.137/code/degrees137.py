"""Check the shifted degree bounds by polynomial composition after homogenization."""
import limit
from endpoint137 import ring,z,v,X,Y,tests
from math import comb

def check(k,s,x):
    # Multiply P(X/u^3 - 2/u - 1/u^2) by u^(3d) and expand in Z.
    variables=list(ring.gens())
    variables[k+2]=x-2*s*s-s
    values=[]
    for name,P in tests():
        d=max(e[4]+e[5] for e in P.to_dict())
        terms={}
        for e,a in P.terms():
            idx=list(map(int,e))
            idx[k]+=3*(d-idx[k+2])
            terms[tuple(idx)]=a
        shifted=ring.from_dict(terms).compose(*variables)
        for deg in range(10-d):
            for i in range(deg+1):
                m=(i,deg-i)[k-2]
                high=max(int(e[k])-3*d-3*m+[0,0,0,0,0,0,0,1,2,9][e[k+2]+m]
                         for e in shifted.to_dict())
                values.append(high)
    print(('u','v')[k-2],'55 row maxima',*values)
    assert len(values)==55 and sum(values)==-63
    if k==2:
        assert all(values[i]==0 for i in (46,47,50))
    correction=sum((10-i)*(3*i-[0,0,0,0,0,0,0,1,2,9][i]) for i in range(10))
    assert correction==479 and sum(values)+correction==416
    print('degree bound',sum(values)+correction,'after division',sum(values)+correction-44)
if __name__=='__main__':
    check(2,z,X)
    check(3,v,Y)
