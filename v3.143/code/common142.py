"""Check both projective resultants and a degree bound for their gcd."""
import limit
from projection142 import P,N,C,TABLE,transform,powers,evaluate,projected,partition
import numpy as np
from flint import nmod_poly
from hashlib import sha256
import json
from pathlib import Path
KPATH=TABLE.with_name('K142.json')
def resultant():
    assert sha256(KPATH.read_bytes()).hexdigest()=='36a6ba378df6d60d5c38db50ebfd1ab15cb3aef22857b71dd40c22407fd4baac'
    a,b=[np.asarray(json.loads(f.read_bytes()),dtype=np.int64) for f in (TABLE,KPATH)]
    assert b.shape==(373,373) and b.min()>=0 and b.max()<P
    first,second=evaluate(a),evaluate(b)
    vals=np.empty((1,N),dtype=np.int64)
    for k,(x,y) in enumerate(zip(first,second,strict=True)):
        F=nmod_poly(x.tolist(),P)
        K=nmod_poly(y.tolist(),P)
        assert F.degree()==322 and 0<=K.degree()<=372
        vals[0,k]=int(F.resultant(K))*pow(int(F[322]),372-K.degree(),P)%P
    coef=transform(vals,True)[0]*powers(pow(C,-1,P),N)%P
    assert 372*648==241056<N and not np.any(coef[241057:])
    res=nmod_poly(coef.tolist(),P)
    assert res.degree()==218246
    for z in (2,5,7,11):
        f,g=[nmod_poly([int(nmod_poly(row.tolist(),P)(z)) for row in grid],P) for grid in (a,b)]
        assert f.degree()==322 and g
        assert int(f.resultant(g))*pow(int(f[322]),372-g.degree(),P)%P==res(z)
    print('Second resultant: projective degree 241056, affine degree 218246, four extra nodes verified.')
    return res

def compare(q,res):
    z=nmod_poly([0,1],P)
    q2,r=divmod(q,z**4730*(z-1)**4075*(z+1)**2660)
    assert not r
    common=q2.gcd(res)
    inf=min(188792-q2.degree(),241056-res.degree())
    assert (common.degree(),inf)==(1787,119)
    assert common.degree()+inf==1906
    print('Common binary divisor modulo the prime: affine degree 1787, infinity 119, total 1906.')
    from boundary142 import boundary
    boundary(common)

if __name__=='__main__':
    q=projected()
    partition(q)
    compare(q,resultant())
