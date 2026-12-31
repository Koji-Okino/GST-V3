"""Cross-check interpolation and the gcd over two fields."""
import limit
from equalx127 import *
from flint import nmod_mpoly_ctx
T=tests()
D=minors(T)
for p in [1000000007,1000000009]:
    Q=nmod_mpoly_ctx.get(('z','w'),p)
    L=[Q.from_dict({(int(i),int(j)):int(v)%p for (i,k,j,l),v in f.to_dict().items()}) for f in D]
    G=None
    for v in L[1:]:
        f=L[0].resultant(v,1)
        coeffs=[0]*(int(f.degrees()[0])+1)
        for (i,j),n in f.to_dict().items():coeffs[int(i)]=int(n)
        r1=nmod_poly(coeffs,p)
        if p==1000000007:
            _,r2=modres(arrays(D[0]),arrays(D[L.index(v)]),p)
            assert r1==r2 or r1==-r2
        assert r1.degree()==(5381 if v==L[1] else 5679)
        print('Direct resultant',p,f.degrees(),flush=True)
        G=G.gcd(r1) if G else r1
    target=X**37*(X-1)**139*(2*X-1)**273*(4*X-1)**3*(4*X-3)*(X+2)**2*F1**6*F2*F3*F7
    assert G.degree()==478 and not G%reduce_p(target,p)
    print('Direct gcd checked',p,flush=True)
