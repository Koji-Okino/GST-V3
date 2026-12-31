"""Check the short proof using only the signs implied by four affine functions."""
from orders114 import COF,DIR,sg,setorder,sign,dot
from itertools import product
import limit

def check(word):
    setorder(word)
    mono={tuple(sign(2*i-j) for i in range(8)) for j in range(-1,16)}
    affine=mono|{tuple(-x for x in w) for w in mono}|{(0,)*8}
    vals={}
    for name,f,row,_,eps in COF:
        if name not in 'uvcd':continue
        options=mono if name in 'uv' else affine
        vals[name]=sorted({tuple(a[i] if x not in f else None for i,x in enumerate(word))
                           for a in options})
    hits=[0,0,0]
    for u,v,c,d in product(*(vals[k] for k in 'uvcd')):
        byname=dict(zip('uvcd',[u,v,c,d]))
        valid=True
        for i,X in enumerate(word):
            # At a singleton group equal numerators by U(e_X).
            # At a pair all nonzero divisors recover the same sign of beta*phi.
            known={}
            for name,f,row,_,eps in COF:
                if name not in byname or X in f:continue
                t=dot(row,DIR[X])
                q=byname[name][i]*eps*sg(i,f)
                if X not in 'AB':
                    assert t!=1
                    q*=sign(t-1)
                    t=0
                if known.setdefault(t,q)!=q:
                    valid=False;break
            if not valid:break
        if not valid:continue
        A,B,G,K=map(word.index,'ABGK')
        assert c[G] and c[K] and d[G] and d[K]
        if word[0]=='L':
            assert v[A]<0<v[G] and u[K]<0 and c[A]>0>c[B] and d[2]>0>d[G]
            hits[0]+=1
        elif v[G]<0:
            assert u[K]<0 and min(c[2],c[G],c[K])>0 and d[B]>0>d[G]
            hits[1]+=1
        else:
            assert u[K]>0 and v[G]>0 and c[K]<0<c[A] and min(d[G],d[K],d[5])>0
            hits[2]+=1
    print(word,'restricted four-cofactor sign patterns:',*hits)
    assert hits==([3,0,0] if word[0]=='L' else [0,5,5])
if __name__=='__main__':
    for t in ('LAIBLGKI','IBLGKIAL'):check(t)
