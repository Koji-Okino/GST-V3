"""Universal factors of the endpoint determinant. All computations are integral."""
import limit
from itertools import combinations
from endpoint137 import tests, W, exact, mons, det, ring, z as u, v, X, Y
from flint import fmpz_poly as Poly


def flip(f):
    return ring.from_dict({(0,0,j,i,l,k):c for (_,_,i,j,k,l),c in f.to_dict().items()})


def matrix(polys):
    positions=mons(9)
    out=[]
    for name,g in polys:
        d=max(i+j for _,_,_,_,i,j in g.to_dict())
        cols={}
        for (_,_,a,b,i,j),c in g.to_dict().items():
            cols.setdefault((i,j),{})[0,0,a,b,0,0]=c
        coeff={key:ring.from_dict(a) for key,a in cols.items()}
        for a,b in mons(9-d):
            out.append([coeff.get((i-a,j-b),ring.constant(0)) for i,j in positions])
    assert len(out)==55
    return out


def axes(M,k):
    s,t=(u,v) if k==0 else (v,u)
    positions=mons(9)
    cols=[positions.index(pair if k==0 else pair[::-1]) for pair in ((8,0),(8,1),(9,0))]
    B=[[exact(p,W(s)**max(pair[k]-7,0)) for p,pair in zip(row,positions)] for row in M]
    H=(2*s-1)*(s*s+1)
    small=[[row[j]%H for j in cols] for row in B]
    nz=[row for row in small if any(row)]
    assert len(nz)==3 and not det(nz,(0,1,2))%H
    print(s,'three-column rank drops modulo (2s-1)(s^2+1).')
    sets=[[(39,41,45),(36,38,46),(18,19,24,26,52),(15,17,21,22,53)],
          [(42,43,46),(33,34,45),(15,17,21,22,51),(18,19,24,26,54)]][k]
    coefficients=[(1,1,1),(-1,-1,1),(-2*t-1,-t*t-1,4,-1,-1),(4,-1,-2*t-1,-t*t-1,-1)]
    for idx,mult in zip(sets,coefficients):
        B[idx[-1]]=[exact(sum(B[i][j]*a for i,a in zip(idx,mult,strict=True)),s) for j in range(55)]
    colvec=(-t*(t+2),2*t+5,-20*t*(t+2))
    for row in B:
        assert not sum(row[i]*a for i,a in zip(cols,colvec))%s
    print(s,'four row divisions and remaining column relation at zero verified.')


def boundary(polys):
    # Base point p=y=0 on v=u^2/(u^2-1). Clear all three denominators.
    s=Poly([0,1])
    a,b=s*s,s*s-1
    c,d=-(2*s+1),s*s+1
    e=-4*b
    assert (2*s+1)*d+(1+s*s)*c==0 and 4*b*d+(2*a-b)*e==0
    for reflected in [False,True]:
        for name,f in polys:
            F=flip(f) if reflected else f
            dv=F.degrees()[3]
            dxy=max(i+j for _,_,_,_,i,j in F.to_dict())
            A=[a**j*b**(dv-j) for j in range(dv+1)]
            B={(i,j):c**i*e**j*d**(dxy-i-j) for i,j in mons(dxy)}
            out=Poly([])
            for (_,_,i,j,k,l),coef in F.to_dict().items():
                out+=coef*(A[j]*B[k,l]).left_shift(i)
            assert not out, (name,reflected)
        print('Boundary evaluation verified for all 26 polynomials. Reflected:',reflected)


def diagonal(polys):
    for i,(_,f) in enumerate(polys[:5]):
        assert flip(f)==(f if i<3 else -f)
    for i in range(6,26,2):
        assert flip(polys[i][1])==polys[i+1][1]
    assert sum(i<j for i,j in mons(9))==25
    print('Diagonal: 26 antisymmetric rows in dimension 25.')


if __name__=='__main__':
    polys=list(tests())
    diagonal(polys)
    boundary(polys)
    M=matrix(polys)
    for k in (0,1):
        axes(M,k)
