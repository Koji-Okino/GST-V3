"""Exclude sixteen modular factors of a common binary divisor by boundary uniqueness."""
import limit
from pathlib import Path
import json
from flint import fmpz_poly, fmpz_mod_poly_ctx, fq_default_ctx, fq_default_poly_ctx, nmod_mat
from endpoint137 import tests, mons

P = 998244353
TABLE = Path(__file__).resolve().parents[1]/'data'/'F139.json'
COL = mons(9)
IDX = {a:i for i,a in enumerate(COL)}
JROWS = (0,5,8)


def exact_curve(ps):
    # Clear (u^2-1)^22*(u^2+1)^9 after the boundary substitution.
    t=fmpz_poly([0,1])
    v=[(t*t)**b*(t*t-1)**(22-b) for b in range(23)]
    xy={(i,j):(-2*t-1)**i*(-4*(t*t-1))**j*(t*t+1)**(9-i-j) for i,j in COL}
    for k in JROWS:
        poly=fmpz_poly([])
        for (_,_,a,b,i,j),c in ps[k][1].to_dict().items():
            poly+=int(c)*t**a*v[b]*xy[i,j]
        assert not poly
    print('Boundary identities over Z: theta0, GH1, 0124.')


def matrices():
    # Encode each coefficient of X^i Y^j as a row with columns u^a v^b.
    coeff, paths = [], []
    def encode(f):
        indices = {}
        for (s,t,a,b,i,j),value in f.to_dict().items():
            assert s==t==0 and a<=22 and b<=22
            if (i,j) not in indices:
                indices[i,j]=len(coeff)
                coeff.append([0]*529)
            coeff[indices[i,j]][23*a+b]=int(value)%P
        return indices
    ps=list(tests())
    for _,f in ps:
        indices=encode(f)
        for k,l in mons(9-max(i+j for i,j in indices)):
            paths.append([(IDX[k+i,l+j],pos) for (i,j),pos in indices.items()])
    assert len(paths)==55 and len(ps)==26
    exact_curve(ps)
    deriv=[[encode(ps[i][1].derivative(c)) for c in ('v','X','Y')] for i in JROWS]
    return nmod_mat(coeff,P), paths, deriv


def full_except_constant(T):
    # Eliminate in descending column order down to column 1.
    for j in range(54,0,-1):
        i=54-j
        r=next((a for a in range(i,55) if not T[a][j].is_zero()),None)
        assert r is not None
        T[i],T[r]=T[r],T[i]
        pivot=T[i]
        inv=pivot[j].inverse()
        pivot[:j+1]=[x*inv for x in pivot[:j+1]]
        for row in T[i+1:]:
            if not row[j].is_zero():
                a=row[j]
                row[:j+1]=[x-a*y for x,y in zip(row[:j+1],pivot)]
    assert T[-1][0].is_zero()


def check_pair(K,u,v,n,encoded):
    assert (u*u-1)*v==u*u
    assert not (u*u+1).is_zero() and not (u*u-1).is_zero()
    X=-(2*u+1)/(u*u+1)
    Y=-4*(u*u-1)/(u*u+1)
    M,paths,deriv=encoded
    def coeff(x):
        arr=[int(a) for a in x.to_list()]
        return arr+[0]*(n-len(arr))
    basis=nmod_mat([coeff(u**i*v**j) for i in range(23) for j in range(23)],P)
    values=[K([int(x) for x in row]) for row in (M*basis).tolist()]
    evals=[X**i*Y**j for i,j in COL]
    T=[]
    for path in paths:
        row=[K(0)]*55
        for j,k in path:
            row[j]=values[k]
        assert sum((values[k]*evals[j] for j,k in path),K(0)).is_zero()
        T.append(row)
    full_except_constant(T)
    def ev(indices):
        return sum((values[k]*evals[IDX[ij]] for ij,k in indices.items()),K(0))
    (a,b,c),(d,e,f),(g,h,j)=[[ev(entry) for entry in row] for row in deriv]
    assert not (a*(e*j-f*h)-b*(d*j-f*g)+c*(d*h-e*g)).is_zero()


def boundary(common):
    raw=json.loads(TABLE.read_bytes())
    encoded=matrices()
    small={(1,71287914),(1,112403087),(1,531792327),(1,636037030),
           (1,796629713),(1,983011038),(3,502706630),(3,523963447),
           (4,796721338),(4,142881709)}
    factors=sorted((f.degree(),int(f[0]),f,m) for f,m in common.factor()[1] if f.degree()>6 or (f.degree(),int(f[0])) in small)
    assert [n for n,c,f,m in factors]==[1]*6+[3,3,4,4,143,143,244,244,294,294]
    print('Degree, constant term, orientation, nonconstant column rank, Jacobian rank')
    for n,c,f,m in factors:
        assert m==1
        mod=fmpz_mod_poly_ctx(P)([int(x) for x in f.coeffs()])
        K=fq_default_ctx(modulus=mod,fq_type='FQ_NMOD')
        R=fq_default_poly_ctx(K)
        A=R([K(row) for row in raw])
        B=R([K(list(col)) for col in zip(*raw)])
        assert (A.degree(),B.degree())==(322,326)
        h=A.gcd(B)
        assert h.degree()==1 and h[1].is_one()
        u,v=-h[0],K.gen()
        switch=(u*u-1)*v!=u*u
        if switch:
            u,v=v,u
        check_pair(K,u,v,n,encoded)
        print(n,c,'swapped' if switch else 'direct',54,3,flush=True)
    excluded=sum(n for n,c,f,m in factors)
    assert excluded==1382 and common.degree()-excluded+119==524
    print('Excluded',excluded,'remaining projective degree at most',524)
