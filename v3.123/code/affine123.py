"""Affine contributions outside the coprime locus. Python 3 and SymPy.
Run with degree112.py in this directory or on PYTHONPATH.
"""
from sympy import Matrix, Rational
from degree112 import (a,b,f,h,i,I0,j,l,L0,n,o,r,p,R,la,H0,J0,k1,k2,
                      X1,X2,T,T1,u,e,v,w,val,coeff,U1,U2,U3,U4,E,RJ,RH)

if not __debug__:
    raise RuntimeError("Run without -O or -OO.")

twice = [
    [ 1,1,-2,-2,-3,1,-2,-1,0,-2,-2,-1,1],
    [ 0,2,-2,-2,-2,0,-2, 0,0, 0,-1, 0,1],
    [ 0,2,-2,-2,-4,2,-2,-2,0,-3,-4,-1,0],
    [ 0,4, 0, 0, 0,0, 2, 0,0, 0, 0, 0,2],
    [-2,2,-4,-6,-4,2,-4,-4,2,-4,-4,-2,0],
]
plane = [
    [-8, 7,-5, 4,-4,-7,-4,-5,-1,-4,-4,-7,-7],
    [-4,-1, 6, 8, 5,-2,-6,-5,-8, 4, 2,-2,-2],
    [ 2, 4, 3,-1,-2,-2, 5,-7,-7,-3, 3,-4,-2],
]
V=[a,b,f,h,i,I0,j,l,L0,n,o,r,p]
eq=[k1,k2,X1,X2,T,T1,u,e,v,w,val(U1,0),val(U2,1),coeff(U3,0),coeff(U3,1),coeff(U4,0),coeff(U4,1),coeff(E,2),coeff(RJ,4),coeff(RH,4)]
def translated(poly,pt):
    for X,d in zip(V,pt):
        if d:poly=poly.compose(X,X+R.domain.convert(d))
    assert poly.coeff(1)==0
    for es,c in poly.items():
        yield tuple(k for k,e in enumerate(es[1:]) for _ in range(e)),Rational(c)
def reduce_row(row,piv,M):
    while row:
        i=max(row)
        if i not in piv:break
        fac=row[i]
        for k,x in piv[i].items():
            val=(row.get(k,0)-fac*x)%M
            if val:row[k]=val
            else:row.pop(k,None)
    if row:
        fac=pow(row[i],-1,M)
        piv[i]={k:x*fac%M for k,x in row.items()}
def extend(eqs,M,B,D,chosen,prev):
    # First retain the old basis, then prefer products from the top layer.
    tail=list(range(13*prev,13*D))
    known=set(chosen+tail)
    perm=chosen+tail+[i for i in reversed(range(13*D)) if i not in known]
    assert len(set(perm))==len(perm)==13*D
    index={v:k for k,v in enumerate(perm)}
    piv={}
    # Koszul relations times every basis element of the old quotient.
    for d in reversed(range(D)):
        for i in range(13):
            for j in range(i):
                row={13*k+i:v for k,v in B[j][d].items()}
                row.update({13*k+j:(M-v)%M for k,v in B[i][d].items()})
                reduce_row({index[k]:v for k,v in row.items()},piv,M)
    # One row per polynomial. Split off the first variable of each term.
    for pol in eqs:
        row={}
        for ex,c in pol:
            i=ex[0]
            v={0:c}
            for j in ex[1:]:
                w={}
                for k,fac in v.items():
                    for l,val in B[j][k].items():
                        w[l]=(w.get(l,0)+fac*val)%M
                v=w
            for k,fac in v.items():
                h=13*k+i
                val=(row.get(h,0)+fac)%M
                if val:row[h]=val
                else:row.pop(h,None)
        reduce_row({index[k]:v for k,v in row.items()},piv,M)
    # Express all products in terms of the nonpivot columns.
    basis=[]
    nextD=1
    for i in range(D*13):
        if i not in piv:
            basis.append({nextD:1})
            nextD+=1
            continue
        r={}
        for j,x in piv[i].items():
            if i==j:continue
            for k,y in basis[j].items():
                r[k]=(r.get(k,0)-x*y)%M
        basis.append({k:v for k,v in r.items() if v})
    nextChosen=[x for i,x in enumerate(perm) if i not in piv]
    assert nextChosen[:D-1]==chosen and set(nextChosen)-known==set()
    return [[basis[index[k+13*j]] for j in range(D)] for k in range(13)],nextD,nextChosen

def hilbert(polys,expected):
    M = 101
    eqs = [[(ex,int(c.p)*pow(int(c.q),-1,M)%M) for ex,c in pol.items() if c]
           for pol in polys]
    prev,chosen,D,B = 0,[],1,[[{}] for _ in range(13)]
    dims = [1]
    for _ in expected[1:]:
        mat,nextD,chosen = extend(eqs,M,B,D,chosen,prev)
        # The newly added basis is in the top degree and annihilated by m.
        B = [Bi+[{} for _ in range(nextD-D)] for Bi in mat]
        prev,D = D,nextD
        dims.append(D)
    assert dims==expected and dims[-1]==dims[-2]
    return dims

def main():
    assert len(set(map(tuple,twice)))==5
    total = 0
    for k,nums in enumerate(twice):
        pt = [Rational(v,2) for v in nums]
        rows = [dict(translated(g,pt)) for g in eq]
        def at(g):
            for x,d in zip(V,pt):
                g = g.compose(x,R.domain.convert(d))
            return Rational(g.coeff(1))
        lam = at(la)
        assert lam==[-1,Rational(-1,2),Rational(-1,2),-2,-2][k]
        # H(0)=0 or J(1)=0 violates coprimality with t or t-1.
        assert not at(H0) or not at(J0+j+1)
        A = Matrix([[g.get((i,),0) for i in range(13)] for g in rows])
        ranks = [A[:m,:].rank() for m in (6,10,19)]
        assert ranks==[[6,10,13],[6,10,12],[6,10,12],[5,8,8],[6,8,8]][k]
        if k==0:
            assert A[list(range(12))+[16],:].det()==Rational(3,2048)
        sec = rows[:10]+[{(j,):Rational(c) for j,c in enumerate(vec)} for vec in plane]
        small = hilbert(sec,[1,1] if k<3 else [1,3,4,4])
        full = hilbert(rows,[[1,1],[1,2,2],[1,2,2]][k] if k<3 else
                       [1,6,15,19,22,25,26,27,28,29,29])
        print(k+1,"lambda",lam,"ranks",ranks,"section",small,"full",full)
        total += 2**(13-ranks[-1])
    assert total==69
    print("Additional length at least",total,"even upper bound",2*((45642-total)//2))

if __name__=="__main__":
    main()
