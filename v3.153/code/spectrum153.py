"""Nine examples in degree 17 and exact differential ranks over Q."""
import limit
from sympy import Matrix, Poly, QQ, symbols, gcd
from sharp153 import u,v,hom,rank,check
from itertools import combinations
from math import prod
from functools import reduce
from flint import fmpq_mat, nmod_mat
z=symbols('z')
rows=[(1,0,0,0),(1,4,6,2),(1,5,5,1),(2,-2,1,-2),(-5,-6,1,5),
      (1,2,-1,-6),(-2,-3,3,4),(6,-3,-6,2),(4,2,-6,0)]

def poly(g):
    return Poly(g,z,domain=QQ)
def cv(g):
    return poly(g.subs({u:z,v:3*z+1}))
def differential(A,B,C,S,V,U,T):
    # 30 variations of three nonics. 17 variations of the marked parameters.
    p,q,h=map(cv,(A,B,C))
    groups=[(cv(u*S),p,h),(cv(V),p,h-p-q),(cv(U),q,h),(cv(T),q,h-p-q)]
    assert sum(g.degree() for g,_,_ in groups)==17
    M=[]
    for g,f,c in groups:
        assert f.rem(g).is_zero and c.rem(g).is_zero
        R=[poly(z**i).rem(g) for i in range(17)]
        for form,coef in [(f,(1,0,0) if p==f else (0,1,0)),
                          (c,(0,0,1) if c==h else (-1,-1,1))]:
            images=[a*r for a in coef for r in R[:10]]+[(r*form.diff()).rem(g) for r in R]
            M.extend([[k.nth(i) for k in images] for i in range(g.degree())])
    assert (len(M),len(M[0]))==(34,47)
    cols=[*range(29),*range(33,38)]
    def res(x):
        return int(x.p)*pow(int(x.q),-1,1009)%1009
    assert all(int(x.q)%1009 for row in M for x in row)
    det=nmod_mat([[res(row[j]) for j in cols] for row in M],1009).det()
    return fmpq_mat([[str(x) for x in row] for row in M]).rank(),int(det)

def main():
    seen=set()
    for i,coeffs in enumerate(rows):
        U=v**4+sum(a*u**(4-j)*v**j for j,a in enumerate(coeffs))
        V=2*U-u**4
        S=U-u**3*v
        T=U+u**4
        A=u*S*V
        B=(u-2*v)*U*T
        C=3*u*S*U
        assert hom(C-A-B-v*V*T).is_zero
        assert hom(A*B).is_sqf and hom(A).gcd(hom(B)).is_one
        assert not (hom(C).as_expr().subs({u:2,v:1})==0)
        assert (C-A-B).subs({u:2,v:1})!=0
        D=u*S*V*U*T
        assert cv(D).degree()==17 and cv(D).is_sqf
        fs,n=check([A,B,A+B,C,0],D)
        assert rank(fs)==3 and n==2*i+1
        r,det=differential(A,B,C,S,V,U,T)
        assert r==34 and det==[807,979,668,148,894,744,267,195,973][i]
        print("Row",i,coeffs,"real",n,"nonreal pairs",8-i,"differential rank",r,"minor mod 1009",det)
        for real in range(n+1):
            for pairs in range(9-i):
                seen.add((real+2*pairs,real))
    assert seen=={(d,r) for d in range(18) for r in range(d+1) if (d-r)%2==0}
    print("All",len(seen),"admissible (degree, real count) pairs below degree 18 covered.")

if __name__=="__main__":
    main()
