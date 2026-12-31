"""Joint parameter polynomials, including the case of a vanishing linear relation.
Here z denotes the affine variable t and v the indeterminate V of the text.
"""
import limit
from itertools import combinations
from math import prod
import sympy as s

z,v,u=s.symbols('z v u')
C=32*u**2+36*z*u+12*z**2-3


def node_algebra(A,B,X,num,den,domain=s.QQ):
    """Characteristic polynomial for num/den in the algebra with X inverted."""
    def P(f):
        return s.Poly(f,z,domain=domain)
    E=P(32*B**2+36*z*A*B+(12*z**2-3)*A**2)
    assert not E.is_zero
    # Remove every primary factor over a zero of X.
    while (g:=E.gcd(P(X))).degree()>0:
        E=E.exquo(g)
    if E.degree()==0:
        return s.Poly(1,v,domain=domain)
    if E.gcd(P(A)).degree()==0:
        W=s.cancel((num/den-v).subs(u,B/A))
        n,d=s.fraction(W)
        assert E.gcd(P(d)).degree()==0
        out=s.Poly(s.resultant(E.as_expr(),n,z),v,domain=domain).monic()
    else:
        # Use the entire finite algebra when A is singular.
        G=s.groebner([C,A*u-B,E.as_expr()],u,z,order='lex',domain=domain)
        powers=[p.LM(order='lex').exponents for p in G.polys]
        basis=[(i,j) for i in range(2) for j in range(E.degree())
               if all(i<a or j<b for a,b in powers)]
        assert len(basis)==E.degree()
        def matrix(f):
            cols=[]
            for a,b in basis:
                r=s.Poly(G.reduce(s.expand(f*u**a*z**b))[1],u,z,domain=domain)
                cols.append([r.coeff_monomial(m) for m in basis])
            return s.Matrix(cols).T
        M=matrix(den).inv()*matrix(num)
        out=s.Poly(M.charpoly(v).as_expr(),v,domain=domain)
    assert out.degree()==E.degree()
    return out


def floor_root(H,d):
    R=H.one
    for fac,mult in H.sqf_list()[1]:
        R*=fac**(mult//d)
    return R.monic()


def reference_columns(x,adj):
    """Use only the input X and the conventions preceding (44)."""
    g=s.sqrt(3)
    if adj:
        # Columns of U are X_i in the basis 1,z,z^2.
        U=s.Matrix([[f.coeff(z,k) for f in x] for k in range(3)])
        assert U.det()!=0
        def syzygy(top):
            target=s.expand(-z*top.dot(s.Matrix(x)))
            assert target.coeff(z,3)==0
            return top*z+U.inv()*s.Matrix([target.coeff(z,k) for k in range(3)])
        return syzygy(s.Matrix([2,-1,-1])/2), syzygy(g*s.Matrix([0,-1,1])/2)
    k=x[2].subs(z,0)
    B,C=x[1].subs(z,-k),-x[0].subs(z,-k)
    d=s.Matrix([B,C,-B-C])
    b1,b2,b3=d*s.sqrt(3/(2*d.dot(d)))
    a1=(b3-b2)*z/g
    b3=s.cancel(-(b1*x[0]+b2*x[1])/x[2])
    a2=(a1*b2+g*x[2]/2)/b1
    a3=(a1*b3-g*x[1]/2)/b1
    return s.Matrix([a1,a2,a3]),s.Matrix([b1,b2,b3])


def multiplication_check(E,expr):
    """Separate check in Q[z]/(E) on the coprime open set."""
    def P(f):
        return s.Poly(f,z,domain=s.QQ)
    num,den=s.fraction(s.cancel(expr))
    h=(P(num)*s.invert(P(den),E))%E
    m=E.degree()
    columns=[]
    for j in range(m):
        r=(h*P(z**j))%E
        columns.append(s.Matrix([r.nth(k) for k in range(m)]))
    return s.Poly(s.Matrix.hstack(*columns).charpoly(v).as_expr(),v,domain=s.QQ)


def verify():
    for k in (0,s.Rational(1,3)):
        H=node_algebra(0,z-k,1,u,1)
        assert H==s.Poly(C.subs({u:v,z:k}),v,domain=s.QQ).monic()
    assert node_algebra(0,z**2,z,u,1).degree()==0
    H=node_algebra(0,z**2,1,u,1)
    assert H==s.Poly((v**2-s.Rational(3,32))**2,v,domain=s.QQ)
    assert floor_root(H,2)**2==H
    print("Special tests: both branches, length four, multiplicity floor, empty localization.")
    q=s.sqrt(3)
    cases=[
     ([z**2+z+1,z**2+2,z],s.Matrix([0,q*z/2,-q*(z*z+2)/2]),s.Matrix([1,-s.S.Half,-z/2-1])),
     ([z**2+1,z**2+2,z**2+z+1],s.Matrix([2*z+1,-z-1,1-z])/2,q*s.Matrix([-3,1-z,z+1])/2)]
    for adj,(x,a,b) in enumerate(cases):
        print('adjacent' if adj else 'disjoint')
        assert (-2*a.cross(b)-q*s.Matrix(x)).applyfunc(s.expand)==s.zeros(3,1)
        aa,bb=reference_columns(x,adj)
        assert (a-aa).applyfunc(s.simplify)==s.zeros(3,1)
        assert (b-bb).applyfunc(s.simplify)==s.zeros(3,1)
        X=s.prod(x)
        y=s.diag(*x)*a.row_join(b)
        paras=[]
        for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]:
            Y=y[[j,k],:]
            assert s.expand(Y.det()+q*X/2)==0
            U=s.Matrix([[u,-3*u-3*z/2],[-3*u-3*z/2,u]])
            W=(Y.adjugate()*U*Y.adjugate().T).applyfunc(s.expand)
            V=s.expand((W.trace()-3*z*X/2) if adj else (W[0,0]-3*X/4))
            A=V.coeff(u)
            B=-V.subs(u,0)
            R=s.Poly(32*B**2+36*z*A*B+(12*z*z-3)*A**2,z,domain='QQ')
            assert R.degree()==(14 if adj else 10)
            print(" i",i+1,"deg",R.degree(),"deg gcd(E,AX)",R.gcd(s.Poly(A*X,z,domain='QQ')).degree(),"real",R.count_roots(-s.oo,s.oo))
            numer=(4*W[0,0]-3*z*X) if adj else 4*W[0,1]/q
            assert R.gcd(s.Poly(A*X,z,domain='QQ')).degree()==0
            assert R.count_roots(-s.oo,s.oo)==2
            assert s.expand(s.resultant(C,V,u)-R.as_expr())==0
            H=node_algebra(A,B,X,s.expand(numer),3*X)
            assert H.degree()==R.degree() and H.gcd(H.diff()).degree()==0
            assert H==multiplication_check(R,(numer/(3*X)).subs(u,B/A))
            paras.append(H)
        assert all(p.gcd(r).degree()==0 for p,r in combinations(paras,2))
        degrees=[1,2,2] if adj else [1,1,1]
        h1,h2,h3=(floor_root(p,d) for p,d in zip(paras,degrees))
        assert h1.gcd(h2).gcd(h3).degree()==0
        print("H squarefree, pairwise gcd degrees 0 0 0, joint test 1")


    print("Reference columns from both inputs and six multiplication matrices verified.")


if __name__=="__main__":
    verify()
