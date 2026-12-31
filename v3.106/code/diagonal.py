"""GST v3.106. A three-plane of length six on the diagonal at infinity."""
from lifted import (a,b,f,h,i,j,l,n,o,r,p,I0,L0,la,P,Q,I,val,
                    U3,U4,quads,cubics,leading)
from sympy import Matrix,symbols,expand

def verify():
    assert cubics[7:9] == [r*r*Q-la*L0,p*p*P+la*val(I,1)]
    assert (cubics[2],cubics[4]) == (val(U3,0),val(U4,0))
    A,B,F,H,J,N,O,U,V,R,T,X,Y = (v.as_expr() for v in
                                   (a,b,f,h,j,n,o,i,l,r,p,I0,L0))
    x,y = symbols('x y')
    top = [leading(g).as_expr() for g in quads+cubics]
    tang = {N:1,O:1,H:2-F+x,J:2-F+x,A:x-y,B:x-y,U:y,V:y,R:0,T:0}
    ctr = {k:expand(v).subs({x:0,y:0}) for k,v in tang.items()}
    d = [expand(g.subs(tang)) for g in top]
    assert d[:4] == [0,0,-x*x,x*x]
    for g in d:
        assert g.subs({x:0,y:0}) == g.diff(x).subs({x:0,y:0}) == g.diff(y).subs({x:0,y:0}) == 0
    assert [expand(leading(g).as_expr().subs(tang)) for g in (la,P,Q)] == [0,2*y,2*y]
    M=Matrix(top).jacobian([A,B,J,O,V,H,U]).subs(ctr)
    assert M[2,:] == M[3,:]
    det=M.extract([0,1,2,8,10],range(5)).det().factor()
    assert expand(det-16*X*Y*(F-2)*(F-1)**2)==0
    print('Diagonal three-plane, all 17 leading equations and both tangents verified.')
    print('Minor',det,'specialization',det.subs({X:7,Y:11,F:3}))
    # h and i are the two free displacements x,y.  The last residual
    # is obtained after cancelling lambda and eliminating z.
    res=Y*(H-R)**2*U**2*leading(P).as_expr()+(X+U)*(J-T)**2*V**2*leading(Q).as_expr()
    s=symbols('s')
    part=expand(res.subs(tang).subs({x:s*x,y:s*y})).coeff(s,3)
    assert expand(part-2*(F-2)**2*(X+Y)*y**3)==0
    print('Residuals',d[3]-d[2],part.factor(),'length',2*3)
    print('Degree saving',6*3**2)

if __name__ == '__main__':
    verify()
