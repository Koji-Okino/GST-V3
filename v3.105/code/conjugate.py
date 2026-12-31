"""Two conjugate pairs of planes at the third cubic cut."""
from lifted import (a,b,f,h,i,I0,j,l,L0,n,o,r,p,P,Q,la,val,U1,U3,R1,R2,
                    coeff,quads,cubics,leading)
from sympy import Matrix, I as unit, expand, simplify

coords = (a,b,f,h,j,n,o,i,l,r,p)
def verify():
    assert [cubics[t] for t in (0,2,9,10)] == [val(U1,0),val(U3,0),coeff(R1,4),coeff(R2,4)]
    top = [leading(g) for g in quads+cubics]
    for u in (unit,-unit):
        cases = [
            ((2*u,-2,0,0,2*u,1,0,0,0,0,0),n,r,15,89600+215040*u,98),
            ((2,-2*u,0,-2*u,0,0,-1,0,0,0,0),o,p,16,75264+100352*u,242)]
        for origin,chart,free,k,det,cubic in cases:
            sub = {v.as_expr():c for v,c in zip(coords,origin)}
            def at(g):
                return expand(g.as_expr().subs(sub))
            for g in top+[leading(P),leading(Q)]:
                assert at(g) == 0
            assert at(leading(la)) == 1-2*u
            def value(g):
                return at(g).subs({I0.as_expr():7,L0.as_expr():11})
            cols = [v for v in coords if v not in (chart,free)]
            rows = top[:6]+[top[6],top[8],top[k]]
            M = Matrix([[value(g.diff(v)) for v in cols] for g in rows])
            assert M.det(method='domain-ge') == det
            ans = -M.inv()*Matrix([value(g.diff(free)) for g in rows])
            def slope(g):
                return simplify(sum(t*value(g.diff(v)) for t,v in zip(ans,cols))
                                + value(g.diff(free)))
            sr,sp,sq,ss = [slope(leading(g)) for g in (r,p,Q,P)]
            assert (sr,sp)==((1,0) if free==r else (0,1))
            assert 7*sr**2*sq + 11*sp**2*ss == cubic
            print('Unit',u,'parameter',free,'minor',det,'cubic coefficient',cubic)
    B = (((24*16*3-4)*3-4)*3-12-4*3)*3
    assert B == 30888
    print('Base',B,'three times',3*B,'seven halves',7*B//2,
          'nine halves',9*B//2,'ten times',10*B)
if __name__ == '__main__':
    verify()
