"""Symbolic checks of the two cubic columns, Gamma prime and the V4--V6 jets."""
import limit
from sympy import symbols, Matrix, cancel, expand
from diagonal_last import center, system, variables, selected, columns, W1, W2, k1
from diagonal_family import (A,B,H,J,N,O,F,U,V,X,Y,z,t,R,T,D,lam,rows,
                             jac,coefficient,exact,graph,cuts,variables as family_vars)
def zero(x):
    assert cancel(x)==0,x
def kernel():
    a,b,u=symbols('alpha beta u')
    r=Matrix([[1+a*u,u**2,u**3,u**4*(b+u)]])
    W=Matrix([[u**3,0],[-u*(3+2*a*u),u**2*(b+2*u)],
              [2+a*u,-u*(2*b+3*u)],[0,1]])
    for g in list(r*W)+list(r.diff(u)*W):zero(g)
    assert W[[0,3],:].det()==u**3
    assert W.subs(u,0)[[2,3],:].det()==2
    assert W.applyfunc(lambda g:expand(g).coeff(u,3))[[0,1],:].det()==2
    print('Cubic columns annihilated, rank two on the entire projective line.')
def gamma():
    x,y,a2,b2,h2,j2,n2,z2=symbols('x y a2 b2 h2 j2 n2 z2')
    d=2*(U-1)*(x-y)
    m=Matrix(system).jacobian(variables).xreplace(center)
    T0=X+U+U*Y
    zero(m.extract(selected,columns).det(method='domain-ge')+8*X*Y*U**3*(U-1)*T0)
    tangent=Matrix([-d/U,d,2*x-y,2*x-y,x,x,y,0,0,0])
    for value in m*tangent:zero(value)
    # Allow all second-order variations except the two free coordinates.
    r2,p2=symbols('r2 p2')
    arc=center|{k:center[k]+t*q+t*t*w for k,q,w in
                zip(variables,tangent,[a2,b2,h2,j2,n2,0,0,r2,p2,z2],strict=True)}
    def term(g,j):return expand(g.xreplace(arc)).coeff(t,j)
    zero(term(W1,2)+2*U*r2)
    zero(term(W2,2)+2*U*p2)
    arc[R]=arc[T]=0
    v2=term(system[6],2)
    w2=term(system[7],2)
    zero(v2+2*U*n2-(X+U)*z2-8*(U-1)*(x-y)**2)
    zero(w2+2*n2+Y*z2-8*(U-1)*(x-y)**2/U)
    zero(v2-U*w2-T0*z2)
    val=4*(U-1)*(x-y)**2/U
    zero(v2.subs({z2:0,n2:val}))
    zero(w2.subs({z2:0,n2:val}))
    zero(term(k1,2)+term(lam,2))
    zero(term(lam,2).subs({z2:0,j2:h2+n2}))
    zero(term(D,2)-2*U*T0*(2*x-y)**2)
    # After z2=0, verify the third-order restrictions with arbitrary cubic variations.
    arc={u:expand(v).subs(z2,0)+t**3*symbols(str(u)+'3') if u in [A,B,H,J,N,z,R,T]
         else expand(v).subs(z2,0) for u,v in arc.items()}
    zero(term(W1,3)+2*U*symbols('r3'))
    zero(term(W2,3)+2*U*symbols('p3'))
    arc[R]=arc[T]=0
    zero(term(k1,3)+term(lam,3))
    zero(term(system[5],2).subs(j2,h2+n2))
    # k1 forces lambda_3=0. Eliminate j3 using this equation in e_3.
    third={symbols('j3'):symbols('h3')+symbols('n3')-symbols('z3')}
    zero(term(lam,3).subs(third))
    e3=term(system[5],3).subs(third).subs(j2,h2+n2)
    zero(e3-(x-y)*n2)
    zero(e3.subs(n2,val)-4*(U-1)*(x-y)**3/U)
    print('Gamma prime: r2=p2=z2=r3=p3=0, n2=4*(i-1)*(x-y)^2/i, e3=(x-y)*n2.')
    print('The initial forms of D and e hold independently of the two cubic cuts with nonzero minor.')
def family():
    for idx in [3,4,5]:
        d=graph(idx)
        cols=[k for k in family_vars if k in d]
        J17=jac[:,[family_vars.index(k) for k in cols]].xreplace(d)
        J8=J17[:8,:]
        M=exact(J17)
        assert M.rank()==9 and M[:8,:].rank()==7
        q=M.nullspace().to_Matrix()[0,:].T
        q=q.applyfunc(lambda w:cancel(w/q[cols.index(F)]))
        for v in J17*q:zero(v)
        b=coefficient(d,cols,q,range(8),2)
        assert exact(J8.row_join(b)).rank()==7
        # Work over the rational function field at the generic point.
        # At the listed cuts also verify the inhomogeneous system has a solution.
        idxs=list(range(8))+list(cuts[idx])
        J10=J17[idxs,:]
        b10=coefficient(d,cols,q,idxs,2)
        assert exact(J10).rank()==exact(J10.row_join(b10)).rank()==9
        # A different system imposes all nine cubics at once. Its additional
        # Taylor column raises the rank. Equation (52a) uses two cuts only.
        b17=coefficient(d,cols,q,range(17),2)
        assert b17[:8,:]==b and b17[idxs,:]==b10
        assert exact(J17.row_join(b17)).rank()==10
        left=exact(J8.T).nullspace().to_Matrix()[0,:]
        zero((left*b)[0])
        for j in [0,1,2,5]:zero(b[j])
        i0,l0=d.get(U,U),d.get(V,V)
        zero(b[6]-8*(i0-l0)/(l0-1))
        zero(b[7]-8*(i0-l0)/(i0-1))
        zero(left[3]);zero(left[4])
        zero((i0-1)*left[6]+(l0-1)*left[7])
        print('V'+str(idx+1),'second Taylor column and zero left-kernel obstruction verified.',
              'Jacobian / augmented ranks for 8 rows: 7/7, 10 rows (two test cuts): 9/9, all 17 rows: 9/10.')
if __name__=='__main__':
    kernel()
    gamma()
    family()
