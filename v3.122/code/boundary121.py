"""Exact rank-drop surfaces on V1, V2 and V3. No numerical root tests."""
import limit
from sympy import Matrix, Poly, QQ, cancel, expand, symbols
from boundary113 import (A, B, F, H, J, U, V, X, Y, T, z, variables, chart1,
                         graph, lam, q0, vanishes)
from plane115 import cubics

s,t=symbols('s t')

def check(k):
    center=graph(k-1)
    params=[w for w in variables if w not in center]
    cols=[w for w in variables if w in center]
    assert params==[[V,F,X],[J,F,X],[F,X,Y]][k-1]
    rows=chart1+cubics()
    assert vanishes([g.xreplace(center) for g in rows])
    rho=0 if k<3 else (X+Y+1)/(4*Y*F**2)
    # Replace row 8 by W8-W7+rho W3. The other nine rows are unchanged.
    h=rows[7]-rows[6]+rho*rows[2]
    jac=Matrix(rows).jacobian(cols).xreplace(center)
    assert vanishes(jac[7,:]-jac[6,:]+rho*jac[2,:])
    q=Matrix([int(c in ((A,B) if k==2 else (A,B,H,J))) for c in cols])
    assert vanishes(jac[:10,:]*q)
    arc=center|{c:center[c]+s*d for c,d in zip(cols,q)}
    assert cancel(expand(h.xreplace(arc)).coeff(s,2)-2)==0

    # Solve eight equations, leaving the displacements in a and x free.
    x=z if k<3 else T
    drop=6 if k==1 else 9
    retained=[i for i in range(10) if i not in (drop,7)]
    solved=[j for j,c in enumerate(cols) if c not in (A,x)]
    assert cols[0]==A and q[0]==1 and q[cols.index(x)]==0
    # The line is cut out by two auxiliary hyperplanes in the center.
    section=dict(zip(params,(1+2*t,5+7*t,15+22*t)))
    ctr=section|{w:g.xreplace(section) for w,g in center.items()}
    M=jac.xreplace(section).applyfunc(expand)
    def pol(g):return Poly(g,t,domain=QQ)
    def minor(rr,cc):return pol(M.extract(rr,cc).det(method='domain-ge'))
    delta=minor(retained+[drop],solved+[cols.index(x)])
    eight=minor(retained,solved)
    ten=minor(retained+[10,11 if k<3 else 16],range(10))
    # The closure rows together with lambda, and also Q on V3.
    constraints=rows[:4]+rows[8:10]+[lam]+([q0] if k==3 else [])
    closure=Matrix(constraints).jacobian(variables).xreplace(ctr)
    pivots=[[0,1,2,4,10,11,12],[0,2,4,5,10,11,12],
            [0,1,2,4,5,10,11,12]][k-1]
    cdet=pol(closure[:,pivots].det(method='domain-ge'))
    units=[X,Y,X+U,F,F-1,J,U,J-1]
    units+=[[V-1,q0],[J+F-2,J+F,q0],[X+Y+U]][k-1]
    excluded=[delta.diff(),eight,ten,cdet]
    for g in units:
        excluded.extend(pol(v) for v in cancel(g.xreplace(ctr)).as_numer_denom())
    # Remove factors invertible on this chart.
    fac=[V**3*(X+V)**2*(F-2)**4*(F-1)**2*(V-1),
         J**4*(X+1)**2*(F+J)*(F+J-2),Y**2*F**5*(X+1)*(X+Y+1)][k-1]
    excluded.append(pol(fac.xreplace(section)))
    raw=jac.extract(retained+[drop],solved+[cols.index(x)]).det(method='domain-ge')
    form=Poly(raw,*params,domain=QQ).exquo(Poly(fac,*params,domain=QQ))
    assert (form.total_degree(),form.degree(X))==[(5,2),(6,2),(4,1)][k-1]
    from sympy import gcd_list, discriminant
    g0=form.as_expr()
    assert gcd_list(Poly(g0,X).all_coeffs()).is_number
    content = Poly(g0,*params,domain='ZZ').content()
    assert content == [64,4,64][k-1]
    print('Integer content on V'+str(k),content)
    print('Residual determinant on V'+str(k),g0)
    if k<3:
        disc=Poly(discriminant(g0,X).subs(F,3),params[0],domain=QQ)
        assert disc.degree()==(6 if k==1 else 8) and disc.is_sqf
        print('Squarefree discriminant at f=3:',disc.as_expr())
    good=delta.sqf_part()
    for v in excluded:
        good=good.exquo(good.gcd(v))
    assert delta.rem(good).is_zero and all(good.gcd(v).is_one for v in excluded)
    assert good.monic()==pol(g0.xreplace(section)).monic()
    out=good.clear_denoms(convert=True)[1].primitive()[1]
    if out.LC()<0:out=-out
    print('V'+str(k),'free',x,'omitted',drop+1,8,'degree',out.degree())
    print('Descending coefficients:',*out.all_coeffs(),flush=True)
    return out.degree()

if __name__=='__main__':
    ds=[check(k) for k in (1,2,3)]
    assert ds==[5,6,4]
    b2=5204-2*sum(ds)
    B=3*b2-154
    total=3*B-112
    print('First cubic additional weight:',2*sum(ds))
    print('b2, B, length, quotient:',b2,B,total,total//2)
    assert (b2,B,total,total//2)==(5174,15368,45992,22996)
