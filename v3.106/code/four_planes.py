"""GST v3.106. Four new planes (1-4) and Gamma prime (5).
All calculations use the generic point of the plane and a specified pair of cuts.
The imported source files are copied verbatim from draft 01.
"""
import limit
from sympy import Matrix, symbols, expand, factor, cancel, S, resultant
from diagonal_last import (A,B,H,J,U,V,F,N,O,R,T,X,Y,z,k1,W1,W2,D,system,t)
from diagonal_family import lam,p0,q0,rows,Z,k2,exact,variables as family_order
Z_alt=4*(J+2*z-T)**2*(X+U+z)*z+lam*(U+2*z)**2*p0
x,y=symbols('x y')
plane_lengths=(2,4,2,2)

def iszero(v):
    return all(cancel(c)==0 for c in v)

def charts():
    # Off lambda=0 these identities allow either chart on its unit locus.
    a,b,u,I1=H-R,J+2*z-T,U+2*z,X+U+z
    X1=R**2*q0-lam*Y*z
    X2=T**2*p0+lam*I1*z
    assert iszero([4*a**2*X1+lam*Z-q0*k1*(2*R*a+lam*V),
                   4*b**2*X2-lam*Z_alt-p0*k2*(2*T*b-lam*u),
                   Y*a**2*Z_alt-I1*b**2*Z-lam*D])
    # Nontrivial restriction of D at lambda=r=p=z=0.
    boundary={R:0,T:0,z:0,H:J-N+O}
    assert cancel(lam.xreplace(boundary))==0 and cancel(D.xreplace(boundary))!=0
    print('Both Z equations, their relation to D and its nonzero boundary restriction verified.')

def check(which):
    eqs=system
    units=V*(U+2*z)*p0*q0*Y*(X+U+z)
    base={O:1,N:1,z:0,H:0,J:0,R:0,T:0}
    if which==1:
        base.update({A:-1,B:-1,U:1,V:1})
        variables=[A,B,U,V,H,J,O,z,R,T]
        free={H:x}
        cuts=[0,1,2,4,5,6,7,8,10]
        det=X*F**3*(F-2)**2*(F-1)*(X+Y+1)
        residue={3:F*(X+Y+1)*x**2}
        expected=7
    elif which==2:
        base.update({A:-V,B:-V,U:V,F:2})
        variables=[A,B,U,H,J,O,z,R,T,F]
        free={H:x,A:y}
        cuts=[0,1,2,4,5,6,8,10]
        det=8*X*V**6*(V-1)*(X-2*Y+3*V)
        residue={3:2*V**3*(X+Y+V)*x**2,
                 7:((4*V-5)*X+(1-2*V)*Y+8*V**2-9*V)*y**2/((V-1)*(X-2*Y+3*V))}
        expected=6
    elif which==3:
        base.update({H:1,J:1,F:1,V:0,A:0,Y:0})
        eqs=[k1,k2,Z_alt,D]+rows[4:]
        units=(H-R)*(J+2*z-T)*(X+U+z)
        variables=[A,H,J,O,V,F,Y,R,T,z]
        free={V:x}
        cuts=[0,1,2,4,5,6,7,10,12]
        det=-64*X*(X+U)*(B+U)**2*(U-1)*(2*B*U-2*B+U**2-2*U)
        residue={3:(X+U)*(U-B)*x**2}
        expected=7
    elif which==4:
        base.update({H:1,J:1,F:1,U:0,B:0,X:0})
        eqs=rows
        units=(H-R)*(J+2*z-T)*Y
        variables=[B,H,J,O,U,F,X,R,T,z]
        free={U:x}
        cuts=[0,1,2,4,5,6,7,10,12]
        det=-64*Y**2*(A+V)**2*(V-1)*(2*A*V-2*A+V**2-2*V)
        residue={3:(Y*(V-A)+2*V**2)*x**2}
        expected=7
    else:
        assert which==5
        base={V:1,A:-1,B:-U,H:0,J:0,N:0,O:0,F:0,R:0,T:0,z:0}
        variables=[A,B,H,J,N,O,F,R,T,z]
        free={O:x,F:y}
        cuts=[0,1,2,4,6,7,10,12]
        det=-8*X*Y*U**3*(U-1)*(X+U+U*Y)
        residue={3:2*U*(X+U+U*Y)*(2*x-y)**2,5:4*(U-1)*(x-y)**3/U}
        expected=6
    assert system[:4]==[k1,W1,W2,D]
    base={k:S(v) for k,v in base.items()}
    assert cancel(units.xreplace(base))!=0
    assert iszero(g.xreplace(base) for g in eqs+[lam,z,k1,k2,Z,Z_alt,D])
    M=Matrix(eqs).jacobian(variables).xreplace(base)
    assert exact(M[:8,:]).rank()==expected
    cols=[k for k,u in enumerate(variables) if u not in free]
    m=M.extract(cuts,cols)
    assert cancel(m.det(method='domain-ge')-det)==0
    print(which,'determinant',det,'first-eight rank',expected)
    # Two more equations increase the rank by exactly two at the test cuts.
    assert expected+2==len(cuts)==len(cols)==10-len(free)
    assert set(cuts)==(set(range(8))-set(residue))|set(cuts[-2:])
    assert exact(M[list(range(8))+cuts[-2:],:]).rank()==expected+2
    if which==2:
        # Same rows in both minors: k1, W1, W2, u, e, v, U1(0), U3(0).
        here=[variables[i] for i in cols]
        original=[c for c in family_order if c in here]
        assert here==[B,U,J,O,z,R,T,F] and original==[B,J,O,U,F,R,T,z]
        m0=M.extract(cuts,[variables.index(c) for c in original])
        assert cancel(m0.det(method='domain-ge')+det)==0
        sample={X:7,Y:11,V:3}
        assert m.xreplace(sample).det()==-489888 and m0.xreplace(sample).det()==489888
        assert iszero([residue[3].xreplace(sample)-1134*x**2,
                       residue[7].xreplace(sample)+S(13)*y**2/4])
        print('Pi2 at (I0,L0,l)=(7,11,3): (b,i,j,o,z,r,p,f) gives -489888,',
              '(b,j,o,i,f,r,p,z) gives +489888.')
    inv=m.inv(method='DM')
    arc=base|{k:base[k]+t*val for k,val in free.items()}
    for order in range(1,4 if which==5 else 3):
        rhs=Matrix([expand(g.xreplace(arc)).coeff(t,order) for g in eqs[:13]])
        correction=(-inv*rhs[cuts,:]).applyfunc(factor)
        for col,val in zip(cols,correction):
            arc[variables[col]]+=val*t**order
        residual=rhs[:8,:]+M[:8,cols]*correction
        if order==1:
            assert iszero(residual)
        if which==5 and order==2:
            assert correction[cols.index(variables.index(z))]==0
        for index,form in residue.items():
            if order==2 or (which==5 and order==3 and index==5):
                val=factor(residual[index])
                assert cancel(val-(0 if (which,order,index)==(5,2,5) else form))==0
                print('row',index,'order',order,val)
    # Confirm the initial forms are homogeneous and coprime in the two-variable cases.
    assert len(free)==len(residue)
    length=1
    for form in residue.values():
        assert form!=0
        poly=form.as_poly(x,y)
        assert poly.is_homogeneous
        length*=poly.total_degree()
    if len(free)==2:
        a0,b0=residue.values()
        assert cancel(resultant(a0.subs(y,1),b0.subs(y,1),x))!=0
        assert cancel(a0.subs({x:1,y:0}))!=0
    return length

if __name__=='__main__':
    charts()
    lengths=[check(entry) for entry in (1,2,3,4,5)]
    assert tuple(lengths[:4])==plane_lengths and lengths[4]==6
    # Gamma prime is already in 42.
    B=(((24*2**4*3-4)*3-4-42-sum(lengths[:4]))*3-12-4*3)*3
    assert B==30420
    print('lengths',lengths,'B',B,'7B/2',7*B//2,'3B',3*B,'9B/2',9*B//2,'10B',10*B)
