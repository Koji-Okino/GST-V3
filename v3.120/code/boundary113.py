"""Special cubic sections on the boundary of GST v3.112.

Run with the v3.112 module degree112.py on the Python path.
Every polynomial, matrix and Taylor coefficient is exact.
"""
import os
for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[key]='1'
if not __debug__:
    raise RuntimeError("Run without optimization.")
from degree112 import (a,b,f,h,i,j,l,n,o,r,p,I0,L0,la,P,Q,quads,
                       d0,d1,deg,X1,X2,Y1,Y2,T as Tc,T1,R0,R1,Z0,S1)
from sympy import Matrix, symbols, Mul, Add, cancel, expand, gcd, factor, Rational
from sympy.polys.matrices import DomainMatrix

z,t,x,y=symbols('z t0 x y')
A,B,H,J,O,U,V,F,X,Y,R,T,N=[v.as_expr() for v in (a,b,h,j,o,i,l,f,I0,L0,r,p,n)]
variables=[A,B,H,J,O,U,V,F,X,Y,R,T,z]  # chart n=1

def homogeneous(g):
    return Add(*(Mul(*(v.as_expr()**m for v,m in zip(g.ring.gens,key)))
                 *c*z**(deg(g)-sum(key)) for key,c in g.items()))

def exact(m):
    d=DomainMatrix.from_Matrix(m.applyfunc(cancel),fmt='sparse')
    assert d.domain.is_Exact and not d.domain.is_EX
    return d

def vanishes(polys):
    return all(cancel(g)==0 for g in polys)

lam,p0,q0=map(homogeneous,(la,P,Q))
k1,k2=map(homogeneous,quads[4:])
X1h,X2h,W1,W2,Tb,T1b,R0b,R1b,Zb,Sb=map(homogeneous,[X1,X2,Y1,Y2,Tc,T1,R0,R1,Z0,S1])
restrictions=list(map(homogeneous,quads[:4]+[d0,d1]))
Z=4*(H-R)**2*Y*z-lam*V**2*q0
Zp=4*(J+2*z-T)**2*(X+U+z)*z+lam*(U+2*z)**2*p0
D=Y*(H-R)**2*(U+2*z)**2*p0+(X+U+z)*(J+2*z-T)**2*V**2*q0
chart1=[k1,k2,Z,D]+restrictions
chart2=[k1,W1,W2,D]+restrictions
chart3=[k2,Zp,Tb,R0b]+restrictions
chart4=[k1,Z,T1b,R1b]+restrictions
openchart=[k1,k2,X1h,X2h]+restrictions

def boundary_checks():
    a1=H-R
    b1=J+2*z-T
    i1=X+U+z
    l1=Y+V+z
    assert vanishes([restrictions[-2]-R*q0*X+Y*Zb, restrictions[-1]-T*p0*l1+i1*Sb,
                     4*a1**2*X1h+lam*Z-q0*k1*(2*R*a1+lam*V),
                     4*b1**2*X2h-lam*Zp-p0*k2*(2*T*b1-lam*(U+2*z)),
                     Y*a1**2*Zp-i1*b1**2*Z-lam*D,
                     V*X1h+R*W1-Y*z*k1])
    # On z=0 use independent coordinates lambda,P,Q in place of n,a,b.
    L,P0,Q0=symbols('L P0 Q0')
    sub={N:L-H+J+O,A:J+V+F-2*O-P0,B:3*H+U+F-2*J-2*O-2*L-Q0,z:0}
    assert vanishes([g.xreplace(sub)-v for g,v in zip((lam,p0,q0),(L,P0,Q0))])
    # Chart 1, lambda=0.
    za,sa=[g.xreplace(sub).subs({L:0,R:0,T:0}) for g in (Zb,Sb)]
    assert expand(sa-P0*(U-O)+2*U*J+2*U*V-2*U*O-2*J*V)==0
    assert expand(za).coeff(Q0)==V-F
    assert gcd(expand(za),expand(sa))==1
    assert all(expand(sa.subs({v:0,w:0}))!=0 for v in (U,P0) for w in (V,Q0))
    # Chart 1, lambda invertible. Set lambda=1 by homogeneity.
    ss={L:1,U:-2*T*(J-T),V:2*R*(H-R)}
    for v in (R,Q0):
        for w in (T,P0):
            pair=[expand(g.xreplace(sub).xreplace(ss).subs({v:0,w:0})) for g in (Zb,Sb)]
            assert gcd(*pair)==1
    # Chart 2, lambda=z=0 and h=j=0.
    assert expand(sa.subs({H:0,J:0}))!=0
    # Chart 2, lambda=0, z=1.
    eq=[g.subs({H:0,J:-2,R:0,T:0,z:1,N:O-1}) for g in (Zb,Sb)]
    assert Matrix(eq).jacobian([X,Y]).det()==2
    print('Both boundary codimension checks verified over Q.')

def gamma():
    linear={N:1,O:1,H:2-F+x,J:2-F+x,A:x-y,B:x-y,U:y,V:y,R:0,T:0,z:0}
    ctr={k:expand(v).subs({x:0,y:0}) for k,v in linear.items()}
    vals=[expand(g.xreplace(linear)) for g in chart1]
    assert vals[:3]+vals[4:]==[0,0,0,0,0,-x*x,x*x,0,0]
    assert expand(vals[3].subs({x:t*x,y:t*y})).coeff(t,3)==expand(2*(F-2)**2*(X+Y)*y**3)
    M=Matrix(chart1).jacobian([A,B,J,O,V,H,U]).xreplace(ctr)
    assert vanishes(M[7,:]-M[6,:])
    extra=Matrix([chart1[7]-chart1[6]]).jacobian([R,T,z]).xreplace(ctr)
    assert vanishes(extra-Matrix([[0,0,-X-Y]]))
    det=factor(M.extract([4,5,6,8,9],range(5)).det())
    assert expand(det+16*X*Y*(F-2)*(F-1)**2)==0
    print('Gamma: minor',det,'length 6')
    return 6

common={N:1,O:1,H:J,R:0,T:0,A:-V,B:-U,z:0}
centers=[
 {U:V,J:2-F,Y:-X-V},
 {U:1,V:1,Y:-X-1},
 {U:1,V:1,J:-F},
 {F:1,J:1,V:0},
 {F:1,J:1,U:0},
 {F:1,J:1,Y:-(X+U)*V/U},
 {F:1,J:1,V:1,B:U+2*Y*U**2/(X+U)},
 {F:1,J:1,U:1,A:V+2*(X+1)*V**2/Y},
]
orders=[2,2,2,3,3,3,2,2]
degrees=[1,1,1,1,1,2,3,3]
sample={J:2,U:2,V:3,F:3,X:7,Y:11}

def graph(index):
    d=common|centers[index]
    for _ in range(3):
        d={k:cancel(expand(v).xreplace(d)) for k,v in d.items()}
    assert all(not (set(v.free_symbols)&set(d)) for v in d.values())
    return d

def coefficient(rows,data,cols,vector,order):
    arc=data|{k:data[k]+t*v for k,v in zip(cols,vector)}
    return Matrix([expand(g.xreplace(arc)).coeff(t,order) for g in rows])

def transverse(rows,center,cols,sam):
    assert vanishes([g.xreplace(center) for g in rows])
    assert len(cols)==len(rows)
    M=Matrix(rows).jacobian(cols).xreplace(center)
    data=sam|{k:expand(v).xreplace(sam) for k,v in center.items()}
    assert not any(g.xreplace(data).free_symbols for g in rows)
    return M,data,M.xreplace(sam)

def family(index):
    d=graph(index)
    assert all(cancel(g.xreplace(d))!=0 for g in (H,J,Y,X+U))
    cols=[k for k in variables if k in d]
    M,data,m=transverse(chart1,d,cols,sample)
    C=exact(M)
    assert C.rank()==m.rank()==9
    if orders[index]==3:
        # The quadratic Taylor column lies in the Jacobian image over the function field.
        q=C.nullspace().to_Matrix()[0,:].T
        q=q.applyfunc(lambda w:cancel(w/q[cols.index(F)]))
        assert vanishes(M*q)
        rhs=coefficient(chart1,d,cols,q,2)
        assert exact(M.row_join(rhs)).rank()==9
    # A nonzero residual coefficient at a rational specialization.
    right=m.nullspace()[0]
    left=m.T.nullspace()[0]
    free=max(k for k in range(10) if right[k])
    skip=max(k for k in range(10) if left[k])
    assert right[free]==left[skip]==1
    keep=[k for k in range(10) if k!=skip]
    other=[k for k in range(10) if k!=free]
    minor=m.extract(keep,other)
    assert minor.det()
    rhs=coefficient(chart1,data,cols,right,2)
    value=(left.T*rhs)[0]
    if orders[index]==3:
        assert value==0
        corr=-minor.inv()*rhs[keep,:]
        tangent=right.copy()
        for k,w in zip(other,corr):
            tangent[k]+=t*w
        rhs=coefficient(chart1,data,cols,tangent,3)
        value=(left.T*rhs)[0]
    assert value!=0
    print('V'+str(index+1),'free',cols[free],'omit row',skip+1,'minor',minor.det(),
          'residual',value,'degree',degrees[index],'length',orders[index])
    return degrees[index]*orders[index]

planes=[
({H:0,J:0,N:0,O:0,F:0,A:-1,B:-U,V:1,R:0,T:0,z:0},chart2,{U:2,X:7,Y:11}),
({H:0,J:0,N:1,O:1,U:1,V:1,A:-1,B:-1,R:0,T:0,z:0},chart2,{F:3,X:7,Y:11}),
({H:0,J:0,N:1,O:1,F:2,U:V,A:-V,B:-V,R:0,T:0,z:0},chart2,{V:3,X:7,Y:11}),
({H:1,J:1,N:1,O:1,F:1,A:0,V:0,Y:0,R:0,T:0,z:0},chart3,{B:3,U:2,X:7}),
({H:1,J:1,N:1,O:1,F:1,B:0,U:0,X:0,R:0,T:0,z:0},chart4,{A:3,V:2,Y:11})]

def plane(k):
    d,eq,sam=planes[k]
    cols=[v for v in [A,B,H,U,J,V,N,O,F,X,Y,R,T,z] if v in d and v!=(V if k==0 else N)]
    M,data,m=transverse(eq,d,cols,sam)
    names=['Gamma prime','Pi1','Pi2','Pi3','Pi4']
    if k>=3:
        units=[H-R,J+2*z-T]+([X,X+U+z,U+2*z,Zb] if k==3 else [Y,Y+V+z,V,Sb])
        assert all(g.xreplace(data)!=0 for g in units)
        ext=eq[:4]+eq[8:10]+[lam,p0 if k==3 else q0]
        assert Matrix(ext).jacobian(cols).xreplace(data).rank()==8
        assert m.rank()==10
        print(names[k],'rank 8 after adjoining lambda and P or Q, determinant',m.det(),'length 1')
        return 1
    assert all(g.xreplace(data)!=0 for g in (V,U+2*z,p0,q0,Y,X+U+z))
    assert exact(M).rank()==m.rank()==8
    frees=[[O,F],[H,A],[H,A]][k]
    cutcols=[v for v in cols if v not in frees]
    skip=[3,[5,9,7][k]]
    idx=[j for j in range(10) if j not in skip]
    cut=m[:,[cols.index(v) for v in cutcols]]
    minor=cut[idx,:]
    assert minor.det()!=0
    if k==0:
        delta=2*(U-1)*(x-y)
        tangent=Matrix([-delta/U,delta,2*x-y,2*x-y,x,x,y,0,0,0])
        assert cols==[A,B,H,J,N,O,F,R,T,z] and vanishes(M*tangent)
        rhs=coefficient(eq,d,cols,tangent,2)
        # The row D has zero differential. All other rows can be solved to second order.
        assert vanishes(M[3,:]) and exact(M.row_join(rhs)[[j for j in range(10) if j!=3],:]).rank()==8
    vec={a:0 for a in cutcols}|{frees[0]:x,frees[1]:y}
    for order in range(1,4 if k==0 else 3):
        rhs=coefficient(eq,data,cols,[vec[c] for c in cols],order)
        update=-minor.inv()*rhs[idx,:]
        residual=(rhs+cut*update).applyfunc(factor)
        for v,c in zip(cutcols,update):
            vec[v]+=c*t**(order-1)
        if order==1:
            assert vanishes(residual)
        if order==2:
            pair=residual[skip,:]
            if k==0:
                assert pair[1]==0
        if order==3:
            pair[1]=residual[skip[1]]
    assert not gcd(pair[0],pair[1]).free_symbols
    assert vanishes([pair[0]-[124*(2*x-y)**2,57*x**2,1134*x**2][k],
                     pair[1]-[2*(x-y)**3,-400*y**2/57,-3*y**2/2][k]])
    length=6 if k==0 else 4
    print(names[k],'minor',minor.det(),'initial forms',pair[0],pair[1],'length',length)
    return length

def four_plane():
    center={A:0,B:0,N:0,O:0,R:0,T:0,U:0,V:0,z:0}
    sample4={H:2,J:3,F:7,X:11,Y:13}
    # Keep e,v,w and omit u to test an open condition on three quadrics.
    selected=[0,1,2,3,5,6,7,8,9]
    cols=list(center)
    M,data,m=transverse([openchart[k] for k in selected],center,cols,sample4)
    assert vanishes([g.xreplace(center) for g in openchart])
    assert all(g.xreplace(data)!=0 for g in (lam,p0,q0,Y,X+U+z,H-R,J+2*z-T))
    tang=Matrix([1,1,0,0,0,0,0,0,0])
    assert vanishes(Matrix(openchart).jacobian(cols).xreplace(center)*tang)
    idx=[0,1,2,5,6,7,8,9]
    mine=m[[j for j in range(9) if j!=3],1:]
    assert mine.det()
    rhs=coefficient([openchart[j] for j in idx],data,cols,tang,2)
    corr=-mine.inv()*rhs
    r2,p2=corr[3],corr[4]
    obstruction=(p0.xreplace(data)*p2**2+q0.xreplace(data)*r2**2*Rational(data[X],data[Y]))
    assert obstruction!=0
    print('Four-plane: minor',mine.det(),'quartic',obstruction,'length 4')
    return 4

if __name__=='__main__':
    boundary_checks()
    weight=gamma()+sum(family(k) for k in range(8))+sum(plane(k) for k in range(5))
    excess=four_plane()
    assert (weight,excess)==(52,4)
    bound=(117*2**4-weight-2*excess)*3**2
    assert bound==16308
    print('Threefold weight',weight,'four-plane weight',excess,'B =',bound)
