"""GST v3.106. Eight further threefolds at lambda = 0.
The labels in this script are local. Rows V1,...,V8 use the chart n=1.
Every calculation is exact over Q or over a rational function field.
"""
from lifted import (a,b,f,h,i,j,l,n,o,r,p,I0,L0,la,P,Q,I,val,
                    quads,cubics,deg)
from sympy import Matrix, Symbol, Mul, Add, cancel, expand
from sympy.polys.matrices import DomainMatrix

def homogeneous(g):
    return Add(*(Mul(*(v.as_expr()**m for v,m in zip(g.ring.gens,key)))
                 *c*z**(deg(g)-sum(key)) for key,c in g.items()))

def exact(m):
    d=DomainMatrix.from_Matrix(m.applyfunc(cancel),fmt='sparse')
    assert d.domain.is_Exact and not d.domain.is_EX
    return d

z,t=Symbol('z'),Symbol('s')
A,B,H,J,O,U,V,F,X,Y,R,T,N=[v.as_expr() for v in (a,b,h,j,o,i,l,f,I0,L0,r,p,n)]
variables=[A,B,H,J,O,U,V,F,X,Y,R,T,z]
lam,p0,q0=map(homogeneous,(la,P,Q))
k1,k2=map(homogeneous,quads[4:])
Z=4*(H-R)**2*Y*z-lam*V**2*q0
D=Y*(H-R)**2*(U+2*z)**2*p0+(X+U+z)*(J+2*z-T)**2*V**2*q0
assert cubics[7:9]==[r*r*Q-la*L0,p*p*P+la*val(I,1)]
rows=[k1,k2,Z,D]+list(map(homogeneous,quads[:4]+cubics[:7]+cubics[9:]))
jac=Matrix(rows).jacobian(variables)

common={N:1,O:1,H:J,R:0,T:0,A:-V,B:-U,z:0}
# Override the common rules for individual threefolds, then compose.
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
# Indices 8,9,10,12 correspond to U1(0), U2(1), U3(0), U4(0).
cuts=[(8,10),(8,9),(8,10),(10,12),(10,12),(10,12),(8,12),(8,10)]
orders=[2,2,2,3,3,3,2,2]
degrees=[1,1,1,1,1,2,3,3]
sample={J:2,U:2,V:3,F:3,X:1,Y:1}

def graph(index):
    d=common|centers[index]
    for _ in range(3):
        d={k:cancel(expand(v).xreplace(d)) for k,v in d.items()}
    assert all(not (set(v.free_symbols)&set(d)) for v in d.values())
    return d

def coefficient(data,cols,vector,which,order):
    arc=data|{k:data[k]+t*v for k,v in zip(cols,vector)}
    return Matrix([expand(rows[j0].xreplace(arc)).coeff(t,order) for j0 in which])

def verify(index):
    d=graph(index)
    assert all(cancel(g.xreplace(d))==0 for g in rows+[lam])
    assert all(cancel(g.xreplace(d))!=0 for g in (H,J,Y,X+U))
    assert d.get(U,U)!=0 or d.get(V,V)!=0
    cols=[k for k in variables if k in d]
    assert len(cols)==10
    M=jac[:,[variables.index(k) for k in cols]].xreplace(d)
    C=exact(M)
    rk=(C[:4,:].rank(),C[:8,:].rank(),C.rank())
    assert rk==((4,7,10) if index<3 else (4,7,9) if index<6 else (4,8,9))
    if orders[index]==3:
        # The common kernel is one-dimensional, with f-derivative normalized to 1.
        q=C.nullspace().to_Matrix()[0,:].T
        q=q.applyfunc(lambda w:cancel(w/q[cols.index(F)]))
        assert (M*q).applyfunc(cancel).is_zero_matrix
        u=coefficient(d,cols,q,range(8),2)
        assert exact(M[:8,:].row_join(u)).rank()==7
    # One specialization proving an upper bound on the generic length.
    data=sample|{k:v.xreplace(sample) for k,v in d.items()}
    idx=list(range(8))+list(cuts[index])
    m=M[idx,:].xreplace(sample)
    assert m.rank()==9
    right=m.nullspace()[0]
    left=m.T.nullspace()[0]
    free=max(k for k in range(10) if right[k])
    skip=max(k for k in range(10) if left[k])
    assert right[free]==left[skip]==1
    keep=[k for k in range(10) if k!=skip]
    other=[k for k in range(10) if k!=free]
    minor=m.extract(keep,other)
    assert minor.det()
    rhs=coefficient(data,cols,right,idx,2)
    value=(left.T*rhs)[0]
    if orders[index]==3:
        assert value==0
        corr=-minor.inv()*rhs[keep,:]
        tangent=right.copy()
        for k,w in zip(other,corr):
            tangent[k]+=t*w
        rhs=coefficient(data,cols,tangent,idx,3)
        value=(left.T*rhs)[0]
    assert value!=0
    print('V'+str(index+1),rk,cols[free],idx[skip],minor.det(),value,orders[index])

if __name__=='__main__':
    for k in range(8):
        verify(k)
    cost=sum(d*e for d,e in zip(degrees,orders))
    assert cost==30
    print('Weighted degree',cost,'degree saving',9*cost)
