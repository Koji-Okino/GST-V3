"""GST v3.106. A further plane of length six where h=j=0."""
from diagonal_family import (A,B,F,H,J,N,O,U,V,R,T,X,Y,z,t,p0,q0,k1,D,rows,
                             Matrix,Symbol,expand)
W1=2*(H-R)*Y*z-R*q0*V
W2=2*(J+2*z-T)*(X+U+z)*z-T*p0*(U+2*z)
system=[k1,W1,W2,D]+rows[4:]
variables=[A,B,H,J,N,O,F,R,T,z]
center={V:1,A:-1,B:-U,H:0,J:0,N:0,O:0,F:0,R:0,T:0,z:0}
sample={X:7,Y:11,U:2}
selected=[0,1,2,4,6,7,10,12]
columns=[0,1,2,3,4,7,8,9]

def verify():
    assert all(expand(g.xreplace(center))==0 for g in system)
    M=Matrix(system).jacobian(variables).xreplace(center)
    x,y=Symbol('x'),Symbol('y')
    d=2*(U-1)*(x-y)
    tangent=Matrix([-d/U,d,2*x-y,2*x-y,x,x,y,0,0,0])
    assert (U*M*tangent).applyfunc(expand).is_zero_matrix
    m=M.xreplace(sample)
    minor=m.extract(selected,columns)
    assert minor.det()==-152768
    data={k:expand(v).xreplace(sample) for k,v in (center|sample).items()}
    arc=data|{v:data[v]+t*w.xreplace(sample) for v,w in zip(variables,tangent)}
    for order in (2,3):
        rhs=Matrix([expand(g.xreplace(arc)).coeff(t,order) for g in system])
        correction=-minor.inv()*rhs[selected,:]
        residual=rhs+m[:,columns]*correction
        if order==2:
            assert expand(residual[3]-124*(2*x-y)**2)==0
            assert expand(residual[5])==0
        else:
            assert expand(residual[5]-2*(x-y)**3)==0
        for k,w in zip(columns,correction):
            arc[variables[k]]+=t**order*w
    print('Plane h=j=0, minor',minor.det(),'residuals 124*(2*x-y)^2 and 2*(x-y)^3.')
    print('Length 6, degree saving 54.')

if __name__=='__main__':
    verify()
