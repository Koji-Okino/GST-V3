"""Connect the two eliminations to the same twelve identities."""
import construct129 as build
import minus129 as minus
import leading129 as extra
import rotation129 as rot

data=build.reconstruct()
print('Cubic identities, exact divisions and quadratic syzygy verified.')
for case in 'ABCD':
    if case=='A':
        m=minus
    else:
        m=extra
        m.case=case
        m.u=m.z
        X,P={'B':(3*m.z-1,m.z+1),'C':(-m.z**0,m.z**0),'D':(2*m.z-1,m.z)}[case]
        J=(1+m.v*m.v)*m.Y+1-2*m.v
        K=(1+m.u*m.u)*X+(1-2*m.u)*P
        m.x,m.p,m.y,m.q=X*J,P*J,K*m.Y,K
        m.common=K*J
        assert m.common==(1+m.u*m.u)*m.x+(1-2*m.u)*m.p
    # Evaluate the general polynomial without using the expanded formula for theta.
    vals=(m.u+m.r*0,m.v,m.x,m.p,m.y,m.q)
    assert data[1].compose(m.r*0,m.r*0,*vals)==m.theta()
    assert data[0].compose(m.r*0,m.r*0,*vals)==0
    print('Case',case,'endpoint relation and Theta_0 verified by direct substitution.')

z,d,x,y,r,P=rot.z,rot.d,rot.x,rot.y,rot.r,rot.P
mod=d*d+z*z
args=(z+d,z-d,2*x+2*d,P+2*d*y,2*x-2*d,P-2*d*y)
u,v,X,p,Y,q=args
assert not ((1+u*u)*X+(1-2*u)*p-(1+v*v)*Y-(1-2*v)*q)%mod
assert not (rot.target-rot.lead*((1+u*u)*X+(1-2*u)*p)**2*(X-p)**2*(Y-q)**2)%mod
a=build.specialize(data,args,r,mod)
b=build.specialize(data,(v,u,Y,q,X,p),r,mod)
assert a==b[:6]+[-f for f in b[6:]]
print('Normalization, nonvanishing target formula and 12 reflection signs verified.')
