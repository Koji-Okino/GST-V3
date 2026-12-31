"""Exclude 2uz-u+2z+1=0 by the unique affine relation on S,T."""
import limit
from flint import fmpz_mpoly_ctx

R=fmpz_mpoly_ctx.get(('z','w','v','r','t','S','T'))
z,w,v,r,t,S,T=R.gens()
d,m=1-2*z,1+2*z
k=12*z**3+4*z**2-z+2
j=1+v**2+(1-2*v)*w
x,y=d**2*j,k
p,q=z*x,w*y
up,vq=z*m*d*j,v*q
ux,vy=m**2*j,v**2*y
K0=k*j
ell=K0+p+q-2*x-2*y
assert x+ux+p-2*up==y+vy+q-2*vq==K0
alpha,beta=r*up,1-r*vq
K=t-1
I=t*K+r*((1-t)*x+t*q)
L=t*K+r*((1-t)*p+t*y)

# All factors are nonzero on the branch.
safe=z*w*d*m*(m-d*z)*(z*z-1)*(w*w-1)*K0*v*(v-w)*(2*z*w-1)
def exact(a,b):
    q0,rem=divmod(a,b)
    assert not rem and q0*b==a
    return q0

def cf(f,name,n):
    i=R.names().index(name)
    return R.from_dict({e[:i]+(0,)+e[i+1:]:c for e,c in f.to_dict().items() if e[i]==n})

def clean(f):
    assert f
    while not (g:=safe.gcd(f)).is_constant():
        f=exact(f,g)
    f=exact(f,R.constant(f.content()))
    return f if f.leading_coefficient()>0 else -f

def res(a,b,name):
    return clean(a.resultant(b,name))

def rows():
    b=2*z*w
    F0,F1=d*b*beta*S,d*b*(1-alpha)*T
    H0,H1=-w*d*(1-r*vy)*S,-v*F1
    J0,J1=-b*m*beta*S,-z*d*(1-r*ux)*T
    def quad(c,e):
        return d*b*t*K+c*(1-t)+e*t
    F,H,J=quad(F0,F1),quad(H0,H1),quad(J0,J1)
    # The two defining residuals have factors d*b*w and d*b*z.
    a=w*(J*L-(t-alpha)*F*K)-I*(b*(1-t)*J0+t*J1)
    b1=z*(H*I-(t-beta)*F*t)-L*((1-t)*H0+b*t*H1)
    A,B=cf(a,'t',3),cf(b1,'t',3)
    U,V=-cf(a,'t',1),-cf(b1,'t',1)
    assert a==t*K*(t*A+U) and b1==t*K*(t*B+V)
    zero={'S':0,'T':0}
    first=exact(B.subs(zero)*A-A.subs(zero)*B,r)
    second=exact(z*d*U-w*z*(d-m)*V,r)
    def coeffs(f):
        c=[cf(cf(f,'r',i),var,1) for i in range(2) for var in ('S','T')]
        assert f==(c[0]+r*c[2])*S+(c[1]+r*c[3])*T
        return c
    return coeffs(first),coeffs(second)

def identity():
    P=exact(L**2*(r*ux-t)+(t-alpha)**2*I*K,r*t)
    Q=exact(I**2*(K+r*vy)-(t-beta)**2*L*t,r*K)
    a,b,c,e=[cf(f.subs({'t':i}),'r',1) for f in (P-Q,Q) for i in (0,1)]
    h,l=cf(P-Q,'t',2),cf(Q,'t',2)
    assert cf(h,'r',0)==-K0
    Z=-K0*(cf(l,'r',0)+ell)
    F=-K0*(a*e-b*c)-ell*a*b
    G=a*Z-K0**2*c
    J=b*(Z-ell*K0)-K0**2*e
    return clean(K0*F*(J-G)-cf(h,'r',1)*G*J)

def main():
    a,b=rows()
    def minor(i,j):
        return clean(a[i]*b[j]-a[j]*b[i])
    D=4*z*z*w*(v-1)+2*z-1
    E=exact(minor(1,3),D)
    assert clean(a[0])==D
    assert (E.degrees()[:3],len(E))==((4,2,2),25)
    d1,d2=4*z*z*w-2*z+1,2*z*w-2*z+1
    assert D.subs({'v':0})==-d1
    assert D.compose(z,w,w,r,t,S,T)==(2*z*w-1)*d2
    assert res(D,b[0],'v')==d1*d2
    print('Linear branch excluded. Second factor',E.degrees()[:3],len(E))
    f,g,h=minor(0,2),minor(0,1),identity()
    W,U,T1=[res(E,q,'v') for q in (f,g,h)]
    Y,Z=[res(W,q,'w') for q in (U,T1)]
    assert [q.degrees()[:3] for q in (f,g,h)]==[(7,2,4),(8,5,5),(15,6,10)]
    assert [q.degrees()[:2] for q in (W,U,T1)]==[(17,8),(26,15),(37,24)]
    assert Y.degrees()==(289,0,0,0,0,0,0) and Z.degrees()==(482,0,0,0,0,0,0)
    print('Tests',*[q.degrees()[:3] for q in (f,g,h)])
    print('First eliminations',*[q.degrees()[:2] for q in (W,U,T1)])
    print('Second eliminations',Y.degrees()[0],Z.degrees()[0])
    assert Y.gcd(Z)==1
    print('Primitive gcd 1. Both endpoint expressions are nonzero.')

if __name__=='__main__':
    main()
