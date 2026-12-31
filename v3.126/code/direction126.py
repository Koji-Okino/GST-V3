"""Build the direction tests from the endpoint quotients and the affine matrix."""
import limit
from flint import fmpz_mpoly_ctx
import sympy as sp
import cubics122 as raw
from rows126 import scale_rows

R = fmpz_mpoly_ctx.get(('z','s','w','r'))
z,s,w,r = R.gens()
rows = scale_rows()

def coeff(P,n,i=3):
    return R.from_dict({tuple(0 if k==i else int(x) for k,x in enumerate(m)):int(t)
                        for m,t in P.to_dict().items() if m[i]==n})

def primitive(P):
    return P//P.content() if P else P

def compress(P):
    parity={int(m[1])%2 for m in P.monoms()}
    assert len(parity)==1
    return R.from_dict({(int(a),int(b)//2,int(e),int(f)):int(t)
                        for (a,b,e,f),t in P.to_dict().items()})

def strip(P,U):
    assert P and U
    while True:
        g=P.gcd(U)
        if g.is_constant():
            return primitive(P)
        P,rest=divmod(P,g)
        assert rest==0

def directions(key):
    a,b=2*z-1,1+z*z
    if key=='main': return z,z,w+a*s,1+b*s,w-a*s,1-b*s
    if key=='sum':  return z,z,w+a,b,w-a,-b
    if key=='x':    return z,-z,1,(1+2*z)*w,1,(1-2*z)*w
    if key=='p':    return z,-z,b*w+2*z,b,b*w-2*z,b
    raise ValueError(key)

def construct(key):
    values=[t+0*z for t in directions(key)]+[r]
    syms=(raw.u,raw.v,raw.x,raw.p,raw.y,raw.q,raw.r)
    def evaluate(P):
        total=R.constant(0)
        for m,n in sp.Poly(P,*syms,domain=sp.ZZ).terms():
            term=R.constant(int(n))
            for x,e in zip(values,m):
                if e: term*=x**e
            total+=term
        return total
    assert not evaluate(raw.relation)
    a,b,c,d,h,j,ell=map(evaluate,(raw.a,raw.b,raw.c,raw.d,raw.h,raw.j,raw.ell))
    Z=h*(j+ell)-ell*r*(b-a)
    F=h*(a*d-b*c)-ell*a*b
    G=a*Z-h*h*c
    J=b*(Z+ell*h)-h*h*d
    assert h*F==b*G-a*J
    theta=coeff(h,1)*F-coeff(b,1)*G+coeff(a,1)*J
    assert theta.degrees()[3]==2
    A,B,C=[[evaluate(t) for t in row] for row in rows.tolist()]
    H=sum(A[i]*(B[(i+1)%3]*C[(i+2)%3]-B[(i+2)%3]*C[(i+1)%3]) for i in range(3))
    assert all(t.degrees()[3]<=3 for t in (F,G,J,H))
    def wedge(X,Y,i):
        return coeff(X,0)*coeff(Y,i)-coeff(X,i)*coeff(Y,0)
    polys=[coeff(theta,i) for i in range(3)]
    for X,Y in [(G-J,H),(G+J,H),(G,J)]:
        polys.extend(wedge(X,Y,i) for i in (1,2,3))
    if key=='main':
        # s denotes D in the compressed polynomials.
        print('Powers removed:',*[int(p.monoms()[0][1])%2 for p in polys])
        polys=list(map(compress,polys))
    return list(map(primitive,polys))
