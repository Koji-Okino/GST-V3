"""Check the 26 primitive rows at integer tuples using arithmetic in Z[t].
Interpolate the scale last, independently of symbolic multivariate division.
"""
import limit
from flint import fmpz_poly as Poly, fmpz_mat
from endpoint137 import tests

def divide(a,b):
    q,r=divmod(a,b)
    assert r==0
    return int(q)

def fit(values):
    q=Poly([])
    B=Poly([1])
    for i,v in enumerate(values,1):
        q+=B*divide(v-q(i),B(i))
        B*=Poly([-i,1])
    return q

def det(rows):
    return int(fmpz_mat([[int(c) for c in row] for row in rows]).det())

def check(u,v,X,Y):
    p,q=(2*u+1)+(u*u+1)*X,(2*v+1)+(v*v+1)*Y
    x,y=4+(2*u-1)*X,4+(2*v-1)*Y
    assert u*v*x*y*p*q
    ell=5+p+q-2*(x+y)
    t=Poly([0,1])
    k=t-1
    def at(r):
        a,b=r*u*p,1-r*v*q
        A,B=t-a,t-b
        I,L=t*k+r*(t*q-k*x),t*k+r*(t*y-k*p)
        W,V=r*u*u*x-t,k+r*v*v*y
        def evaluate(s,h):
            N=t*k+k*(r*u*x*s)+t*((a-1)*h)
            O=t*k-k*(b*s)+t*(r*v*y*h)
            U=(L*O*W+2*A*B*k*N)%I
            T=(I*N*V-2*A*B*t*O)%L
            R=divide(U(0),r*r*x)
            S=divide(T(1),r*r*y)
            D=q*R-divide(U(1),r*r)
            E=p*S-divide(T(0),r*r)
            C=2*(r*u*x+b)*s+2*(a-1-r*v*y)*h+r*((1+u*u)*x-q)-2*b
            F=(x+p)*(u*x+(1-2*u)*p)*R-(u+1)*((u+1)*x+(1-3*u)*p)*(E-p*S)
            return D,E,C,F
        rows=[(i-z,j-z,z) for i,j,z in zip(evaluate(1,0),evaluate(0,1),evaluate(0,0))]
        LHS=L*L*W+A*A*I*k
        RHS=I*I*V-B*B*L*t
        P,Q=LHS//(r*t),RHS//(r*k)
        assert r*t*P==LHS and r*k*Q==RHS
        D=P-Q
        a,b,c,d=[divide(f(j),r) for f in (D,Q) for j in (0,1)]
        h,j=D[2],Q[2]
        z=h*(j+ell)-ell*r*(b-a)
        f,g,l=h*(a*d-b*c)-ell*a*b,a*z-h*h*c,b*(z+ell*h)-h*h*d
        return rows,(a,b,h,f,g,l,det(rows[:3]))
    rows,vals=zip(*(at(r) for r in range(1,7)))
    a,b,h,f,g,l,H=map(fit,zip(*vals))
    theta=h[1]*f-b[1]*g+a[1]*l
    assert theta.degree()<=2
    out={'theta'+str(i):int(theta[i]) for i in range(3)}
    out.update(GJ1=divide(g[0]*l[1]-l[0]*g[1],5),GJ2=divide(g[0]*l[2]-l[0]*g[2],5),GH1=int(g[0]*H[1]-H[0]*g[1]))
    m=fit([T[3][2] for T in rows])[0]
    for r,T in enumerate(rows,1):
        T[-1]=[divide(2*f+m*c,r) for f,c in zip(T[-1],T[2])]
    M=[]
    for i in range(4):
        fs=list(map(fit,zip(*(T[i] for T in rows))))
        assert all(z.degree()<=1 for z in fs)
        M.append([z[k] for k in (0,1) for z in fs])
    factors={'0123':2*u*v*x,'0124':2*u*v*y,'0134':4*u*u*v*v*x*y,
             '0235':u*x*q,'1245':v*y*p,'0125':1,'0135':2*u*v*x,
             '0145':2*u*v*y,'0234':2*u*u*v*x,'1234':2*u*v*v*y}
    for name,A in factors.items():
        out[name]=divide(det([[row[int(i)] for i in name] for row in M]),A)
    return out

if __name__=='__main__':
    symbolic=dict(tests())
    for u,v,X,Y in [(2,3,1,2),(3,2,2,1),(-2,5,3,7),(7,-3,9,1),(4,6,-2,-3),(2,2,0,0)]:
        D=check(u,v,X,Y)
        E=check(v,u,Y,X)
        D.update({k+'*':a for k,a in E.items() if k.isdigit()})
        assert D.keys()==symbolic.keys()
        for name,f in symbolic.items():
            assert int(f(0,0,u,v,X,Y))==D[name],name
        print((u,v,X,Y),'26 exact evaluations agree')
