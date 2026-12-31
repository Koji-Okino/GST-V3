"""A five-record reconstruction over Q. Affine coefficients run from low to high."""
import limit
import sympy as s
from five171 import labels, V, combinations
from functools import reduce
from math import prod
t,x=s.symbols('t x')
p='000002122322220'
P={'12':18*t**2+79*t+3, '13':t-1, '14':9*t**2+17*t-1, '15':18*t**2+4*t+3,
   '23':27*t**3+69*t**2+t+3, '24':27*t**2+6*t+17, '25':36*t**2+23*t-9,
   '34':9*t**2+32*t+9, '35':9*t**2+17*t+24}
def projection(a,b):
    for i,j in combinations(labels,2):
        M=s.Matrix([V[z] for z in (i,j,b,a)]).T
        if M.det():
            return M,{k:tuple(M.inv()*s.Matrix(v)) for k,v in V.items()}
def rem(f,g):
    return s.rem(f,g,t)
def kernel(fs,N):
    mat=s.Matrix([[s.expand(rem(f[z],N[z])).coeff(t,k)
                   for f in fs] for z in N for k in range(2)])
    return mat.nullspace()
def pencil(v,N):
    return kernel([{z:(v[z][1] if d==0 else -v[z][0])*t**j for z in N}
                  for d in (0,1) for j in range(6)],N)
def form(c):
    return sum(z*t**i for i,z in enumerate(c))
def height(v,N,f,g,h):
    # Interpolate B times the prescribed height in degree at most nine.
    D=prod(N.values())
    def fun(z,y):
        i=next(j for j in (0,1) if v[z][j])
        return v[z][h]*y[i]/v[z][i]
    Z={}
    for z,d in N.items():
        r=s.cancel(D/d)
        Z[z]=s.expand(r*s.invert(r,d,t))
    c=[]
    for i in range(3):
        c.append(sum(s.expand(Z[z]*(rem(t**i*fun(z,f),N[z])+x*rem(t**i*fun(z,g),N[z]))) for z in N))
    c=[s.rem(q,D,t) for q in c]
    m=s.Matrix([[q.coeff(t,k) for q in c] for k in (8,9)])
    b=m.row(0).cross(m.row(1))
    B=s.expand(form(b)); H=s.expand(sum(u*v0 for u,v0 in zip(b,c)))
    assert s.degree(B,x)<=2 and s.degree(H,x)<=3 and s.degree(H,t)<=7
    return B,H,fun

def solve(a,b,N):
    M,v=projection(a,b)
    basis=pencil(v,N)
    assert len(basis)==2
    f,g=[tuple(map(form,[u[:6],u[6:]])) for u in basis]
    q=s.expand(f[0]*g[1]-f[1]*g[0])
    assert q!=0
    D=prod(N.values())
    assert s.degree(q,t)==10 and rem(q,D)==0
    Hs=[height(v,N,f,g,h) for h in (2,3)]
    pars=[]
    for z in ['13','23']:
        def d(y):return s.expand(y[0]*v[z][1]-y[1]*v[z][0])
        u,b0=d(f),d(g)
        on=prod(q for i,q in N.items() if rem(u,q)==rem(b0,q)==0)
        off=s.cancel(D/on)
        bot,top=s.cancel(b0/on),-s.cancel(u/on)
        assert s.degree(s.gcd(bot,top),t)==0
        h=5-s.degree(on,t)
        def sub(L):
            return s.expand(sum(L.coeff(x,i)*top**i*bot**(3-i) for i in range(4)))
        tests=[]
        for B,H,fun in Hs:
            W=sub(s.expand(H-B*(fun(z,f)+x*fun(z,g))))
            q0,r=s.div(W,off,t)
            assert r==0
            tests.append(q0)
        J=s.gcd(*tests)
        assert h==5 and all(s.degree(k,t)==12 for k in tests)
        assert s.Poly(J,t).monic()==s.Poly(P[z],t,domain=s.QQ).monic()
        den=s.invert(bot,J,t)
        alpha=rem(den*top,J)
        assert not alpha.has(t)
        pars.append(alpha)
        print('Split',z,'two degrees 12, gcd',s.Poly(J,t).monic().as_expr())
    assert pars[0]==pars[1]==s.Rational(36,31)
    alpha=pars[0]
    print('Pencil parameter',alpha)
    (B,H),(A,G)=[(u.subs(x,alpha),v0.subs(x,alpha)) for u,v0,_ in Hs]
    F=[s.expand(q) for q in M*s.Matrix([A*B*(u+alpha*v0) for u,v0 in zip(f,g)]+[A*H,B*G])]
    F=[s.cancel(q/F[0].subs(t,0)) for q in F]+[0]
    assert max(s.degree(q,t) for q in F)==9 and s.degree(reduce(s.gcd,F),t)==0
    assert s.Matrix([[q.coeff(t,i) for i in range(10)] for q in F[:4]]).rank()==4
    for lab in labels:
        di=[F[i]-F[j] for i,j in combinations(range(5),2)
            if (str(i+1) in lab)==(str(j+1) in lab)]
        assert max(s.degree(u,t) for u in di)==9
        assert s.Poly(reduce(s.gcd,di),t,domain=s.QQ).monic()==s.Poly(P.get(lab,1),t,domain=s.QQ).monic()
    assert ''.join(str(s.degree(P.get(lab,1),t)) for lab in labels)==p
    # Also compute the triple Vandermonde gcd directly, including the point at infinity.
    triples = [s.Poly((F[i]-F[j])*(F[j]-F[k])*(F[k]-F[i]), t, domain=s.QQ)
               for i,j,k in combinations(range(5),3)]
    assert max(z.degree() for z in triples)==27
    assert reduce(s.Poly.gcd,triples).monic()==s.Poly(prod(P.values()),t,domain=s.QQ).monic()
    print('Rank four, primitive, fifteen split gcds and the degree-18 triple gcd verified.')
    return F

if __name__=='__main__':
    N={k:P[k] for k in ('12','14','15','24','25')}
    solve('34','35',N)
