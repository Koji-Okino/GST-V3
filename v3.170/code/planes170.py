"""Two normalized sextic tests for the disjoint nonic profile."""
import limit
from functools import lru_cache
from itertools import combinations, permutations
from math import comb, lcm, prod

from flint import fq_default_ctx, fq_default_poly_ctx, nmod_poly
import sympy as sp


def check_identities():
    u, v, L, H, J, t, a, b, c, d = sp.symbols("U R L H J t a b c d")
    q = sp.Symbol("q")
    W = (2*L+(2*u+v)*(u+2*v))/4
    g = 2*q-3*u
    N = (4*W+3*v*g)**2-16*L*g**2
    assert not sp.expand(N.subs(L,q*q/4)+(3*q+2*v-2*u)**2*
                         (7*q*q-12*q*(u+v)-4*(u-v)**2)/4)
    S = sp.Poly((a+b*t+c*t*t+d*t**3)**2, t)
    assert not sp.expand(test([S.nth(j) for j in range(5)]))
    assert not sp.expand(N.subs(q,2*u+v)-4*(L-(u+2*v)**2)**2)
    L0 = 2*H*J-(2*u+v)*(u+2*v)/2
    for Q, J0, root, linear in [
        (2*u+v-H,2*u+7*v/4-H,(4*u+5*v-4*H)*(5*u+4*v-3*H),5*u+4*v-3*H),
        (2*H-u/2-v,2*v+7*u/4-H,(5*u+4*v-4*H)*(5*u+4*v-12*H)/2,5*u+4*v-12*H),
    ]:
        G = 2*(Q**2+L0)-3*u*Q
        P = sp.cancel(((4*H*J*Q+3*v*G)**2-16*L0*G**2)/H**2)
        assert P.is_polynomial(u,v,H,J) and sp.total_degree(P)==4
        assert not sp.expand(P.subs(J,J0)-root**2)
        assert not sp.rem(sp.diff(P,J).subs(J,J0),linear,H)
    Q = 2*u+v
    G = 2*(Q**2+L)-3*u*Q
    assert not sp.expand(G-4*W)
    assert not sp.expand((4*W*Q+3*v*G)**2-16*L*G**2-64*W**2*((u+2*v)**2-4*L))
    h = (8*b*b+11*b*(c-d)+8*(c-d)**2)/9
    y = c+d*t
    ell = b*b+b*y+y*y-h
    roots = (4*b+5*c+3*d*t-2*d,5*b+4*c+12*d*t+8*d)
    assert not sp.expand(36*(b*b+7*b*y/4+y*y-h/2)-prod(roots))
    for i, sign in enumerate((1,-1)):
        k = sign*(c-b-d)/3
        target = (2*b+y)*t*(1 if not i else -sp.Rational(1,2))
        det = t*(d*d-d*ell/target)+d*d-d*ell.subs(t,-1)/k
        assert not sp.rem(sp.cancel(det).as_numer_denom()[0],roots[1-i],t)
    print("D: square test, two local expansions and remote-root determinants verified.")


def orders():
    near, simple = 0, 0
    for k in range(3):
        for j in range(3):
            r = 1-k
            rows = [[min(r,0),0,r,r]]*(3-j)+[[1,2,2,3+min(r,0)]]*j
            n,i,w,f = [min(sum(z[c] for z,c in zip(rows,P))
                          for P in permutations(set(range(4))-{s})) for s in range(4)]
            # At t = aT both A,B have this lower order.
            m = min(n,i+1,w+1,f+2+min(r,0))
            # At a general t, l and m(t) have orders r and -r.
            A,B = min(n,i,f+r),min(n,w,f)
            G = min(r+2*B,-r+2*A,A+B)
            count = 2*comb(2,k)**2*comb(2,j)**2
            near += count*(4*(2+4*m)-4)
            simple += count*4*(2*G+2*j)
    assert (near,simple)==(2464,1856)
    print("D: boundary orders", near, simple, "and improved order",near+88)


def test(y):
    A,B,C,D,E=y
    return 64*A**3*E-4*B*(8*A*A*D-4*A*B*C+B**3)-(4*A*C-B*B)**2


p=10009
r,q=pow(3,-1,p),pow(2,-1,p)
t=nmod_poly([0,1],p)


def line(x):
    a,b,c,d=[s*x+k for s,k in zip((3,5,1,4),(5,9,2,17))]
    if isinstance(x,int):
        a,b,c,d = [z%p for z in (a,b,c,d)]
    U,R=a+b*t,t*(c+d*t)
    u,v=a-b,d-c
    k,C=(u-v)*r,5*u+4*v
    h=u*u+u*v+v*v-k*k
    L=U*U+U*R+R*R-h*t*t
    W=U*U+7*q*q*U*R+R*R-h*q*t*t
    return a,b,c,d,k,C,L,W


@lru_cache(None)
def fields(degree):
    F=fq_default_ctx(p,degree)
    return F,fq_default_poly_ctx(F)


def products(x):
    a,b,c,d,k,C,L,W=line(x)
    H=int(L.resultant(W))*pow(a*d,-4,p)%p
    if not (k*C*H)%p or not L.discriminant() or not W.discriminant():
        return None
    F,pol=fields(lcm(*(f.degree() for G in (L,W) for f,_ in G.factor()[1])))
    T=pol.gen()
    ll,ww=([z for z,_ in pol([int(z) for z in G.coeffs()]).roots()] for G in (L,W))
    assert len(ll)==len(ww)==4
    U,R=b*T+a,T*(c+d*T)
    W=pol([int(z) for z in W.coeffs()])
    lall=[1-T/z for z in ll]
    P,Q=F.one(),F.one()
    count=0
    for i,j in combinations(range(4),2):
        l=a*lall[i]*lall[j]
        m=a*prod(L0 for u,L0 in enumerate(lall) if u!=i and u!=j)
        e=l[2]

        def row(z,alpha):
            Lz=l(z)
            return [Lz-alpha,-z*alpha,z*Lz,z*z*(d*Lz-alpha*e)]

        A,B,C0,D=row(F(-1),F(k%p))
        vals=[(row(z,-(U(z)+2*R(z))*q),row(z,2*U(z)+R(z))) for z in ww]
        for i0,j0 in permutations(range(4),2):
            x0,y0=ww[i0],ww[j0]
            E,G,I,J=vals[i0][0]
            K,M,N,O=vals[j0][1]
            l1,l2,l3,l4,l5,l6=E*M-G*K,E*N-I*K,E*O-J*K,G*N-I*M,G*O-J*M,I*O-J*N
            n=B*l6-C0*l5+D*l4
            u=-A*l6+C0*l3-D*l2
            w=A*l5-B*l3+D*l1
            f=-A*l4+B*l2-C0*l1
            ar,br=pol([n,u,e*f]),pol([n,w,d*f])
            ab=ar*br
            if x == 0:
                assert n and f and ab(F(-1))
                for z,target in ((F(-1),F(k%p)),(x0,-(U(x0)+2*R(x0))*q),
                                 (y0,2*U(y0)+R(y0))):
                    assert l(z)*br(z)==target*ar(z)
            G=2*(l*br*br+m*ar*ar)-3*U*ab
            W1=(1-T/x0)*(1-T/y0)
            G0,rem=divmod(G,W1)
            assert not rem
            W2=W//W1
            Y,rem=divmod((4*W2*ab+3*R*G0)**2-16*l*m*G0**2,T**2*(1+T)**2)
            assert not rem and Y.degree()<=6
            P*=test([Y[i] for i in range(5)])
            Q*=test([Y[6-i] for i in range(5)])
            count+=1
    assert count==72 and F(int(P))==P and F(int(Q))==Q
    fac=pow(k*C,-576,p)*pow(H,-144,p)
    return [int(P)*fac*pow(a,-2552,p)*pow(d,2176,p)%p,
            int(Q)*fac*pow(a,-1856,p)*pow(d,1480,p)%p]


def interpolate(xs,ys):
    tree=[[t-x for x in xs]]
    while len(tree[-1])>1:
        A=tree[-1]
        tree.append([A[j]*A[j+1] if j+1<len(A) else A[j] for j in range(0,len(A),2)])
    derivative=tree[-1][0].derivative()
    values=[nmod_poly([y*pow(int(derivative(x)),-1,p)%p],p) for x,y in zip(xs,ys)]
    for A in tree[:-1]:
        values=[A[j]*values[j+1]+A[j+1]*values[j] if j+1<len(A) else values[j]
                for j in range(0,len(values),2)]
    return values[0]


def compute():
    assert sp.isprime(p)
    a,b,c,d=3*t+5,5*t+9,t+2,4*t+17
    k=(a-b-d+c)*r
    C=5*(a-b)+4*(d-c)
    def special(i):
        L,W=line(i)[-2:]
        return [int(L.resultant(W)),int(L.discriminant()),int(W.discriminant())]
    R,DL,DW=[interpolate(range(17),ys) for ys in zip(*(special(i) for i in range(17)))]
    H,rem=divmod(R,(a*d)**4)
    assert not rem and H.degree()==8
    S=k*C*H
    Z=S*a*d
    assert Z.degree()==12 and Z.gcd(Z.derivative()).is_one()
    assert S.gcd(DL*DW).is_one()
    assert DL.degree()==DW.degree()==12
    assert all(D % (a*d)**2 == 0 and (D//((a*d)**2)).gcd(a*d).is_one() for D in (DL,DW))
    # At a = 0, use U/a = 1 + bT, R/a = cT at t=aT.
    # At d = 0, reverse the two lists and exchange b,c.
    for rev,root in enumerate((a,d)):
        x=(-int(root[0])*pow(int(root[1]),-1,p))%p
        a0,b0,c0,d0,kk,cc,L,W=line(x)
        hh=((a0-b0)**2+(d0-c0)**2+(a0-b0)*(d0-c0)-kk**2)%p
        if rev:
            b0,c0=c0,b0
            L,W=L.reverse(degree=4), W.reverse(degree=4)
        U0,R0=1+b0*t,c0*t
        for z in (L//(t*t), W//(t*t), U0**2+U0*R0+R0**2-hh*t*t,
                  U0**2+7*q*q*U0*R0+R0**2-hh*q*t*t):
            assert z.degree()==2 and z[0] and z.discriminant()
    print("D modulo 10009: degrees H, ad k C H =",H.degree(),str(Z.degree())+"; boundary tests passed.")
    xs,vals=[],[]
    for x in range(p):
        if not (a*d)(x):
            continue
        out=products(x)
        if out is not None:
            xs.append(x)
            vals.append(out)
        if len(vals)==3082:
            break
    assert len(xs)==3082 and xs[0]==0
    F,G=[interpolate(xs[:-1],ys[:-1]) for ys in zip(*vals)]
    assert [int(E(xs[-1])) for E in (F,G)]==vals[-1]
    assert F.degree()==G.degree()==3080 and F.gcd(G).is_one()
    print("D: 3081 samples and one check, 72 assignments each. Degrees 3080, 3080, gcd 1.")


if __name__=="__main__":
    check_identities()
    orders()
    compute()
