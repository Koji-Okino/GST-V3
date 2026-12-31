"""Unit test for the auxiliary affine polynomial on a length-two fiber.

All arithmetic is exact. In the integer five-variable context u,v,w denote
endpoints and chart parameter, r is scale and t is the curve variable.
In the double exceptional chart the second variable serves as q.
"""
import limit
from flint import fmpz_mpoly_ctx, fmpq_mpoly_ctx, fmpz_mat, fmpz, fmpz_poly
from functools import reduce
from itertools import combinations

ctx=fmpz_mpoly_ctx.get(('u','v','w','r','t'))
u,v,w,r,t=ctx.gens()

def exact(z,d):
    q,remainder=divmod(z,d)
    assert not remainder
    return q

def gcdall(rows):
    return reduce(lambda a,b:a.gcd(b),rows)

def strip(z,factors):
    # The caller has excluded all these factors.
    assert z
    for g in factors:
        while not z%g:
            z=exact(z,g)
    return z

def factors(z):
    # Multiplicities do not affect zero sets.
    assert z
    return [g for g,k in z.factor()[1]]

def product(terms):
    return reduce(lambda a,b:a*b, terms,ctx.constant(1))

def f(u):
    return (u*u-u-1)*(u*u-u+1)


def get(f,j,k):
 return ctx.from_dict({e[:j]+(0,)+e[j+1:]:a for e,a in f.terms() if e[j]==k})
def pair(Z,l,h):
 c0=c1=ctx.constant(0)
 for k in reversed(range(Z.degrees()[4]+1)):
    f=get(Z,4,k)
    c0,c1=f-r*l*(c1-c0),f+c1-r*h*(c1-c0)
 return c0,c1
def cross(a,b):
    return [a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3)]
def dot(a,b):
    return sum(i*j for i,j in zip(a,b))
def subst(z,n,d):
 k=z.degrees()[3]
 return sum(get(z,3,i)*n**i*d**(k-i) for i in range(k+1))

def minors(u,v,p,q,x,y):
    # Horner reduction in t modulo I or L, retaining values at 0 and 1.
    alpha,beta=r*u*p,1-r*v*q
    I,L=t*(t-1)+r*((1-t)*x+t*q),t*(t-1)+r*((1-t)*p+t*y)
    A,B,W,V=t-alpha,t-beta,r*u*u*x-t,t-1+r*v*v*y
    RR,SS,DD,EE = [],[],[],[]
    for N,O in [((t-1)*r*u*x,(1-t)*beta),(t*(alpha-1),t*r*v*y),(t*(t-1),t*(t-1))]:
        a0,a1=pair(L*O*W+2*A*B*(t-1)*N,x,q)
        b0,b1=pair(I*N*V-2*A*B*t*O,p,y)
        RR.append(exact(a0,r**2*x)); SS.append(exact(b1,r**2*y))
        DD.append(RR[-1]*q-exact(a1,r**2)); EE.append(SS[-1]*p-exact(b0,r**2))
    CC=[2*(r*u*x+beta),-2*(r*v*y+1-alpha),r*((1+u*u)*x-q)-2*beta]
    HH,PP,QQ=dot(cross(DD,EE),CC),dot(cross(DD,CC),RR),dot(cross(EE,CC),SS)
    return HH,PP,QQ

def constraints(u,v,p,q,x,y):
    # Coprimality at the first scale and the two affine equations
    # at the complementary root. m,n here are multiplied by K0.

    a=-p*u*u+2*p*u-x
    b=v*v*(x*y-p*q)+u*u*p*y
    c=p*u*u-p-u*u*x
    e=u*u*(x*y-p*q)+v*v*q*x
    E=a*e-b*c
    K0=(1+u*u)*x+(1-2*u)*p
    ell=K0+p+q-2*x-2*y
    m=x*x+p*p*(1-u*u)+2*p*u*(u-1)*x
    n=y*y+q*q*(1-v*v)+2*q*v*(v-1)*y
    j0=-2*p+2*q*v-2*q-v*v*y+4*x+y
    j1=2*p*q*v-q*q*v*v+q*q+2*q*v*v*y-2*q*v*y-2*q*x-2*v*v*x*y+x*x
    C0=(j0+ell)*K0
    C1=j1*K0-ell*(n-m)
    d0= -y*y+n
    d1= p*q*q*v*v-2*q*v*v*x*y
    F=m*C0-K0**2*x*x
    G=m*C1+K0**2*v*v*x*x*y
    H=n*(C0+ell*K0)-K0**2*d0
    J=n*C1-K0**2*d1
    R=exact(F*J-G*H,K0)
    return E,R,b+e,b

ctxq=fmpq_mpoly_ctx.get(ctx.names())
def lift(z):return ctxq.from_dict(z.to_dict())
def span(g,fv,rows,target,N=13):
    du,dv=g.degrees()[0],fv.degrees()[1]
    g,fv=lift(g),lift(fv)
    U,V=ctxq.gens()[:2]
    def red(z):return z%g%fv
    def row(z,k):
        data=[0]*((N+1)*du*dv)
        d=fmpz(1)
        for (a,b,c,_,_),y in z.terms():d=d.lcm(y.denominator)
        for (a,b,c,_,_),y in z.terms():data[((c+k)*du+a)*dv+b]=(d*y).numerator
        return data
    M=[]
    for z in rows:
        h=red(lift(z))
        for a in range(du):
          for b in range(dv):
             k=red(h*U**a*V**b)
             if k:M.extend(row(k,c) for c in range(N+1-k.degrees()[2]))
    r0=fmpz_mat(M).rank()
    r1=fmpz_mat(M+[row(red(lift(target)),0)]).rank()
    assert r0==r1
    return r0


def exceptional(double,fu):
    # Use w=p throughout. For two exceptional endpoints put v'=1-u
    # and use the indeterminate v for q.
    p=w
    if double:
        vv=1-u
        s=1+u*u
        q=v
        x=1+(2*u-u*u)*p
        y=u*u+(2*vv-vv*vv)*q
    else:
        vv=v
        s=(1+u*u)*f(v)
        q=u*u*v*v-1
        x=f(v)+(2*u-u*u)*p
        y=u*u*f(v)+(2*v-v*v)*q
    assert not ((1+u*u)*x+(1-2*u)*p-s)%fu
    assert not ((1+vv*vv)*y+(1-2*vv)*q-s)%fu
    e,R,T,_=constraints(u,vv,p,q,x,y)
    h=subst(minors(u,vv,p,q,x,y)[0]%fu,s,T%fu)%fu
    def norm(z):
        return (z%fu).resultant(fu,0)
    def project(z):
        return norm((e%fu).resultant(z%fu,2))
    g=project(h).gcd(project(R))
    if not double:
        g=strip(g,[v*v-v-1,v*v-v+1])
    fv,=factors(g)
    sign=fu==u*u-u-1
    if double:
        assert fv==(5*v*v-10*v+1 if sign else v-1)
    else:
        assert fv==(v*v-3*v+1 if sign else v*v+v-1)
    return span(fu,fv,[e,R,h],s+p+q-2*x-2*y,14)


def symm(f):
 assert f.compose(v,u,w,r,t)==f
 n=f.degrees()[0]
 A=[2+0*u,u]
 for i in range(2,n+1):
    A.append(u*A[-1]-v*A[-2])
 g=sum(k*v**j*(A[i-j] if i>j else 1) for (i,j,_,_,_),k in f.terms() if i>=j)
 assert g.compose(u+v,u*v,w,r,t)==f
 return g

def ev(f):
 a,b=f.degrees()[:2]
 D=[[0]*(b+1) for i in range(a+1)]
 for (i,j,k,l,m),c in f.terms():
    assert k==l==m==0
    D[i][j]=c
 return [fmpz_poly(row) for row in D]
def resultant(f,g):
 m,n=f.degrees()[0],g.degrees()[0]
 N=m*g.total_degree()+n*f.total_degree()-m*n
 F,G=ev(f),ev(g)
 def val(i):
    a=fmpz_poly([z(i) for z in F])
    b=fmpz_poly([z(i) for z in G])
    assert a.degree()==m and b.degree()==n
    return a.resultant(b)
 y=[val(i) for i in range(4,N+5)]
 first=[]
 fac=1
 for i in range(N+1):
    q,r=divmod(y[0],fac)
    assert not r
    first.append(q)
    fac*=i+1
    y=[b-a for a,b in zip(y,y[1:])]
 z=fmpz_poly([])
 for i in range(N,-1,-1):
    z=z*fmpz_poly([-4-i,1])+first[i]
 assert z(N+7)==val(N+7)
 return z//z.content()


def main(quick):
    ranks=[exceptional(d,g) for d in [False,True] for g in (u*u-u-1,u*u-u+1)]
    assert ranks==[58,60,60,28]
    print('Exceptional charts, ranks',*ranks)
    s=f(u)*f(v)
    p=((1+u*u)*w-1)*f(v)
    q=((1+v*v)*(1-w)-1)*f(u)
    x=s*w+(2*u-u*u)*p
    y=s*(1-w)+(2*v-v*v)*q
    assert (1+u*u)*x+(1-2*u)*p==s==(1+v*v)*y+(1-2*v)*q
    ell=s+p+q-2*x-2*y
    e,R,T,b=constraints(u,v,p,q,x,y)
    e,R=exact(e,s**2),exact(R,s**4)
    assert e.degrees()[:3]==(4,4,3) and R.degrees()[:3]==(14,14,8)
    coeffs=[get(e,2,i) for i in range(4)]
    assert gcdall(i.resultant(j,1) for i,j in combinations(coeffs,2))==u**4*(u*u-u-1)**4
    print('Ordinary chart: degrees (4,4,3), (14,14,8). No zero cubic.')
    z=exact(e.resultant(R,2),s**4)
    f14,f34=sorted(factors(exact(z,(u-v)*(u*v-u-v)**5)),key=lambda g:g.degrees()[0])
    assert exact(z,(u-v)*(u*v-u-v)**5*f14*f34).total_degree()==0
    assert f14.degrees()[:2]==(14,14) and f34.degrees()[:2]==(34,34)
    def rank_projection(pol):
        a=strip(subst(pol,s,T),[f(u),f(v)])
        c=strip(subst(pol,s*w,b),[f(u),f(v)])
        g=strip(e.resultant(a,2),[f(u),f(v)]).gcd(e.resultant(c,2))
        assert g
        return a,g
    (hh,h),(pp,P),(qq,Q)=map(rank_projection,minors(u,v,p,q,x,y))
    assert h.degrees()[:2]==(68,68) and P.degrees()[:2]==(64,62) and Q.degrees()[:2]==(62,64)
    H,= [g for g in factors(h) if g.degrees()[0]==58]
    A,= [g for g in factors(P) if g.degrees()[0]==41]
    B=A.compose(v,u,w,r,t)
    assert not Q%B
    assert H.degrees()[:2]==(58,58) and A.degrees()[:2]==B.degrees()[:2]==(41,41)
    print('Projected ranks: bidegrees (68,68), (64,62), (62,64).')
    # Diagonal and reciprocal-sum divisors.
    candidates=[u-1,u+1,u*u+u-1,u*u+u+1,3*u*u-3*u+1,
                u**4-4*u**3+5*u**2-2*u+1,u*u-3*u+3,u-2]
    allowed=u*f(u)*product(candidates)
    for g in (u-v,u*v-u-v):
        def sub(l):
            return g.resultant(l,1)
        for k in factors(sub(e)):
            if not k.degrees()[2]:
                assert not allowed%k
                continue
            if not sub(ell)%k:
                continue
            d=gcdall(k.resultant(sub(l),2) for l in (R,hh,pp))
            assert not allowed%product(factors(d))
    extra=[]
    for pol,main_factor in [(h,H),(P,A),(Q,B)]:
        for g in factors(pol):
            if g!=main_factor and g!=u*v-u-v:
                if g not in extra:extra.append(g)
    assert len(extra)==7
    for g in extra:
        d=gcdall(g.resultant(l,1) for l in (z,h,P,Q))
        assert not allowed%product(factors(d))
    print('Other projected factors checked:',len(extra))
    # From now on H,A,B and f14*f34 must all vanish.
    # In symm output, u stands for sum, v for product.
    hs,ps=symm(H),symm(A+B)
    X=fmpz_poly([0,1])
    choices=[X-1,X+1,X*X-3*X+1,X**4+X**3+2*X**2-X+1,X*X+X+1]
    for l,expected in [(f14,(693,475)),(f34,(1775,1235))]:
        L=symm(l)
        if quick:
            continue
        res1,res2=resultant(L,hs),resultant(L,ps)
        assert (res1.degree(),res2.degree())==expected
        d=res1.gcd(res2)
        print('Symmetric resultants',*expected,'gcd',d.degree())
        assert d.degree()==(154 if l==f14 else 414)
        # X=uv cannot be zero by the open conditions.
        for fac in [X]+choices:
            while not d%fac:
                d=d//fac
        assert d.degree()==0
    for fac in choices:
        g=sum(c*(u*v)**i for i,c in enumerate(fac.coeffs()))
        d=gcdall(g.resultant(l,1) for l in (f14*f34,H,A,B))
        assert not allowed%product(factors(d))
    print('All five product tests passed.')
    ranks=[]
    counts=[]
    for g in candidates:
        base=len(ranks)
        d=gcdall(g.resultant(l,0) for l in (z,h,P,Q))
        for fv in sorted(factors(d),key=str):
            if not (v*f(v))%fv:
                continue
            ranks.append(span(g,fv,[e,R,hh,pp],p*ell**2*T))
        counts.append(len(ranks)-base)
    assert counts==[2,3,1,2,1,1,1,1]
    print('Factor counts',*counts)
    assert sorted(ranks)==[13]*6+[52,54,54,54,56,216]
    print('Ordinary chart, 12 ranks',*sorted(ranks))
    print('All target rows in the respective spans.')
    if quick:
        print('Quick run: symmetric elimination skipped.')

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--quick',action='store_true',help='omit four symmetric resultants')
    main(parser.parse_args().quick)
