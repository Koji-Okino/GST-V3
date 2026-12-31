"""Length two: rule out the identically zero h and the zero leading coefficient ell.
Only the direction relation and the five rows of v3.121 (4)-(7) are used
in the integer computation, together with the polynomial definitions of
v3.139 (22)-(23). No length-three restriction is imported.
"""
import limit
from flint import fmpz_mpoly_ctx
ctx=fmpz_mpoly_ctx.get(('t','r','u','v','x','p','y','q'))
t,r,u,v,x,p,y,q=ctx.gens()
K=t-1
a,b=r*u*p,1-r*v*q
A,B=t-a,t-b
I,L=t*K+r*((1-t)*x+t*q),t*K+r*((1-t)*p+t*y)
W,V=r*u**2*x-t,t-1+r*v**2*y
NO=[(-(1-t)*r*u*x,(1-t)*b),(t*(a-1),t*r*v*y),(t*K,t*K)]
def exact(f,g):
    q,s=divmod(f,g)
    assert not s
    return q
def coeff(f,key,k):
    j=ctx.names().index(key)
    return ctx.from_dict({e[:j]+(0,)+e[j+1:]:c for e,c in f.to_dict().items() if e[j]==k})
def row(mod,expr,j):
    return [(expr(n,o)%mod).subs({'t':j}) for n,o in NO]
rho=[row(I,lambda n,o:L*o*W+2*A*B*K*n,j) for j in [0,1]]
eta=[row(L,lambda n,o:I*n*V-2*A*B*t*o,j) for j in [0,1]]
R=[exact(g,r*r*x) for g in rho[0]]; S=[exact(g,r*r*y) for g in eta[1]]
D=[q*f-exact(g,r*r) for f,g in zip(R,rho[1])]
E=[p*f-exact(g,r*r) for f,g in zip(S,eta[0])]
C=[2*(r*u*x+1-r*v*q),-2*(r*v*y+1-r*u*p),r*((1+u**2)*x-q)-2*(1-r*v*q)]
def det(rows):
 if len(rows)==1:return rows[0][0]
 return sum((-1)**j*h*det([a[:j]+a[j+1:] for a in rows[1:]]) for j,h in enumerate(rows[0]))
H=det([D,E,C])
P=det([D,C,R])
Q=det([E,C,S])
PP=exact(L**2*W+A**2*I*K,r*t)
QQ=exact(I**2*V-B**2*L*t,r*K)
h=coeff(PP-QQ,'t',2)
h1=coeff(h,'r',1)
def expr(X,Y):
 return [t,r,u,v,(2*u-1)*X,(u*u+1)*X,(2*v-1)*Y,(v*v+1)*Y]
def parts(X,Y):
 z=expr(X,Y)
 return [f.compose(*z) for f in (h1,H,P,Q)]
def trim(f):
 return exact(f,f.content())

def L2(U): return U**2 - 2*U + 2
def G(U): return U**2 - U - 1
def M(U): return U**2 - U + 1
def J(U): return 9*U**4 - 18*U**3 - 11*U**2 + 10*U + 1
def F(U): return L2(U)*G(U)*J(U)
def test(U): return L2(U)*G(U)


def minors(hh, pp, qq):
    # Columns correspond to 1,r,...,r^4. Omit r or r^2.
    assert all(not f or f.degrees()[1] <= d for f,d in
               ((hh,3),(pp,4),(qq,4)))
    table = [[coeff(f,'r',k) for k in range(5)] for f in (hh,r*hh,pp,qq)]
    return [det([row[:j]+row[j+1:] for row in table]) for j in (1,2)]


def exceptional():
    for i in (1,3):
        for j in (1,3):
            d,hh,pp,qq=[f.subs({'u':i,'v':j}) for f in parts(1,y)]
            for f in minors(hh,pp,qq):
                d=d.gcd(f)
            assert d and trim(d)==1
            print('Exceptional pair',i,j,'primitive gcd 1')


def zero_leading():
    H1,hh,pp,qq=parts((v-1)*(v-3),-(u-1)*(u-3))
    assert H1.degrees()[2:4]==(6,6)
    res=[trim(H1.resultant(trim(f),'v')) for f in minors(hh,pp,qq)]
    assert [f.degrees()[2] for f in res]==[613,583]
    common=res[0].gcd(res[1])
    assert common == (L2(u)*G(u)**6*J(u)**2*(u*u+1)**10*(2*u-1)**20*
                      u**40*(u-3)**110*(u-1)**113)
    assert F(u).gcd(H1.resultant(F(v),'v'))==test(u)
    assert L2(u).gcd(H1.resultant(G(v),'v'))==1
    assert H1%G(u)%G(v)==50*(2*u*v-u-v-2)
    print('Zero ell: degrees 613, 583, gcd 325. Only simultaneous L or equal G roots.')
    return H1


def zero_difference():
    # With x=(2u-1)X, y=(2v-1)Y, a0,a1 scale by X^2,X^2 Y,
    # while b0,b1 scale by Y^2,XY^2. Use the formal variables x,y for X,Y.
    g=[exact((PP-QQ).subs({'t':j}),r) for j in (0,1)]
    aa,bb=[f.compose(*expr(1,1)) for f in g]
    a0,b0=[coeff(f,'r',0) for f in (aa,bb)]
    a1,b1=[coeff(f,'r',1) for f in (aa,bb)]
    assert g[0].compose(*expr(x,y))==x*x*(a0+r*y*a1)
    assert g[1].compose(*expr(x,y))==y*y*(b0+r*x*b1)
    assert a0==test(u)*M(u) and b0==test(v)*M(v)
    assert a0.gcd((a1+b1).resultant(b0,'v'))==test(u)
    assert L2(u).gcd((a1+b1).resultant(G(v),'v'))==1
    # Equal golden roots force the entire difference to vanish for all X,Y.
    assert not (PP-QQ).compose(*expr(x,y)).compose(t,r,u,u,x,p,y,q)%G(u)
    print('Zero difference: only simultaneous L or G roots. Equal G roots give P=Q.')


if __name__=='__main__':
    assert coeff(h,'r',0).compose(*expr(x,y))==0
    assert h.degrees()[1]<=1
    exceptional()
    zero_leading()
    zero_difference()
