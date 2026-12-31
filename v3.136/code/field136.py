"""One simple closed point of degree 262 and its affine rank obstruction."""
from records136 import data, polynomial, curves
from flint import nmod_poly, fmpz, fmpz_mpoly_ctx
from special136 import gcd
import one135 as src
from itertools import permutations
import json
p = 2287
assert fmpz(p).is_prime()

def read(name):
    return json.loads((data/name).read_text('ascii'))

def poly(v):
    return nmod_poly([int(c)%p for c in v],p)

def irreducible(f,n,divisors):
    assert f.degree()==n and all(fmpz(i).is_prime() for i in divisors)
    m=n
    for i in divisors:
        while m%i==0:
            m//=i
    assert m==1
    X=poly([0,1])
    a=X
    for j in range(1,n+1):
        a=a.pow_mod(p,f)
        if j in [n//q for q in divisors]:
            assert (a-X).gcd(f)==1
    assert a==X

def product_field():
    h=poly(polynomial().coeffs())
    irreducible(h,131,[131])
    def sp(f):
        v=[poly([]) for _ in range(int(f.degrees()[2])+1)]
        for (a,b,i,j),c in f.terms():
            assert a==b==0
            v[int(i)][int(j)] = int(c)%p
        assert v[-1].gcd(h)==1
        return v
    c,e,y=map(sp,curves())
    g=gcd(c,e,h)
    assert len(g)==2 and gcd(g,y,h)==g
    sigma=-g[0]
    assert sigma.degree()==130
    print('Prime 2287. Irreducible product factor 131. Degrees in s: 35,36,34.')
    print('Common monic gcd s-sigma(d). Degree of sigma',sigma.degree())
    return h,sigma

def mul_values(f,values,mod):
    terms=list(f.terms())
    assert len(values)==len(f.degrees())
    tab=[]
    for a,n in zip(values,f.degrees()):
        t=[poly([1])]
        for j in range(int(n)):
            t.append(t[-1]*a%mod)
        tab.append(t)
    out=poly([])
    for exps,c in terms:
        v=poly([c])
        for vtab,j in zip(tab,exps):
            if j:
                v=v*vtab[int(j)]%mod
        out+=v
    return out%mod

def det(M,mod):
    n=len(M)
    out=poly([])
    for perm in permutations(range(n)):
        a=poly([(-1)**sum(i>j for k,i in enumerate(perm) for j in perm[k+1:])])
        for row,j in zip(M,perm):
            a=a*row[j]%mod
        out+=a
    return out%mod

def verify():
    h,sigma=product_field()
    obj=read('point136.json')
    mod,w,R,z=[poly(obj[k]) for k in ('T','w','R','z')]
    assert mod.leading_coefficient()==1
    irreducible(mod,262,[2,131])
    t=poly([0,1])
    d=t*w%mod
    s=t+w
    assert h.compose_mod(d,mod)==0 and sigma.compose_mod(d,mod)==s
    assert all(f.degree()<262 for f in (w,R,z))
    print('Irreducible witness modulus degree 262. Constant term',int(mod[0]))
    print('w,R,z constant terms',*(int(f[0]) for f in (w,R,z)))
    args=(z,R,t,w)
    def val(f):
        return mul_values(f,args,mod)
    for f in [src.t,src.w,src.R,src.P,src.Q,src.T,src.W,src.m,src.n,src.D,src.z]:
        assert val(f)
    eq=(src.F,src.G,src.H,src.L)
    assert all(not val(f) for f in eq)
    J=det([[val(f.derivative(k)) for k in ('t','w','R','z')] for f in eq],mod)
    assert J
    print('All eleven open factors nonzero. F,G,H,L vanish. Jacobian digit',int(J[0]))
    def ratio(a,b):
        g,i,_=b.xgcd(mod)
        assert g==1
        return a*i%mod
    u=ratio(val(src.a),val(2*src.t*src.D*src.J))
    v=ratio(val(src.b),val(2*src.w*src.D*src.K*src.z))
    assert u and v and (v*v-R*u*u)%mod==0
    assert (1+u*u+(1-2*u)*t-z*(1+v*v+(1-2*v)*w))%mod==0
    vals=(poly([]),poly([]),u,v,t,w,z)
    M,h0,h1=matrix()
    assert not mul_values(h1,vals,mod)
    digit_h0=int(mul_values(h0,vals,mod)[0])
    assert digit_h0==1416
    print('Equation (45): affine h, h1 zero at the witness, h0 digit',digit_h0)
    N=[[mul_values(f,vals,mod) for f in row[:4]] for row in M]
    delta=det(N,mod)
    assert delta
    print('u,v digits',int(u[0]),int(v[0]),'and minor 0123 digit',int(delta[0]))
    print('Digit means coefficient of 1 in the power basis.')
    return delta

# Build the affine matrix from v3.130 (21)-(25). In this function only,
# t is the form variable, p is the first ratio and y is the ratio z.
def exact(x,y):
    a,b=divmod(x,y);assert not b;return a
def matrix():
    rng=fmpz_mpoly_ctx.get(('t','r','u','v','p','w','y'))
    t,r,u,v,p,w,y=rng.gens()
    x,q=t**0,w*y
    # v3.129 (15)-(16), (20)-(21)
    k = t-1
    alpha, beta = r*u*p, 1-r*v*q
    A, B = t-alpha, t-beta
    I, L = t*k+r*(x+(q-x)*t), t*k+r*(p+(y-p)*t)
    W, V = r*u*u*x-t, k+r*v*v*y
    N, O = (k*r*u*x,t*(alpha-1),t*k), (-k*beta,t*r*v*y,t*k)
    R, D, E, Z = [], [], [], []
    for n,o in zip(N,O):
        rho = (L*o*W+2*A*B*k*n) % I
        eta = (I*n*V-2*A*B*t*o) % L
        R.append(exact(rho.subs({'t':0}),r*r*x))
        D.append(q*R[-1]-exact(rho.subs({'t':1}),r*r))
        Z.append(-exact(eta.subs({'t':0}),r*r))
        E.append(p*exact(eta.subs({'t':1}),r*r*y)+Z[-1])
    C = [2*(r*u*x+beta),2*(alpha-1-r*v*y),r*((1+u*u)*x-q)-2*beta]
    ab = (u+1)*((u+1)*x+(1-3*u)*p)
    cd = (x+p)*(u*x+(1-2*u)*p)
    assert cd-p*ab == u*(x-3*p)*(x-u*p)
    F = [cd*a-ab*b for a,b in zip(R,Z)]
    m = F[2].subs({'r':0})
    T = [exact(2*f+m*c,r) for f,c in zip(F,C)]
    M = []
    for row in (D,E,C,T):
        assert all(not f.degrees()[0] and f.degrees()[1] <= 1 for f in row if f)
        M.append([a.subs({'r':0}) for a in row]+[a.derivative('r') for a in row])
    # (45). Check the two exact quotients symbolically. The first
    # formal variable t in this local ring plays the role of xi.
    numer = (L*L*W+A*A*I*k, I*I*V-B*B*L*t)
    assert all(f.degrees()[1] <= 3 for f in numer)
    for f in numer:
        third = f.derivative('r').derivative('r').derivative('r')
        assert third.degrees()[0] <= 2
    diff = exact(numer[0],r*t)-exact(numer[1],r*k)
    h = exact(diff.derivative('t').derivative('t').subs({'t':0}),2)
    assert h.degrees()[1] == 1
    return M, h.subs({'r':0}), h.derivative('r')
if __name__=='__main__': verify()
