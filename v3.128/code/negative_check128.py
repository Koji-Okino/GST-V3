"""A second exact computation of (31)-(41) by subset expansion and Newton differences."""
import limit
from flint import fmpz_mpoly_ctx, fmpz_poly, fmpz_mat
from itertools import combinations
from math import factorial
import sympy as sp

R = fmpz_mpoly_ctx.get(('c','s','t','r','X'))
c,s,t,r,X = R.gens()
R2 = fmpz_mpoly_ctx.get(('s','c','z'))
R3 = fmpz_mpoly_ctx.get(('c','z'))
z = fmpz_poly([0,1])


def exact(f,g):
    h,rem = divmod(f,g)
    assert not rem
    return h


def coef(f,var,n):
    i = R.gens().index(var)
    return R.from_dict({tuple(int(h) if j!=i else 0 for j,h in enumerate(m)):v
                        for m,v in f.terms() if m[i]==n})


def compress(f):
    d = {}
    for (i,j,k,l,m),a in f.terms():
        assert l==m==0 and k%2==0
        d[int(j),int(i),int(k//2)] = a
    return R2.from_dict(d).primitive()[1]


def forms():
    # X is the variable of the two quotients in (11), t the ratio in (31).
    u,v = c+s*t,c-s*t
    K,L = 1+u**2+t-2*u*t,1+v**2-t+2*v*t
    x,p,y,q = L,L*t,K,-K*t
    assert x*(1+u**2)+(1-2*u)*p==y*(1+v**2)+(1-2*v)*q==K*L
    D = 2*x+2*y-p-q
    assert D==(2-t)*L+(2+t)*K
    I = X*(X-1)+r*(x+(q-x)*X)
    L0 = X*(X-1)+r*(p+(y-p)*X)
    P = exact(L0**2*(r*u**2*x-X)+(X-r*u*p)**2*I*(X-1),r*X)
    Q = exact(I**2*(X-1+r*v**2*y)-(X-1+r*v*q)**2*L0*X,r*(X-1))
    a = exact(coef(P-Q,X,0),r)
    b = exact((P-Q).subs({'X':1}),r)
    affc = exact(coef(Q,X,0),r)
    e = exact(P.subs({'X':1}),r)
    J = coef(coef(P-Q,X,2),r,1)
    A = exact(coef(a,r,0),L*L)
    B = exact(coef(b,r,0),K*K)
    M = exact(coef(a,r,1),L*L*K)
    N = exact(coef(b,r,1),K*K*L)
    C = exact(J-A*L**2-B*K**2,K*L)
    assert a==L**2*(A+r*K*M) and b==K**2*(B+r*L*N)
    assert affc==L**2*(1-r*v**2*K) and e==-K**2*(1-r*u**2*L)
    assert A==(u**2-1)*t**2+2*u*(1-u)*t-1 and B==(v**2-1)*t**2-2*v*(1-v)*t-1
    assert M==v**2+u**2*t*(2+t**2) and N==u**2-v**2*t*(2+t**2)
    assert C==2*(u**2+v**2+(u+v)*t**2)
    # Use the two functionals of (36) and the constant term of (34).
    def value(f,m):
        return coef(f,r,1)+m*coef(f,r,0)
    m,n = u**2*L,v**2*K
    assert value(e,m)==value(affc,n)==0
    left = exact(value(K*L*affc+D*a,m),L**2)
    right = exact(value(D*b-K*L*e,n),K**2)
    assert left==(m-n)*K*L+D*(m*A+K*M)
    assert right==(n-m)*K*L+D*(n*B+L*N)
    H = exact(left+right,D)
    T = exact(coef(a,r,0)*coef(b,r,1)-coef(a,r,1)*coef(b,r,0),K**2*L**2)
    E = exact(coef((K*L*e-D*b)*a-K*L*affc*b,r,0),-L**2*K**2)
    assert T==A*N*L-B*M*K and E==K*L*(A+B)+D*A*B
    W = exact(B*M*H+(v**2*B+M)*T,L)
    Y = exact(M*N*J-(L*M-K*N)*T,K*L)
    assert W==A*B*(u**2*M+v**2*N)+(A+B)*M*N and Y==B*M**2+A*N**2+C*M*N
    print('Quotient identities and auxiliary equations checked.')
    return [compress(p) for p in (exact(H,t*t),J,exact(T,t),E,exact(W,t*t),Y)]


def terminal(F):
    S,C = sp.symbols('s c')
    for w,expected in [(-1,[S**2,S*C,C**2-2*S]),(-2,[1])]:
        polys = [sum(int(v)*S**int(m)*C**int(n)*w**int(b)
                     for (m,n,b),v in p.terms()) for p in F]
        gb = sp.groebner(polys,S,C,domain=sp.QQ,order='grevlex',method='f5b')
        assert list(gb)==expected
        print('Terminal',w,'reduced basis checked.')


def det(rows):
    # Laplace expansion along row n for every n-subset of the nine columns.
    dp = {():R3.constant(1)}
    for n,f in enumerate(rows,1):
        cols = [{} for _ in range(9)]
        for (ix,j,k),v in f.terms():
            cols[int(ix)][int(j),int(k)] = v
        col = [R3.from_dict(d) for d in cols]
        dp = {sub:sum((-1)**(n+1+t)*dp[sub[:t]+sub[t+1:]]*col[m]
                      for t,m in enumerate(sub)) for sub in combinations(range(9),n)}
    return dp[tuple(range(9))]


def minors(F):
    S = R2.gens()[0]
    f,g,h,i,j,k = F
    for extra,n,bdeg in [([S*g,S*i,S*S*f,j],14,18),
                         ([S*h,S*i,S*S*g,k],14,21),
                         ([S*g,S*h,j,k],15,20)]:
        d = det([f,g,h,i,S*f]+extra)
        assert min(m[1] for m in d.monoms())==n
        out = exact(d,R3.gens()[1]**n).primitive()[1]
        assert out.degrees()==(19,bdeg)
        print('Removed power',n,'bidegrees',19,bdeg)
        yield out


def table(f):
    out = [fmpz_poly() for _ in range(20)]
    for (j,k),v in f.terms():
        out[int(j)][int(k)] = v
    return out[::-1]


def resultant(a,b,w):
    # Keep all 38 columns even when the degree in c falls at a node.
    A,B = [[f(w) for f in row] for row in (a,b)]
    return fmpz_mat([[0]*j+C+[0]*(18-j) for C in (A,B) for j in range(19)]).det()


def newton(a,b,n):
    # Divide the j-th forward difference on -5,-6,... by (-1)^j j!.
    vals = [resultant(a,b,-j-5) for j in range(n+2)]
    poly,basis = fmpz_poly(),fmpz_poly([1])
    for j in range(n+1):
        den = (-1)**j*factorial(j)
        assert vals[0]%den==0
        poly += basis*(vals[0]//den)
        basis *= z+(j+5)
        vals = [v-u for u,v in zip(vals,vals[1:])]
    assert vals==[0]
    assert poly(5)==resultant(a,b,5)
    print('Sylvester bound',n,'Newton degree',poly.degree())
    return poly


def compare(dets, results):
    # Only this final comparison uses the primary implementation.
    import negative128 as ref
    t, v = ref.t, ref.s
    F = [ref.compress(w) for w in (ref.exact(ref.H,t*t), ref.J, ref.exact(ref.T,t),
                                   ref.E, ref.exact(ref.W,t*t), ref.Y)]
    a,b,c,d,e,f = F
    common = F[:4]+[v*a]
    extra = [(v*b, v*d, v*v*a, e), (v*c, v*d, v*v*b, f), (v*b, v*c, e, f)]
    found = []
    for group, power, check in zip(extra, (14,14,15), dets):
        h = ref.exact(ref.determinant(common+list(group)), t**power).primitive()[1]
        assert h.degrees()[0] == 0
        assert R3.from_dict({(int(j),int(k)):n for (_,j,k),n in h.terms()}) == check
        found.append(h)
    for h, result in zip(found[1:], results):
        assert ref.interpolate(found[0],h) == result
    print('All three primitive determinants and all 1361 resultant coefficients agree.')


if __name__=='__main__':
    F = forms()
    terminal(F)
    dets = list(minors(F))
    A,B,C = map(table,dets)
    P,Q = newton(A,B,741),newton(A,C,722)
    assert P.degree()==691 and Q.degree()==668
    gcd = P.gcd(Q)
    assert gcd==gcd.content()*z**15*(z+2)**2*(z-1)**4*(z+1)**8
    print('Primitive gcd of degree 29 with the four stated multiplicities.')
    compare(dets, (P,Q))
