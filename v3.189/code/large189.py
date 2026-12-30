"""Fifth-coefficient exclusion for k >= 24. Run under Python with -B."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from itertools import combinations
from collections import Counter
from functools import cache, reduce
from math import gcd, prod, factorial
from sympy import QQ
from sympy.polys.rings import ring
from flint import (fmpq, fmpq_mat, nmod_mat, fmpz_mat, fmpz_poly,
                   fmpz_mpoly_ctx, fmpq_mpoly_ctx, fmpz)

p = 1000000007
assert fmpz(p).is_prime()
names = "T,a,b,c,d,q,y2,y3,y4,y5,y6,y7,y8,y9"
R,T,a,b,c,d,q,*Y = ring(names, QQ)
y = [R.one, R.zero, *Y]
P = T**4 + a*y[2]*T**2 + b*y[3]*T + c*y[4] + d*y[2]**2
Zctx = fmpz_mpoly_ctx.get(names.split(","))
Qctx = fmpq_mpoly_ctx.get(names.split(","))


def D(f,j):
    assert all(f.degree(z) <= 0 for z in y[10-j:])
    return (sum(i*(y[i+j]-y[i-1]*y[j+1])*f.diff(y[i]) for i in range(2,10-j))
            + (T**(j+1)-y[j+1])*f.diff(T)
            + ((j+1)*T**j + q*sum(y[i]*T**(j-i) for i in range(j+1)))*f)


def rem4(f):
    assert f.degree(T) <= 4
    return f - f.coeff_wrt(T,4)*P


def V(f):
    return rem4(D(f,1))


def Z(f):
    return rem4((q+5)*D(f,2)-D(D(f,1),1))


U = rem4((q+6)*D(P,2)-D(D(P,1),1))
F = [U, V(U), V(V(U)), Z(U), V(V(V(U))), Z(V(U)), V(Z(U))]
rows = [[f.coeff_wrt(T,j) for j in range(4)] for f in F]
weights = (6,7,8,8,9,9,9)
minors = {I: sum(weights[i] for i in I)-6 for I in combinations(range(7),4)
          if sum(weights[i] for i in I) <= 30}
assert Counter(minors.values()) == {23:1,24:6}
# Indices 1,2,3,4 correspond to a,b,c,d. The last vector is the
# specific monomial forced to vanish by that test.
stages = [
    ((),        (1,1,1,1), (0,0,4,0)),
    ((3,),      (2,1,1,1), (0,4,0,0)),
    ((3,2),     (2,2,1,1), (1,0,0,2)),
    ((3,2,1),   (2,2,2,1), (0,0,0,2)),
    ((3,2,4),   (3,2,1,1), (3,0,0,0)),
    ((3,2,1,4), (4,3,2,1), (0,0,0,0)),
]


def det(M):
    if len(M)==1:
        return M[0][0]
    return sum((-1)**i*z*det([r[:i]+r[i+1:] for r in M[1:]])
               for i,z in enumerate(M[0]))


def top(f,j,k,e):
    zero,length,_ = stages[k]
    terms = {}
    for u,x in f.items():
        if any(u[h] for h in zero):
            continue
        assert sum(u[6:]) >= length[j] and int(x)==x
        if sum(u[6:]) == length[j] and not any(u[e+5:]):
            terms[tuple(u)] = int(x)
    return Zctx.from_dict(terms)


def six():
    # Exact Newton substitutions, including the nonlinear terms.
    h = [R.one]
    for j in range(1,7):
        h.append(-6*sum(y[i]*h[j-i] for i in range(1,j+1))/j)
    z = y[:7]
    for j in range(7,10):
        z.append(-sum(h[i]*z[j-i] for i in range(1,7)))
    subst = {y[i]:z[i] for i in range(7,10)}
    def translate(f):
        terms = {tuple(u):fmpq(str(x)) for u,x in f.compose(subst).items()
                 if sum(u[6:])<=2}
        return Qctx.from_dict(terms)
    # Each entry has at least one y, so four factors and length <=5
    # require only lengths 1 and 2 in every entry.
    return [[translate(f) for f in r] for r in rows]


@cache
def equations(e,k):
    special = (e,k)==(6,0)
    mat = six() if special else [[top(f,j,k,e) for j,f in enumerate(r)] for r in rows]
    data = {}
    for I in minors:
        for u,x in det([mat[i] for i in I]).to_dict().items():
            if special:
                if sum(u[6:])>5:
                    continue
                x *= 720**6
                assert x.denominator==1
                x = int(x)
            mon = tuple(i for i,h in enumerate(u[6:],2) for _ in range(h))
            assert sum(mon)==minors[I]
            terms = data.setdefault((I,mon),{})
            terms.setdefault(u[1:5],fmpz_poly([]))[u[5]] = x
    cols = sorted({t for v in data.values() for t in v})
    assert stages[k][2] in cols
    return cols,data


def strip(M):
    out = []
    for r in M:
        h = reduce(lambda x,y:x.gcd(y),r)
        assert h and all(i<8 for i,_ in h.roots())
        out.append([x//h for x in r])
    return [list(r) for r in zip(*out)]


def pivots(A):
    return [next(j for j in range(A.ncols()) if A[i,j]) for i in range(A.rank())]


def interpolate(M):
    bound = sum(max(z.degree() for z in row) for row in M)
    def value(h):
        return fmpz_mat([[z(h) for z in row] for row in M]).det()
    V = [value(j-bound//2) for j in range(bound+1)]
    differences = []
    for j in range(bound+1):
        a,r = divmod(V[0],factorial(j))
        assert not r
        differences.append(a)
        V = [y-x for x,y in zip(V,V[1:])]
    h = fmpz_poly([])
    for j in reversed(range(bound+1)):
        h = h*fmpz_poly([bound//2-j,1])+differences[j]
    assert h and h(bound+1)==value(bound+1)
    assert all(i<8 for i,_ in h.roots())
    return bound,h.degree()


def symbolic(e,k):
    cols,data = equations(e,k)
    # Lexicographic minor order, then decreasing y exponent vector.
    def key(t):
        I,mon = t
        return I,tuple(-mon.count(i) for i in range(2,10))
    M = [[data[t].get(x,fmpz_poly([])) for x in cols] for t in sorted(data,key=key)]
    special = (e,k)==(6,0)
    if special:
        assert cols[0]==(0,0,2,0) and cols[6]==(0,1,1,0)
        assert all(r[0]*15==r[6]*4*fmpz_poly([-9,1]) for r in M)
        M = strip(strip([r[1:] for r in M]))
    A,rank = nmod_mat([[int(z(123))%p for z in row] for row in M],p).transpose().rref()
    assert rank==len(M[0])
    minor = [M[i] for i in pivots(A)]
    if special:
        minor = strip(strip(minor))
    bound,degree = interpolate(minor)
    expected = [(35,14,110,102),(57,10,71,63),(88,4,21,21),
                (129,2,13,12),(127,2,11,9),(33,1,2,2)]
    assert (len(M),rank,bound,degree)==((64,50,330,293) if special else expected[k])
    print("cutoff",e,"stage",k+1,"rows",len(M),"rank",rank,
          "bound",bound,"degree",degree,"integer roots >= 8: none")


@cache
def parts(w,e):
    if not w:
        return ((),)
    return tuple(t+(i,) for i in range(2,min(w,e)+1) for t in parts(w-i,i))


@cache
def coeff(e,m,t):
    return (prod(fmpq(m,e)-i for i in range(len(t)))
            /fmpq(prod(factorial(i) for i in Counter(t).values())))


def equations_in_x(e,m,w,rs,extra=()):
    cols = [(m,t) for j in range(m+1,min(w+1,m+e)) for t in parts(w-j,e)]+list(extra)
    d = {t:[0]*len(cols) for t in rs}
    for j,(u,t) in enumerate(cols):
        for s in parts(w-sum(t),e):
            h = tuple(sorted(s+t))
            if h in d:
                d[h][j] = coeff(e,u,s)
    return list(d.values()),len(cols)


def projected(e,m,w):
    rs = [t for t in parts(w,e) if t[-1]>9]
    M,n = equations_in_x(e,m,w,rs)
    return not n or bool(rs) and fmpq_mat(M).rank()==n


@cache
def truncation(e,m,w,n):
    rs = [t for t in parts(w,e) if len(t)<=n]
    M,col = equations_in_x(e,m,w,rs)
    if not col:
        return rs,[],None
    def mod(x):
        return int(x.numerator)*pow(int(x.denominator),-1,p)%p
    A,r = nmod_mat([[mod(x) for x in row] for row in M],p).transpose().rref()
    assert r==fmpq_mat(M).rank()
    return rs,pivots(A),A


def trial(e,m,u,k):
    cols,data = equations(min(9,e),k)
    blocks = []
    n = sum(stages[k][1])
    for I,w in minors.items():
        rs,b,A = truncation(e,m,w,n)
        L = []
        for t in rs:
            v = data.get((I,t),{})
            scale = prod(-i*pow(e,-1,p) for i in t)%p
            L.append([scale*int(v[x](u))%p if x in v else 0 for x in cols])
        for i,j in enumerate(b):
            if not any(L[j]):
                continue
            for z in range(len(rs)):
                if z!=j and A[i,z]:
                    L[z] = [(l-int(A[i,z])*v)%p for l,v in zip(L[z],L[j])]
            L[j] = [0]*len(cols)
        blocks.extend(x for x in L if any(x))
    assert nmod_mat(blocks,p).rank()==len(cols)


def finite():
    cases = [(e,m,e*m-A*e-B*m) for m in range(7,24) for e in range(6,m)
             if gcd(e,m)==1 for A in range(1,m) for B in range(1,e)
             if A*B>=24 and e*m-A*e-B*m>m]
    pairs = sorted({(e,m) for e,m,u in cases})
    other = [(e,m) for e,m in pairs if not all(projected(e,m,w) for w in (23,24))]
    left = [(e,m,u) for e,m,u in cases if (e,m) in other]
    assert (len(cases),len(pairs),len(other),len(left))==(3110,75,18,113)
    assert all(e>=7 for e,m,u in cases)
    print("finite",len(cases),"triples",len(pairs),"pairs",len(pairs)-len(other),"projected")
    assert (7,19,20) in left
    for e,m,u in left:
        if (e,m,u)!=(7,19,20):
            for k in range(6):
                trial(e,m,u,k)
    print("truncated quotient tests",len(left)-1,"triples, six stages each")
    aug = [(20,t) for t in [(2,),(3,),(4,),(2,2),()]]
    M,n = equations_in_x(7,19,25,parts(25,7),aug)
    before = fmpq_mat([r[:-1] for r in M]).rank()
    after = fmpq_mat(M).rank()
    assert (before,after)==(11,12)
    print("direct",7,19,20,"ranks",before,after)


if __name__=="__main__":
    for k in range(6):
        symbolic(7 if k==0 else 6,k)
    symbolic(6,0)
    finite()
