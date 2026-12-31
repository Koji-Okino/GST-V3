"""Cross-check (17), (19) and (21). Share the determinant (8) with the main test."""
from pathlib import Path
from runpy import run_path
from collections import Counter
from functools import cache
from math import comb, factorial, gcd
from concurrent.futures import ProcessPoolExecutor
from flint import fmpz, fmpz_mat, fmpz_poly as P, nmod_mat, fmpq, fmpq_mat

here = Path(__file__).resolve().parent
root = here.parent
run_path(str(here / "limit.py"))
prime = 1000000009
mvar = P([0, 1])


@cache
def partitions(n, bound):
    if n==0:
        return ((),)
    return tuple((i,)+p for i in range(2,min(bound,n)+1)
                 for p in partitions(n-i,i))


@cache
def center(p):
    """Substitute the binomial formula. Recover powers of M1 from total weight."""
    out = {():1}
    for n in p:
        nxt = Counter()
        for t,c in out.items():
            nxt[t] += c*(-1)**n*(1-n)
            for i in range(2,n+1):
                nxt[tuple(sorted((*t,i)))] += c*comb(n,i)*(-1)**(n-i)
        out = nxt
    return {k:v for k,v in out.items() if v}


def moments(e,m,r):
    """Use the largest part, grouping equal terms in the derivation and convolution."""
    N, s = e*m, e+m

    @cache
    def lift(w,t):
        if w == sum(t):
            return f(t)
        return (r-w+1)*lift(w-1,t)

    @cache
    def f(p):
        if not p:
            return 1 if isinstance(m,int) else P([1])
        j, tail, w = p[-1]-1, p[:-1], sum(p)-1
        def term(*extra):
            return lift(w,tuple(sorted(tail+tuple(i for i in extra if i>1))))
        z = (N+r-s*j)*term(j)
        z += N*sum((1 if k+k==j else 2)*term(k,j-k) for k in range(1,j//2+1))
        for l,count in Counter(tail).items():
            row = list(tail)
            row.remove(l)
            z -= l*count*f(tuple(sorted(row+[l+j])))
        return z

    def entry(row,col,w):
        return sum(a*lift(w,tuple(sorted(t+row))) for t,a in center(col).items())
    return entry, lambda: (f.cache_clear(),lift.cache_clear())


def matrix(e,m,r):
    entry, clear = moments(e,m,r)
    X = [[entry(t,p,15+w) for p in partitions(15,min(e,7))]
         for w in range(12) for t in partitions(w,w)]
    clear()
    assert len(X)==56
    return X


@cache
def coeffs(e):
    return {p[::-1]:row for p,row in run_path(str(here/'fixed187.py'))['coeffs'](e).items()}


def products(X,e,Q,h):
    c = coeffs(min(e,7))
    support = sorted({k for row in c.values() for k in row})
    assert (0,0) in support
    vals = [{k:v(Q) for k,v in c.get(t,{}).items()} for t in partitions(15,min(e,7))]
    shifts = [(l,d-l) for d in range(h+1) for l in range(d+1)]
    mon = sorted({(i+l,j+s) for i,j in support for l,s in shifts})
    # Use all equations, without row compression.
    eq = [{k:sum(x*b[k] for x,b in zip(row,vals) if k in b) for k in support}
          for row in X]
    return [[row.get((a-l,b-s),0) for a,b in mon] for l,s in shifts for row in eq]


def direct():
    """Use the differential recursion for the power series coefficients."""
    def series(u):
        a = [{():fmpq(1)}]
        for n in range(1,14):
            row = Counter()
            for i in range(2,min(n,5)+1):
                for t,v in a[n-i].items():
                    row[tuple(sorted(t+(i,)))] += v*fmpq((u+5)*i-5*n,5*n)
            a.append(row)
        return a
    d, c = series(8), series(9)
    rows = []
    for n in range(9,13):
        for t in partitions(13-n,5):
            rows.append({tuple(sorted(t+k)):v for k,v in d[n].items()})
    for t in [(2,),(3,),()]:
        rows.append({tuple(sorted(t+k)):v for k,v in c[13-sum(t)].items()})
    B = [[row.get(t[::-1],0) for t in partitions(13,5)] for row in rows]
    assert (fmpq_mat(B[:-1]).rank(),fmpq_mat(B).rank())==(6,7)


def finite():
    assert fmpz(prime).is_prime()
    def full(A):
        return nmod_mat([[int(x)%prime for x in row] for row in A],prime).rank()==len(A[0])
    count = Counter()
    for e in range(5,14):
        for m in range(e+1,15):
            if gcd(e,m)>1:
                continue
            for q in range(m+1,e*m-e-m+1):
                r = e*m-e-m-q
                j = r*pow(m,-1,e)%e
                i = (r-m*j)//e
                if not 5<=(i+1)*(j+1)<=14:
                    continue
                if (e,m,q)==(5,8,9):
                    direct()
                    count[-1]+=1
                    continue
                X = matrix(e,m,r)
                if full(X):
                    count[0]+=1
                else:
                    count[next(h for h in range(1,6) if full(products(X,e,q,h)))]+=1
    assert [count[i] for i in range(-1,6)]==[1,263,132,10,1,6,1]
    print("414 triples, prime", prime, "direct, full, product orders 1-5",
          *(count[i] for i in range(-1,6)),flush=True)


def low(e,i):
    r = e*i
    entry, clear = moments(e,mvar,r)
    eps = 1-r%2
    n = (r-3-3*eps)//2
    head = (2,)*(n-3)+(3,)*eps
    # The columns x^3, x M2, M3 differ from (19) by a unit triangular change.
    rows = [[entry(col,head+t,r) for col in ((),(2,),(3,))]
            for t in ((2,2,2),(2,4),(3,3))]
    clear()
    return [rows[0][a]*(rows[1][b]*rows[2][c]-rows[2][b]*rows[1][c])
            for a,b,c in [(0,1,2),(1,2,0),(2,0,1)]]


def interpolate(A):
    """Lagrange interpolation on a disjoint grid, with a binary product tree."""
    d = min(sum(max(v.degree() for v in row) for row in B) for B in (A,zip(*A)))
    n = len(A)
    def det(t):
        return fmpz_mat(n,n,[a(t) for row in A for a in row]).det()
    # Main grid ends at floor(d/2). The new grid starts one step later.
    def tree(start, stop):
        if stop-start==1:
            x = d//2+1+start
            return (mvar-x, P([det(x)*comb(d,start)*(-1)**(d-start)]))
        mid = (start+stop)//2
        a,b = tree(start,mid)
        c,g = tree(mid,stop)
        return a*c,b*c+a*g
    scaled = tree(0,d+1)[1]
    D = scaled//factorial(d)
    assert D and D*factorial(d)==scaled and D(-17)==det(-17)
    return D


def roots(D):
    """Test all integers through a strict Taylor shift, with exact fallback."""
    assert D
    b = 32
    while b<=512:
        T = D(mvar+b)
        if all(c>0 for c in T) or all(c<0 for c in T):
            return {t for t in range(15,b) if not D(t)}
        b *= 2
    return {int(v) for v,_ in D.roots() if v>=15}


def test(row):
    e,i,j,method,h,deg,maxdeg,expected = row
    if method=="pure":
        D = sum(low(e,i))
        z = roots(D)
        maxfactor = 0
    else:
        r = e*i+j*mvar
        A = matrix(e,mvar,r)
        if h:
            A = products(A,e,e*mvar-e-mvar-r,h)
        A = [[x if isinstance(x,P) else P([x]) for x in line] for line in A]
        # Select the prescribed rows using exact rank at 211.
        data = fmpz_mat([[v(211) for v in line] for line in A])
        R, _, rank = data.transpose().rref()
        assert rank==len(A[0])
        B = [A[next(k for k,v in enumerate(line) if v)] for line in R.tolist()]
        factors = []
        for step in range(2):
            other = []
            for line in B:
                g = P([])
                for v in line:
                    g = g.gcd(v)
                factors.append(g)
                other.append([v//g for v in line])
                assert all(g*u==v for u,v in zip(other[-1],line))
            B = list(zip(*other))
        D = interpolate(B)
        maxfactor = max(v.degree() for v in factors)
        z = roots(D)
        for v in factors:
            z |= roots(v)
    assert (D.degree(),maxfactor,sorted(z))==(deg,maxdeg,expected), (row,D.degree(),maxfactor,z)
    assert all(gcd(e,t)!=1 or (e-j-2)*t<=(i+1)*e for t in z)
    return (e,i,j)


def entries():
    out = []
    lines = (root/'results'/'fixed187.log').read_text().splitlines()[1:-2]
    for line in lines:
        e,i,j,method,h,d,g,*z = line.split()
        out.append((int(e),int(i),int(j),method,int(h),int(d),int(g),list(map(int,z))))
    cases = {(e,a-1,b-1) for e in range(5,15) for a in range(1,15)
             for b in range(1,e-1) if 5<=a*b<=14 and (a>1 or e<=7)}
    assert {x[:3] for x in out}==cases and len(cases)==len(out)==220
    return out


if __name__=='__main__':
    with ProcessPoolExecutor(4) as pool:
        rows = entries()
        futures = [pool.submit(test,row) for row in rows]
        finite()
        for n,(row,task) in enumerate(zip(rows,futures),1):
            assert row[:3]==task.result()
            if n%20==0:
                print(n,"unbounded cases verified",flush=True)
    print("All degrees, maximum factor degrees and integer roots from 15 agree.")
