"""Untruncated centered ranks. Two marks x,z have relative masses a,c.
The other centered roots have sum U and product y. All partitions use
parts >= 2, in increasing lexicographic order, omitting the selected
moment r. Column j extracts x^j after setting z=1.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))

from flint import fmpz_poly, fmpz_mpoly_ctx, fmpz_mat
from fractions import Fraction

R = fmpz_mpoly_ctx.get(("a", "c"))
a,c = R.gens()


def parts(n, r, m=2):
    if not n:
        yield ()
    for i in range(m,n+1):
        if i!=r:
            for v in parts(n-i,r,i):
                yield (i,)+v


def mul(x,y):
    z = [0]*(len(x)+len(y)-1)
    for i,t in enumerate(x):
        for j,u in enumerate(y):
            z[i+j] += t*u
    return z


def power(x,n):
    out = [1]
    for _ in range(n):
        out = mul(out,x)
    return out


def matrix(k,A,C,r):
    # y = Y/den. B[j] and P[j] are multiplied by den^floor(j/2).
    U = [-C,-A]
    Y = power(U,r)
    Y[0] += C
    Y[-1] += A
    den = [2] if r==2 else [3*v for v in U]
    B,P = [[2],U],[None,None]
    for j in range(2,k+1):
        t = mul(den if j%2==0 else [1],mul(U,B[-1]))
        B.append([x-y for x,y in zip(t,mul(Y,B[-2]),strict=True)])
        e = mul(power(den,j//2),[C]+[0]*(j-1)+[A])
        P.append([x+y for x,y in zip(B[-1],e,strict=True)])
    out = []
    for p in parts(k,r):
        f = power(den,k//2-sum(h//2 for h in p))
        for h in p:
            f = mul(f,P[h])
        out.append(f)
    return out


def minor(k,n,last):
    rows = matrix(k,a,c,2)
    t = [rows[j][:n] for j in [*range(n-1),last]]
    d = 1
    for h in range(n-1):
        for i in range(h+1,n):
            for j in range(h+1,n):
                p = t[i][j]*t[h][h]-t[i][h]*t[h][j]
                t[i][j] = p/d
                assert t[i][j]*d == p
        d = t[h][h]
        assert d
    return t[-1][-1]


def interpolate(start,values):
    # Consecutive integer arguments, Newton differences divided by j!.
    coeffs = []
    denom = 1
    while values:
        t,r = divmod(values[0],denom)
        assert r==0
        coeffs.append(t)
        denom *= len(coeffs)
        values = [x-y for x,y in zip(values[1:],values)]
    p = fmpz_poly()
    for j in range(len(coeffs)-1,-1,-1):
        p = p*fmpz_poly([-start-j,1])+coeffs[j]
    return p


def last_minors():
    # Every term at x^j has degrees in a,c at most j,22-j respectively.
    # Sum these bounds for j=0,...,14 to get 105 and 225.
    fixed = [*range(11),12,13,14]
    x = fmpz_poly([0,1])
    data = [[],[]]
    for A in range(-52,54):
        m = matrix(15,A,x,3)
        rows = [[fmpz_poly(q) for q in m[i][:15]] for i in [*fixed,15,16]]
        ans = [[],[]]
        for C in range(-112,114):
            t = [[q(C) for q in row] for row in rows]
            for j in (0,1):
                ans[j].append(int(fmpz_mat(t[:14]+[t[14+j]]).det()))
        for j in (0,1):
            data[j].append(interpolate(-112,ans[j]))
    for polys in data:
        yield R.from_dict({(i,j):int(h) for j in range(226)
                 for i,h in enumerate(interpolate(-52,[int(p[j]) for p in polys])) if h})


def residual(d):
    # Exclude linear factors that cannot vanish at the allowed degrees.
    assert d
    unit, factors = d.factor()
    check = unit
    out = []
    for f,n in factors:
        check *= f**n
        if f.total_degree()==1:
            assert (f in [a+i for i in range(-3,3)] or
                    f in [c+i for i in range(-3,3)] or
                    f in [a-c+i for i in range(-2,3)] or
                    f in [a+c+i for i in range(-2,3)] or
                    f in [2*a-1,2*c-1]), str(f)
        else:
            out.append(f)
    assert check == d
    return sorted(out,key=lambda f:f.total_degree())


def separate(f,g):
    # A common zero forces a rational root a=M/H of the resultant.
    res = f.resultant(g,1)
    assert res
    unit, factors = res.factor()
    check = unit
    for t,n in factors:
        check *= t**n
        if t.total_degree()==1:
            root = Fraction(-int(t(0,0)),int(t(1,0)-t(0,0)))
            assert root<=0 or root.denominator<4, root
    assert check == res
    return sorted(t.total_degree() for t,n in factors)


def main():
    for k,n in enumerate((1,1,1,2,2,3,4,5,6,8,9,10),3):
        rest = residual(minor(k,n,n-1))
        if k in (9,10,11):
            f, = rest
            print("Swap",k,separate(f,f.compose(c,a)))
        elif k==13:
            f, = rest
            M = a+c+2
            assert f==a*c*(M-23)+2*M*(M-1)
            print("Weight 13 remaining factor verified")
        elif k==14:
            f, = rest
            g, = residual(minor(k,n,n))
            print("Change row",k,separate(f,g))
        else:
            assert not rest
        print("Weight",k,"rank at least",n,"modulo p2",flush=True)
    d,e = last_minors()
    f,g = residual(d)
    print("Swap",15,separate(f,f.compose(c,a)))
    v,w = residual(e)
    assert v==f
    print("Change row",15,separate(g,w))
    print("Weight 15 rank at least 15 modulo p3")
    run_path(str(Path(__file__).resolve().with_name("cross_early.py")))["verify"](d,e)


if __name__=="__main__":
    main()
