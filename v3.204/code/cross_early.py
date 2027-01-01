"""Alternative check of (25)-(27). Same minors, no interpolation or factoring.

Use the explicit two-root power sum, exact symbolic elimination, and
Sylvester matrices over Z[c]. After removing a list of inadmissible
linear factors, a finite-field test excludes all other rational roots.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))

from functools import reduce
from math import comb, gcd, prod, isqrt

from flint import fmpz_mpoly_ctx, fmpz_poly
from sympy.utilities.iterables import partitions

R = fmpz_mpoly_ctx.get(("c", "d"))
c,d = R.gens()


def rows(k,n,r):
    a,b,x = fmpz_mpoly_ctx.get(("c","d","x")).gens()
    U = -a*x-b
    D = 3*U if r == 3 else 2*x**0
    N = U**r+a*x**r+b

    def moment(j):
        # D^floor(j/2) times P_j. Expand -j [t^j] log(1-Ut+(N/D)t^2).
        h = j//2
        return (a*x**j+b)*D**h + sum(
            (j*comb(j-i,i)//(j-i))*U**(j-2*i)*(-N)**i*D**(h-i)
            for i in range(h+1))

    P = {j:moment(j) for j in range(2,k+1) if j != r}
    parts = sorted(tuple(sorted(j for j,m in p.items() for _ in range(m)))
                   for p in partitions(k) if 1 not in p and r not in p)
    for part in parts:
        power = k//2-sum(j//2 for j in part)
        row = (D**power*prod(P[j] for j in part)).to_dict()
        yield [R.from_dict({(s,t):v for (s,t,i),v in row.items() if i==l})
               for l in range(n)]


def cancel(num,den):
    # Cancel factors before multiplying. All polynomial divisions are exact.
    factors = num.copy()
    for z in den:
        for i,x in enumerate(factors):
            h = z.gcd(x)
            factors[i],z = x/h,z/h
            if z.is_one():
                break
        assert z in (1,-1)
        factors[0] *= z
    return prod(factors)


def minors(A):
    # Every minor consists of the first n-1 rows and one final row.
    n = len(A[0])
    common,den = [],[]
    last = [[] for _ in A[n-1:]]
    for i in range(n-1):
        pivot = A[i][i]
        assert pivot
        # An m by m block with the pivot removed has determinant
        # pivot^(m-2) times the previous one before row normalization.
        den.extend([pivot]*(n-i-2))
        for j in range(i+1,len(A)):
            row = [pivot*A[j][l]-A[j][i]*A[i][l] for l in range(i+1,n)]
            g = reduce(lambda p,q:p.gcd(q),row)
            assert g
            (common if j<n-1 else last[j-n+1]).append(g)
            A[j][i+1:] = [t/g for t in row]
    return [cancel(common + v + [w[-1]],den) for v,w in zip(last,A[n-1:],strict=True)]


def strip(f):
    # Remove only explicitly nonvanishing factors. No irreducibility needed.
    assert f
    for p in (c,d,c+d,c-d,2*c,2*d):
        offsets = (range(-3,3) if p in (c,d) else
                   range(-2,3) if p in (c+d,c-d) else (-1,))
        for i in offsets:
            while True:
                q,r = divmod(f,p+i)
                if r:
                    break
                f = q
    return f/f.content()


def sylvester(f,g):
    m,n = int(f.degrees()[1]),int(g.degrees()[1])
    zero = fmpz_poly()
    A = []
    for p,degree,copies in [(f,m,n),(g,n,m)]:
        q = [fmpz_poly([p[i,j] for i in range(int(p.degrees()[0])+1)])
             for j in reversed(range(degree+1))]
        for t in range(copies):
            A.append([zero]*t + q + [zero]*(copies-1-t))
    # Bareiss with row swaps. Overall sign does not affect the zero set.
    prev = fmpz_poly([1])
    for i in range(len(A)-1):
        j = next(t for t in range(i,len(A)) if A[t][i])
        A[i],A[j] = A[j],A[i]
        for s in range(i+1,len(A)):
            for l in range(i+1,len(A)):
                A[s][l] = (A[s][l]*A[i][i]-A[s][i]*A[i][l])/prev
        prev = A[i][i]
    return A[-1][-1]


def exclude(f,g):
    h = sylvester(f,g)
    assert h
    # Try excluded rational roots. Completeness is proved below.
    count = 0
    roots = [(a,b) for b in range(1,4) for a in range(-5,6) if gcd(a,b)==1]
    for a,b in roots + [(-137,4)]:
        assert a<=0 or b<4
        while True:
            q,r = divmod(h,fmpz_poly([-a,b]))
            if r:
                break
            h = q
            count += 1
    h = h/fmpz_poly([h.content()])
    # A projective rational root would reduce to a projective root
    # modulo every prime. The leading coefficient tests infinity.
    for p in range(2,10000):
        if any(p%i == 0 for i in range(2,isqrt(p)+1)):
            continue
        if h.leading_coefficient()%p and all(h(i)%p for i in range(p)):
            print("Sylvester: removed multiplicity",count,
                  "residual degree",h.degree(),"no projective root mod",p)
            return
    raise AssertionError("No modular exclusion certificate")


def verify(first,second):
    for k,n in enumerate((1,1,1,2,2,3,4,5,6,8,9,10,15),3):
        A = list(rows(k,n,3 if k==15 else 2))
        selected = A[:11]+A[12:17] if k==15 else A[:n+int(k==14)]
        det = minors(selected)
        if k==15:
            for z,h in zip(det,(first,second),strict=True):
                assert z.degrees() == (105,211) and z.to_dict()==h.to_dict()
                print("Weight 15 coefficients agree, bidegree",z.degrees(),"terms",len(z))
        rest = [strip(z) for z in det]
        print("Weight",k,"residual degrees",*(z.total_degree() for z in rest),flush=True)
        f = rest[0]
        if 9 <= k <= 11:
            assert f.total_degree()==(2,4,8)[k-9]
            exclude(f,f.compose(d,c))
        elif k==13:
            M = c+d+2
            cubic = c*d*(M-23)+2*M*(M-1)
            assert f in (cubic,-cubic)
        elif k==14:
            assert [z.total_degree() for z in rest] == [10,10]
            exclude(*rest)
        elif k==15:
            shared = f.gcd(rest[1])
            u,v = (z/shared for z in rest)
            assert (shared.total_degree(),u.total_degree(),v.total_degree()) == (7,8,11)
            exclude(shared,shared.compose(d,c))
            exclude(u,v)
        else:
            assert f.is_constant()
    print("All 15 minors and six eliminations verified")


if __name__ == "__main__":
    early = run_path(str(Path(__file__).resolve().with_name("early204.py")))
    verify(*early["last_minors"]())
