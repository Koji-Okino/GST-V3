"""Check inversion and (36)-(38) using integer polynomials only.

The symmetric inputs come from pair134. After that step all coefficients
are treated as univariate polynomials in d. In particular the resultant
test in this script does not use the prime from (35).
"""
from contextlib import redirect_stdout
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "code"))
import pair134 as p
from flint import fmpz_poly as Z


def inversion():
    # In the localization pull back z,R,t,w to 1/z,1/R,w,t.
    # Multiply explicitly by z^i R^j to avoid any denominators.
    def flip(A, i, j):
        return p.ring.from_dict({
            (i-int(e), j-int(f), int(h), int(g)): a
            for (e,f,g,h),a in A.terms()
        })
    for A,B,i,j in (
        (p.P,p.Q,0,1), (p.Q,p.P,0,1), (p.D,p.D,0,2),
        (p.U,p.V,1,2), (p.V,p.U,1,2), (p.a,p.b,1,2), (p.b,p.a,1,2),
        (p.F,p.G,2,4), (p.G,p.F,2,4), (p.H,-p.H,2,3), (p.L,p.L,2,2)
    ):
        assert flip(A,i,j)==B
    print("Eleven reciprocal identities over Z verified.")


def cofactor(E, D, K):
    # Ascending coefficients of the scaled polynomial in r.
    a=[Z() for _ in range(54)]
    for (i,j,h,k),c in E.terms():
        assert i==j==0
        a[int(h)][int(k)]=c*3**(53-int(h))
    # Divide in Z[d][r] first. Only then reduce each coefficient modulo D.
    b=[Z() for _ in range(53)]
    b[-1]=a[-1]
    for i in range(51,-1,-1):
        b[i]=a[i+1]+K*b[i+1]
    assert not ((a[0]+K*b[0])%D)
    b=[v%D for v in b]
    assert b[-1] and all(v.degree()<D.degree() for v in b)
    for k in range(54):
        product=(b[k-1] if k else Z())-(K*b[k] if k<53 else Z())
        assert not ((a[k]-product)%D)
    return b


def check(A,C):
    d=Z([0,1])
    cases=(
        (d-4,Z([12])),(d-3,Z([12])),(d*d-d+1,3*(d+1)),
        (d**5-9*d**4+18*d**3+42*d**2-162*d+106,Z([464,-578,26,85,-16]))
    )
    for i,(D,K) in enumerate(cases,1):
        phi27=(2-d)*(K**3-27*d*K-12*K*K+216*d+36*K)-54*(d+4)+36*K
        assert not ((K*K-36*d,K-3*d-3,K-3*d-3,phi27)[i-1]%D)
        first,second=(cofactor(E,D,K) for E in (A,C))
        # Both input r-degrees are 52. A determinant term has 104 factors.
        bound=104*(D.degree()-1)
        def value(x):
            f,g=[Z([v(x) for v in col]) for col in (first,second)]
            assert f.degree()==g.degree()==52
            return f.resultant(g)
        V=p.interpolate([value(x) for x in range(7,8+bound)])
        assert V.degree()==bound and V(-11)==value(-11)
        assert V.gcd(D)==Z([1])
        print("Group", i, "degree", D.degree(), "exact resultant degree",
              V.degree(), "gcd 1, both exact remainders zero.",flush=True)


if __name__=="__main__":
    inversion()
    with redirect_stdout(sys.stderr):
        A,_,C=p.symmetric_equations()
    check(A,C)
