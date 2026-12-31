"""Exact terminal tests by rational solution in the quotient of ZZ[z]."""
from rotation129 import matrix, rows, target, stored
from flint import fmpz_poly as Poly, fmpz_mat, nmod_mat
def expand(L,f):
    c = f.leading_coefficient()
    m = f.degree()
    g = Poly([v*c**(m-i-1) for i,v in enumerate(f.coeffs()[:-1])]+[1])
    t = Poly([0,1])
    rows = L + [goal]
    n = max(p.degree() for row in rows for p in row)
    def cv(p):
        return Poly([v*c**(n-i) for i,v in enumerate(p.coeffs())])%g
    for i,row in enumerate(rows):
        W = list(map(cv,row))
        for j in range(m if i<len(L) else 1):
            yield [int(u[k]) for u in W for k in range(m)]
            W = [(t*u)%g for u in W]

def solve(L,f):
    E = list(expand(L,f))
    p = 1000003
    A = nmod_mat([[v%p for v in row] for row in E[:-1]],p)
    assert (A.nrows(),A.ncols())==(115*f.degree(),91*f.degree())
    def piv(A):
        R,k=A.rref()
        return [next(i for i in range(R.ncols()) if R[j,i]) for j in range(k)]
    I,J = piv(A.transpose()),piv(A)
    B = fmpz_mat([[E[i][j] for i in I] for j in J])
    g = fmpz_mat([[E[-1][j]] for j in J])
    num,den = B.solve(g).numer_denom()
    V = fmpz_mat([E[i] for i in I])
    # This comparison over ZZ covers ALL columns, irrespective of modular rank.
    assert den and num.transpose()*V==fmpz_mat([E[-1]])*den
    return len(I)

goal=rows([target],12)[0]
Z=Poly([0,1])
factors=[Z,2*Z+1,2*Z**2-6*Z+9,12*Z**5-40*Z**4+64*Z**3-44*Z**2+17*Z-4,
         2*Z**2+2*Z+1,2*Z**2-2*Z+1,Z**2+1,
         4*Z**4-4*Z**3+2*Z**2+2*Z+1,4*Z**4-4*Z**3+2*Z**2-2*Z+1,8*Z**2-4*Z+1,Z-1]
powers=[269,1,1,1,2,4,8,11,13,26,49]

def gcd():
    A,B=stored(0),stored(1)
    assert (A.degree(),B.degree())==(1340,1321)
    f=A.gcd(B)
    w=Poly([1])
    for g,n in zip(factors,powers):
        w*=g**n
    assert f.degree()==502 and f==w*f.content()
    print("Primitive gcd of degree 502 verified. The factor z is a unit on the locus.")

if __name__=="__main__":
    M=matrix()
    gcd()
    for i,(g,k) in enumerate(zip(factors[1:],[83,166,415,164,160,158,312,308,168,62]),1):
        assert solve(M,g)==k
        print("Factor",i,"power",powers[i],"selected rows",k,"verified columns",91*g.degree())
