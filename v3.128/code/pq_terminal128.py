"""Exact rational row combinations for all ten p=q exceptions."""
from pq128 import matrix, goal, factors, coefficients, cols, Poly, fmpz_mat
from flint import nmod_mat

def expand(L,f):
    c = f.leading_coefficient()
    m = f.degree()
    g = Poly([v*c**(m-i-1) for i,v in enumerate(f.coeffs()[:-1])]+[1])
    t = Poly([0,1])
    d = coefficients(goal)
    rows = L+[[d.get(k,Poly()) for k in cols]]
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
    assert (A.nrows(),A.ncols())==(172*f.degree(),190*f.degree())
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

if __name__=='__main__':
    L=matrix()
    for i,(f,n) in enumerate(zip(factors,[169,167,160,160,169,169,288,338,680,1352])):
        assert solve(L,f)==n
        print('Factor',i+1,'selected rows',n,'all',190*f.degree(),'columns verified over Q.',flush=True)
