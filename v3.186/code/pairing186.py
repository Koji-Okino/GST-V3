"""Finite checks of (48) over Q, using no moment recursion or prior output."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name('limit.py')))
from math import gcd, comb
from flint import fmpq_mat, fmpq_mpoly_ctx


def check(H, M, p):
    r = p*H
    q = H*M-H-M-r
    assert q > max(H, M) and gcd(H, M) == 1 and p < M
    # Use the coefficients of D(z) as independent generators of weights 1,...,p.
    R = fmpq_mpoly_ctx.get(tuple('d'+str(i) for i in range(1,p+1)))
    one = R.term(1, (0,)*p)
    D = [one, *R.gens()]
    b = [one]
    for n in range(1,H+p+1):
        b.append(sum(((H+M)*i-M*n)*D[i]*b[n-i]
                     for i in range(1,min(n,p)+1))/(M*n))
    # Enumerate monomials and compare all graded quotient dimensions to the
    # complete-intersection series, through p consecutive zero weights.
    def monomials(n, i):
        if i == 0:
            if n == 0:
                yield ()
            return
        for a in range(n//i+1):
            for prefix in monomials(n-i*a,i-1):
                yield prefix+(a,)

    E = [list(monomials(n,p)) for n in range(r+p+1)]
    basis = [[R.term(1,v) for v in row] for row in E]
    dims = list(map(len,E))
    for j in range(H+1,H+p+1):
        for n in range(r+p,j-1,-1):
            dims[n] -= dims[n-j]
    assert dims[r] == 1 and dims[r+1:] == [0]*p and sum(dims) == comb(H+p,p)
    for n, exps in enumerate(E):
        rows = []
        for j in range(H+1,min(H+p,n)+1):
            for A in basis[n-j]:
                coeff = (A*b[j]).to_dict()
                rows.append([coeff.get(v,0) for v in exps])
        if n == r:
            # d_1^r is the first monomial. Move it to the last column
            # before elimination so the top functional can be read off.
            assert exps[0] == (r,) + (0,)*(p-1)
            reduced, rank = fmpq_mat([row[1:]+row[:1] for row in rows]).rref()
            assert rank == len(exps)-1
            for i in range(rank):
                assert reduced[i,i] == 1
            lam = dict(zip(exps,[1]+[-reduced[i,rank] for i in range(rank)]))
        else:
            rank = fmpq_mat(rows).rank() if rows else 0
        assert len(exps)-rank == dims[n]

    def L(P):
        return sum(c*lam[v] for v,c in P.to_dict().items())

    for n in range(r+1):
        gram = fmpq_mat([[lam[tuple(i+j for i,j in zip(a,b))]
                          for b in E[r-n]] for a in E[n]])
        assert gram.rank() == dims[n] == dims[r-n]

    # Recover M_j from the logarithmic derivative of D. Under the derivation
    # h_i -> h_i^(j+1), the same expansion gives Delta_j on each D_i.
    y = [one]
    for k in range(1,r+1):
        y.append(-sum(D[i]*y[k-i] for i in range(1,min(p,k-1)+1))
                 - (k*D[k]/M if k <= p else 0))
    count = 0
    for j in range(1,r+1):
        ward = (H*M+r-j*(H+M))*y[j]+H*M*sum(y[i]*y[j-i] for i in range(1,j))
        deriv = [-M*sum(D[i-k]*y[k+j] for k in range(1,i+1))
                 for i in range(1,min(p,r-j)+1)]
        for A in basis[r-j]:
            assert L(sum(A.derivative(i)*v for i,v in enumerate(deriv))-A*ward) == 0
            count += 1
    print(H, M, p, sum(dims), r+1, count)


if __name__ == '__main__':
    print('H M p dimension pairing-ranks Ward-tests')
    for args in [(5,7,3),(7,6,3),(5,9,4),(8,7,4)]:
        check(*args)
