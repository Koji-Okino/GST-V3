"""Balanced determinants in the exceptional-node rank theorem. python-flint 0.9.
Symbolic identities in Z[R,I,c], where I denotes i. Further checks use integers and rationals.
"""
from math import prod, gcd
from pathlib import Path
from runpy import run_path

policy = Path(__file__).resolve().with_name("limit.py")
run_path(str(policy))

if not __debug__:
    raise RuntimeError("Assertions are required")
from flint import fmpz_mpoly_ctx

ctx = fmpz_mpoly_ctx.get(("R","I","c"))
R, I, c = ctx.gens()


def matrix(p, parity):
    d = 2*p - 2 + parity
    L = 2*R + d - 1
    def weight(j):
        return (prod(R+t+c-p+1 for t in range(j)) *
                prod(R+t-c for t in range(j,d)))
    def entry(j, m):
        x = R+j
        g = x**m if m<p-1 else x**p + (I-c*L+(p-1)*c-p*(p-1)//2)*x**(p-1)
        return weight(j)*(R+d-j+I)*g
    return [[entry(j,m)+entry(d-j,m) for j in range(p)] for m in range(p)]


def determinant(matrix):
    # Direct cofactor expansion. Only p <= 5 here.
    if len(matrix) == 1:
        return matrix[0][0]
    return sum((-1)**j * t * determinant([r[:j]+r[j+1:] for r in matrix[1:]])
               for j,t in enumerate(matrix[0]))


def leading(f):
    deg = f.degrees()[2]
    return sum(val * R**r * I**i for (r,i,h),val in f.to_dict().items() if h==deg)


def residual_tests(p, parity, expected):
    # If H divides the leading coefficient, exhaust the admissible cutoffs.
    # Scale W by H^d and the top polynomial by H. All entries are integers.
    from flint import fmpq, fmpq_mat
    counts = [0,0]
    d = 2*p-2+parity
    for h in range(3,expected+1):
        if expected%h or (h-p-parity)%2:
            continue
        r = (h-p-parity+2)//2
        if r<2:
            continue
        top = r+d
        cuts = [range(2*top,(h*(top-1)-1)//2+1),
                range(2*top-1,(h+top+p-3)+1)]
        for mode,values in enumerate(cuts):
            for M in values:
                i = M-top if mode==0 else top-1
                if gcd(h,M)>1 or h*(M-i-1)<=2*M:
                    continue
                n = h+2*i+p
                assert mode==0 or n>M+i+1
                assert 2*i+2*r+d==n and i>=1
                L = n-2*i-1
                w = [prod((r+t-p+1)*h+M for t in range(j)) *
                     prod((r+t)*h-M for t in range(j,d)) for j in range(d+1)]
                alpha = h*(i-p*(p-1)//2)+M*(p-1-L)
                def term(j,m):
                    x = r+j
                    g = x**m if m<p-1 else x**(p-1)*(x*h+alpha)
                    return w[j]*(r+d-j+i)*g
                rows = [[term(j,m)+term(d-j,m) for j in range(p)] for m in range(p)]
                assert determinant(rows)!=0,(p,parity,h,M,i)
                # Cross-check using the original rational product coordinates.
                # The common normalization of all X is immaterial.
                cc = fmpq(M,h)
                X = {top: fmpq(1)}
                for x in range(top-1,r-1,-1):
                    X[x] = X[x+1]*(x-cc)/(x+cc)
                def lifted(t,x):
                    if t==0:
                        return X[x]*(1/(cc*L)-fmpq(1,i+x))
                    if t==1:
                        return X[x]*(1/(cc+x-1)-fmpq(1,i+x))
                    return X[x]/prod(cc+x-j for j in range(1,t+1))
                A = fmpq_mat([[lifted(t,x)+lifted(t,L+1-x) for x in range(r,r+p)]
                              for t in range(p)])
                assert A.det()!=0
                counts[mode]+=1
    return counts


def check(p, parity):
    det = determinant(matrix(p,parity))
    assert det
    coef, factors = det.factor()
    assert coef * prod(a**b for a,b in factors) == det
    allowed = ([R+j for j in range(p)] + [R+I+p-1] +
               [2*R+j for j in range(2*p)] + [c-j for j in range(p)] +
               [2*c-1-2*j for j in range(p)] +
               [R+c-j for j in range(1,p)] +
               [R-c+j for j in range(2*p)])
    if p==1 and parity==0:
        assert det == 2*(R+I)*(R+I-c*(2*R-1))
        print('p=1 even, central linear factor verified')
        return
    residue = prod(a**b for a,b in factors if a not in allowed and -a not in allowed)
    expected = prod(range(1,2*p-2+2*parity,2))
    assert leading(residue) in (expected,-expected)
    counts = residual_tests(p, parity, expected)
    assert counts == {(4, 1): [1665, 42], (5, 0): [1707, 41]}.get((p, parity), [0, 0])
    print('p',p,'parity',parity,'absolute leading coefficient',expected,'remaining small and large cases',*counts)


if __name__=="__main__":
    for p in range(1,6):
        for parity in (0,1):
            check(p,parity)


def examples():
    from flint import fmpq, fmpq_mat
    # Surviving weights in [1], results/layers191.log.
    cases = {
        (2, 3, 10): [6,7,8],
        (3, 5, 7): [8,9,10,10,11,11,12],
        (4, 7, 8): [10,11,12,12,13,13,14,14,15,16],
        (4, 7, 9): [10,11,12,12,13,13,14,14,14,15,15,16],
        (3, 4, 9): [8,9,10,10,11,12],
        (4, 6, 11): [10,11,12,12,13,13,14,14,14,15,15,16],
        (3, 3, 13): [8,9,10],
        (4, 5, 11): [10,11,12,12,13,13,14,14,15],
    }
    def one(i,H,M):
        assert gcd(H,M)==1 and H*(M-i-1)>2*M
        c = fmpq(M,H)
        u, top = (1, M-i) if M <= 2*i else (2, i+1)
        X = {x: prod(((k-c)/(k+c) for k in range(x,i+1)),start=fmpq(1))
             for x in range(u,top+1)}
        weights = []
        for n in range(2*i+2,max(2*(i+top),M+i+1)+1):
            s = n-H-2*i-1
            L = H+s
            pairs = [(x,L+1-x) for x in X if x<=L+1-x<=top]
            e = int(M > 2*i and n <= M+i+1)
            cols = len(pairs)+e
            if not cols:
                continue
            if s<0:
                weights.extend([n]*cols)
                continue
            # Use the first row, then successive differences.
            def entry(t,x):
                if t==0:
                    return X[x]*(1/(c*L)-fmpq(1,i+x))
                if t==1:
                    return X[x]*(1/(c+x-1)-1/(c*L))
                return X[x]/prod(c+x-k for k in range(1,t+1))
            rows = [[entry(t,x)+entry(t,y) for x,y in pairs]+[int(t==0)]*e
                    for t in range(s+1)]
            rank = fmpq_mat(rows).rank()
            expected = min(s+1,cols)
            if M<=2*i and H==2*(M-i)-1 and n==2*M:
                expected=0
            assert rank==expected,(i,H,M,n,rank,expected)
            weights.extend([n]*(cols-rank))
        return weights
    for args,expected in cases.items():
        assert one(*args)==expected
    print('Agreement with v3.191 on 8 examples and 62 generator weights.')
    total = 0
    for i in range(1,15):
        for M in range(i+2,3*i+4):
            for H in range(3,2*i+4):
                if gcd(H,M)==1 and H*(M-i-1)>2*M:
                    one(i,H,M)
                    total+=1
    assert total == 2422
    print('Rational lifted rows tested on',total,'parameter triples.')


if __name__=="__main__":
    examples()
