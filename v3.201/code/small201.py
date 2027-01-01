"""Raw integer matrices at every weight through the one-tail socle bound.

Use the original degree-M presentation without changing bases. The two
power series are expanded by multinomials in simultaneous201.direct.
Compare with the alternating expression, including n=1, q<=m, n>=M.
"""
from pathlib import Path
from runpy import run_path
root = Path(__file__).resolve().parent
run_path(str(root/"limit.py"))
from math import gcd, comb
matrix_test = run_path(str(root/"simultaneous201.py"))["direct"]
alt = run_path(str(root/"alternating201.py"))
term, x, G = (alt[key] for key in ("term","x","gaussian"))

def check(M,H,n):
    q = n*H-M
    D = n+1
    P = sum((-1)**j*x**(j*q+j*(j+1)//2)*term(H,M,D,j)
            for j in range(M//D+1))
    C,r = divmod(P,G(H,1))
    assert not r
    a,b = divmod(M,n)
    assert C.degree() == n*a*(H-a)+b*(H-2*a-1)-H+1
    assert C[C.degree()] == 1 and C.degree() <= (M-1)*(H-1)
    assert H*C(1)==sum((-1)**j*comb(H,j)*comb(H-1+M-j*D,H-1)
                       for j in range(M//D+1))
    return matrix_test(M,H,q,(M-1)*(H-1),C)

if __name__ == "__main__":
    stats = [0]*5
    for M in range(2,8):
        for H in range(2,9):
            if gcd(M,H)>1 or (M-1)*(H-1)>32:
                continue
            for n in range(1,M+2):
                q = n*H-M
                if q<=0:
                    continue
                tests=check(M,H,n)
                for i,v in enumerate((1,tests,n==1,q<=max(M,H),n>=M)):
                    stats[i]+=v
    print("triples, weights, n=1, small q, n>=M",*stats)
