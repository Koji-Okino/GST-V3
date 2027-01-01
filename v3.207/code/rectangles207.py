"""Finite tests of the rectangle sum beyond p=3. No extrapolation."""
from pathlib import Path
from math import gcd, comb
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from base import Poly, x, gaussian, multiplier, upper

def proposal(p, H):
    return (x**(2*p+2)+x**(2*p+4))*sum(
        x**(4*r)*gaussian(H+p-3-r, p-1-r) for r in range(p))

def verify(p, M, H):
    q = (M-p-1)*H-2*M
    assert q > max(M,H) and gcd(M,H) == 1 and M > 2*p
    F = (M-1)*(H-1)
    L = comb(M+H,M)//(M+H)-M*comb(H+p-2,p)+H*comb(H+p-2,p-1)
    v = upper((M,H,q))
    assert sum(v) == L
    A, rem = divmod(gaussian(M+H,M), sum(x**j for j in range(M+H)))
    assert not rem
    rev = x**(F+1-len(v))*Poly(v[::-1])
    E = multiplier(M,H,p-1)+x**(2*p)*gaussian(H+p-2,p)
    Q = proposal(p,H)
    assert rev == A-multiplier(M,H,p)+x*(E+Q)
    assert Q(1) == 2*comb(H+p-2,p-1)
    print(p,M,H,q,L,len(v),Q(1),*list(Q),flush=True)
    return L,len(v),Q.degree()+1

if __name__ == '__main__':
    print('p M H q L length dimQ and Q coefficients from zero')
    for p in range(4,9):
        cases = []
        for H in range(4,9):
            for M in range(2*p+1,51):
                if gcd(M,H) != 1 or (M-p-1)*H-2*M <= max(M,H):
                    continue
                L = comb(M+H,M)//(M+H)-M*comb(H+p-2,p)+H*comb(H+p-2,p-1)
                if L <= 1600:
                    cases.append(verify(p,M,H))
                break
        print('p cases classes C terms Q terms',p,len(cases),*map(sum,zip(*cases)))
