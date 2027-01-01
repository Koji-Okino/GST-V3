"""Small M below the uniform threshold. Direct modular upper bounds."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from base import x,gaussian,multiplier,upper,Poly
from strip207 import proposal,legal
from math import comb
def verify(M,H):
    q=(M-4)*H-2*M
    F=(M-1)*(H-1)
    A,rem=divmod(gaussian(M+H,M),sum(x**j for j in range(M+H)))
    assert not rem
    E=multiplier(M,H,2)+x**6*gaussian(H+1,3)
    Q=proposal(H)
    expect=A-multiplier(M,H,3)+x*(E+Q)
    assert Q(1)==H*(H+1)
    L=comb(M+H,M)//(M+H)-M*comb(H+1,3)+H*comb(H+1,2)
    v=upper((M,H,q))
    assert sum(v)==L and expect==x**(F+1-len(v))*Poly(v[::-1])
    assert len(v)==F-15 and v[-1]==1
    print(M,H,q,L,len(v),*v,flush=True)
    return len(v),L
if __name__=='__main__':
    print('M H q L length and C coefficients from weight zero')
    for H in (4,5,6):
        res=[verify(M,H) for M in range(6,4*H+4) if legal(M,H)]
        print('H cases coefficients classes',H,len(res),*map(sum,zip(*res)),flush=True)
