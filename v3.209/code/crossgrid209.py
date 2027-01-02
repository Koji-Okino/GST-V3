"""Recompute unscaled rows over Q and check the discrepancy using (5)-(6).

Use logarithmic differentiation to build the power coefficients, exact
rational row reduction and a separate extraction of (30). For M < 2p
we use boundary209's quotient algorithm solely for an upper bound on
the top degree. All reflected coefficients used below must vanish even
over the finite field. These are finite checks of (24).
"""
from functools import cache
from math import gcd
from pathlib import Path
from runpy import run_path
from flint import fmpq, fmpq_mat, fmpz_poly

base = Path(__file__).resolve().parents[1]
run_path(str(base/"code/limit.py"))
simultaneous = run_path(str(base/"code/boundary209.py"))["simultaneous"]
x = fmpz_poly([0, 1])


@cache
def mons(k, h):
    """Descend through parts h,...,2. Each tuple is a monomial."""
    if not k:
        return ((),)
    return tuple((i,)+m for i in range(2, min(k,h)+1) for m in mons(k-i,i))


@cache
def rect(h, j):
    # Exact quotient of the two products in the definition of G.
    num = den = x**0
    for i in range(1,j+1):
        num *= 1-x**(h+i)
        den *= 1-x**i
    q,r = divmod(num,den)
    assert not r
    return q


def rank(rows):
    return fmpq_mat(rows).rref()[1] if rows else 0


def grid(p,H,M,kmax):
    q = (M-p-1)*H-2*M
    assert gcd(H,M)==1 and q>max(M,H)
    F = (M-1)*(H-1)
    g = [{():fmpq(1)}]
    for k in range(1,kmax+1):
        g.append({})
        for j in range(2,min(H,k)+1):
            for a,v in g[k-j].items():
                b = tuple(sorted((*a,j),reverse=True))
                g[k][b] = g[k].get(b,0)+v*fmpq((H+M)*j-H*k,H*k)

    # Formula (30), including all pair and higher terms.
    numerator = x**0
    for j in range(1,H):
        numerator *= 1-x**(M+j)
    P = x**0
    for j in range(2,H+1):
        P *= sum(x**t for t in range(0,kmax+1,j))
    series = (1-numerator)*P
    A,rem = divmod((1-x)*rect(M,H),1-x**(M+H))
    assert not rem
    def B(r):
        return (1+x**M)*rect(H,r)+sum(x**j for j in range(r+1,M))*rect(H-1,r)
    W = B(p)-x*(B(p-1)+x**(2*p)*rect(H-2,p))
    D = (x**(2*p+2)+x**(2*p+4))*sum(x**(4*j)*rect(H-2,p-1-j) for j in range(p))
    if M<2*p:
        C = simultaneous((M,H,q))
        # By the modular upper bound, C_{F-k}=0 throughout the tested range.
        assert F-kmax>=len(C)
        print("Reflected zero range",p,H,M,q,len(C)-1,F-kmax,F)
    else:
        assert (p,H,M)==(4,9,8)
        # For this boundary case the length squeeze of Theorem 5 applies.
        C = list(map(int,(base/'results/boundary209.log').read_text(
            encoding='ascii').splitlines()[10].split()[1:]))
        assert sum(C)==313
    G = A-fmpz_poly(C[::-1])*x**(F+1-len(C))
    diff = W-G-x*D
    for k in range(kmax+1):
        if k==1:
            assert G[k]==diff[k]==0
            continue
        mon = mons(k,H)
        index = {a:i for i,a in enumerate(mon)}
        y,z,s = [],[],[]
        for t in range(k+1):
            for a in mons(t,H):
                if len(a)>p and k-t<=M:
                    continue
                row = [0]*len(mon)
                for b,v in g[k-t].items():
                    row[index[tuple(sorted(a+b,reverse=True))]] = v
                if k-t>M:
                    s.append(row)
                if len(a)<=p:
                    y.append(row)
                    if k-t>M:
                        z.append(row)
        Y,S,Z,U = map(rank,(y,s,z,y+s))
        i = Y+S-U
        b = (sum(len(a)<=p for t in range(k-M) for a in mons(t,H))
             -sum(len(a)<p for t in range(k-M-H+1) for a in mons(t,H)))
        assert S==series[k] and Y==sum(a.count(3)//2+sum(j>=4 for j in a)<=p for a in mon)
        assert Y-i==G[k] and i-b==diff[k] and Z<=min(i,b)
        if (p,H,M,k)==(4,9,8,21):
            assert (Y,S,Z,U,i,b)==(109,65,63,110,64,63)
        print(p,H,M,k,len(mon),Y,S,Z,U,i,b,i-b,i-Z,Y-i)


if __name__=='__main__':
    print("p H M k P Y S Z sum intersection cutoff finite_delta one_tail_delta G")
    for args in [(4,9,8,21),(4,15,7,22),(5,10,9,24),(6,9,11,26)]:
        grid(*args)
