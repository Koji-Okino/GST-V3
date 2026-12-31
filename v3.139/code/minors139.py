"""Reconstruct two order-224 minors by exact finite-field interpolation."""
import limit
from pathlib import Path
from math import comb
import json
import numpy as np
from flint import nmod_mat, nmod_poly, fmpz

DATA = Path(__file__).resolve().parents[1]/'data'
P, N, C = 998244353, 1 << 17, 3
M, L, E = 326, 322, 212
BOUND = (L-E)*L+(M-E)*M
assert fmpz(P).is_prime() and BOUND == 72584 < N
OMEGA = pow(3, (P-1)//N, P)
assert pow(OMEGA,N,P)==1 and pow(OMEGA,N//2,P)==P-1


def change(n):
    # z^n (2+1/z)^j
    return nmod_mat([[comb(j,n-i)*pow(2,j-n+i,P)%P if j>=n-i else 0
                     for j in range(n+1)] for i in range(n+1)],P)


def series(base, n):
    a = [1]
    for _ in range(1,n):
        a.append(a[-1]*base%P)
    return np.asarray(a,dtype=np.int64)


def transform(values, inverse=False):
    """Radix-two transform, one polynomial per row."""
    root = pow(OMEGA,-1,P) if inverse else OMEGA
    rev = np.zeros(N,dtype=np.int64)
    idx = np.arange(N,dtype=np.int64)
    for _ in range(17):
        rev = 2*rev+(idx&1)
        idx >>= 1
    a = np.ascontiguousarray(values[:,rev])
    step=1
    while step<N:
        tmp = a.reshape(-1,2*step)
        left, right=tmp[:,:step],tmp[:,step:]
        w = series(pow(root,N//(2*step),P),step)
        b = right*w % P
        right[:] = (left-b)%P
        left[:] = (left+b)%P
        step*=2
    if inverse:
        a = a*pow(N,-1,P)%P
    return a


def evaluate(table):
    out=np.empty((N,table.shape[0]),dtype=np.uint32)
    width=table.shape[1]
    scale=series(C,width)
    for i in range(0,len(table),16):
        part=table[i:i+16]
        work=np.zeros((len(part),N),dtype=np.int64)
        work[:,:width]=part*scale%P
        out[:,i:i+len(part)]=transform(work).T
    return out


def minors(x,y):
    a=nmod_poly(x.tolist(),P)
    b=nmod_poly(y.tolist(),P)
    assert a.degree()==M
    m=M
    v=1
    for n in range(L,E,-1):
        assert b.degree()==n
        assert ((m-E)*(n-E))%2==0
        v=v*pow(int(b[n]),m-n+1,P)%P
        a,b=b,a%b
        m=n
    assert b.degree()==E and m==E+1
    return v*int(b[0])%P,v*int(b[E])%P


def main():
    raw=json.loads((DATA/'F139.json').read_bytes())
    mat=change(L)*nmod_mat(raw,P)*change(M).transpose()
    t=np.asarray([list(map(int,row)) for row in mat.tolist()],dtype=np.int64)
    assert t.shape==(L+1,M+1)
    b=evaluate(t)
    a=evaluate(t.T)
    print('Transformed coefficient grid',N,'points over F_'+str(P),flush=True)
    h=np.array([minors(x,y) for x,y in zip(a,b,strict=True)],dtype=np.int64).T
    assert h.shape==(2,N)
    coeff=transform(h,True)*series(pow(C,-1,P),N)%P
    assert not np.any(coeff[:,BOUND+1:])
    data=coeff[:,:BOUND+1].tolist()
    assert data==json.loads((DATA/'minors139.json').read_bytes())
    f,g=[nmod_poly(z,P) for z in data]
    assert f.degree()==g.degree()==BOUND and f.gcd(g)==1
    print('Every remainder degree checked down to',E)
    print('Minor degrees',f.degree(),g.degree(),'leading residues',int(f[BOUND]),int(g[BOUND]))
    print('All',2*(BOUND+1),'coefficients agree. Monic gcd 1.')


if __name__=='__main__':
    main()
