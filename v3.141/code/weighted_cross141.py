"""Separate checks for the weighted bounds and the staircase counts.

Reconstruct each chart from the modular table. A nonzero residue at the
claimed weight supplies an upper witness. It does not replace the integer
lower-bound test. Only the memory limit is imported from the other scripts.
"""
import limit
from pathlib import Path
from math import comb
import json
from flint import nmod_mat, nmod_poly
p = 998244353
infty = 'inf'
points = (0,1,-1,infty)
# Ordinary order in v3.140, then the target for (1,2) and (2,1).
targets = {(1,1):(12,13,13), (infty,infty):(47,60,58),
           (infty,1):(62,74,67), (1,infty):(61,66,72),
           (infty,-1):(49,66,55), (-1,infty):(48,54,64),
           (infty,0):(5,6,7), (0,infty):(5,7,6),
           (0,1):(2,), (1,0):(1,)}
weights = {ab:list(zip((1,1,2),(1,2,1),ns)) for ab,ns in targets.items()}
weights[0,0] = [(1,1,63), (1,2,88), (2,3,163), (3,4,231), (1,3,92),
                (3,5,254), (4,5,295), (2,5,181), (1,4,93)]
def chart(a, n):
    if a == infty:
        return nmod_mat([[int(n == i+j) for j in range(n+1)] for i in range(n+1)],p)
    return nmod_mat([[comb(j,i)*a**(j-i) % p if j>=i else 0 for j in range(n+1)]
                     for i in range(n+1)],p)
def verify_residues():
    path = Path(__file__).resolve().parents[1]/'data'/'F139.json'
    f = nmod_mat(json.loads(path.read_bytes()),p)
    left = {a:chart(a,322)*f for a in points}
    right = {b:chart(b,326).transpose() for b in points}
    count = 0
    for (a,b),conditions in weights.items():
        g = left[a]*right[b]
        if a == b == 0:
            # In total degree n, replace the polynomial in v/u by its
            # translate evaluated at 1 + w/u. No relevant degree exceeds 100.
            for n in range(101):
                q = nmod_poly([g[n-j,j] for j in range(n+1)],p)
                h = q(nmod_poly([1,1],p))
                for j in range(n+1):
                    g[n-j,j] = h[j]
        for A,B,m in conditions:
            assert (m//min(A,B)) <= 100
            witness = min((A*i+B*j,i,j,int(g[i,j])) for i in range(m//A+1)
                          for j in range((m-A*i)//B+1) if g[i,j])
            assert witness[0] == m
            count += 1
    print('Ordinary and weighted modular witnesses:',count)
    assert count == 35

def minimal(conditions):
    def ok(i,j):
        return i>=0 and j>=0 and all(A*i+B*j >= m for A,B,m in conditions)
    return [(i,j) for i in range(101) for j in range(101)
            if ok(i,j) and not ok(i-1,j) and not ok(i,j-1)]

def outside(generators):
    x = min(i for i,j in generators if not j)
    y = min(j for i,j in generators if not i)
    forbidden = set()
    for i,j in generators:
        forbidden.update((k,l) for k in range(i,x) for l in range(j,y))
    return {(i,j) for i in range(x) for j in range(y)} - forbidden

def verify_count():
    jets = dict.fromkeys(points,0)
    total = dict.fromkeys(points,0)
    for (a,b),first in weights.items():
        if a == b == 0:
            second = [(A,B,m-B) for A,B,m in first]
        elif a == b:
            m,n,k = targets[a,b]
            second = [(1,1,m-1), (1,2,min(n,k)-1), (2,1,min(n,k)-1)]
        else:
            second = [(B,A,m) for A,B,m in weights[b,a]]
        M,N = minimal(first),minimal(second)
        product = sorted(set((i+k,j+l) for i,j in M for k,l in N))
        # Remove generators divisible by a lexicographically earlier one.
        minimal_product = []
        for i,j in product:
            if not minimal_product or j < minimal_product[-1][1]:
                minimal_product.append((i,j))
        J = outside(minimal_product)
        jets[b] += 1+max(i+j for i,j in J)
        total[b] += len(J)-len(outside(M))-len(outside(N))
    assert list(jets.values()) == [199,174,130,407]
    assert list(total.values()) == [4730,4075,2660,9055]
    print('Jet exponents:',*jets.values())
    print('Colength bounds:',*total.values())
if __name__ == '__main__':
    verify_residues()
    verify_count()
