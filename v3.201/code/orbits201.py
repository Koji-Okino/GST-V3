"""Enumerate cyclic orbits and reconstruct minimum representatives modulo H."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from math import comb, gcd

def words(M,H):
    if H == 1:
        yield (M,)
        return
    for a in range(M+1):
        for w in words(M-a,H-1):
            yield (a,)+w

def check(M,H):
    ns = tuple(n for n in range(1,M) if n*H>M)
    counts = {n:[0,0] for n in ns}
    total = 0
    for w in words(M,H):
        if any(w[i:]+w[:i] < w for i in range(1,H)):
            continue
        total += 1
        least = [0]
        for i in range(H-1):
            least.append(least[-1]+M-H*w[i])
        assert least[-1]+M-H*w[-1] == 0
        assert sorted(a%H for a in least)==list(range(H))
        assert all(a+M>=least[(i+1)%H] for i,a in enumerate(least))
        for n in ns:
            q = n*H-M
            ok = all(a+q>=least[i-1] for i,a in enumerate(least))
            t = sum(i>n for i in w)
            assert ok == (t==0)
            counts[n][0] += ok
            counts[n][1] += max(t-1,0)
    assert total*H == comb(M+H-1,M)
    for n,(c,r) in counts.items():
        terms = [(-1)**j*comb(H,j)*comb(M-(n+1)*j+H-1,H-1)
                 for j in range(M//(n+1)+1)]
        assert c*H==sum(terms) and r*H==sum(terms[2:])
    return total,len(ns),sum(1 for n in ns if n*H-M>max(M,H) and n+1<M)

if __name__ == "__main__":
    tests=[check(M,H) for M in range(2,16) for H in range(2,12)
           if gcd(M,H)==1 and M+H<=19]
    print("M,H pairs",len(tests))
    print("orbits, triples, pure triples with p>=1",*(sum(v) for v in zip(*tests)))
