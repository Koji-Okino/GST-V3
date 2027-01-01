"""Count residue minima and enumerate nonincreasing gap profiles from scratch."""
from pathlib import Path
from runpy import run_path
from math import gcd, comb
from itertools import accumulate
run_path(str(Path(__file__).with_name("limit.py")))

def stable(M, H, q):
    # With least representative w_i of i mod H and w_0=0, stability
    # under d is exactly w_{i+d} <= w_i + d (indices taken modulo H).
    # Use d=M first: the coprime cycle visits every residue exactly once.
    w = [0] * H
    def visit(i):
        j = (i + M) % H
        if j == 0:
            return int(all(w[(r+q) % H] <= w[r]+q for r in range(H)))
        total = 0
        for w[j] in range(j, w[i]+M+1, H):
            total += visit(j)
        return total
    return visit(0)

def count():
    print("p M H q residue_count")
    for p in range(3,9):
        cases = total = 0
        for H in range(4, 7 if p == 3 else 9):
            M = 2*p
            while True:
                M += 1
                if p == 3 and M >= 4*H+4:
                    break
                q = (M-p-1)*H-2*M
                if gcd(M,H) != 1 or q <= max(M,H):
                    continue
                n = stable(M,H,q)
                assert n == comb(M+H,M)//(M+H) - M*comb(H+p-2,p) + H*comb(H+p-2,p-1)
                if p == 3 or n <= 1600:
                    print(p,M,H,q,n)
                    total += n
                    cases += 1
                if p > 3:
                    break
        print("index cases classes",p,cases,total)

def partitions(n, last):
    if n == 0:
        yield ()
    for h in range(min(n,last),0,-1):
        for r in partitions(n-h,h):
            yield (h,)+r

def failures(r):
    # A positive part r_i records a jump r_i+1. From the last element on
    # the tail contains every integer, so only smaller sums need inspection.
    members = list(accumulate((a+1 for a in r), initial=0))
    bad = {}
    for i,d in enumerate(members[:-1]):
        small = {a-d for a in members[i:-1]}
        gaps = set(range(members[-1]-d)) - small
        extra = {a+b for a in small for b in small} & gaps
        if extra:
            bad[i] = (sorted(extra), max(gaps))
    return bad

def profiles():
    print("genus rows / failed tail, new sums, largest gap / in Theorem 1")
    all_cases = covered = 0
    for g in range(1,15):
        for r in partitions(g,g):
            bad = failures(r)
            if not bad or 0 in bad:
                continue
            hit = len(bad)==1 and all(A == [b] for A,b in bad.values())
            all_cases += 1
            covered += int(hit)
            print(g,r,sorted((i,a,b) for i,(a,b) in bad.items()),int(hit))
    print("non-Arf covered outside",all_cases,covered,all_cases-covered)
    assert (all_cases,covered)==(18,10)

if __name__ == "__main__":
    count()
    profiles()
