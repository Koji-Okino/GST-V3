"""Integer checks for the layer counts, Koszul signs and sufficient bounds.

This checks dimension arithmetic. A dimension cap is only an upper bound
on a layer rank. The attainment assertions require the proofs in the paper.
All test intervals are inclusive except the right end of a threshold gap.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from collections import Counter
from functools import cache
from itertools import accumulate
from math import gcd

MAX_M = 36
MAX_H = 15
K = 2*MAX_M + 5
LOSS = {(0,-1), (1,0), (1,1), (0,-2)}


def admissible(p, H, M):
    return (p >= 2 and M > 2*p and gcd(M,H) == 1
            and (M-p-1)*H - 2*M > max(M,H))


@cache
def gaussian(h, r):
    """Rectangle partitions by removal of one part of size h."""
    if h == 0 or r == 0:
        return (1,) + (0,)*K
    a, b = gaussian(h-1,r), gaussian(h,r-1)
    return a[:h] + tuple(a[j]+b[j-h] for j in range(h,K+1))


def at(v, j):
    return v[j] if j >= 0 else 0


def counts(H):
    # Raw monomials sorted by length. Independently, grid monomials
    # sorted by floor(d_3/2)+sum_{i>=4} d_i, using 2a+3b, b=0,1.
    raw = [[0]*(K+1) for _ in range(K//2+1)]
    cap = [[0]*(K+1) for _ in raw]
    raw[0][0] = 1
    cap[0] = [int(k != 1) for k in range(K+1)]
    for table, parts in ((raw, range(2,H+1)), (cap, [6]+list(range(4,H+1)))):
        for i in parts:
            for s in range(1,len(table)):
                for w in range(i,K+1):
                    table[s][w] += table[s-1][w-i]
    ring = list(map(sum, zip(*raw)))
    assert ring == list(map(sum, zip(*cap)))
    return [list(accumulate(v)) for v in raw], cap, ring


def sizes(H, M, ring):
    # Compute S in two ways. First divide the Gaussian polynomial times
    # 1-x by 1-x^(M+H) to recover A. Then multiply the Hilbert series of
    # the polynomial ring by the full signed complete-intersection product.
    g = gaussian(H,M)
    A = []
    for k in range(K+1):
        A.append(g[k]-at(g,k-1)+at(A,k-M-H))
    signed = ring[:]
    for i in range(1,H):
        for k in range(K,M+i-1,-1):
            signed[k] -= signed[k-M-i]
    assert A == signed
    return [a-b for a,b in zip(ring,A)]


def short_rows(p, H, M):
    # B^circ from the two rectangle differences, without layer counts.
    a, b, c = (gaussian(H,r) for r in (p,p-1,p-2))
    return list(accumulate(at(a,j)-at(b,j-1)-at(b,j-H+1)+at(c,j-H)
                           for j in range(-M-1,K-M)))


def near(H, s, t, u, ns, es, cap):
    # After removing twos, the residual partition bounds are t and t-H+3.
    # The cap counts unpaired threes, pairs of threes and parts 4,...,H.
    # In the tiny residual weights u<=4 only one possible partition uses
    # more than s >= 3 counted parts: four increments of one at s=3.
    assert s >= 3 and 0 <= t <= 3 and u <= 4
    assert ns == (1,2,4,7)[t]
    assert es == ((1,2)[t-H+3] if t-H+3 >= 0 else 0)
    caps = {5:(1,1,3,4,7), 6:(1,1,4,5,11), 7:(1,1,4,6,12), 8:(1,1,4,6,13)}
    assert cap == (0 if u<0 else caps[min(H,8)][u]-int(u==4 and s==3))


def thresholds():
    print("p H v210 uniform refined first_uniform first_refined added_uniform added_refined")
    for p,H in ((3,15),(4,11),(5,9),(10,12),(100,10),(1000,100)):
        B = max(H,6)
        old = min(p*(B-2)-3,(11*p*B+16)//17+2)
        uniform = p*B//2
        refined = uniform-int(p*B%4==0)
        assert uniform <= old and 2*(uniform-1)+4 < p*B+3 <= 2*uniform+4
        for M in range(refined-2,uniform+2):
            assert (M >= refined) == (2*M+5 >= p*B+3 if M%2 else 2*M+4 >= p*B+3)
        first, added = [], []
        for new in (uniform, refined):
            first.append(next(M for M in range(new,new+H+1) if admissible(p,H,M)))
            added.append(sum(admissible(p,H,M) for M in range(new,old)))
            # Solve both strict inequalities on M and count by residue.
            lo = max(new, 2*p+1, (p+1)*H//(H-3)+1, (p+2)*H//(H-2)+1)
            residue = [r for r in range(H) if gcd(r,H)==1]
            assert first[-1] == min(lo+(r-lo)%H for r in residue)
            assert added[-1] == sum(max(0,(old-1-r)//H-(lo-1-r)//H) for r in residue)
        print(p,H,old,uniform,refined,*first,*added)


def check():
    layers, losses, totals = Counter(), Counter(), Counter()
    odd = Counter()
    for H in range(5,MAX_H+1):
        N, cap, ring = counts(H)
        for M in range(5,MAX_M+1):
            ps = [p for p in range(2,(M+1)//2) if admissible(p,H,M)]
            if not ps:
                continue
            totals["pairs_H_M"] += 1
            totals["triples"] += len(ps)
            S = sizes(H,M,ring)
            short = {p:short_rows(p,H,M) for p in ps}
            for k in range(2*M+6):
                T = k-M-1
                # Only single and pair terms can occur at these weights.
                assert k < 3*M+6
                singles = sum(at(ring,k-M-i) for i in range(1,H))
                pairs = sum(at(ring,k-2*M-i-j)
                            for i in range(1,H) for j in range(i+1,H))
                assert S[k] == singles-pairs
                assert pairs == {3:1,4:1,5:3}.get(k-2*M,0)
                net, projected = [], []
                for s in range(T//2+1):
                    ns = N[s][T]
                    es = at(N[s-1],T-H+1) if s else 0
                    r = ns-es
                    assert r >= 0
                    net.append(r)
                    projected.append(min(r,cap[s][k]))
                    if k <= 2*M+4+M%2:
                        t, u = T-2*s, k-4*s
                        if 2*s < M:
                            assert projected[s] == r
                        else:
                            assert 0 <= 2*s-M <= 3+M%2-t
                            assert u == t+1-(2*s-M)
                            near(H,s,t,u,ns,es,cap[s][k])
                            if k <= 2*M+4:
                                assert r-projected[s] == int((t,u) in LOSS)
                                layers[t,u] += 1
                                losses[t,u] += r-projected[s]
                            else:
                                assert M%2 and k == 2*M+5
                                if (t,u) == (3,3):
                                    assert r == min(H,7) and projected[s] == r-1
                                else:
                                    assert (t,u,r,projected[s]) == (1,-1,2,0)
                                odd[t,u,r,projected[s]] += 1
                assert sum(net) == singles
                if k == 2*M+5 and M%2 == 0:
                    if H >= 7:
                        a = M//2
                        assert (net[a+1],cap[a+1][k]) == (4,1)
                        assert (net[a+2],cap[a+2][k]) == (1,0)
                        assert sum(net)-sum(projected) >= 4 > pairs
                        assert sum(projected) < S[k]
                        for p in ps:
                            assert sum(projected[p+1:]) < S[k]-short[p][k]
                        totals["even_next_pairs_H_M"] += 1
                        totals["even_next_triples"] += len(ps)
                    continue
                assert sum(projected) == S[k]
                if k <= 2*M+4:
                    totals["uniform_weights_H_M_k"] += 1
                    totals["uniform_layers_H_M_k_s"] += len(net)
                    totals["uniform_weights_p_H_M_k"] += len(ps)
                else:
                    totals["odd_extra_pairs_H_M"] += 1
                    totals["odd_extra_triples"] += len(ps)
                    totals["odd_extra_layers_H_M_k_s"] += len(net)
                totals["distinct_weights_H_M_k"] += 1
                totals["nonempty_layers_H_M_k_s"] += len(net)
                for p in ps:
                    assert sum(net[:p+1]) == short[p][k]
                    assert sum(projected[p+1:]) == S[k]-short[p][k]
                    B = max(H,6)
                    assert (M >= p*B//2) == (p*B+3 <= 2*M+4)
                    assert (M >= p*B//2-int(p*B%4==0)) == (2*M+1+M%2 >= p*B)
                    totals["weights_p_H_M_k"] += 1
    assert set(layers) == {(t,t+1-d) for d in range(4) for t in range(4-d)}
    assert {z for z in losses if losses[z]} == LOSS
    assert sum(losses.values()) == 2*totals["pairs_H_M"]
    print("5 <= H <=",MAX_H,"5 <= M <=",MAX_M,"2 <= p < M/2")
    print("Through 2M+4: t u nonempty_layers_H_M_k_s total_loss_from_caps")
    for z in sorted(layers):
        print(*z,layers[z],losses[z])
    assert sum(odd.values()) == 2*totals["odd_extra_pairs_H_M"]
    assert sum((z[2]-z[3])*v for z,v in odd.items()) == 3*totals["odd_extra_pairs_H_M"]
    print("Odd M at 2M+5: t u N_minus_E capped_rank_bound cases_H_M")
    for z in sorted(odd):
        print(*z,odd[z])
    for key in sorted(totals):
        print(key,totals[key])
    print("Koszul pair counts at 2M+3, 2M+4, 2M+5:",1,1,3)
    print("At 2M+5 for even M and H >= 7 the two cap losses are 3 and 1.")


if __name__ == "__main__":
    check()
    thresholds()
