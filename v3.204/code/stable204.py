"""Check the two series against the gap order and the two direct studies."""
from pathlib import Path
from runpy import run_path
BASE = Path(__file__).resolve().parents[1]
run_path(str(BASE / "code/limit.py"))

from functools import cache
from math import gcd, comb

def gap_poset_count(M, H, q):
    """Normalize the minimum to zero. Count upper sets among the gaps."""
    # Every integer >= F belongs to <M,H>. Build <M,H,q> below F.
    F = (M-1)*(H-1)
    reach = [True] + [False]*(F-1)
    for t in range(1,F):
        reach[t] = any(t >= d and reach[t-d] for d in (M,H,q))
    gaps = [t for t in range(F) if not reach[t]]
    up, down = [], []
    for u in gaps:
        up.append(sum(1 << j for j,v in enumerate(gaps) if v >= u and reach[v-u]))
        down.append(sum(1 << j for j,v in enumerate(gaps) if v <= u and reach[u-v]))

    @cache
    def count(mask):
        if not mask:
            return 1
        # Including u forces all successors. Excluding it removes all predecessors.
        bit = mask & -mask
        j = bit.bit_length()-1
        return count(mask & ~up[j]) + count(mask & ~down[j])

    answer = count((1 << len(gaps))-1)
    count.cache_clear()
    return answer, len(gaps)


def cyclic_count(M,H):
    """Use v3.202 (35)-(36) with q=(M-3)H-2M.

    Count lists of H nonnegative entries with sum M and every cyclic
    adjacent sum at most M-3. States retain the last entry and the sum.
    Coprimality makes every orbit under cyclic shift have size H.
    """
    from collections import defaultdict
    assert gcd(M,H)==1
    bound = M-3
    total = 0
    for first in range(bound+1):
        states = {(first,first):1}
        for _ in range(1,H):
            step = defaultdict(int)
            for (last,subtotal),count in states.items():
                for v in range(min(M-subtotal,bound-last)+1):
                    step[v,subtotal+v] += count
            states = step
        total += sum(count for (last,subtotal),count in states.items()
                     if subtotal == M and last+first <= bound)
    answer, rem = divmod(total,H)
    assert rem == 0
    return answer


def vectors():
    nodes = {}
    for line in (BASE / "results/nodes204.log").read_text().splitlines()[1:-1]:
        header, data = line.split(" B ")
        m,h,q,F,B,G,Q = map(int,header.split())
        b, rest = data.split(" G ")
        g, w = rest.split(" Q ")
        vectors = [list(map(int,t.split())) for t in (b,g,w)]
        assert [sum(v) for v in vectors] == [B,G,Q]
        nodes[m,h] = vectors
    laurent = {}
    for line in (BASE / "results/laurent204.log").read_text().splitlines()[1:-1]:
        head, data = line.split(" Q ")
        m,h,*rest = map(int,head.split())
        w, c = data.split(" C ")
        laurent[m,h] = [list(map(int,s.split())) for s in (w,c)]
    assert len(nodes) == 60 and len(laurent) == 5
    return nodes, laurent


def check(m,h):
    F = (m-1)*(h-1)
    q = m*h-2*m-3*h
    L,g = gap_poset_count(m,h,q)
    assert L == cyclic_count(m,h)
    assert L == comb(m+h,m)//(m+h)-m*comb(h,2)+h*h
    assert 2*g == F-(16 if m == 5 else 12)
    A = [1] + [0]*F
    for j in range(1,m):
        for k in range(j+1,F+1):
            A[k] += A[k-j-1]
        for k in range(F,h+j-1,-1):
            A[k] -= A[k-h-j]
    assert A == A[::-1] and sum(A) == comb(m+h,m)//(m+h)
    def rectangle(j,k):
        return max(0,min(j,k//2)-max(0,k-j)+1)
    def mix(k):
        def delta(t):
            return max(t,0)+int(t==0)
        return delta(k)+delta(k-m-h)-max(k-m,0)-max(k-h,0)
    B,G,Q = [],[],[]
    for k in range(F+1):
        b = rectangle(h,k)+rectangle(h,k-m)+sum(rectangle(h-1,k-j) for j in range(3,m))
        e = mix(k-1)+rectangle(h-2,k-5)
        w = sum(int(t<=k<t+h-1)+int(k==t+4) for t in (7,9))
        B.append(b)
        G.append(b-e-w)
        Q.append(w)
    assert min(G)>=0 and sum(Q)==2*h
    C = [i-j for i,j in zip(A,G)][::-1]
    assert min(C)>=0 and sum(C)==L and C[2*g]==1 and not any(C[2*g+1:])
    return C,L,(B,G,Q[1:]+[0])


if __name__ == "__main__":
    nodes, laurent = vectors()
    pairs = {(m,h) for m in range(5,62) for h in range(4,180//(m-1)+2)
             if (m-1)*(h-1)<=180 and gcd(m,h)==1 and m*h-2*m-3*h>max(m,h)}
    print("F<=180",len(pairs))
    pairs.update(nodes)
    total = weights = 0
    for m,h in sorted(pairs):
        C,L,data = check(m,h)
        weights += len(C)
        total += L
        if (m,h) in nodes:
            for v,z in zip(nodes.pop((m,h)),data,strict=True):
                assert z==v+[0]*(len(z)-len(v))
            print(m,h,L,'C',*C)
        if (m,h) in laurent:
            q,c = laurent.pop((m,h))
            assert C==c and data[-1][:len(q)]==q
    assert not nodes and not laurent
    print("Cyclic adjacent-sum counts match the gap recursion",len(pairs))
    print("Pairs, coefficients, stable classes",len(pairs),weights,total)
