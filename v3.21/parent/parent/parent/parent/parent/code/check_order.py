"""Recover sampled one-record indices from their labels.

The counter below enumerates components with individual capacity checks.
For ordinary records, splits are then ordered by the C++ state priorities.
For exceptional records we reproduce the component order and rank the high
suffixes at the leaves. This is a check of selection, not a cover ranker.
"""
import sys
from random import Random
from functools import cache
from math import prod
from base import X, ids, bits, cells, indexes, required
from select_cover import pick, solve, w, exceptional

def check(j, q, samples, expected):
    future = [[] for _ in range(7)]
    adj = [[0]*45 for _ in range(7)]
    for k in sorted(required(j)):
        mask = bits(cells[k])
        beta = (len(cells[k])-1).bit_length()
        for u in cells[k]:
            adj[beta][u] |= mask ^ (1 << u)
        for d in range(1,beta+1):
            future[d].append((mask, 1 << (beta-d)))
    priority = {}
    for d in range(1,7):
        def score(u):
            return sum(32//n for m,n in future[d] if (m >> u) & 1)
        priority[d] = sorted(range(45), key=score, reverse=True)

    def branches(s,d):
        # BFS from the smallest unvisited state. The final BFS layer
        # lies on the right in the first orientation used in low.py.
        todo = s
        parts = []
        while todo:
            wave = todo & -todo
            sides = [0,0]
            side = 0
            while wave:
                sides[side] |= wave
                todo &= ~wave
                neighbours = 0
                for i in indexes(wave):
                    neighbours |= adj[d][i]
                if neighbours & sides[side]:
                    return
                wave = neighbours & todo
                side ^= 1
            parts.append((sides[side], sides[1-side]))
        checks = [(m & s,n) for m,n in future[d] if (m&s).bit_count()>n]
        checks.sort(key=lambda item:item[1])
        def visit(i,left,right):
            for m,n in checks:
                if (m & left).bit_count()>n or (m & right).bit_count()>n:
                    return
            if i==len(parts):
                yield left,right
            else:
                a,b = parts[i]
                yield from visit(i+1,left|a,right|b)
                yield from visit(i+1,left|b,right|a)
        yield from visit(1,*parts[0])

    @cache
    def count(s,d):
        k = s.bit_count()
        if not s:
            return 1
        if d==7:
            return prod(q-i for i in range(k))
        if k==1:
            return q << (7-d)
        return 2*sum(count(a,d+1)*count(b,d+1) for a,b in branches(s,d))

    def rank(s,d,labels):
        if not s:
            return 0
        if d==7:
            used = []
            pos = 0
            for i in indexes(s):
                v = labels[i] >> 6
                assert 0<=v<q and v not in used
                pos = pos*(q-len(used)) + v-sum(x<v for x in used)
                used.append(v)
            return pos
        right = bits(i for i in indexes(s) if (labels[i]>>(d-1))&1)
        left = s ^ right
        if j!=20 and d==6:
            # Final ordinary split uses the smallest state first.
            assert s.bit_count()<=2 and right.bit_count()<=1 and left.bit_count()<=1
            return int(bool(right & (s & -s)))
        skip = 0
        if j==20:
            # Exceptional order alternates a split and its reflection.
            for a,b in branches(s,d):
                length = count(a,d+1)*count(b,d+1)
                if a==left:
                    break
                skip += length
                if b==left:
                    break
                skip += length
            else:
                raise AssertionError('Exceptional split not found')
        else:
            # Compare each split with the observed one at the first
            # state where the two bit assignments differ.
            found = False
            for a,b in branches(s,d):
                length = count(a,d+1)*count(b,d+1)
                for other in (a,b):
                    diff = right ^ other
                    if not diff:
                        found = True
                    else:
                        first = next(i for i in priority[d] if diff & (1<<i))
                        if right & (1<<first):
                            skip += length
            assert found
        return skip + rank(left,d+1,labels)*count(right,d+1) + rank(right,d+1,labels)

    assert count(X,1)==expected, j
    for pos,labels in samples:
        assert len(labels)==len(set(labels))==45
        assert all(0<=v<64*q for v in labels)
        got = rank(X,1,labels)
        assert pos==got, (j,q,pos,got)
    count.cache_clear()

def main():
    rng = Random(25107710)
    def probes(n):
        return [0,rng.randrange(1,n-1),n-1]
    for q in (2,4,8):
        n = exceptional(q)
        check(20,q,[(u,solve(20,(q,u))) for u in probes(n)],n)
        print('PASS 3 exceptional ranks including suffixes, q =',q,flush=True)
    positions = {j:probes(w[j]) for j in ids}
    rows = [pick(sys.argv[1],[(j,positions[j][k]) for j in ids]) for k in range(3)]
    for j in ids:
        check(j,1,[(positions[j][k],rows[k][j]) for k in range(3)],w[j])
    print('PASS',3*len(ids),'ordinary ranks across',len(ids),'violation sets')

if __name__=='__main__':
    main()
