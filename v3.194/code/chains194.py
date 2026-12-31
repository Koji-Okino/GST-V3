"""Exact checks on sorted equalities, two successive steps and the length bound."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from collections import Counter, defaultdict
from itertools import combinations, product
from math import gcd

if not __debug__:
    raise RuntimeError("Assertions required")


def brute(x, y, N):
    # Evaluate membership by addition independently of the product formula.
    hit = bytearray(N*N+1)
    hit[0] = 1
    for q in range(1, len(hit)):
        hit[q] = (q >= x and hit[q-x]) or (q >= y and hit[q-y])
    best = {}
    for A in range(1, y):
        for B in range(1, x):
            q = x*y - A*x - B*y
            if q < 1:
                break
            if hit[q]:
                continue
            if q not in best or A*B < best[q][0]:
                best[q] = (A*B, [(A, B)])
            elif A*B == best[q][0]:
                best[q][1].append((A, B))
    for q in range(1, N*N+1):
        assert (q in best) == (not hit[q] and q % gcd(x, y) == 0)
    assert all(len(pairs) == 1 for k, pairs in best.values())
    return hit, {q: pairs[0] for q, (k, pairs) in best.items()}


def rule(x, y, X, Y, q):
    """Only used on proper enlargements for a common gap with finite minimum."""
    s = 1 + q//y
    A, rem = divmod(s*y-q, x)
    if rem:
        return None
    assert 0 < A*x < y and s < x//gcd(x, y)
    if (X,Y) == (x, y-x) and A >= x-s and A > s:
        return 'S'
    if A <= x-s and x > 2*s:
        if x == 2*X and y == Y:
            return 'H'
        if y % 2 == 0 and [X,Y] == sorted((x, y//2)):
            v = y//2
            g = gcd(x,v)
            assert 2*s < x//g
            if g > 1 and x//g == 2*s+1 and A*x > v:
                return 'excluded'
            return 'D'
    return None


def check(N):
    pairs = list(combinations(range(2,N+1),2))
    tabs = {p: brute(*p,N) for p in pairs}
    cnt = Counter()
    for x,y in pairs:
        hit, best = tabs[x,y]
        cnt['unique'] += len(best)
        for A in range(1,(y-1)//x+1):
            for s in range(1,x+1):
                q = s*y-A*x
                assert (not hit[q]) == (s < x//gcd(x,y))
                if not hit[q]:
                    assert best[q] == (A,x-s)
                cnt['source'] += 1
                if y%2 == 0:
                    v = y//2
                    if x == v:
                        assert q%x == 0
                        continue
                    hit2, best2 = tabs[tuple(sorted((x,v)))]
                    g = gcd(x,v)
                    assert (not hit2[q]) == (2*s < x//g)
                    if not hit2[q]:
                        C,D = best2[q]
                        failed = A*(x-2*s) > C*D
                        assert failed == (g>1 and x//g==2*s+1 and A*x>v)
                        cnt['D comparisons'] += 1

    adj = defaultdict(list)
    sharp = []
    for (x,y),(X,Y) in product(pairs, repeat=2):
        hit, old = tabs[x,y]
        hit2, new = tabs[X,Y]
        if not (hit2[x] and hit2[y]) or (hit[X] and hit[Y]):
            continue
        cnt['inclusions'] += 1
        for q,(A,B) in old.items():
            if hit2[q]:
                continue
            C,D = new[q]
            s,t = 1+q//y, min(A,B)
            delta = A*B-C*D
            assert X<=x and Y<=y and delta>=s*t
            tag = rule(x,y,X,Y,q)
            assert (delta==s*t) == (tag in ('S','H','D'))
            cnt['finite'] += 1
            adj[x,y,q].append((X,Y,s,t,delta,C*D))
            if tag:
                cnt[tag] += 1
            if delta != s*t:
                continue
            assert q == s*y-A*x and 0 < A*x < y and B == x-s
            sharp.append((x,y,X,Y,q,tag,s,t,A))
            if tag=='S':
                assert (C,D)==(A-s,x-s) and (A-s)*X<Y and 1+q//Y==s
            if tag=='H':
                assert (C,D)==(2*A,X-s) and 2*A*X<Y and 1+q//Y==s
            if tag=='D':
                assert (C,D) == ((A,x-2*s) if X==x else (x-2*s,A))
                if A*x<y//2:
                    assert 1+q//Y==2*s and X==x
                else:
                    assert A*x>y//2
                    cnt['D overshoots'] += 1

    # Check immediate sharp successors, even when q is below the old maximum.
    for x,y,X,Y,q,tag,s,t,A in sharp:
        for U,V,S,T,delta,K in adj.get((X,Y,q),()):
            if delta==S*T:
                cnt['sharp pairs'] += 1
                assert tag!='D' or A*x<y//2
    # Count two-step chains once per choice of common lower bound t0.
    # Admissible h exist iff s+t0 < U and s+t0 <= K; the drop is
    # independent of h. Larger h only tighten these two restrictions.
    for (x,y,q), edges in adj.items():
        if q<=y:
            continue
        for X,Y,s,t,d,k in edges:
            for U,V,S,T,delta,K in adj.get((X,Y,q),()):
                for t0 in range(1,min(t,T,U-1-s,K-s)+1):
                    cnt['two steps'] += 1
                    assert min(d,delta)>=s*t0 and d+delta>=2*s*t0+1
                    if min(d,delta)==s*t0:
                        cnt['one tight'] += 1
    assert cnt['finite']==113651
    assert [cnt[k] for k in ('S','H','D','excluded')]==[457,1038,1108,47]
    print("Generator bound",N)
    for key in sorted(cnt):
        print(key,cnt[key])


def sharp_families():
    examples = steps = 0
    for h,t,extra,r in product(range(2,17), range(1,9), (0,1,4), (1,2,3,5,8,13,21,34,55)):
        s = max(2,h,t) + extra
        x = s+t
        a = (h+t-1)//t
        y0 = x*(a+r*s)+1
        q = (s-1)*y0+1
        assert q>y0
        for j in range(r+1):
            y = y0-j*x
            assert y>x>h and gcd(x,y)==1 and 1+q//y==s
            # Least nonnegative y-coefficient in a representation modulo x.
            u = (q*pow(y,-1,x))%x
            assert u*y>q
            A,B = (u*y-q)//x, x-u
            assert (A,B)==(a+(r-j)*s,t)
            if j==0:
                start = A*B
            else:
                assert prev-A*B==s*t
                steps += 1
            if j<r:
                assert min(A,B)==t and rule(x,y,x,y-x,q)=='S'
            prev = A*B
        assert h<=prev<h+t and (start-h)//(s*t)==r
        examples += 1
    print("Sharp families",examples,"steps",steps)


if __name__ == '__main__':
    check(32)
    sharp_families()
