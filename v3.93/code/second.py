"""A second check of the Vieta sums in gap coordinates, using integers only."""
from itertools import combinations, permutations
from math import lcm
from functools import lru_cache
from collections import Counter

alphabet = 'ABCDEFGHIJKLMNO'
parts = tuple('12345') + tuple(map(''.join, combinations('12345',2)))
def slot(c):
    return ord(c.upper()) - 65

def require(b):
    if not b:
        raise ValueError("Invalid root-sum witness")

def check(p,w,r,terms):
    n = len(w)
    require(type(r) is int and 0 <= r < n)
    mult = [int(x) for x in p]
    labels = [slot(c) for c in w]
    require(all((k-labels.count(i)) in (0,2) for i,k in enumerate(mult)))
    require(all(type(t[0]) is int and t[0]>0 for t in terms))
    require(all(len(t)==2 for t in terms))
    directions = []
    gaps = [0]*(n-2)
    for wt,t in terms:
        if type(t) is int:
            require(0 <= t < n)
            k=(t-r-1)%n
            require(0 <= k < n-2)
            gaps[k] -= wt
            continue
        v,s = t
        require(len(v)==5 and sum(v)==0 and all(type(a) is int for a in v))
        require(type(s) is int and s in (1,-1))
        f = v + [a+b for a,b in combinations(v,2)]
        u = f[labels[r]]
        require(u)
        directions.append((wt*s,f,u))
    scale = lcm(*(abs(u) for _,_,u in directions))
    gaps = [scale*x for x in gaps]
    strict = any(gaps)
    sigma = [0]*5
    unmarked = [0]*15
    offset = 0
    for ws,f,u in directions:
        h = ws*scale
        for i in range(5):
            sigma[i] += (h//u)*f[i]
        deg=9
        loc=Counter()
        for i in range(15):
            if f[i]==0:
                deg -= mult[i]
                if mult[i] > labels.count(i):
                    unmarked[i] -= h
        # Start in the archived chart. Correct the end sign once on closing.
        visible=[]
        for i,k in enumerate(labels):
            if f[k]:
                visible.append((i, (f[k]<0) ^ w[i].islower()))
            else:
                loc[i] -= h
        lost = 0
        for (a,t),(b,l) in zip(visible,visible[1:]+[(visible[0][0]+n,not visible[0][1])]):
            if (b-a-1+t+l)%2:
                end = (b if h>0 else a)%n
                require(end!=r)
                loc[end] -= h
                lost += 1
        require(deg == lost)
        strict |= lost>0
        # t_{r+k} = origin + sum of all earlier positive gaps.
        for i,val in loc.items():
            pos=(i-r-1)%n
            require(pos<n-1)
            offset += val
            for j in range(pos):
                gaps[j] += val
    require(strict and not any(sigma+unmarked+gaps+[offset]))
    return True

@lru_cache(None)
def permutations_of(p):
    ans=[]
    for s in permutations('12345'):
        a=[''.join(sorted(s[int(t)-1] for t in g)) for g in parts]
        j=[parts.index(g) for g in a]
        if ''.join(p[i] for i in j)==p:
            ans.append(''.join(alphabet[i] for i in j))
    return ans

def images(p,w):
    out=set()
    for tr in permutations_of(p):
        s=''.join(tr[slot(c)] if c.isupper() else tr[slot(c)].lower() for c in w)
        start=s.upper().index('A')
        for d in (1,-1):
            chars=[]
            for i in range(len(s)):
                q,k=divmod(start+i*d,len(s))
                chars.append(s[k].swapcase() if q%2 else s[k])
            v=''.join(chars)
            out.add(v if v[0]=='A' else v.swapcase())
    return out

def all_sums(rows,records):
    ans={}
    for i,p,w,targets,r,terms in records:
        require(type(i) is int and all(type(k) is int for k in targets))
        require(1<=i<=len(rows) and tuple(rows[i-1])==(p,w))
        check(p,w,r,terms)
        group=images(p,w)
        exact=[k for k,(pp,ww) in enumerate(rows,1) if p==pp and ww in group]
        require(exact==targets and i in exact and not set(exact)&ans.keys())
        ans.update({k:i for k in exact})
    return ans
