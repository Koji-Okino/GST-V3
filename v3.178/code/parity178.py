"""Recount (25) and (28) by dynamic programming on ten order comparisons.

The geometric allocations and real multisets come from realextra178.py for
all five rows. No order, traversal or variation routines from it are used.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import permutations
from pathlib import Path
from runpy import run_path

code = Path(__file__).resolve().parent
run_path(str(code / 'limit.py'))
source = run_path(str(code / 'realextra178.py'))
labels = '12345'
pairs = [i+j for i in labels for j in labels if i < j]
full = (1 << len(pairs))-1
levels = (-F(17,250), -F(3,50), -F(1,100))


def mask(test):
    return sum(1 << n for n,(i,j) in enumerate(pairs) if test(i,j))


def inside(block):
    return mask(lambda i,j: i in block and j in block)


# A set is uppermost if every comparison with its complement points down.
@cache
def end(state, block):
    high = mask(lambda i,j: i in block and j not in block)
    low = mask(lambda i,j: i not in block and j in block)
    cross = state & (high | low)
    return 1 if cross == high else -1 if cross == low else 0


@cache
def moves(state,u,psi,K):
    out = []
    def add(t,flip,du,dp,side=0):
        out.append((t,state ^ flip,u*du,psi*dp,side))
    add('Z',0,-1,1)
    for i in labels:
        side = end(state,i)
        if not side:
            continue
        rest = inside(labels.replace(i,''))
        if i in K:
            if u > 0 and psi == side:
                add('S'+i,rest,-1,-1,side)
        else:
            for c in 'SRWH':
                add(c+i,0 if c=='W' else rest,1 if c in 'RW' else -1,
                    1 if c=='W' else -1,side)
    if u < 0:
        ends = [p for p in pairs if end(state,p)]
        assert len(ends)==2
        for ab,cd in (ends,ends[::-1]):
            a,b = inside(ab),inside(set(labels)-set(ab))
            for c,flip in zip('BCDXY',(a|b,0,b,a|b,a)):
                add(c+ab,flip,-1,1 if c in 'CD' else -1,end(state,ab))
            add('U'+ab+cd,inside(cd),-1,-1)
        add('L'+''.join(ends),inside(ends[0])|inside(ends[1]),-1,1)
    return out


def value(p):
    return -(p-2)*(2*p-1)/(27*(2*p*p+15*p+42))


def tally(p,w,K,ys):
    weights = dict(zip(list(labels)+pairs,map(int,p),strict=True))
    adj = sum(F(1,2) if t[0]=='L' else F(2,3) for t in w if t[0] in 'LU')
    # The two residual edges have multiplicity two.
    residual = [s for s in pairs if sum(v for t,v in weights.items()
                if len(set(s)&set(t))!=1)==13]
    assert len(residual)==2
    fixed = {'S'+i:value(F(-16-2*sum(i in s for s in residual))
                         +(adj if i=='1' else 0)) for i in K}
    def signs(x):
        assert x not in ys
        return tuple(1 if x>y else -1 for y in ys)
    first = signs(fixed['S1'])
    known = {t:signs(x) for t,x in fixed.items()}
    known.update((t,signs(0 if t[0]=='L' else -F(7,81))) for t in w if t[0] in 'LX')
    counts = Counter(w)
    counts['S1'] -= 1
    # Mixed-radix integer encoding of the remaining multiset.
    stride = {}
    size = 1
    for t,n in counts.items():
        stride[t] = size,n+1
        size *= n+1
    states = Counter()
    # A bit equals one for an inversion. Apply S1 to the initial order.
    # Equal states with identical observation history summaries merge.
    for seq in permutations('2345'):
        start = mask(lambda i,j: i!='1' and seq.index(i)>seq.index(j))
        states[start ^ full,start ^ inside('2345'),-1,1,size-1,True,first,(0,)*len(ys)] += 1
    for _ in range(len(w)-1):
        nxt = Counter()
        for (goal,state,u,psi,left,negative,last,changes),mult in states.items():
            for t,new,nu,np,side in moves(state,u,psi,K):
                if t not in stride:
                    continue
                step,radix = stride[t]
                if not (left//step)%radix:
                    continue
                good = negative and (u>0 or t[0] not in 'SZ')
                seen,nums = last,changes
                if ys:
                    c = t[0]
                    obs = known.get(t)
                    if c=='D':
                        obs = (side*psi,)*len(ys)
                    elif c=='S' and obs is None and u>0 and len(ys)==3:
                        obs = tuple(-side*psi if (y+F(1,87))*side*psi>0 else 0 for y in ys)
                    if obs is not None:
                        # Add one if the incoming sign disagrees with the
                        # previous outgoing sign. Zero denotes missing data.
                        nums = tuple(x+int(bool(a) and a!=b) for x,a,b in zip(changes,obs,last))
                        seen = tuple(-a if c=='D' else a or b for a,b in zip(obs,last))
                nxt[goal,new,nu,np,left-step,good,seen,nums] += mult
        states = nxt
        if not states:
            break
    # Close the circle by comparing the last outgoing sign to S1.
    for (goal,state,u,psi,left,good,last,changes),mult in states.items():
        if state==goal and (u,psi,left)==(1,1,0):
            yield tuple(n+(a!=b) for n,a,b in zip(changes,first,last)),good,mult


def check(idx,p):
    K = ''.join(i for i,k in zip(labels,p) if k=='1')
    ys = levels[:1] if idx==0 else () if idx==1 else levels
    allowed = [set(),set(),{(2,0),(4,0),(4,2)},{(4,0)},{(4,0),(4,2)}][idx]
    counts,rec,hist = Counter(),Counter(),Counter()
    words = set()
    for q in source['allocations'](15,p):
        counts['all'] += 1
        if any(q['S'+i]!=1 for i in K):
            continue
        m = Counter(t[0] for t in q.elements())
        d,x,y,z = (m[s] for s in 'DXYZ')
        for w in source['real_parts'](q):
            if sum(t[0] not in 'RW' for t in w)<2*len(K):
                continue
            assert w not in words
            words.add(w)
            counts['real'] += 1
            r = sum(t[0]=='D' for t in w)
            if not (m['L']+m['U']) and (d,r) in allowed:
                continue
            counts['tested'] += 1
            outcomes = list(tally(p,w,K,ys))
            counts['admit'] += bool(outcomes)
            for values,good,num in outcomes:
                counts['walks'] += num
                if idx==0:
                    hist[d,values[0]] += num
                    assert (values[0]>4)==(values[0]>d)
                level = next((i for i,n in enumerate(values) if n>d),None)
                if level is not None:
                    counts[level] += num
                else:
                    assert good and sum(t[0]=='S' for t in w)==7 and w.count('Z')==z
                    assert not sum(m[t] for t in 'LUCR') and z<=1
                    assert 7-F(5,6)*d-F(7,4)*x-F(4,5)*y>0
                    rec[d,x,y,z] += num
    row = tuple(counts[k] for k in ('all','real','tested','admit','walks',0,1,2))
    print(p,*row,'residues',sorted(rec.items()),flush=True)
    if idx==0:
        assert hist=={(4,4):16,(4,6):400}
        print('Histogram (D, changes)',sorted(hist.items()))
    return row,rec


if __name__=='__main__':
    print('profile all real tested admit walks level1 level2 level3 residues (D,X,Y,Z)')
    expected = [
        ((123,252,252,26,416,400,0,0), {(4,0,0,1):16}),
        ((162,49,49,2,278,0,0,0), {(4,0,0,1):224,(3,0,1,0):54}),
        ((178,4732,859,94,1440,1248,96,0), {(2,1,0,1):24,(3,0,1,0):72}),
        ((705,343,146,4,658,624,4,28), {(4,0,0,1):2}),
        ((182,2252,571,0,0,0,0,0), {}),
    ]
    for idx,p in enumerate(('111132332332422','111223412423331',*source['profiles'])):
        assert check(idx,p)==expected[idx]
