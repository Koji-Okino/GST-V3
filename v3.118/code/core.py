"""Projection to three marks, flags and support enumeration for the all-moving word."""
import limit
from collections import Counter
from itertools import combinations, product
from functools import lru_cache
from math import lcm
from sympy import Matrix
from contacts import system, dirs, dotrow, dot, R, planes, res
from local import span, inds, der_rows, eliminate

s = system('112222222')
key, top, labels = s['key'], s['top'], s['labels']
assert (len(key),len(s['eq']),labels)==(41,27,'ABFHIJLNOQZPSWV')
marks = 'GKM'
simple = frozenset('ABQZPSWV')
assert simple==frozenset(y for y in labels if s['cap'][y]==1)
whole = (1<<11)-1
flats = {a for a in range(whole+1) if span(a)==a}
proper = sorted(flats-{0,whole})
flags = [f for r in range(1,4) for f in combinations(proper,r)
         if all(a&b==a for a,b in zip(f,f[1:]))]
assert len(proper)==88 and Counter(map(len,flags))=={1:88,2:392,3:353}

def rows(M):
    """Integral row basis over Q."""
    D,piv=M.rref()
    out=[]
    for i in range(len(piv)):
        r=D.row(i)
        d=lcm(*(v.q for v in r))
        out.append(tuple(int(v*d) for v in r))
    return out

# Unknowns are 41 contacts followed by delta_j = tau_j - tau_1, j=2,...,11.
E=rows(Matrix(s['eq']))
assert len(E)==13
equations=Matrix([tuple(v)+(0,)*10 for v in E]+[
    tuple(top[j]-top[0])+tuple(-int(j==i) for i in range(1,11)) for j in range(1,11)])
assert equations.rank()==23

def project(points):
    """Eliminate contacts at the omitted marks. Keep all ten differences."""
    kept=[i for i,(c,y) in enumerate(key) if c[0] in points]
    omit=[i for i in range(len(key)) if i not in kept]
    left=Matrix.hstack(*equations[:,omit].T.nullspace()).T
    return kept,rows((left*equations)[:,kept+list(range(41,51))])

projections={p:project(p) for p in (*marks,marks)}
assert [len(projections[p][1]) for p in (*marks,marks)]==[8,8,7,23]
for p in marks:
    assert all((c[0]==p)==(j in projections[p][0]) for j,(c,y) in enumerate(key))

def rays(points,flag,pattern=None):
    """Gaps on successive proper flats are nonnegative in the closed cone."""
    kept,eq=projections[points]
    positions=[j for j,k in enumerate(kept) if pattern is None or
               key[k][1] in pattern[points.index(key[k][0][0])]]
    chosen=[kept[j] for j in positions]
    n=len(chosen)+len(flag)
    M=[]
    for r in eq:
        row=tuple(r[j] for j in positions)+tuple(
            sum(v*((b&1)-((b>>i)&1)) for i,v in enumerate(r[len(kept):],1))
            for b in flag)
        if any(row):M.append(row)
    # Here each coordinate is a separate nonnegative variable. The degree
    # restrictions across different marks are applied outside the ray routine.
    data=dict(n=n,z=R([0]*n),key=list(range(n)),caps={},cap={},
              U={j:R(int(i==j) for i in range(n)) for j in range(n)},eq=M)
    D,_,_=dirs(data)
    return chosen,list(D.values())

from collections import defaultdict
from functools import cache
from local import rank, pr
flags=[()]+flags
maxima=[f for f in flags if len(f)==3]
@cache
def unions(p,F):
    ii,V=rays(p,F)
    n=len(ii)
    D={0}
    for v in V:
        m=sum(1<<i for i,x in enumerate(v) if x)
        D|={u|m for u in D}
    out=defaultdict(list)
    for m in sorted(D):
        sub=tuple(F[i] for i in inds(m>>n))
        L=frozenset(key[k][1] for i,k in enumerate(ii) if m>>i&1)
        out[sub].append(L)
    return out
def patterns(p,flag):
    F=next(f for f in maxima if set(flag)<=set(f))
    return unions(p,F)[flag]
@cache
def allows(mask):
    return sum(1<<i for i,flag in enumerate(flags) if all((a|(b&mask)) in flats for a,b in zip((0,)+flag,flag+(whole,))))
def alloptions(p):
    val=[[] for f in flags]
    pats=defaultdict(int)
    for i,f in enumerate(flags):
        for pat in patterns(p,f):pats[pat]|=1<<i
    unions.cache_clear()
    print('mark',p,'patterns',len(pats),flush=True)
    symbols={y:tuple(int(y in pl+r) for pl,r in zip(planes,res)) for y in labels+p}
    for pat,v in pats.items():
        extra=sorted(pat-simple)+[y for y in labels if (p+'1',y) not in s['U']]
        base=[int(p in pl)+sum(y in pl+r for y in pat) for pl,r in zip(planes,res)]
        for u in range(1<<len(extra)):
            e=tuple(extra[j] for j in inds(u))
            levels=[0]*10
            h=base.copy()
            for x in e:
                h=[i+j for i,j in zip(h,symbols[x])]
            for j,k in enumerate(h):levels[k]|=1<<j
            pool=v
            mask=0
            for level in reversed(levels):
                if not level:continue
                mask|=level
                if mask==whole:break
                pool&=allows(mask)
                if not pool:break
            if pool:
                d=frozenset(e)
                for q in inds(pool):val[q].append((pat,d))
    print('mark',p,'options',sum(map(len,val)),flush=True)
    return val
def triples(f,slots):
    order=sorted(range(3),key=lambda i:len(slots[i]))
    i,j,k=order
    result=[None]*3
    ban=[[c,c|b,b] for c,b in slots[k]]
    allk=(1<<len(ban))-1
    masks={ch:[sum((1<<m) for m,w in enumerate(ban) if ch in w[t]) for t in (1,2)] for ch in labels}
    for a,b in slots[i]:
        result[i]=(a,b)
        for c,d in slots[j]:
            if (a&c&simple or d&(a|b) or b&c):continue
            mask=allk
            for y in a|c|b|d:
                mask&=~masks[y][int(y not in simple and y not in b and y not in d and not (y in a and y in c))]
                if not mask:break
            if mask:
                result[j]=(c,d)
                for m in inds(mask):
                    result[k]=slots[k][m]
                    yield tuple(result)

def generate():
    sets=[alloptions(p) for p in marks]
    assert list(map(lambda z:sum(map(len,z)),sets))==[19345,19345,29826]
    data={}
    for ix,f in enumerate(flags):
        tr=list(triples(f,[L[ix] for L in sets]))
        if tr:
            assert len(tr)==len(set(tr))
            data[f]=tr
    assert len(data)==147 and sum(map(len,data.values()))==4588
    return data
