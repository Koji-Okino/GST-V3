"""Direct verification of the supplied homogeneous sums, using integers only."""
from collections import defaultdict
from itertools import combinations, combinations_with_replacement
from functools import lru_cache

LETTERS = 'ABCDEFGHIJKLMNO'
SETS = [(i,) for i in range(5)] + list(combinations(range(5), 2))
V = {s: tuple(int(i in t)-int(4 in t) for i in range(4)) for s,t in zip(LETTERS, SETS)}
MON = list(combinations_with_replacement(range(4), 2))
VAL = {s: tuple(v[i]*v[j] for i,j in MON) for s,v in V.items()}
if not __debug__:
    raise RuntimeError('Enable assertions')


@lru_cache(None)
def tangents(p,w):
    """T_e signs immediately after simple invisible marks in root-free gaps of R_e."""
    t=w.upper()
    n=len(t)
    out={}
    for U in SETS[5:]:
        visible={c for c,T in zip(LETTERS,SETS) if len(set(T)&set(U))==1}
        d=9-sum(int(k) for s,k in zip(LETTERS,p) if s not in visible)
        vals=[(i,(-1)**(c.islower()+(U[1] in SETS[LETTERS.index(c.upper())])))
              for i,c in enumerate(w) if c.upper() in visible]
        if not vals:
            continue
        forced=0
        sg={}
        for (i,a),(j,b) in zip(vals,vals[1:]+[(vals[0][0]+n,-vals[0][1])]):
            if a*(-1)**(j-i-1)!=b:
                forced+=1
            else:
                for k in range(i+1,j):
                    sg[k%n]=a*(-1)**(k-i+(k>=n))
        if forced==d:
            for j,s in sg.items():
                edge=tuple(int(k==U[0])-int(k==U[1]) for k in range(4))
                out[j,edge]=s*(-1)**(j+w[j].islower())
    return out


def check(p,w,degree,terms):
    s=w.upper()
    hidden={k for k,d in zip(LETTERS,p) if int(d)>s.count(k)}
    good={i for i,k in enumerate(s) if k not in hidden}
    assert type(degree) is int and degree in (1,2)
    assert all(type(j) is int for j in good)
    total=defaultdict(int)
    strict=False

    def edge(x,y):
        assert type(x) is type(y) is int and x in good and y in good and x!=y
        return min(x,y)*32+max(x,y)

    def add(x,y,value):
        total[min(x,y)*1024+max(x,y)]+=value

    for term in terms:
        if term[0]=='C':
            _,a,b,c,d,r,m=term
            assert degree==2 and a<b<c<d and type(r) is int and r in (0,1)
            assert type(m) is int and m>0
            add(edge(a,c),edge(b,d),-m)
            if r:
                add(edge(a,d),edge(b,c),m)
            else:
                add(edge(a,b),edge(c,d),m)
            strict=True
            continue
        tag,j,q,mul=term
        assert tag in ('Q','D') and type(j) is int and j in good
        assert len(q)==10 and all(type(x) is int for x in q)
        assert len(mul)==2*(degree-1) and len(s)<32
        extra=edge(*mul) if mul else 0
        val={l:sum(x*y for x,y in zip(q,vec)) for l,vec in VAL.items()}
        assert not any(val[k] for k in hidden|{s[j]})
        v=V[s[j]]
        grad=tuple(sum(x*((i==k)*v[h]+(h==k)*v[i]) for x,(i,h) in zip(q,MON))
                   for k in range(4))
        if tag=='Q':
            assert not any(grad)
        else:
            scale=next(x for x in grad if x)
            assert all(g in (0,scale,-scale) for g in grad)
            direction=tuple(g//scale for g in grad)
            assert scale*tangents(p,w)[j,direction]>0
            strict=True
        for i in good-{j}:
            add(edge(i,j),extra,(-1)**(i+(i>j))*val[s[i]])
    assert max(total.values(),default=0)<=0 and (strict or any(total.values()))
    return sum(v<0 for v in total.values())
