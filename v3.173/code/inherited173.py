"""Recompute the v3.172 column from bound171 with the covectors of (18)."""
import limit
from csv import DictReader
from itertools import combinations, permutations
from functools import cache
from collections import Counter
from pathlib import Path

labels=tuple("12345")+tuple(map("".join,combinations("12345",2)))
planes={frozenset(i for i in labels if not sum(h[int(c)-1] for c in i))
        for g in ((1,-1,0,0,0),(1,1,-1,-1,0),(1,-1,-1,-1,2))
        for h in permutations(g)}
assert len(planes)==45
@cache
def containing(a,b):
    return tuple(Z for Z in planes if a in Z and b in Z)
@cache
def line(a,b):
    return frozenset.intersection(*containing(a,b))
assert len({line(a,b) for a,b in combinations(labels,2)})==55

counts=Counter()
def recover(w,O,old):
    H={i for i in w if w[i]>=2}
    M=sorted(H-O)
    assert len(O)==5 and O<=H and len(M) in (2,3,4)
    if len(M)>2:
        if any(w[i]>2 for i in M):
            assert old==1
            return 1
        caps=[]
        for a,b in combinations(M,2):
            L=line(a,b)
            cap=9-sum(w[i] for i in L)
            assert not L&O and 4<=max(sum(w[i] for i in Z-L)
                                      for Z in containing(a,b))<=cap<=5
            caps.append(cap)
        return min(old,2 if min(caps)==4 else 4)
    if old!=12:
        return old
    a,b=M
    L=line(a,b)
    assert not O&L and sum(w[i] for i in L)==4
    through=containing(a,b)
    S={s for Z in through if not Z&O for s in Z-L if w[s]==1}
    assert len(S)>=2
    groups={Z&O for s in S for c in M for Z in containing(s,c)}
    if max(map(len,groups))==3:
        counts["plane"]+=1
        return 10
    assert max(map(len,groups))==2
    assert not frozenset.intersection(*(T for T in groups if len(T)==2))
    forced=set()
    for Z in through:
        if len(Z&O)==2:
            for x in Z-L:
                if w[x]>2*(x in O):
                    forced.update((Z&O)-line(x,a)-line(x,b))
    if len(forced)>=2:
        counts["resultant"]+=1
        return 10
    counts["retained at eleven"]+=1
    return 11

root=Path(__file__).resolve().parents[1]
with (root/"data/five172.tsv").open(encoding="ascii",newline="") as f:
    rows=list(DictReader(f,delimiter="\t"))
changes=Counter()
for row in rows:
    w=dict(zip(labels,map(int,row["profile"]),strict=True))
    O=set(row["observed"].split(","))
    old=int(row["bound171"])
    actual=recover(w,O,old)
    assert actual==int(row["bound172"])
    if actual<old:
        changes[old,actual]+=1
assert len(rows)==5166
assert counts=={"plane":93,"resultant":46,"retained at eleven":58}
assert changes=={(12,10):139,(12,11):58,(4,2):19,(6,4):423}
print("All 5166 bound172 entries recovered from bound171 using 45 covector planes.")
print("639 changes. Of 197 bounds of twelve, 93 + 46 become ten and 58 become eleven.")
