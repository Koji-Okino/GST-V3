"""Enumerate integral profiles. The ten diagonal inequalities suffice to prune."""
from real86 import LABELS, EDGES, POINTS, COEFF, VAL, word
from itertools import combinations_with_replacement, permutations
from collections import Counter

def actions(s):
    for perm in permutations(LABELS):
        if tuple(s[i] for i in perm)==s:
            yield tuple(EDGES.index(tuple(sorted((perm[i],perm[j])))) for i,j in EDGES)

def profiles(n,s):
    e=2*n+1-sum(s)
    masks=[tuple(i for i,x in enumerate(row[5:]) if not x) for row in VAL]
    cap=[n-sum(x for x,y in zip(s,row) if not y) for row in VAL]
    group=tuple(actions(s))
    stats=Counter()
    reps=set()
    def rec(w,rem,room):
        j=len(w)
        if j==10:
            if rem:return
            stats['D']+=1
            if any(sum(w[i] for i in masks[t])>cap[t] for t in range(10,25)):return
            stats['DB']+=1
            if any(sum(w[i] for i in masks[t])>cap[t] for t in range(25,45)):return
            stats['all']+=1
            reps.add(s+min(tuple(w[i] for i in p) for p in group))
            return
        # Each unused pair belongs to exactly four diagonal planes.
        if sum(r for r,H in zip(room,masks) if H[-1]>=j)<4*rem:return
        upper=min([rem]+[r for r,H in zip(room,masks) if j in H])
        for a in range(upper+1):
            rec(w+(a,),rem-a,[r-a if j in H else r for r,H in zip(room,masks)])
    rec((),e,cap[:10])
    return stats,sorted(reps)

def families(n):
    for d in range(1,n-4):
        for comb in combinations_with_replacement(LABELS,d):
            s=tuple(comb.count(i) for i in LABELS)
            if s==tuple(sorted(s,reverse=True)):
                yield s

if __name__=='__main__':
    for n in (7,8):
        for s in families(n):
            stats,R=profiles(n,s)
            print(n,word(s),stats,len(R),flush=True)
            for m in R: print(word(m),flush=True)
