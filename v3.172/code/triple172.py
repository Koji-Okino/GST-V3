"""Five quadratic records, three missing heavy splits and the degree-twelve cases."""
import limit
from collections import Counter
from csv import DictReader
from itertools import combinations, permutations
from pathlib import Path

root = Path(__file__).resolve().parents[1]
labels = '1 2 3 4 5 12 13 14 15 23 24 25 34 35 45'.split()

def det(A):
    if len(A) == 1:
        return A[0][0]
    return sum((-1)**j*x*det([r[:j]+r[j+1:] for r in A[1:]])
               for j,x in enumerate(A[0]) if x)

v = {s: tuple(int(i in s)-int('5' in s) for i in '1234') for s in labels}
def spans(S):
    return any(det([tuple(v[s][i] for i in I) for s in S])
               for I in combinations(range(4),len(S)))

def flat(S):
    return frozenset(t for t in labels if not spans((*S,t)))

lines = {e:flat(e) for e in combinations(labels,2)}
planes = {flat(e) for e in combinations(labels,3) if spans(e)}
assert len(set(lines.values()))==55 and len(planes)==45
assert max(map(len,lines.values()))==3

def lower_upper(w,O,ab):
    L=lines[ab]
    assert not L & O
    N=9-sum(w[t] for t in L)
    l=max(sum(w[t] for t in Z-L) for Z in planes if L<=Z)
    assert 4<=l<=N<=5
    return N

def compute():
    small={r.split()[0] for r in (root/'data/minimum163.txt').read_text('ascii').splitlines()}
    assert len(small)==14
    with (root/'data/five171.tsv').open(encoding='ascii',newline='') as f:
        inherited=list(DictReader(f,delimiter='\t'))
    reductions=Counter()
    seen=set()
    total, reduced, minima = Counter(), Counter(), {}
    out=['profile\tobserved\tbound171\tbound172']
    for r in inherited:
        profile=r['profile']
        w=dict(zip(labels,map(int,profile),strict=True))
        H={s for s in w if w[s]>=2}
        assert sum(w.values())==18 and all(sum(w[s] for s in Z)<=9 for Z in planes)
        O=frozenset(r['observed'].split(','))
        assert len(O)==5 and O<=H and (profile,O) not in seen
        seen.add((profile,O))
        old=int(r['bound'])
        new=old
        if len(H)>=8:
            C=sorted(H-O,key=labels.index)
            assert 3<=len(C)<=4
            N=min(lower_upper(w,O,p) for p in combinations(C,2))
            if any(w[s]!=2 for s in C):
                assert old==1
            else:
                new=min(old,2 if N==4 else 4)
        if old==12:
            assert len(H)==7
            a,b=sorted(H-O,key=labels.index)
            L=lines[(a,b)]
            assert w[a]==w[b]==2 and not L&O and sum(w[t] for t in L)==4
            sub=[Z for Z in planes if L<=Z]
            assert max(sum(w[t] for t in Z-L) for Z in sub)>=4
            assert all(len(Z&H)<=4 for Z in planes)
            S={s for Z in sub if not Z&O for s in Z-L if w[s]==1}
            assert len(S)>=2
            rmax=max(len(W&O) for W in planes for s in S
                     if s in W and (a in W or b in W))
            assert rmax in (2,3)
            new=10 if rmax==3 else 11
            if rmax==3:
                reductions['plane']+=1
            if rmax==2:
                pairs=[W&O for W in planes if len(W&O)==2 and W&S and W&{a,b}]
                assert pairs and not set.intersection(*(set(p) for p in pairs))
                forced={i for Z in sub if len(Z&O)==2
                        for x in Z-L if w[x]>2*int(x in O)
                        for i in Z&O if spans((a,x,i)) and spans((b,x,i))}
                if len(forced)>=2:
                    new=10
                    reductions["resultant"]+=1
        if new<old:
            reduced[(len(H),old,new)]+=1
        if profile in small:
            minima[(profile,tuple(sorted(O)))]=new
        out.append(f"{profile}\t{r['observed']}\t{old}\t{new}")
        total[(len(H),new)]+=1
    assert len(seen)==5166 and len(minima)==784
    assert len(set(k[0] for k in seen))==196
    assert reductions=={'plane':93,'resultant':46}
    print('New bounds of ten',sorted(reductions.items()))
    print('Improvements (heavy, old, new)',sorted(reduced.items()))
    print('Bounds',1,2,4,6,8,10,11)
    for h in (7,8,9):
        print(h,*(total[h,k] for k in (1,2,4,6,8,10,11)))
    print('Total',*(sum(total[h,k] for h in (7,8,9)) for k in (1,2,4,6,8,10,11)))
    print('Minimum',sorted(Counter(minima.values()).items()))
    unknown(minima)
    return '\n'.join(out)+'\n'

def unknown(minima):
    group=[dict(zip('12345',p)) for p in permutations('12345')]
    def move(p,s):
        return ''.join(sorted(p[i] for i in s))
    def move_set(p,O):
        return tuple(sorted(move(p,s) for s in O))
    b={}
    for (profile,O),cost in minima.items():
        for p in group:
            w={move(p,s):d for s,d in zip(labels,profile,strict=True)}
            key=(''.join(w[s] for s in labels),move_set(p,O))
            b[key]=min(cost,b.get(key,cost))
    sums=Counter()
    for (profile,O),cost in b.items():
        sums[O]+=cost
    reps={}
    for obs in combinations(labels[5:],5):
        rep=min(move_set(p,obs) for p in group)
        assert sums[obs]==sums[rep]
        assert sum(all(move(p,s)==s for s in obs) for p in group)==1
        reps[rep]=sums[rep]
    print('Unknown profile')
    for O,c in sorted(reps.items()):
        print(','.join(O),c)
    print('Unknown assignment',sum(sums.values()))

if __name__=='__main__':
    assert compute().encode('ascii')==(root/'results/five172.tsv').read_bytes()
