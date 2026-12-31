"""Incidence certificates for the improvements to five-record recovery."""
import limit
from collections import Counter
from csv import DictReader
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LABELS = "1 2 3 4 5 12 13 14 15 23 24 25 34 35 45".split()
V = {s: tuple(int(i in s)-int('5' in s) for i in '1234') for s in LABELS}

def det(M):
    if len(M) == 1:
        return M[0][0]
    return sum((-1)**j*x*det([r[:j]+r[j+1:] for r in M[1:]])
               for j,x in enumerate(M[0]) if x)

def independent(S):
    return any(det([tuple(V[s][i] for i in I) for s in S])
               for I in combinations(range(4),len(S)))

def flat(S):
    return frozenset(t for t in LABELS if not independent((*S,t)))

LINES = {frozenset(e):flat(e) for e in combinations(LABELS,2)}
PLANES = {flat(e) for e in combinations(LABELS,3) if independent(e)}
assert len(set(LINES.values())) == 55 and len(PLANES) == 45
assert max(map(len,LINES.values())) == 3

def line(a,b):
    return LINES[frozenset((a,b))]

def ordered(S):
    return sorted(S,key=LABELS.index)

def projection(w,O,missing,old):
    a,b = ordered(missing)
    L = line(a,b)
    assert w[a] == w[b] == 2 and L.isdisjoint(O)
    assert sum(w[i] for i in L) == 4
    assert any(independent(T) for T in combinations(O,4))
    sub = [Z for Z in PLANES if L <= Z]
    lower = max(sum(w[i] for i in Z-L) for Z in sub)
    assert 3 <= lower <= 5
    j = {i:w[i]-2*int(i in O) for i in w}
    residual = [(Z,x) for Z in sub for x in Z-L if j[x] > 0]
    assert all(len(Z&O) <= 2 for Z in sub)
    doubles = [(Z,x) for Z,x in residual if len(Z&O) == 2]
    simple = {x for Z,x in residual if not Z&O and w[x] == 1}
    costs = []
    for c in (a,b):
        if not any(line(c,x)&Z&O for Z,x in doubles):
            continue
        assert lower == 5
        for Z,s in residual:
            o = len(Z&O)
            if o >= 2:
                continue
            J = line(c,s)
            assert J <= Z and J&L == {c}
            m = sum(j[i] for i in J-L)
            assert m > 0
            costs.append(max(4,(7-2*o-2*len(J&O))//m))
    if costs and min(costs)<old:
        return min(costs),"line"
    if old <= 8:
        return old,"-"
    # No remaining bound eleven. These fourteen rows have old bound ten.
    assert old == 10 and simple and lower >= 4
    for c in (a,b):
        for s in simple:
            for W in PLANES:
                if not {c,s} <= W or len(W&O) != 3:
                    continue
                other = b if c == a else a
                if any(s in line(i,k) and len(flat((other,s,i))&O) == 2
                       for i,k in combinations(W&O,2)):
                    return 9,"triple"
    for Z,x in doubles:
        assert all(not line(c,x)&Z&O for c in (a,b))
        for W in PLANES:
            if W&missing and W&simple and len(W&O) == 2 and not W&O&Z:
                return 9,"disjoint"
    raise AssertionError("No applicable certificate")

def compute():
    with (ROOT/'data/five172.tsv').open(encoding='ascii',newline='') as f:
        rows = list(DictReader(f,delimiter='\t'))
    out = ['profile\tobserved\tbound172\tbound173\tmethod']
    seen = set()
    change,total = Counter(),Counter()
    for row in rows:
        profile = row['profile']
        w = dict(zip(LABELS,map(int,profile),strict=True))
        H = {s for s in w if w[s] >= 2}
        O = frozenset(row['observed'].split(','))
        assert len(O) == 5 and O <= H and 7 <= len(H) <= 9
        assert sum(w.values()) == 18 and (profile,O) not in seen
        seen.add((profile,O))
        old = int(row['bound172'])
        assert old in (1,2,4,6,8,10,11)
        new,method = old,"-"
        if old >= 6:
            assert len(H) == 7
            new,method = projection(w,O,H-O,old)
        assert new <= old and new in (1,2,4,5,6,7,8,9)
        total[len(H),new] += 1
        if new != old:
            change[old,new,method] += 1
        out.append(f"{profile}\t{row['observed']}\t{old}\t{new}\t{method}")
    assert len(seen) == 5166 and len({p for p,O in seen}) == 196
    assert change == {(6,4,'line'):626,(6,5,'line'):52,(8,4,'line'):44,
                      (8,5,'line'):359,(10,7,'line'):125,(11,7,'line'):58,
                      (10,9,'triple'):11,(10,9,'disjoint'):3}
    print("Improvements",sum(change.values()))
    for key,count in sorted(change.items()):
        print(*key,count)
    costs = (1,2,4,5,6,7,8,9)
    print("Heavy",*costs)
    for h in (7,8,9):
        print(h,*(total[h,k] for k in costs))
    print("All",*(sum(total[h,k] for h in (7,8,9)) for k in costs))
    return '\n'.join(out)+'\n'

if __name__ == '__main__':
    assert compute().encode('ascii') == (ROOT/'results/five173.tsv').read_bytes()
