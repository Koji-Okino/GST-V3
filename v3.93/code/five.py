"""The five-zero obstruction: two marked targets plus one residual root."""
from itertools import combinations, product, permutations
from pathlib import Path
from collections import Counter
LABELS = tuple('12345')+tuple(a+b for a,b in combinations('12345',2))
SPLIT = dict(zip('ABCDEFGHIJKLMNO', LABELS))
CASES = {
    '110002112121223': ((('12','34'),('13','24'),('14','23'),'23'),
                        (('12','34'),('13','24'),('14','23'),'14'))
}

def windows(edge, w, marks, degree, saturated=True):
    a,b = edge
    if degree==0:
        return []
    pts = [(k, (a in t)==w[k].isupper()) for k,t in enumerate(marks)
           if (a in t)!=(b in t)]
    if not pts:
        return None
    n = len(w)
    end = (pts[0][0]+n,not pts[0][1])
    arcs = [tuple(t%n for t in range(i,j))
            for (i,s),(j,u) in zip(pts,pts[1:]+[end])
            if (s != u) ^ bool((j-i-1)%2)]
    return arcs if not saturated or len(arcs)==degree else None

def events(marks,Q,T,B,c):
    # B has two endpoints b. The selected residual root of C contributes c.
    # Order c either way if it can share a gap with b.
    for x,y,z in product(*B,c):
        for order in permutations(((x,'b'),(y,'b'),(z,'c'))):
            s = ''.join(('Q' if e in Q else 'T' if e in T else '')
                        + ''.join(v for j,v in order if j==k)
                        for k,e in enumerate(marks))
            for j,v in enumerate(s):
                if v=='b':
                    r = s[j:]+s[:j]
                    if set(r[1:r.index('b',1)]) <= {'Q'}:
                        yield r

def same_sheet(s):
    assert s.count('T')==2 and s.count('c')==1 and s.count('b')==2
    return len({s[:i].count('Q')%2 for i,ch in enumerate(s) if ch in 'Tc'})==1

def witness(p,w):
    marks = tuple(SPLIT[x.upper()] for x in w)
    d = dict(zip(LABELS,map(int,p)))
    q = {a+b:9-sum(n for t,n in d.items() if (a in t)==(b in t))
         for a,b in combinations('12345',2)}
    for i,(P,Q,T,e) in enumerate(CASES.get(p,()),1):
        assert e in T
        assert {f for R in (P,Q,T) for f in R}=={a+b for a,b in combinations(sorted(''.join(P)),2)}
        assert all(len(set(''.join(R)))==4 for R in (P,Q,T))
        assert [sum(d[f] for f in R) for R in (P,Q,T)]==[4,3,2]
        assert [sum(q[f] for f in R) for R in (P,Q,T)]==[0,2,4]
        if any(f in marks for f in P) or sum(marks.count(f) for f in T)!=2:
            continue
        x,y,roots = (windows(f,w,marks,q[f],f!=e) for f in (*Q,e))
        if x is None or y is None or roots is None:
            continue
        assert len(x+y)==2
        for k,c in enumerate(roots,1):
            lists = sorted(set(events(marks,Q,T,x+y,c)))
            if lists and all(map(same_sheet,lists)):
                return i,k,lists
    return None

def check(words):
    if not __debug__:
        raise RuntimeError('Enable assertions.')
    selected = {}
    tally = Counter()
    coverage = Counter()
    for n,(p,w) in enumerate(words,1):
        proof = witness(p,w)
        if proof:
            i,k,lists = proof
            selected[n] = proof
            tally[p,i,k]+=1
            coverage.update(lists)
    print('Five-zero tests by profile, case and residual root:', sorted(tally.items()))
    print('Excluded:',len(selected),'event lists:',sum(coverage.values()),'distinct:',len(coverage))
    return selected

if __name__=='__main__':
    path = Path(__file__).resolve().parents[1]/'data'/'survivors.txt'
    check([tuple(row.split()) for row in path.read_text().splitlines()])
