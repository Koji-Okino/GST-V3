"""Check exact determinant inequalities. No logarithms are computed."""
import limit
from collections import Counter
from itertools import combinations
import json
from pathlib import Path
from moment import orbit

if not __debug__:
    raise RuntimeError('Enable assertions.')
ROOT = Path(__file__).resolve().parents[1]
LET = 'ABCDEFGHIJKLMNO'
S = dict(zip(LET, [(i,) for i in range(5)] + list(combinations(range(5), 2))))

def dist(i, j):
    assert i != j
    return ('d', min(i,j), max(i,j))

def system(profile, word, contrasts):
    """Index the marks first, then the forced roots, starting at zero."""
    n = len(word)
    arcs = [(i,i) for i in range(n)]
    t = word.upper()
    deg = dict(zip(LET, map(int, profile)))
    assert all(deg[c]-t.count(c) in (0,2) for c in LET)
    eq = []
    for q, v in enumerate(contrasts):
        assert len(v)==5 and all(type(x) is int for x in v) and sum(v)==0 and any(v)
        b = {c:sum(v[j] for j in S[c]) for c in LET}
        invisible = [c for c in LET if not b[c] and deg[c]]
        vis = [i for i,c in enumerate(t) if b[c]]
        assert vis
        signs = [b[c] if w.isupper() else -b[c] for c,w in zip(t,word)]
        roots = [i for i,c in enumerate(t) if not b[c]]
        extra = [c for c in invisible if deg[c]-t.count(c)==2]
        # The interval that ends at the first visible mark is inspected first.
        for i,j in zip([vis[-1]]+vis[:-1], vis):
            gap = j-i-1 if i<j else j+n-i-1
            endpoint = signs[j] if i<j else -signs[j]
            if signs[i]*endpoint*(-1)**gap < 0:
                roots.append(len(arcs))
                arcs.append((i,j))
        assert len(roots)+2*len(extra)==9
        for i in vis:
            row = Counter({('scale',q):1, ('mark',i):-1})
            row.update(dist(i,j) for j in roots)
            row.update(('hidden',c,i) for c in extra)
            magnitude = abs(signs[i])
            assert magnitude in (1,2)
            row['one'] -= magnitude-1
            eq.append(row)
    return eq, arcs

def branch_arcs(word,V,arcs,side):
    # The two strict comparisons are proved in the manuscript.
    assert word=="AGNffNkbMii" and side in (-1,1)
    def roots(q,contrast,indices):
        assert V[q]==contrast
        # Check the root numbers against the sign test in contrast order.
        offset=len(system("110002122212122",word,V[:q])[1])
        end=len(system("110002122212122",word,V[:q+1])[1])
        assert list(range(offset,end))==indices
    roots(5,[1,0,0,0,-1],[11,12])
    roots(7,[0,1,-1,1,-1],[14])
    roots(10,[1,-1,0,1,-1],[18,19])
    roots(11,[1,-1,1,0,-1],[20])
    roots(14,[1,1,0,-1,-1],[23,24])
    assert [arcs[x] for x in (11,14,18,20,23,24)]==[
        (5,0),(10,1),(8,0),(8,0),(1,2),(5,7)]
    arcs[14]=(10,0) if side<0 else (0,1)


def ordered(ids, arcs, n, side):
    def once(intervals):
        ends=[v for pair in intervals for v in pair]
        return sum((b-a)%n for a,b in zip(ends,ends[1:]+ends[:1]))==n
    # In the second case root 14 may equal mark 0. No term uses both.
    if side>0 and 0 in ids and 14 in ids:
        return False
    if once([arcs[r] for r in ids]):
        return True
    if side:
        for k in range(4):
            i,j,r,s=ids[k:]+ids[:k]
            if (i,j) in [(11,18),(18,20)]:
                if once([(arcs[i][0],0),arcs[r],arcs[s]]):
                    return True
    return False


def derivative(profile,word,V,entry):
    # One common tangent vector at the marked point, with unit determinant.
    _,g,J,v,q,h,l,c=entry
    assert word=='AGkbloFFolM' and g==8
    assert all(type(x) is int for x in [g,q,h,l,c]+J+v)
    assert c>0 and len(J)==len(v)==len(set(J))==3
    assert all(0<=j<len(V) for j in J) and all(abs(x) in (1,2) for x in v)
    assert all(sum(V[j][k]*u for j,u in zip(J,v))==0 for k in range(5))
    assert {q,h,l}=={0,1,2} or (l==-1 and 0<=q<3 and 0<=h<3 and h!=q)
    signs=[]
    logs=[]
    n=len(word)
    t=word.upper()
    for j,u in zip(J,v):
        k=len(system(profile,word,V[:j])[1])
        arcs=system(profile,word,V[:j+1])[1]
        b={x:sum(V[j][i] for i in S[x]) for x in LET}
        marks=[i for i,x in enumerate(t) if not b[x]]
        assert g in marks
        assert all(a!=z and not (0<(g-a)%n<(z-a)%n) for a,z in arcs[k:])
        r=next(y for y in range(1,n+1) if b[t[(g+y)%n]])
        i=(g+r)%n
        signs.append(u*b[t[i]]*(-1)**(r-1+(g+r>=n)+word[i].islower()))
        form=Counter({('scale',j):1,'one':abs(u)-1})
        form.update(dist(g,a) for a in marks+list(range(k,len(arcs))) if a!=g)
        form.update(('hidden',x,g) for x,d in zip(LET,profile)
                    if not b[x] and int(d)-t.count(x)==2)
        logs.append(form)
    assert all(signs[q]*s<0 for z,s in enumerate(signs) if z!=q)
    row=Counter()
    for m in ([h] if l==-1 else [h,l]):
        row.update(logs[q])
        row.subtract(logs[m])
    if l!=-1:
        row['one']-=2
    return row

def check(profile,word,V,weights,terms,side=0):
    equations, arcs = system(profile,word,V)
    n = len(word)
    if side:
        assert profile=="110002122212122"
        branch_arcs(word,V,arcs,side)
    total = Counter()
    for j,c in weights:
        assert type(j) is int and 0<=j<len(equations)
        assert type(c) is int and c
        for name,v in equations[j].items():
            total[name] += c*v
    strict = 0
    for entry in terms:
        if entry[0]=='der':
            for key,value in derivative(profile,word,V,entry).items():
                total[key]+=value*entry[-1]
            strict+=int(entry[-2]==-1)
            continue
        i,j,k,l,u,v,c=entry
        assert all(type(x) is int for x in [i,j,k,l,u,v,c]) and c>0
        assert (u,v) in ((1,0),(0,1),(1,1))
        ids = [i,j,k,l]
        assert len(set(ids))==4 and all(0<=r<len(arcs) for r in ids)
        # Travel through each allowed arc and on to the next. One turn
        # certifies cyclic order. A residual root is inside its open arc.
        assert all(a!=b or r<n for r,(a,b) in enumerate(arcs))
        assert ordered(ids,arcs,n,side)
        total[dist(i,k)] += c*(u+v)
        total[dist(j,l)] += c*(u+v)
        total[dist(i,j)] -= c*u
        total[dist(k,l)] -= c*u
        total[dist(i,l)] -= c*v
        total[dist(j,k)] -= c*v
        total['one'] -= 2*c*u*v
        strict += (u+v==1)
    assert strict and not any(total.values())
    return len(arcs)-n, len(equations), strict

def verify(rows, records):
    covered = {}
    for i,p,w,targets,V,weights,terms in records:
        assert type(i) is int and 1<=i<=len(rows) and tuple(rows[i-1])==(p,w)
        images = orbit(p,w)
        assert targets == [j for j,(q,z) in enumerate(rows,1) if p==q and z in images]
        assert i in targets and not set(covered).intersection(targets)
        if i==44:
            assert len(weights)==len(terms)==2
            for side,W,T in zip([-1,1],weights,terms):
                check(p,w,V,W,T,side)
        else:
            check(p,w,V,weights,terms)
        covered.update({j:i for j in targets})
    return covered

if __name__=='__main__':
    rows = [line.split() for line in (ROOT/'data/survivors.txt').read_text().splitlines()]
    records = [json.loads(line) for line in (ROOT/'data/logs.jsonl').read_text().splitlines()]
    print('Covered rows:', sorted(verify(rows,records)))
    for i,p,w,targets,V,W,T in records:
        for side,A,B in (zip([-1,1],W,T) if i==44 else [(0,W,T)]):
            nr,ne,k = check(p,w,V,A,B,side)
            print(i,w,side,len(V),'contrasts,',nr,'residual roots,',len(A),'of',ne,
                  'equalities,',k,'strict and',len(B)-k,'weak inequalities.')
