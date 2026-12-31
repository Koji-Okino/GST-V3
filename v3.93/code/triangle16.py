"""Finite checks for the hidden quadratic on 45. Python standard library."""
from collections import defaultdict
from itertools import combinations, permutations, product
from pathlib import Path

PROFILE = '111001112122222'
REPS = ('AFBhCGJ', 'AFBhCkkGJ', 'AFBJGCh', 'AFBJGMMCh')
EDGES = tuple(a+b for a,b in combinations('12345', 2))
LABELS = tuple('12345') + EDGES
SPLIT = dict(zip('ABCDEFGHIJKLMNO', LABELS))
DEG = dict(zip(LABELS, map(int, PROFILE)))
CROSS = ('14', '15', '24', '25', '34', '35')

def relabel(word):
    lookup = {s:c for c,s in SPLIT.items()}
    table = {c:lookup[''.join(sorted(s.translate(str.maketrans('23','32'))))]
             for c,s in SPLIT.items()}
    return ''.join(table[c] if c.isupper() else table[c.upper()].lower() for c in word)

def orbit(w):
    return {v for u in (w,relabel(w)) for v in (u, u[0]+u[:0:-1].swapcase())}

def windows(edge, w, marks):
    a,b = edge
    invisible = lambda t: (a in t) == (b in t)
    q = 9-sum(d for t,d in DEG.items() if invisible(t))
    points = [(k, (a in t) == w[k].isupper()) for k,t in enumerate(marks) if not invisible(t)]
    assert q == int(edge in ('14','25','35')) and points
    n = len(w)
    end = (points[0][0]+n, not points[0][1])
    intervals = [tuple(k%n for k in range(i,j))
                 for (i,u),(j,v) in zip(points,points[1:]+[end])
                 if (u != v) ^ bool((j-i-1) % 2)]
    assert len(intervals)==q
    return intervals

def patterns(w, marks, i, j, slots):
    P,Q,T = (i+'4',j+'5'),(i+'5',j+'4'),(i+j,'45')
    key = {e:s for pair,s in zip((P,Q,T),'PQT') for e in pair}
    intervals = [(s,u) for e,s in zip(P+Q,'aabb') for u in slots[e]]
    assert len(intervals)==2
    for x,y in product(*(u for s,u in intervals)):
        items = [(x,intervals[0][0]), (y,intervals[1][0])]
        for order in permutations(items):
            raw = ''.join(key.get(m,'')+''.join(s for k,s in order if k==n)
                          for n,m in enumerate(marks))
            assert raw.count('T')==1
            for t,c in enumerate(raw):
                if c in 'ab':
                    seq = raw[t:]+raw[:t]
                    last = next(k for k in range(1,len(seq)) if seq[k] in 'ab')
                    if 'T' not in seq[:last]:
                        yield seq

def turn(seq, m):
    """v3.91 (17) on the single cut. Angles in units of pi/4."""
    x = 1
    y = 1 if seq[0]=='a' else -1
    delta = -1
    for c in seq[1:]:
        if c=='P':
            delta += 2*x*y
            x = -x
        elif c=='Q':
            delta -= 2*x*y
            y = -y
        else:
            assert c in 'ab'
            delta += (1 if c=='a' else -1)*x*y
            break
    base = 4*m+2*seq.count('a')
    assert (base+delta)%4 == 0 and (base-delta)%4 == 0
    return delta,(base+delta)//4,(base-delta)//4

def phases(w, marks, slots):
    """Arguments in units of pi/2 of D1(F)/D1(G), D2(J)/D2(F), D3(G)/D3(J)."""
    phases = []
    for i,u,v in [('1','G','F'),('2','F','J'),('3','J','G')]:
        start,stop = w.upper().index(u), w.upper().index(v)
        low,high = sorted((start,stop))
        orient = 1 if start<stop else -1
        phi = 0
        for j,sign in [('4',1),('5',-1)]:
            e = i+j
            assert marks[start]!=e and marks[stop]!=e
            theta = 2*marks[low+1:high].count(e)
            for window in slots[e]:
                inside = {low <= k < high for k in window}
                assert len(inside)==1
                theta -= int(inside.pop())
            phi += orient*sign*theta
        phases.append((phi+2)%4-2)
    assert sum(phases)%4==0
    return tuple(phases)

def check(words):
    if not __debug__:
        raise RuntimeError('Enable assertions.')
    assert len(words)==16 and set(words)==set().union(*(orbit(w) for w in REPS))
    groups = defaultdict(set)
    for w in REPS:
        marks = tuple(SPLIT[c.upper()] for c in w)
        slots = {e:windows(e,w,marks) for e in CROSS}
        assert all(DEG[e]-marks.count(e) in (0,2) for e in LABELS)
        assert '45' not in marks
        phi = phases(w,marks,slots)
        print(w, 'phases', phi, 'gaps', *(slots[e][0] for e in ('14','25','35')))
        for i,j in combinations('123',2):
            m = DEG[i+'4']+DEG[j+'5']
            lists = sorted(set(patterns(w,marks,i,j,slots)))
            assert lists
            print(' ',i+j,*lists)
            for z in lists:
                val = turn(z,m)
                assert max(val[1:])<=5
                groups[val].add(z)
    assert {k:len(v) for k,v in groups.items()}=={(0,4,4):8,(-2,4,5):7,(2,5,4):1}
    for k,v in sorted(groups.items()):
        print('Delta, K+, K-', k, *sorted(v))
    print('All 16 words covered. The three marked ratios have positive product.')
    return True

if __name__=='__main__':
    file=Path(__file__).resolve().parents[1]/'data'/'survivors.txt'
    check([w for p,w in map(str.split,file.read_text().splitlines()) if p==PROFILE])
