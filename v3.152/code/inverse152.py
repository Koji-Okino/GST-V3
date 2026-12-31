"""Compute all genus bounds and the profile-determined pencils."""
import limit
from collections import Counter
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from flint import fmpz_mat

path=Path(__file__).resolve().parents[1]/'data'/'profiles143.txt'
assert sha256(path.read_bytes()).hexdigest()=='a45245ac774eba243d424b990b6ce3081685ce012f90563924be989529d6a2ed'
words=path.read_text("ascii").splitlines()
blocks=[(i,) for i in range(5)]+list(combinations(range(5),2))


def project(J,B):
    b=max(i for i in range(5) if i not in J)
    p=[int(i in B)-int(b in B) for i in range(5) if i not in J and i!=b]
    if len(J)==2:
        p.append(int(J[0] in B)-int(J[1] in B))
    s=next(t for t in p if t)
    return tuple(s*t for t in p)


def pencil(d,q):
    marks=sorted(q,key=lambda v:(-q[v],v))
    pattern=''.join(str(q[v]) for v in marks)
    e=3 if pattern=='3322221' else 2
    powers=[(a,b,e-a-b) for a in range(e+1) for b in range(e+1-a)]
    for special in (marks[:2] if e==3 else [None]):
        rows=[]
        order=0
        for v in marks[:6 if e==3 else 4]:
            x,y,z=v
            rows.append([x**a*y**b*z**c for a,b,c in powers])
            order+=q[v]
            if v==special:
                rows.append([a*x**(a-1)*y**b*z**c if a else 0 for a,b,c in powers])
                rows.append([b*x**a*y**(b-1)*z**c if b else 0 for a,b,c in powers])
                rows.append([c*x**a*y**b*z**(c-1) if c else 0 for a,b,c in powers])
                order+=q[v]
        assert order==e*d-1
        assert len(powers)-fmpz_mat(rows).rank()==2
    return (d,pattern,e)


def run():
    records=[]
    counts=Counter()
    centers=Counter()
    minima=Counter()
    patterns=Counter()
    for word in words:
        weights=dict(zip(blocks,map(int,word),strict=True))
        gaps=[]
        for J,a in weights.items():
            if not a:
                continue
            d=9-a
            q=Counter()
            for B,t in weights.items():
                if t and B!=J:
                    q[project(J,B)]+=t
            assert sum(q.values())==18-a
            gap=((d-1)*(d-2)-sum(t*(t-1) for t in q.values()))//2
            assert gap>=0
            gaps.append(gap)
            counts[d]+=1
            if not gap:
                centers[word]+=1
                info=pencil(d,q)
                patterns[info]+=1
                center=''.join(str(i+1) for i in J)
                records.append(f'{word} {center} {d} {info[1]} {info[2]}\n')
        minima[min(gaps)]+=1
    raw=''.join(records).encode('ascii')
    assert (path.parent/'pencils152.txt').read_bytes().replace(b'\r\n',b'\n') == raw
    assert counts=={6:975,7:4462,8:5503}
    assert len(centers)==sum(centers.values())==32
    assert patterns=={(6,'3322221',3):4,(6,'33321111',2):2,
                      (7,'4333111',2):1,(8,'444311',2):25}
    assert sorted(minima.items())==list(enumerate([32,215,120,253,203,96,26,11,8]))
    print('Projection counts by degree:',sorted(counts.items()))
    print('Profiles by minimum genus difference:',sorted(minima.items()))
    print('Degree, mark weights, inverse degree and count:',sorted(patterns.items()))
    print('32 projections in 32 profiles. All prescribed pencils have dimension two as vector spaces.')


if __name__=='__main__':
    run()
