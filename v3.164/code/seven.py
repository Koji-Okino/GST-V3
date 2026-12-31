"""Exact incidence certificates for reconstruction from seven quadratics."""
import limit
import sympy as sp
from collections import Counter
from itertools import combinations as subsets, combinations_with_replacement
from pathlib import Path

data = Path(__file__).resolve().parents[1] / "data"
words = sorted({l.split()[0] for l in (data/"allocations152.txt").read_text().splitlines()})
low = {l.split()[0] for l in (data/"minimum163.txt").read_text().splitlines()}
V = {"".join(s): tuple(int(i in s)-int("5" in s) for i in "1234")
     for m in (1,2) for s in subsets("12345",m)}
def matrix(seq):
    return sp.Matrix([V[v] for v in seq])
def quadratic(v):
    return [a*b for a,b in combinations_with_replacement(v,2)]

lines = {frozenset(t) for t in subsets(V,3) if matrix(t).rank()==2}
planes = {frozenset(q) for q in subsets(V,4) if matrix(q).det()==0}
proper = {p for p in planes if not any(t<=p for t in lines)}
X = sp.symbols("x:4")
certs, types, counts = Counter(), Counter(), Counter()
exception = {}
covered = set()
details = Counter()
for w in words:
    supp = [v for v,c in zip(V,w) if c!='0']
    heavy = [v for v,c in zip(V,w) if c>='2']
    k = len(heavy)
    if k<7:
        continue
    covered.add(w)
    counts[k] += 1
    Q = sp.Matrix([quadratic(V[v]) for v in supp]).nullspace()
    assert len(Q)<=1
    tag = 0
    if Q:
        h = sum(a*b for a,b in zip(Q[0],quadratic(X)))
        tag = sp.hessian(h,X).rank()
        assert tag in (2,4)
    certs[tag] += 1
    details[k,tag] += 1
    for seq in subsets(heavy,7):
        I = set(seq)
        assert matrix(seq).rank()==4
        short = [q for q in proper if q<=I]
        assert all(matrix(sorted(p|{t})).rank()==4 for p in short for t in I-p)
        if any(len(p&q)==2 for p,q in subsets(short,2)):
            types["two planes"] += 1
            continue
        triples = sorted([sorted(t) for t in lines if t<=I])
        assert len(triples)==2
        a,b = triples
        assert set(a).isdisjoint(b)
        S = matrix(a[:2]+b[:2]).T.inv()
        def proj(z):
            return (S*sp.Matrix(V[z]))[:2,0]
        witness = [(z,t) for z in supp if z not in I for t in a if
                   proj(z)!=sp.zeros(2,1) and sp.Matrix.hstack(proj(z),proj(t)).det()==0]
        assert witness and w not in exception
        exception[w] = (a,b,witness[0])
        types["two lines"] += 1
assert len(words)==964 and len(low)==14 and low<=covered and len(covered)==196
assert counts=={7:168,8:27,9:1} and types=={"two planes":418,"two lines":2}
assert certs=={0:165,2:9,4:22}
assert [[details[k,j] for j in (0,2,4)] for k in (7,8,9)] == [[153,6,9],[12,3,12],[0,0,1]]
print("Profiles with 7, 8, 9 heavy splits:", *map(counts.get,(7,8,9)))
print("No quadric / unique of rank 2 / unique of rank 4:", *map(certs.get,(0,2,4)))
print("420 choices:",types["two planes"],"two planes,",types["two lines"],"two lines")
for w,(a,b,(z,t)) in sorted(exception.items()):
    print(w,"project onto",*a,"along",*b,"projection agrees for",z,t)
print("Covered among the 14 minimum profiles:",len(low))
