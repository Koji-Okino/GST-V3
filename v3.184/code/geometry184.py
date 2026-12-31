"""Check the four graphs, local residue losses and exact comparisons."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from itertools import combinations, product
from csv import DictReader
from collections import Counter
import sympy as S

base=Path(__file__).resolve().parents[1]
def rows(stem):
    with (base/"data"/(stem+"183.tsv")).open(encoding="ascii") as f:
        return list(DictReader(f,delimiter="\t"))
allrows=rows("gap")
assert len(allrows)==len({(r["n"],r["profile"]) for r in allrows})==445
assert [r for r in allrows if (r["n"],r["E"]) in [("12","8"),("15","6")]]==rows("boundary")
assert len(rows("boundary"))==58
labels='12345'
pairs=[''.join(c) for c in combinations(labels,2)]
triangles=[]
for r in allrows:
    w=dict(zip(list(labels)+pairs,map(int,r['profile']),strict=True))
    n=int(r["n"])
    edges={p:n-sum(x for d,x in w.items() if len(set(p)&set(d))!=1) for p in pairs}
    assert min(edges.values())>=0 and list(edges.values())==list(map(int,r["edges"].split(",")))
    assert 7*n-3*sum(w.values())==6 and sum(w[i] for i in labels)==int(r["A"])
    assert sum(edges.values())==int(r["E"])
    if r["E"]=="6":
        assert n==15
        print(r['profile'],*(p+"^"+str(k) for p,k in edges.items() if k))
        for c in combinations(labels,3):
            if all(edges[i+j] for i,j in combinations(c,2)):
                triangles.append((r['profile'],''.join(c)))
assert triangles==[('111122332332423','345')]
print("Profiles 445, boundary 58, unique triangle",triangles)
a,p,x=S.symbols("a p x")
s=-(p-2)*(2*p-1)/(27*(2*p*p+15*p+42))
r=-(x-2)*(2*x-1)/(27*(2*x+1)*(x+2))
assert S.cancel((s+S.Rational(1,27))*27*(2*p*p+15*p+42))==20*p+40
assert S.cancel((r+S.Rational(1,27))*27*(2*x+1)*(x+2))==10*x
assert S.discriminant(2*p*p+15*p+42,p)<0
assert S.cancel(S.diff(s.subs(p,-a),a)*27*(2*a*a-15*a+42)**2)==40*(a*a-4*a-6)
assert s.subs(p,-17)<S.Rational(-67,1000)<s.subs(p,-18)<s.subs(p,-19)<S.Rational(-62,1000)<-S.Rational(1,27)
print("Two level inequalities, derivative and translations verified.")
# For w at T use x. For v bound 1/x between -1 and 1.
for w,mode in product("12",["three","14","24"]):
    v="1" if w=="2" else "2"
    for kind in (["T"] if mode=="three" else ["T","F"]):
        b={i:S.Integer(-16) for i in "1234"}
        for i in "34": b[i]-=1
        for i in "142435":
            if i in b:b[i]-=1
        if mode!="three": b[mode[0]]+=S.Rational(1,2)
        assert (b["3"],b["4"])==(-18,-19)
        if kind=="T":
            assert b[v]>=-17 and b[v]+2<=-14
            assert b[w]+2>=-15 and b[w]+3<=-S.Rational(27,2)
        else:
            assert -17<b[v]+1<-14
print("Residue intervals for 10 choices of events and distinguished label verified.")

