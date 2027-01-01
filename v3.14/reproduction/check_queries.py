"""Query behavior and a second enumeration by branching on uncovered edges."""
from pathlib import Path
from functools import cache
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from model import F,I,read,records,probes,DROP
from classify import classify


def exhaustive(edges):
    start = tuple(sorted({frozenset(h) for h in edges},key=lambda h:(len(h),sorted(h))))
    @cache
    def visit(E,budget):
        if not E:
            return {frozenset()}
        packed=set()
        left=budget
        for e in E:
            if e.isdisjoint(packed):
                packed.update(e)
                left-=1
                if left<0:
                    return set()
        result=set()
        for i in E[0]:
            child=tuple(t for t in E if i not in t)
            for a in visit(child,budget-1):
                result.add(a|{i})
        return result
    assert not visit(start,16)
    assert visit(start,17)=={frozenset(x-I) for x in F}
    visit.cache_clear()


bank=records()
for old in (False,True):
    inputs=records(old)
    exhaustive([v for j,(_,_,v) in enumerate(inputs) if j>=21 and not (old and j in DROP)])
print("PASS shortest-edge branching on both banks",flush=True)
cases=0
for mode in ("any","six"):
    for i,x in enumerate(F):
        q=x if mode=="any" else x-{139}
        assert classify(sorted(q),mode)["catalogue_id"]==i
        for c in q:
            y=classify(sorted(q-{c}),mode)
            assert y["status"]=="compatible" and (mode=="any" or y["bits"]==6)
            assert bank[y["record"]][0]==y["labels"]
            assert not (q-{c}).intersection(bank[y["record"]][2])
            cases+=1
for q,m in [([1,1],"any"),([-1],"six"),([140],"six"),([],"bad"),(list(range(39)),"any"),(list(range(38)),"six")]:
    try:
        classify(q,m)
    except ValueError:
        continue
    raise AssertionError("Invalid input accepted")
print("PASS 408 obstructions,",cases,"deletions, six invalid inputs")
