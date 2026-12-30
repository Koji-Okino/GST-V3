"""Coefficient extraction for the 54 raw allocation counts in the cubic case.
No search over real walks. Counts include distinguished choices."""
from collections import Counter
from itertools import combinations
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))

labels = range(5)
edges = list(combinations(labels,2))
pairs = [frozenset(e) for e in edges]

def count(profile):
    w = tuple(map(int, profile))
    singles, marks = w[:5], w[5:]
    splits = [frozenset([i]) for i in labels] + pairs
    r = tuple(12 - sum(d for s,d in zip(splits,w) if len(s & e) != 1)
              for e in pairs)
    assert min(r) >= 0 and sum(r) == 8
    # Sparse generating series indexed by remaining edges and Z budget.
    # A local variable is reset for each label or pair. The second
    # local variable records the presence of a T at each distinguished label.
    sums = Counter({(r,0):1})
    def factor(size, terms, require_T=False):
        nonlocal sums
        p = Counter({(a,b,size,False):v for (a,b),v in sums.items()})
        for cost, budget, used, is_T in terms:
            # Multiply by the geometric series of this event.
            for (a,b,n,seen),v in list(p.items()):
                while n>=cost and all(a[j]>=t for j,t in used):
                    n-=cost
                    b+=budget
                    a=tuple(x-dict(used).get(j,0) for j,x in enumerate(a))
                    seen = seen or is_T
                    p[a,b,n,seen]+=v
        sums = Counter()
        for (a,b,n,seen),v in p.items():
            if n==0 and (seen or not require_T):
                sums[a,b]+=v
    for i,s in enumerate(singles):
        terms = [(1,0,(),False),(1,-1,(),False),(2,0,(),False)] # S,R,W
        for tri in combinations([j for j in labels if i!=j],3):
            used = tuple((j,1) for j,e in enumerate(pairs) if e <= set(tri))
            if all(r[j] for j,t in used):
                terms += [(k,1,used,k==0) for k in (0,1,2)] # T,F,J
        factor(s,terms,s==0)
    for i,j in combinations(range(10),2):
        if not pairs[i]&pairs[j] and r[i] and r[j]:
            factor(0,[(0,1,((i,k),(j,h)),False)
                      for k,h in ((1,1),(1,2),(2,1))]) # L,U
    for j,m in enumerate(marks):
        factor(m,[(l,-int(l==2),((j,k-l),),False)
                  for k,l in ((1,1),(2,2),(2,1),(3,1),(3,2))])
        sums = Counter({(a,b):v for (a,b),v in sums.items() if not a[j] and b>=0})
    return sum(sums.values())

if __name__=='__main__':
    root = Path(__file__).resolve().parents[1]
    profiles = [line.split()[3] for line in (root/'data/boundary188.tsv').read_text(encoding='ascii').splitlines()
                if line.startswith('12\t4\t8\t')]
    results = [count(p) for p in profiles]
    assert len(results)==54 and sum(results)==18222
    print("Raw allocation counts by sparse generating series")
    print(*results)
    print('Total',sum(results))
    assert results==[int(x.split()[2]) for x in (root/'results/boundary189.log').read_text(encoding='ascii').splitlines()[1:55]]
