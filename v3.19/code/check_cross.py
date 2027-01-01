"""Alternative explicit local path enumeration and rational EGF multiplication."""
from history_model import *
from fractions import Fraction

def egf_product(factors):
    out=[Fraction(1)]
    for f in factors:
        b=[Fraction(x,factorial(i)) for i,x in enumerate(f)];nxt=[Fraction(0)]*(len(out)+len(b)-1)
        for i,x in enumerate(out):
            for j,y in enumerate(b):nxt[i+j]+=x*y
        out=nxt
    ans=[x*factorial(i) for i,x in enumerate(out)]
    assert all(x.denominator==1 for x in ans)
    return [int(x) for x in ans]
def main():
    data=load('data/histories.json');visits=0;local_total=0
    # Enumerate every actual local path, without memoizing continuation counts.
    # Build comparisons with Python sets, not the primary integer-mask ordering.
    sets={v:set(cells(v)) for v in ORDER}
    low={v:[u for u in ORDER if sets[u]<sets[v]] for v in ORDER}
    covers={v:[u for u in low[v] if not any(sets[u]<sets[w]<sets[v] for w in low[v])] for v in ORDER}
    assert all(set(low[v])==set(LOW[v]) and set(covers[v])==set(EDGE[v]) for v in ORDER)
    for graph,table in ((low,P),(covers,S)):
        for start in ORDER:
            found=Counter();stack=[(start,0)]
            while stack:
                v,k=stack.pop();visits+=1
                if not graph[v]:found[k]+=1;local_total+=1
                else:stack.extend((u,k+1) for u in graph[v])
            assert [found[k] for k in range(max(found)+1)]==table[start]
    for sat,key in ((False,'strict'),(True,'saturated')):
        table=S if sat else P
        for name,rows in IDEALS.items():
            p=egf_product([polyadd(table[v] for v in roots) for roots in rows])
            assert p==data['ideal_histories'][key][name]['coefficients']
        for name,top in TOPS.items():
            assert egf_product([table[v] for v in top])==data['source_histories'][key][name]['coefficients']
    # An 80-state product graph provides an explicit multi-record check.
    from itertools import product as cartesian
    rows=[tuple(v for v in ORDER if v==CAPS[i] or below(v,CAPS[i])) for i in (1,9,12)]
    states=sorted(cartesian(*rows),key=lambda t:sum(v.bit_count() for v in t))
    assert len(states)==80
    for sat in (False,True):
        table={};edges=covers if sat else low
        for state in states:
            successors=[]
            for i,v in enumerate(state):
                for u in edges[v]:successors.append(state[:i]+(u,)+state[i+1:])
            table[state]=[0]+polyadd(table[t] for t in successors) if successors else [1]
        assert polyadd(table.values())==rowpoly(rows,sat)
    emit('results/crosscheck.json',dict(local_states=len(ORDER),explicit_terminal_paths=local_total,
         explicit_stack_visits=visits,global_egf_comparisons=14,product_states=80,
         all_passed=True,independent_scientific_validation=False))
    print('PASS explicit local paths, 14 rational EGF comparisons, and 80-state product graph')
if __name__=='__main__':main()
