"""Exact nested binary coloring by recursively splitting prefix classes."""
from functools import lru_cache
from itertools import product,combinations
from collections import Counter

def search(n,cells):
    edges=tuple(sorted(((sum(1<<v for v in vs),(len(vs)-1).bit_length()) for vs in cells),key=lambda e:(e[1],e[0])))
    stats=Counter();proof={}
    @lru_cache(None)
    def visit(V,h):
        stats['states']+=1
        relevant=[(E&V,b) for E,b in edges if (E&V).bit_count()>1]
        key=f'{h}:{V}'
        if not relevant:return {}
        if any(b<=h or W.bit_count()>(1<<(b-h)) for W,b in relevant):
            stats['capacity_failures']+=1;proof[key]={'kind':'capacity'};return None
        vertices=[i for i in range(n) if V>>i&1]
        adj={i:set() for i in vertices}
        for W,b in relevant:
            if b==h+1:
                u,v=[i for i in vertices if W>>i&1]
                adj[u].add(v);adj[v].add(u)
        colors={};parts=[]
        for root in vertices:
            if root in colors:continue
            colors[root]=0;todo=[root];pair=[0,0]
            while todo:
                u=todo.pop();pair[colors[u]]|=1<<u
                for v in sorted(adj[u]):
                    if v in colors:
                        if colors[v]==colors[u]:
                            stats['odd_cycle_failures']+=1;proof[key]={'kind':'nonbipartite'};return None
                    else:colors[v]=1-colors[u];todo.append(v)
            parts.append(pair)
        branches=[]
        for flips in product((0,1),repeat=len(parts)-1):
            left=parts[0][0]
            for pair,flip in zip(parts[1:],flips):left|=pair[flip]
            right=V^left;stats['splits']+=1
            if any(max((W&left).bit_count(),(W&right).bit_count())>(1<<(b-h-1)) for W,b in relevant):
                stats['split_capacity_failures']+=1;branches.append([left,'capacity']);continue
            a=visit(left,h+1)
            if a is None:branches.append([left,f'{h+1}:{left}']);continue
            b=visit(right,h+1)
            if b is None:branches.append([left,f'{h+1}:{right}']);continue
            result={v:(0 if left>>v&1 else 1)<<h for v in vertices}
            for sub in (a,b):
                for v,x in sub.items():result[v]|=x
            return result
        proof[key]={'kind':'exhausted','parts':parts,'branches':branches}
        return None
    ans=visit((1<<n)-1,0)
    if ans is None:
        used={};todo=[f'0:{(1<<n)-1}']
        while todo:
            key=todo.pop()
            if key in used:continue
            node=proof[key];used[key]=node
            todo += [why for _,why in node.get('branches',[]) if why!='capacity']
    else:used={}
    return ans,dict(stats),used

