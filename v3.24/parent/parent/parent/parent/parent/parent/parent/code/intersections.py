"""Direct pairwise intersections for all maximum families, using group projections."""
from boxes import *
from itertools import combinations
def main():
    full=[tuple(map(tuple,x)) for x in load('data/families.json')]
    # Within a group of quota two, put the two IDs in increasing order.
    tables=[]
    for r in full:
        i=0; row=[]
        for k in groups:
            end=i+len(opts[k][0])
            partial={tuple(sorted(t)) for t in product(*r[i:end])}
            assert partial<=set(opts[k]) and len(partial)==weight(r[i:end])
            row.append(partial)
            i=end
        assert i==len(r)==19
        tables.append(row)
    n=len(tables)
    assert n==128
    def meet(*ids):
        return prod(len(set.intersection(*sets)) for sets in zip(*(tables[i] for i in ids)))
    adj=[set() for _ in range(n)]
    pairs=Counter()
    for i,j in combinations(range(n),2):
        m=meet(i,j)
        pairs[m]+=1
        if m:
            adj[i].add(j); adj[j].add(i)
    assert pairs=={0:8032,204800:32,409600:64}
    isolated=[i for i,t in enumerate(adj) if not t]
    tris=set()
    for i,t in enumerate(adj):
        if t:
            j,k=sorted(t)
            assert len(t)==2 and adj[j]=={i,k} and adj[k]=={i,j}
            tris.add(tuple(sorted([i,j,k])))
    assert len(tris)==len(isolated)==32
    size=819200
    unique=[size]*n
    for a in tris:
        m=meet(*a)
        assert m==204800
        for i in a:unique[i]=size-sum(meet(i,j) for j in adj[i])+m
    assert min(unique)>0 and sum(unique)==58982400
    many=32*204800
    twice=sum(d*c for d,c in pairs.items())-3*many
    assert sum(unique)+twice+many==load('data/overlap.json')['profiles']==78643200
    # Weighted inclusion-exclusion on each connected component, including
    # all pair intersections and the triple intersection of each triangle.
    w={int(j):n for j,n in load('parent/data/counts.json')['ordinary'].items()}
    def weight_of_intersection(*ids):
        return prod(sum(prod(w[j] for j in p) for p in set.intersection(*sets))
                    for sets in zip(*(tables[i] for i in ids)))
    one=sum(weight_of_intersection(i) for i in range(n))
    two=sum(weight_of_intersection(i,j) for i in range(n) for j in adj[i] if i<j)
    three=sum(weight_of_intersection(*t) for t in tris)
    fixed=prod(w[j] for j in old.FIXED if j!=20)
    gold=load('data/overlap.json')
    assert (one-two+three)*fixed==gold['six_bit_mass']
    assert list(map(lambda v:v*fixed,[one-2*two+3*three,two-3*three,three]))==[
            gold['six_bit_mass_by_membership'][str(j)] for j in (1,2,3)]
    print('PASS weighted inclusion-exclusion by triangles and all three membership classes')
    emit('data/intersections.json',dict(pairs_by_intersection=dict(pairs),triangles=sorted(tris),
        isolated=isolated,private_sizes=unique,largest_disjoint_collection=len(tris)+len(isolated)))
    print('PASS 8128 pairs, 32 triangles and 32 isolated families, maximum disjoint collection 64')
if __name__=='__main__':main()
