"""Independent product check of the shape formula and the three-source minimum."""
from construct import templates, menu, prod, load, emit, recipes, product, Counter, odd

D=(1,2)
E=(1,2,4)
common=[D]*3+[E]*3+[(1,2,4,8),(1,2,3,5),(1,2,3,4,5)]
tails=[[D,D,D],[D,(1,2,3,4)],[(1,2,5,6)]]
def dominates(x,y):
    return len(x)>=len(y) and all(a>=b for a,b in zip(reversed(x),reversed(y)))

def main():
    sets=[]
    for ts,tail in zip(templates,tails):
        factors=common+tail
        assert sorted(factors)==sorted(tuple(sorted(menu(t))) for t in ts if len(t)>1)
        sets.append({tuple(sorted(x for x in row if x>1)) for row in product(*factors)})
    S=set.union(*sets)
    assert sorted(S)==list(map(tuple,load('data/upper.json')['shape_list']))
    assert S==set(recipes())
    largest=sorted(x for x in S if not any(x!=y and dominates(y,x) for y in S))
    assert len(largest)==3 and all(sum(s in t for t in sets)==1 for s in largest)
    assert {tuple(sorted(len(t) for t in ts if len(t)>1)) for ts in templates}==set(largest)
    ds={prod(x) for x in S}
    assert len(S)==1225 and len(ds)==158 and len({(len(x),prod(x)) for x in S})==621
    stats={str(h):sum(1 for s in S if sum(1<<i for i,t in enumerate(sets) if s in t)==h) for h in range(1,8)}
    out=dict(shapes=len(S),degrees=len(ds),maximal=largest,minimum_sources=3,
             membership_by_bitmask=stats,common=common,tails=tails,menu_totals=list(map(len,sets)))
    emit('data/products.json',out)
    print('PASS three shape products',list(map(len,sets)),'maximal',largest)
    print('Membership masks',stats)
if __name__=='__main__':main()
