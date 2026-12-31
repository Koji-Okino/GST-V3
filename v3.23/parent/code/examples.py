"""Construct extremal histories and three exact distances for one common pair."""
from marker import *
from random import Random

@cache
def extremes(e):
    assert not switches(e) and STATS[e][1]==0
    d,(i,j)=diameter(graph(e,{}))
    return (paths(*e)[i],paths(*e)[j])

def ends(name,pick,comparison=False):
    if name not in CASES or not 0<=pick<4: raise ValueError('Bad source or index')
    lower={2:435,3:247,6:(443 if comparison else CASES[name][2]),7:(255 if comparison else 302),
           9:465,12:49,14:287,15:93,16:45,17:72+pick//2,18:281+pick%2}
    es=tuple((u,lower[i] if LOW[u] else u) for i,u in enumerate(TOP[name]))
    assert all(b in CLOSED[a] and not LOW[b] for a,b in es)
    return es

def pair(name,system,pick=0,comparison=False):
    d=decode(system)
    es=ends(name,pick,comparison)
    focal=6 if comparison else 7
    local=[(paths(*E)[1],paths(*E)[373]) if comparison and i==6 else
           ((B if code(d)=='1111' else A),C) if i==focal else extremes(e)
           for i,e in enumerate(es)]
    result=[]
    for t in (0,1):
        u=steps(local[focal][t]); k=(0 if t else 9) if comparison else (6 if t else 1)
        other=[x for i in sorted(range(65),reverse=bool(t)) if i!=focal for x in steps(local[i][t])]
        result.append(dict(start=[x for x,y in es],end=[y for x,y in es],steps=[list(x) for x in u[:k]+other+u[k:]]))
    return result

def maximum(name,n,pick):
    a,b=pair(name,n,pick)
    r=transform(a,b,n)
    eps=int(len(set(code(decode(n))))==1)
    val=(1168 if name=='III' else 1317)+eps
    assert r['optimal'] and r['lower']==r['upper']==val
    assert r['swaps']==(1090 if name=='III' else 1248)
    return a,b,r

def marked():
    a,b=pair('III',0,comparison=True)
    es,inp=input_paths(a,b)
    output('examples/block_start.json',a)
    output('examples/block_target.json',b)
    m=41
    adj=edges(E,0)
    assert len(adj)==3780
    print('Marked graph',len(adj),'states',sum(map(len,adj.values()))//2,'edges')
    # With the focal coordinate at the end, work on the first m steps alone.
    initial=inp[0][2][9:]; target=inp[1][2][:-9]
    bg=list(es);bg[6]=(571,571)
    def obj(word):
        return dict(start=[x for x,y in bg],end=[y for x,y in bg],steps=word)
    z=transform(obj(initial),obj(target),0)
    assert z['optimal'] and (z['swaps'],z['bridges'])==(721,59)
    for floor,expect in [(7,1086),(8,1126),(9,1167)]:
        cost,t=shortest(E,0,(1,9),(373,0),m,floor)
        moves=expand(t,m)+z['moves']
        assert len(moves)==cost+780==expect
        assert replay(es,inp[0][2],moves,decode(0))==inp[1][2]
        swaps=sum(x[1]==-1 for x in moves)
        assert swaps==721+floor*m
        assert min(len(paths(*E)[y[0]])-1 for x,y,r in t)==floor
        result=dict(system=0,minimum_allowed_length_at_6=floor,swaps=swaps,
                    bridges=len(moves)-swaps,upper=expect,lower=expect,moves=moves,
                    weighted_distance=cost,trace=t)
        output('examples/floor'+str(floor)+'_moves.json',result)
        print('Floor',floor,swaps,len(moves)-swaps,expect)
        for k in (1,2,3,7,20,60):
            assert shortest(E,0,(1,9),(373,0),k,floor)[0]==k*floor+18+(floor==7)

def main():
    marked()
    for tag,n in [('standard',0),('mixed',system_for('0001')),('ones',system_for('1111'))]:
        a,b,r=maximum('III',n,0)
        if tag!='mixed':
            output('examples/'+tag+'_start.json',a)
            output('examples/'+tag+'_target.json',b)
        else:
            assert a==saved('examples/standard_start.json') and b==saved('examples/standard_target.json')
        output('examples/'+tag+'_moves.json',r)
        print(tag,n,r['swaps'],r['bridges'],r['upper'])
    rng=Random(25124176)
    tally=Counter()
    for bits in product(range(2),repeat=4):
        digs=decode(rng.randrange(TOTAL))
        digs.update(zip(CORE,bits))
        n=encode(digs)
        for name in CASES:
            for pick in range(4):
                a,b,r=maximum(name,n,pick)
                tally[name,r['upper']]+=1
    assert sum(tally.values())==128
    print('PASS 128 constructions',sorted(tally.items()))
if __name__=='__main__':main()
