"""Short proof certificate on the 335 paths from vertex 383 to 302."""
from metric import *


def main():
    ps=paths(*SPECIAL)
    S=[i for i,p in enumerate(ps) if len(p)==7]
    L=[i for i,p in enumerate(ps) if len(p)==8]
    assert (len(S),len(L))==(20,315)
    base,alt=pieces(SPECIAL)
    assert len(base)==750 and set(alt)==set(CORE+GATES)
    assert [[len(e) for e in alt[t]] for t in CORE]==[[4,4],[3,3],[2,2],[1,1]]
    gates=[]
    for t in GATES:
        assert len(alt[t])==9 and all(len(a)==1 for a in alt[t])
        edges=[a[0] for a in alt[t]]
        s=edges[0][0]
        T=[y for x,y in edges]
        assert all(x==s and y in L for x,y in edges) and s in S
        gates.append((s,T))
    assert len({s for s,T in gates})==4 and len(set().union(*(set(T) for s,T in gates)))==36
    vertices,hg,hd=hasse(SPECIAL)
    assert len(vertices)==56 and sum(map(len,hg))==252
    assert hd[381][356]==7 and hd[383][302]==6
    layers=[[v for v in vertices if hd[381][v]==k] for k in range(8)]
    assert sum(map(len,layers))==56
    records=[]
    for z in product(range(2),repeat=4):
        digits=dict(zip(CORE,z))
        g=graph(SPECIAL)
        for i,j in digits.items():
            for x,y in alt[i][j]:
                g[x].append(y)
                g[y].append(x)
        assert sum(map(len,g))==1520
        assert sorted(map(sorted,components(g)))==sorted([S,L])
        D=[distances(g,i) for i in range(len(g))]
        ds=max(max(D[x]) for x in S)
        dl=max(max(D[x]) for x in L)
        assert ds==9 and dl==16+int(len(set(z))==1)
        anchors=[[D[i][j] for j,T in gates] for i,U in gates]
        assert anchors==[[3*abs(i-j) for j in range(4)] for i in range(4)]
        # Uniform mixed bound, without any assumption about the four chosen ends.
        mix=max(min(D[x][s]+1+max(D[t][y] for t in T) for s,T in gates)
                for x in S for y in L)
        assert mix==15
        a,b=ps.index(B if all(z) else A),ps.index(C)
        minima=[[min(D[i][t] for t in T) for _,T in gates] for i in (a,b)]
        assert minima==[[6]*4]*2 and D[a][b]==dl
        records.append(dict(bits=code(digits),short=ds,long=dl,mixed_bound=mix,
                            witnesses=[a,b],entry_minima=minima))
    emit('data/critical.json',dict(pair=SPECIAL,base_edges=len(base),rules=CORE,
         cross_rows=GATES,short_anchors=[s for s,T in gates],long_options=[T for s,T in gates],
         anchor_distances=anchors,paths={str(ps.index(p)):p for p in (A,B,C)},
         hasse_layers_from_381=layers,patterns=records))
    print('PASS 16 patterns, 20 short and 315 long paths, four disjoint groups of nine choices')
    print('PASS Hasse distance 381 to 356 is seven, all entry minima are six')


if __name__=='__main__':
    main()
