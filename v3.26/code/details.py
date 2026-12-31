"""Additional certificates for the numerical examples and structure of the input."""
from walks import *
from distance import solve

def check():
    T=paths(571,542)
    E=edits(T,default)
    G,D=graphs(T,E)
    assert T[0]==(571,563,543,542) and T[9]==(571,569,566,544,542)
    assert D[563][544]==2 and D[563][562]==D[562][544]==1
    S=[(0,)]
    counts=[]
    short=(0,5,6,10,9)
    long=(0,1,2,4,8,7,9)
    cert=[]
    for n in range(7):
        A=[w for w in S if w[-1]==9]
        counts.append(len(A))
        if n in (4,6):
            w=short if n==4 else long
            assert w in A
            m=layered(T,E,w)
            F=matrix(3)
            for i,j in zip(w,w[1:]):
                F=advance(F,E[i,j])
            assert F==m
            cert.append(dict(walk=w,cost=m))
        S=[w+(j,) for w in S for j in G[w[-1]]]
    assert counts==[0,0,0,0,1,0,9]
    B=target(T,0,9,D)
    assert [(i,j) for i in range(4) for j in range(5) if B[i][j]!=cert[0]['cost'][i][j]]==[(1,3)]
    assert cert[0]['cost'][1][3]==3 and B[1][3]==2 and cert[1]['cost']==B
    print('PASS 571 to 542, walk counts at lengths 0..6',counts)
    T=paths(557,514)
    E=edits(T,book({689:2}))
    d,gen=marked(T,E,3)
    A=list(gen((10,3)))
    assert len(A)==2 and d[10,4]==6 and d[10,3]==8
    costs=[layered(T,E,w) for w in A]
    R=floors(T,E)
    goals=[target(T,3,10,R[h]) for h in (3,4)]
    by_walk = {w: (m[0][3],m[1][4],m[0][4]) for w,m in zip(A,costs)}
    assert by_walk == {(3,13,15,16,6,16,18,12,10):(2,3,3),
                       (3,4,2,1,0,1,7,9,10):(3,2,3)}
    assert [(m[0][3],m[1][4],m[0][4]) for m in goals] == [(2,2,3),(3,3,4)]
    assert min(d[10,h]+m[0][3]+m[1][4] for h,m in zip((3,4),goals))==12
    assert min(d[10,h]+m[0][3]+m[1][4]+m[0][4] for h,m in zip((3,4),goals))==15
    assert all(min(m[i][j] for m in costs)==goals[0][i][j] for i in range(5) for j in range(5))
    assert any(layered(T,E,w)==goals[1] for w in gen((10,4)))
    print('PASS two marks, 25 separate minima, no simultaneous minimizer')
    size=sum(comb(len(p)+len(q)-2,len(p)-1) for p in paths(571,443) for q in paths(383,302))
    assert size==1278598750
    assert Counter(len(t)-1 for t in paths(571,443)) == {7:5,8:90,9:293}
    assert Counter(len(t)-1 for t in paths(383,302)) == {6:20,7:315}
    assert max(len(p) for u,v in pairs for p in paths(u,v))==10
    assert max(len(p) for u,v in below(383) for p in paths(u,v))==8
    print('PASS retained example size',size,'length bound 16')
    queries={f.name:solve(json.loads(f.read_bytes())) for f in sorted((ROOT/'examples').glob('*.json'))}
    assert [q['distance'] for q in queries.values()]==[12,3,12,16,21]
    record('details.json',dict(detour=cert,counts=counts,two_marks=A,matrices=costs,goals=goals,queries=queries))
if __name__=='__main__':
    check()
