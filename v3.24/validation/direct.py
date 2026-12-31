"""Direct checks on explicit shuffles, including a second nongraded factor."""
from check import *
from math import comb
import io,os,subprocess,tempfile

def add_graph(P,ed):
    print(len(P),*[len(p)-1 for p in P],len(ed),file=src)
    for (i,j),abc in ed.items():print(i,j,*abc,file=src)
def bits(n):return (1<<n)-1
def start(z,Q,ed):
    add_graph(P,segments(P,rules({767:z})))
    add_graph(Q,ed)
    counts.append(sum(comb(len(p)+len(q)-2,len(q)-1) for p in P for q in Q))

def checks(z,m):
    return [min(7*m+r['d'],6*m+r['r']) for r in data[z]['pairs']]
src=io.StringIO();expect=[];counts=[]
data=read('data/focal.json')['digits']
P=paths(584,443)
for z,m in product(range(2),range(5)):
    start(z,[tuple(range(m+1))],{})
    print(0,file=src)
    expect.append(checks(z,m))
for m in (8,9):
    start(1,[tuple(range(m+1))],{})
    print(m+1,file=src)
    for k in range(m+1):
        # k steps at cut 0, the rest at cut 1. Target has all steps at cut 7.
        print(0,0,bits(k)|(bits(m-k)<<(k+1)),0,0,bits(m)<<7,file=src)
    expect.append([6*m+min(k,8) for k in range(m+1)])
Q=paths(349,299)
H=defaultdict(set)
for p in Q:
    for x,y in zip(p,p[1:]): H[x].add(y);H[y].add(x)
D={i:bfs(i,H) for i in H}
bad=0
for a,b in product(range(2),range(9)):
    ed=segments(Q,rules({367:a,368:b}))
    g=defaultdict(set)
    for i,j in ed:g[i].add(j)
    L=[bfs(i,g) for i in range(10)]
    bad+=int(max(max(q.values()) for q in L)==6)
    i,j,k,l=next((i,j,k,l) for i,p in enumerate(Q) for j,q in enumerate(Q)
                 if len(p)==len(q)==5 and L[i][j]==5
                 for k,x in enumerate(p) for l,y in enumerate(q) if D[x][y]==4)
    assert k+l==4
    for z in (0,1):
        start(z,Q,ed)
        print(55,file=src)
        for r in data[z]['pairs']:
            u,v=r['pair']
            def split(t,c):return bits(c)|(bits(4-c)<<(c+len(P[t])-1))
            print(u,i,split(u,k),v,j,split(v,l),file=src)
        expect.append([5+x for x in checks(z,4)])
assert bad==4
with tempfile.TemporaryDirectory() as tmp:
    binary=Path(tmp)/'shuffles'
    subprocess.run([os.getenv('CXX','g++'),'-std=c++17','-O3',str(root/'validation/shuffles.cpp'),'-o',binary],check=True)
    rows=subprocess.check_output([binary],input=(str(len(expect))+'\n'+src.getvalue()).encode()).decode().splitlines()
assert len(rows)==len(expect)
for j,line in enumerate(rows):
    got=list(map(int,line.split()))
    assert got==[counts[j]]+expect[j],(j,got,expect[j])
print('PASS all pairs in ten graded-chain tests, state counts',counts[:5], 'per digit')
print('PASS 550 conditional maxima from',sum(n*n for n in counts[:10]),'ordered distances')
print('PASS 19 placements at m=8,9, state counts',counts[10:12])
print('PASS 1980 nongraded examples, 36 graphs of',counts[12],'states, 4 of 18 options need correction')
