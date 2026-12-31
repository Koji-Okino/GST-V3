import resource
s,h=resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,(min(x for x in (s,h,27500000000) if x>=0),h))
from collections import Counter
from functools import cache
def grid(a,b):
 n=a*b;full=(1<<n)-1
 cells=[1<<i for i in range(n)]
 pred={x:sum(1<<j for j in (i-b if i>=b else -1,i-1 if i%b else -1) if j>=0) for i,x in enumerate(cells)}
 succ={x:sum(y for y in cells if pred[y]&x) for x in cells}
 @cache
 def paths(i,j):
    if i==j==full:return Counter({'':1})
    c=Counter()
    for x in cells:
        if not i&x and not pred[x]&~i:
            for w,m in paths(i|x,j).items():c[('U' if j&x else 'D')+w]+=m
        if not j&x and not succ[x]&~j:
            for w,m in paths(i,j|x).items():c[('U' if i&x else 'D')+w]+=m
    return c
 return paths(0,0)

from pathlib import Path
from itertools import product,combinations
from math import comb
import sys,csv
root=Path(__file__).resolve().parents[1]/'results'
def emit(name,content):
    f=root/name
    if sys.argv[1:]==['--write']:f.write_bytes(content.encode())
    else:assert f.read_bytes()==content.encode(),name

def lower(w):
    for i in range(len(w)-1):
        if w[i:i+2]=='UD':yield w[:i]+'DU'+w[i+2:]

def envelope(a,b):
    X=list(product(range(a),range(b)))
    C=[sum(1<<k for k,(u,v) in enumerate(X) if (x-u)*(y-v)>=0) for x,y in X]
    def union(S):
        z=0
        for t in S:z|=t
        return z.bit_count()
    m=[min(map(union,combinations(C,k))) for k in range(1,len(X)+1)]
    w=''
    for v in m:w+='D'*(v-w.count('D'))+'U'
    seen={w}; todo=[w]
    while todo:
        for u in lower(todo.pop()):
            if u not in seen:seen.add(u);todo.append(u)
    return m,w,seen

def costs(w):
    v=[22]
    for x in w:v.append(v[-1]+(1 if x=='U' else -1))
    return v

if __name__=='__main__':
 if not __debug__:raise SystemExit('Enable assertions')
 P,Q=grid(3,4),grid(2,5)
 for a,b,C in [(3,4,P),(2,5,Q)]:
    m,w,seen=envelope(a,b)
    assert set(C)==seen
    edges=[(C[t],C[u]) for t in C for u in lower(t)]
    assert all(x<=y for x,y in edges)
    assert all(C[t]==C[t[::-1].translate(str.maketrans('UD','DU'))] for t in C)
    print(a,b,m,w,len(C),sum(C.values()),len(edges),sum(x==y for x,y in edges))
    emit(f'grid_{a}x{b}.csv','steps,routes\n'+''.join(f'{t},{C[t]}\n' for t in sorted(C)))
 for b in range(1,11):
    g=grid(2,b)
    assert len(g)==comb(2*b,b)//(b+1)
    print("2-row grid", b, "words",len(g),"minimum",min(g.values()),"ties",sum(v==min(g.values()) for v in g.values()))
    if b>=3:
        assert min(g.values())==2*comb(b+2,2)**2
        assert all((v==min(g.values()))==(w[b+1]=="U" and w[-b-2]=="D") for w,v in g.items())
        assert sum(v==min(g.values()) for v in g.values())==comb(2*b-4,b-2)//(b-1)
 Z=2*sum(P.values())*sum(Q.values())
 lines=['first,steps,weight,total_cost\n'];freq=Counter();area=Counter();allsteps=set()
 for first in (7,17):
    for x,y in product(sorted(P),sorted(Q)):
        w='U'*20+(x+y if first==7 else y+x)+'D'*20
        assert w not in allsteps
        allsteps.add(w)
        v=costs(w);k=P[x]*Q[y]
        assert len(v)==85 and v[-1]==22 and max(v)==42
        assert [i for i,d in enumerate(v) if d==42]==[20,44 if first==7 else 40,64]
        freq[k]+=1;area[sum(v)]+=k
        lines.append(f'{first},{w},{k},{sum(v)}\n')
 assert area=={int(r['total_cost']):2*int(r['product']) for r in csv.DictReader((root/'v340_area.csv').read_text().splitlines())}
 assert sum(area.values())==Z and len(allsteps)==15204 and len(freq)==2096
 assert (freq[min(freq)],freq[max(freq)])==(10,2)
 print("rarest totals",Counter(int(l.split(",")[3]) for l in lines[1:] if int(l.split(",")[2])==min(freq)))
 print('PASS traces, weights, denominator, min, max, area classes',len(allsteps),len(freq),Z,min(freq),max(freq),len(area))
 emit('traces.csv',''.join(lines))
 emit('weights.csv','weight,traces\n'+''.join(f'{k},{freq[k]}\n' for k in sorted(freq)))
