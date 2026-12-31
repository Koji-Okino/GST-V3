"""Count exact substitution distances and classify maximizing local pairs."""
from model import graph,ends
from base import *
from export import universal
import csv,sys

KEYS=(626,689,725,736,745,756)
RADIX=tuple(len(var[r]) for r in KEYS)
assert RADIX==(4,4,2,2,2,4)
WORDS=[''.join(map(str,d)) for d in product(*(range(n) for n in RADIX))]
TABLE=[
 ('00 01 03 21 30 31 33','1121 0021 2222 1121'),
 ('02 32','1121 1121 2222 1121'),
 ('10 11','1132 0132 2232 1132'),
 ('12','2232 2232 2232 2232'),
 ('13','1132 1132 2232 1132'),
 ('20 22 23','1111 0010 2222 1111')]
def lookup(w):
    z=[s for group,s in TABLE if w[:2] in group.split()]
    assert len(z)==1
    return 40+int(z[0].split()[int(w[2]+w[4],2)][int(w[5])])

def read_pairs(path):
    with path.open() as f:
        return [tuple(map(int,r[:8])) for r in list(csv.reader(f))[1:]]

def score(v,rows,scores):
    # Code x as 2*x before reaching h, 2*x+1 after. Lengths below h are forbidden.
    T=paths(571,v)
    h=max(map(len,T))-2
    F=graph(571,v)
    forced=[];optional=defaultdict(list)
    for (x,y),(_,_,_,k,d,_) in F.items():
        if min(len(T[x]),len(T[y]))<=h:continue
        hit=int(len(T[y])==h+1)
        edges=[(2*x,2*y+hit),(2*x+1,2*y+1)]
        if k<0:forced+=edges
        else:optional[k,d]+=edges
    relevant={k for k,d in optional}
    assert relevant==set(KEYS)-({626} if v==530 else set())
    requests=defaultdict(list)
    for pos,(u,p,q,level,rho,t,i,j) in rows:
        assert u==v and level==h and len(T[p])==len(T[q])==h+2
        requests[q].append((pos,2*p+1,rho,t))
    for w,values in zip(WORDS,scores,strict=True):
        G=[[] for _ in range(2*len(T))]
        for x,y in forced:G[x].append(y)
        for k,d in zip(KEYS,w,strict=True):
            for x,y in optional[k,int(d)]:G[x].append(y)
        for q,items in requests.items():
            D=[-1]*len(G)
            D[2*q]=0;todo=[2*q]
            for x in todo:
                a=D[x]+1
                for y in G[x]:
                    if D[y]==-1:
                        D[y]=a
                        todo.append(y)
            for pos,x,rho,t in items:
                assert D[x]>=rho>0
                values[pos]=41+t-D[x]

def census(out):
    P=read_pairs(out/'candidates.csv')
    names=[p[:3] for p in P]
    assert names==sorted(set(names)) and len(P)==2547
    scores=[bytearray(len(P)) for w in WORDS]
    for v in sorted(ends+(530,)):
        score(v,[(i,x) for i,x in enumerate(P) if x[0]==v],scores)
    assert all(min(z)>0 for z in scores)
    (out/'scores.bin').write_bytes(b''.join(scores))
    base=names.index((497,2,139))
    assert P[base][3:]==(5,9,11,5,4)
    maximum=[max(r) for r in scores]
    W=[frozenset(j for j,x in enumerate(r) if x==b) for b,r in zip(maximum,scores)]
    assert all(base in z for z in W)
    assert maximum==list(map(lookup,WORDS))
    assert Counter(maximum)=={40:50,41:220,42:210,43:32}
    assert all((g==43)==(w[0]=='1' and w[5]=='2') for w,g in zip(WORDS,maximum))
    # A change of just one digit must affect the specified output on some inputs.
    def essential(values):
        return [k for j,k in enumerate(KEYS) if len(set((w[:j]+w[j+1:],z) for w,z in zip(WORDS,values)))>512//RADIX[j]]
    assert essential(maximum)==[626,689,725,745,756]
    assert essential(W)==list(KEYS)
    assert maximum[0]==maximum[8]==41 and WORDS[8]=='000100'
    assert W[0]<W[8] and (len(W[0]),len(W[8]))==(252,504)
    allwin=frozenset.intersection(*W)
    anywin=frozenset.union(*W)
    assert {names[i] for i in allwin}=={(v,p,q) for v in ends for p,q in universal(v)}
    assert len(allwin)==20 and len(anywin)==1354 and sum(map(len,W))==139324
    uid={};detail={}
    with (out/'settings.csv').open('w',newline='') as f:
        wr=csv.writer(f,lineterminator='\n')
        wr.writerow(['digits','maximum','r5_example','L_example','pair_count','set_id'])
        for w,z,g in zip(WORDS,W,maximum):
            ident=uid.setdefault(z,len(uid))
            wr.writerow([w,g,52-g,575-g,len(z),ident])
    assert len(uid)==78 and len(set(zip(maximum,W)))==97
    for g in range(40,44):
        A=[z for z,k in zip(W,maximum) if k==g]
        detail[g]=dict(words=len(A),systems=len(A)*prod(len(opts) for k,opts in var.items() if k not in KEYS),
            lists=len(set(A)),minimum_size=min(map(len,A)),maximum_size=max(map(len,A)),
            intersection=len(frozenset.intersection(*A)),union=len(frozenset.union(*A)))
    profile={}
    peak=list(map(max,zip(*scores)))
    assert Counter(peak)=={39:673,40:763,41:673,42:378,43:60}
    for v in sorted(ends+(530,),reverse=True):
        I={k for k,row in enumerate(P) if row[0]==v}
        profile[v]=dict(sent=len(I),peaks=dict(Counter(peak[i] for i in I)),
                        any=len(I&anywin),all=len(I&allwin))
    data=dict(rows=KEYS,extensions=prod(len(opts) for k,opts in var.items() if k not in KEYS),
        systems=detail,intervals=profile,lookup=TABLE,universal=[names[k] for k in sorted(allwin)],
        set_count=len(uid),joint_count=len(set(zip(maximum,W))),membership_count=sum(map(len,W)))
    (out/'spectrum.json').write_text(json.dumps(data,sort_keys=True,indent=1)+'\n')
    print('PASS',len(P)*len(WORDS),'scores, 40/41/42/43 in 50/220/210/32 words')
    print('PASS 1,354 possible winners, 20 universal pairs, 78 lists, 97 value-list pairs')

if __name__=='__main__':census(Path(sys.argv[1]))
