"""Independent implementation using cell inclusion, forward cut costs and a lifted graph.
The finite data and source model are shared. This does not import the proof program.
"""
import json,sys,resource
from pathlib import Path
from functools import cache
from collections import Counter,defaultdict
from itertools import combinations_with_replacement,product
from math import prod
if not __debug__:raise RuntimeError('Enable assertions')
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,)*2)
root=Path(__file__).resolve().parents[1]
def read(n):return json.loads((root/n).read_bytes())
base='parent/parent/parent/parent/data/'
V={r['id']:frozenset(r['cells']) for r in read(base+'vertices.json')}
down={i:{j for j in V if V[j]<V[i]} for i in V}
nexts={i:sorted(x.difference(*(down[j] for j in x))) for i,x in down.items()}
@cache
def paths(u,v):
    if u==v:return ((u,),)
    return tuple((u,)+p for x in nexts[u] if V[v]<=V[x] for p in paths(x,v))
def bfs(start,adj):
    todo=[start];d={start:0}
    for u in todo:
        for v in adj[u]:
            if v not in d:d[v]=d[u]+1;todo.append(v)
    return d
def segments(P,book):
    edges={}
    for i,p in enumerate(P):
        for a in range(len(p)):
            for b in range(a+2,min(len(p),a+5)):
                s=p[a:b+1]
                if s not in book:continue
                t=book[s]
                j=P.index(p[:a]+t+p[b+1:])
                assert (i,j) not in edges
                edges[i,j]=a,b,a+len(t)-1
    return edges
def rules(digits):
    book={}
    for r,x in enumerate(bridges):
        u,v=map(tuple,options[r][digits.get(r,0)] if r in options else x['sides'])
        assert u not in book and v not in book
        book[u]=v;book[v]=u
    return book

bridges=read(base+'bridges.json')
options={x['row']:x['options'] for x in read('parent/parent/parent/data/catalogue.json')['variables']}
def check_focal():
    data=read('data/focal.json');P=paths(584,443)
    assert list(map(list,P))==data['paths']
    A=defaultdict(set)
    for p in P:
        for x,y in zip(p,p[1:]):A[x].add(y);A[y].add(x)
    phi=bfs(443,A)
    assert {str(x):v for x,v in phi.items()}==data['potential']
    assert phi[584]==phi[581]==6 and phi[443]==0
    assert all(abs(phi[a]-phi[b])<=1 for a in A for b in A[a])
    flag={i:len(p)==7 for i,p in enumerate(P)}
    for z,r in enumerate(data['digits']):
        edges=segments(P,rules({767:z}))
        assert sorted((i,j) for i,j in edges if i<j)==list(map(tuple,r['edges']))
        G=defaultdict(set)
        for i,j in edges:
            for state in [False,True]:
                G[i,state].add((j,state or flag[j]))
        for rec in r['walks']:
            w=rec['walk']
            assert flag[w[-1]]
            # For a given initial cut, propagate minimum costs forward.
            costs=[]
            for cut in range(len(P[w[0]])):
                live={cut:0}
                for i,j in zip(w,w[1:]):
                    a,b,c=edges[i,j];new=defaultdict(lambda:10**6)
                    for k,price in live.items():
                        if a<k<b:
                            new[a]=min(new[a],price+k-a)
                            new[c]=min(new[c],price+b-k)
                        else:
                            u=k if k<=a else k+c-b
                            new[u]=min(new[u],price)
                    live=new
                costs.append(min(v+abs(k-3) for k,v in live.items()))
            assert costs==rec['vector'] and max(costs)<=3
        assert [tuple(q['pair']) for q in r['pairs']]==list(combinations_with_replacement(range(10),2))
        for row in r['pairs']:
            i,j=row['pair'];D=bfs((i,flag[i]),G)
            assert row['r']==D[j,True]
            assert row['d']==min(D.get((j,False),100),D[j,True])
            u,v=[r['walks'][x]['walk'] for x in row['walk_ids']]
            assert (u[0],v[0])==(i,j) and u[-1]==v[-1]==row['terminal']
            assert len(u)+len(v)-2==row['r']
        assert next(x for x in r['pairs'] if x['pair']==[0,0])['r']==6+2*z
    print('PASS 58 forward cut vectors and 110 lifted distances')
def check_backgrounds():
    src=read('parent/data/sources.json')
    B=read('data/backgrounds.json')
    for name,cap in src.items():
        assert len(cap)==65 and cap[7]==383
        for t in [False,True]:
            fs=[];extra=[]
            for i,u in enumerate(cap):
                if i==6:continue
                q=Counter()
                for a in down[u]|{u}:
                    for b in down[a]|{a}:
                        if t and nexts[b]:continue
                        lengths={len(p)-1 for p in paths(a,b)}
                        if len(lengths)>1:
                            assert i==7
                            if (a,b)!=(383,302):extra.append(max(lengths))
                        q[max(lengths)]+=1
                fs.append(q)
            key=name+('_reduced' if t else '_all')
            item=B[key]
            # Evaluate at an integer larger than the sum of coefficients.
            base=1+prod(sum(q.values()) for q in fs)
            v=prod(sum(n*base**h for h,n in q.items()) for q in fs)
            poly=[]
            while v:v,d=divmod(v,base);poly.append(d)
            assert item['by_height']==poly and item['all']==sum(poly)
            assert sum(poly[3 if name=='II' else 4:])==item['strict']
            assert len(extra)*(base-1)//(153 if t else 1044)==item['added']
            if name=='II':
                assert item['only_00']==sum(poly[8:]) and item['both_behaviors']==sum(poly[9:])
    print('PASS independent polynomial evaluation, full and reduced endpoints')
def check_queries():
    sys.path.insert(0,str(root/'code'))
    from compare import result
    full=read('data/focal.json')
    for z in (0,1):
        table=full['digits'][z]
        for m in range(47):
            c=next(r for r in table['maxima'] if r['first']<=m<=r['last'])
            for entry in table['pairs']:
                y=result('II',str(z),m,entry['pair'][::-1],17)
                assert y['maximizing_pairs']==c['pairs'] and y['D443']==17+6*m+c['offset']
                assert y['conditional']==17+min(7*m+entry['d'],6*m+entry['r'])
                assert y['gap_447_minus_443']==m+4-c['offset']
                assert y['competitor_diameter']==17+7*m+4
    count=0
    for line in (root/'parent/data/census.txt').read_text().splitlines():
        r=line.split()
        for m in range(42):
            a=result('III',r[0],m)
            assert a['sign']==r[-2][min(m,4)] and a['threshold']==int(r[-1])
            assert a['competitor_minus_Fstar']==9*m+17
            count+=1
    assert count==688128
    for args in [('II','2',1),('II','1',47),('II','1',2,[0,10]),('III','0',2),('III','000000000',42),('III','000000000',2,[1,2])]:
        try:result(*args)
        except ValueError:pass
        else:raise AssertionError(args)
    print('PASS lookup II 5170 conditional cases, III 688128 signs, 6 bad inputs')
if __name__=='__main__':
    check_focal()
    check_backgrounds()
    check_queries()
