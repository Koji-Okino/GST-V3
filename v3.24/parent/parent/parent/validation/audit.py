"""Validation from distributed cell sets. No imports from the research modules."""
from collections import Counter, defaultdict
from itertools import product,combinations
from math import prod
from pathlib import Path
import resource,json
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,)*2)
if not __debug__: raise RuntimeError('Enable assertions')
root=Path(__file__).resolve().parents[1]
def read(path):return json.loads((root/path).read_bytes())
v=[set(x['cells']) for x in read('parent/data/vertices.json')]
lower=[{j for j,y in enumerate(v) if y<x} for x in v]
edge=[sorted(row.difference(*(lower[j] for j in row))) for row in lower]
paths=defaultdict(list)
for i in range(len(v)):
    pending=[(i,)]
    for p in pending:
        paths[i,p[-1]].append(p)
        pending.extend(p+(j,) for j in edge[p[-1]])
for group in paths.values():group.sort()
assert len(paths)==5729
book=read('parent/data/bridges.json')
variants=[]
for r in book:
    ps=paths[r['upper'],r['lower']]
    variants.append(list(product(*([p for p in ps if p[1] in g] for g in r['components']))))
assert prod(map(len,variants))==4458050224128
assert all(list(map(list,a[0]))==b['sides'] for a,b in zip(variants,book,strict=True))
assert read('data/catalogue.json')['variables']==[
    dict(row=i,upper=r['upper'],lower=r['lower'],size=r['size'],
         options=[[list(x),list(y)] for x,y in variants[i]])
    for i,r in enumerate(book) if len(variants[i])>1]


def rule_map(digits,forced=False):
    m={}
    for i,options in enumerate(variants):
        if forced and len(options)>1:continue
        a,b=options[digits.get(i,0)]
        m[a],m[b]=b,a
    return m


def neighbours(p,rules):
    for i in range(len(p)-2):
        for j in range(i+3,min(len(p),i+5)+1):
            piece=p[i:j]
            if piece in rules:
                yield p[:i]+rules[piece]+p[j:]


def component_data(group,rules):
    ids={p:j for j,p in enumerate(group)}
    reach=[(1<<j)|sum(1<<ids[q] for q in neighbours(p,rules)) for j,p in enumerate(group)]
    # Propagate all starting vertices as bit sets until stabilization.
    changed=[0]*len(group)
    adj=[list(ids[q] for q in neighbours(p,rules)) for p in group]
    for j,row in enumerate(adj):
        assert len(set(row))==len(row)
        if row:changed[j]=1
    t=1
    while True:
        t+=1
        old=reach[:]
        any_change=False
        for j,row in enumerate(adj):
            for k in row:reach[j]|=old[k]
            if old[j]!=reach[j]:
                changed[j]=t
                any_change=True
        if not any_change:break
    parts=defaultdict(list)
    for mask,count in zip(reach,changed):parts[mask].append(count)
    return sorted([len(a),max(a)] for a in parts.values())


def all_intervals():
    forced=rule_map({},True)
    local={(w,u):(m,b,sorted(c)) for w,u,m,b,c in read('data/local.json')}
    cases=read('data/graded.json')['cases']
    graded={tuple(x['pair']):x for x in cases}
    tested=0
    for e,group in sorted(paths.items()):
        h=max(map(len,group))-1
        parts=component_data(group,forced)
        assert local[e]==(h,sum(d+1 for n,d in parts)-1,parts)
        if len(parts)>1 and len(set(map(len,group)))==1:
            r=graded[e]
            for i,z in enumerate(product(range(2),repeat=len(r['bits']))):
                assert component_data(group,rule_map(dict(zip(r['bits'],z))))==[[len(group),r['diameters'][i]]]
                tested+=1
    assert len(local)==5729 and tested==72
    print('PASS 5729 forced component decompositions and 72 graded cases')
    caps=read('parent/parent/parent/data/caps.json')
    bound=read('data/bounds.json')
    for i,c in enumerate(caps):
        x=v.index(set(c['failures']))
        selected=[e for e in paths if v[e[0]]<=v[x]]
        h=max(local[e][0] for e in selected)
        ends=[[u,local[w,u][1]] for w,u in sorted(selected) if local[w,u][0]==h]
        assert all(w==x and not edge[u] for w,u in selected if local[w,u][0]==h)
        assert dict(root=x,id=i,high=ends,height=h,upper=max(local[e][1] for e in selected))==bound['caps'][i]
    print('PASS 14 cap bounds and maximum-height endpoints')
    # Direct copy of the position table printed in GST v3.20.
    rows=[[2,3,7,0,10,4,8,9,11,1,13,12],[2,3,6,0,10,8,9,11,1,13,12],[2,3,5,0,8,9,11,1,13,12]]
    for key,terminal in [('all',False),('terminal',True)]:
        factors=[]
        for cap in caps:
            roots=set(cap['failures'])
            factors.append(sum(v[w]<=roots and (not terminal or not edge[u]) and
                               len(set(map(len,ps)))==1 for (w,u),ps in paths.items()))
        counts=[prod(factors[t] for t in r) for r in rows]
        intersection=prod(factors[t] for t in rows[0] if t!=4)
        total=sum(counts)-intersection
        obj=read('data/graded.json')['populations'][key]
        assert total==obj['total'] and obj['per_interval']*factors[0]==total
        assert [n*factors[0] for n in obj['parts']]==[counts[0],counts[1]-intersection,counts[2]]
    print('PASS both background counts by inclusion-exclusion')


def project(a,word):
    current=a['start'][:]
    loc=[[x] for x in current]
    order=[]
    for x,y in word:
        i=current.index(x)
        assert y in edge[x] and y not in current
        current[i]=y
        order.append(i)
        loc[i].append(y)
    assert sorted(current)==sorted(a['end'])
    return order,list(map(tuple,loc))


def example(tag):
    stem='standard' if tag=='one_change' else tag
    a,b=[read('examples/'+stem+'_'+s+'.json') for s in ('start','target')]
    assert a['start']==b['start'] and a['end']==b['end']
    r=read('examples/'+tag+'_moves.json')
    digits={}
    index=r['system']
    for i in reversed(range(len(book))):
        index,digits[i]=divmod(index,len(variants[i]))
    assert not index
    rules=rule_map(digits)
    x,y=a['steps'][:],b['steps']
    wa,pa=project(a,x)
    wb,pb=project(a,y)
    swaps=0
    for move in r['moves']:
        i,j=move[:2]
        assert 0<=i<len(x)-1
        if j==-1:
            assert len(move)==2 and not (set(x[i]) & set(x[i+1]))
            x[i:i+2]=x[i:i+2][::-1]
            swaps+=1
        else:
            assert 0<=j<len(variants) and move[2] in (0,1)
            p=variants[j][digits[j]][move[2]]
            q=rules[p]
            assert x[i:i+len(p)-1]==[list(z) for z in zip(p,p[1:])]
            x[i:i+len(p)-1]=[list(z) for z in zip(q,q[1:])]
        project(a,x)
    assert x==y and swaps==r['swaps']
    local=0
    for p,q in zip(pa,pb):
        dist={p:0}
        fifo=[p]
        for u in fifo:
            for w in neighbours(u,rules):
                if w not in dist:dist[w]=dist[u]+1;fifo.append(w)
        local+=dist[q]
    # In these examples the other coordinates occur as oppositely ordered blocks.
    other=[j for j,p in enumerate(pa) if len(p)>1 and j!=7]
    assert [i for i in wa if i!=7]==sorted(i for i in wa if i!=7)
    assert [i for i in wb if i!=7]==sorted((i for i in wb if i!=7),reverse=True)
    assert all(len(set(map(len,paths[pa[i][0],pa[i][-1]])))==1 for i in other)
    k=[len(pa[j])-1 for j in other]
    cross=sum(m*n for m,n in combinations(k,2))
    if tag=='graded':
        assert wa[-7:]==[7]*7 and wb[:7]==[7]*7
        assert len(set(map(len,paths[383,255])))==1
    else:
        assert wa[0]==7 and wa[-6:]==[7]*6 and wb[:6]==[7]*6 and wb[-1]==7
        assert pa[7][1]==381 and pb[7][6]==356
        verts=set().union(*paths[383,302])
        reached={381}
        for i in range(7):
            assert 356 not in reached
            reached|={j for j in verts if any(j in edge[u] or u in edge[j] for u in reached)}
        assert 356 in reached
    assert cross+7*sum(k)==swaps
    assert local==r['bridges'] and local+swaps==len(r['moves'])==r['upper']==r['lower']
    print('PASS',tag,'replay and lower bound',local,swaps,local+swaps)


if __name__=='__main__':
    all_intervals()
    for name in ('standard','one_change','ones','graded','second'):
        example(name)
