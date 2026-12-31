"""Exact finite data for GST v3.24. Run in check mode after extraction."""
from seventh import M, ROOT, scan, nonuniform
from collections import Counter, defaultdict
from itertools import combinations_with_replacement, product
from math import prod
from pathlib import Path
import json, sys
if not __debug__: raise RuntimeError("Enable assertions")


def record(name, obj):
    s=(json.dumps(obj,indent=2,sort_keys=True)+'\n').encode()
    p=ROOT/'data'/name
    if '--generate' in sys.argv:p.write_bytes(s)
    assert p.read_bytes()==s,name
    print('PASS',name,flush=True)


def back(p,q,f):
    a=next(i for i,(x,y) in enumerate(zip(p,q)) if x!=y)-1
    t=next(i for i,(x,y) in enumerate(zip(p[::-1],q[::-1])) if x!=y)
    b,c=len(p)-t,len(q)-t
    assert 2<=b-a<=4 and 2<=c-a<=4 and p[a]==q[a] and p[b]==q[c]
    return f[:a+1]+[min(j-a+f[a], b-j+f[c]) for j in range(a+1,b)]+f[c:]


def formula(z,m):
    if z==0:return min(m+4,6)
    return max(5,min(m+4,6),min(m+3,7),min(m,8))


def focal():
    e=(584,443)
    P=M.paths(*e)
    assert M.switches(e)==(767,) and len(P)==10 and P==tuple(sorted(P))
    assert [(x,y) for x,y in sorted(M.pieces(e)[0])] == sorted(M.pieces(e)[0])
    s=[i for i,p in enumerate(P) if len(p)==7]
    assert s==[4,5,6] and {len(p) for p in P}=={7,8}
    v,adj,D=M.hasse(e)
    assert D[584][443]==D[581][443]==6
    assert P[0][1]==581 and max(max(x.values()) for x in D.values())==6
    result={'paths':P, 'potential':{str(x):D[x][443] for x in v},'digits':[]}
    print('II paths',len(P),'short',s,'cover edges',sum(map(len,adj))//2)
    for z in (0,1):
        g=M.graph(e,{767:z})
        edges=[(i,j) for i,row in enumerate(g) for j in sorted(row) if i<j]
        dist=[M.distances(g,i) for i in range(10)]
        assert min(map(min,dist))==0
        banks={}; vectors=[]; ids={}
        for a in s:
            # Enumerate shortest walks to a. Retain one central-cut certificate per input.
            def visit(w,f):
                i=w[0]
                if max(f)<=3 and (i,a) not in banks:
                    banks[i,a]=w
                    ids[i,a]=len(vectors)
                    vectors.append(dict(walk=w,vector=f))
                for j in sorted(g[i]):
                    if dist[j][a]==dist[i][a]+1:
                        visit([j]+w,back(P[j],P[i],f))
            visit([a],[abs(k-3) for k in range(7)])
        assert set(banks)==set(product(range(10),s))-{(0,6)}
        pairs=[]
        for i,j in combinations_with_replacement(range(10),2):
            d=dist[i][j]
            r=min(dist[i][a]+dist[j][a] for a in s)
            if i in s or j in s:assert r==d
            else:assert M.distances(M.graph(e),i)[j]==d
            a=next(a for a in s if (i,a) in banks and (j,a) in banks and dist[i][a]+dist[j][a]==r)
            pairs.append(dict(pair=[i,j],d=d,r=r,terminal=a,walk_ids=[ids[i,a],ids[j,a]]))
        hist=Counter((x['d'],x['r']) for x in pairs)
        seq=[]
        for m in range(47):
            scores=[min(m+x['d'],x['r']) for x in pairs]
            top=max(scores)
            who=[x['pair'] for x,u in zip(pairs,scores) if u==top]
            assert top==formula(z,m)
            assert (m+4-top>0)==(m>=3)
            if z and m>=8: assert who==[[0,0]]
            if seq and (seq[-1]['pairs'],seq[-1]['offset'])==(who,top):
                seq[-1]['last']=m
            else:seq.append(dict(first=m,last=m,pairs=who,offset=top))
        assert max(x['r']-x['d'] for x in pairs)==6+2*z
        print('digit',z,'central walks',len(vectors),'pairs',len(pairs),'d,r bins',len(hist))
        print('maxima',[(x['first'],x['last'],x['offset'],len(x['pairs'])) for x in seq])
        result['digits'].append(dict(edges=edges,walks=vectors,pairs=pairs,maxima=seq))
    return result


def multiply(a,b):
    c=Counter()
    for i,x in a.items():
        for j,y in b.items(): c[i+j]+=x*y
    return c


def polynomials():
    out={}
    for name,threshold in [('II',3),('III',4)]:
        for reduced in (False,True):
            key=name+('_reduced' if reduced else '_all')
            p=Counter({0:1})
            for i,row in enumerate(M.IDEALS[name]):
                if i==6: continue
                opts=M.parent.options(row,reduced)
                if i!=7:assert all(M.STATS[e][1]==0 for e in opts)
                else:
                    assert len(opts)==(153 if reduced else 1044)
                    assert sum(M.STATS[e][1]>0 for e in opts)==(7 if reduced else 15)
                p=multiply(p,Counter(M.height(e) for e in opts))
            assert set(p)==set(range(47 if name=='II' else 42)) and min(p.values())>0
            b=json.loads((ROOT/'parent/parent/data'/(name+'.json')).read_bytes())['backgrounds'][int(reduced)]
            diff={m:p[m]-sum(b[k].get(str(m),0) for k in ('graded','split')) for m in p}
            assert all(diff[m]>=0 and (m>=4 or diff[m]==0) for m in p)
            strict=sum(v for m,v in p.items() if m>=threshold)
            out[key]={'by_height':[p[m] for m in range(len(p))],
                      'all':sum(p.values()), 'strict':strict, 'added':sum(diff.values())}
            if name=='II':
                out[key]['only_00']=sum(v for m,v in p.items() if m>=8)
                out[key]['both_behaviors']=sum(v for m,v in p.items() if m>=9)
            print('backgrounds',key,'total',sum(p.values()),'uniform',strict,'added',sum(diff.values()))
    return out


def main():
    assert M.TOTAL==4458050224128 and len(M.VARIABLE)==23
    for e,h,d in [((584,447),7,4),((571,448),9,17)]:
        assert M.STATS[e]==(h,0) and not M.switches(e) and M.diameter(M.graph(e))[0]==d
    record('focal.json',focal())
    record('backgrounds.json',polynomials())
    keys=nonuniform()
    assert Counter(map(M.height,keys))=={4:6,5:5,6:3,7:1}
    scans=[]
    for e in keys:
        obj=scan(e);scans.append(obj)
        print('position 7',e,obj['assignments'],obj['histogram'],flush=True)
    assert sum(x['assignments'] for x in scans)==124200
    record('position7.json',scans)
    print('PASS 15 nongraded intervals, 124200 interval-assignment pairs')
    print('PASS 110 conditional maxima at 47 heights and both competitor diameters')


if __name__=='__main__':main()
