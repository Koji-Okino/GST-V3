"""Finite diameter bounds, graded cases and the six binary choices."""
from metric import *


def local_tables():
    rows={}
    cases={}
    for e in PAIRS:
        g=graph(e)
        sizes=[]
        for comp in components(g):
            diam=max(max(distances(g,i)) for i in comp)
            sizes.append([len(comp),diam])
        # The diameter contribution of an unknown connecting tree is at most c-1.
        upper=sum(d+1 for _,d in sizes)-1
        rows[e]=(height(e),upper,sizes)
        if STATS[e][1]:
            continue
        bits=[i for i in BITS if in_interval(i,e)]
        assert set(switches(e))==set(bits)
        if not bits:
            assert len(sizes)==1
            continue
        table=[]
        for vals in product(range(2),repeat=len(bits)):
            d,_=diameter(graph(e,dict(zip(bits,vals))))
            assert d==3*len(bits)-2+int(len(set(vals))==1)
            table.append(d)
        cases[e]=dict(bits=bits,diameters=table,reduced=not LOW[e[1]])
    assert len(rows)==5729 and len(cases)==15
    assert sum(len(v['diameters']) for v in cases.values())==72
    emit('data/local.json',[[*e,*v] for e,v in rows.items()],True)
    return rows,cases


def bounds(rows):
    caps=[]
    for i,v in enumerate(cap_vertices()):
        opts=parent.options(CLOSED[v],False)
        h=max(rows[e][0] for e in opts)
        ends=[e for e in opts if rows[e][0]==h]
        assert all(w==v and not LOW[u] for w,u in ends)
        caps.append(dict(id=i,root=v,height=h,upper=max(rows[e][1] for e in opts),
                         high=[[u,rows[w,u][1]] for w,u in ends]))
    bounds={}
    for name in NAMES:
        active={i:cap_id(w) for i,w in enumerate(TOP[name]) if LOW[w]}
        heights=[caps[t]['height'] for t in active.values()]
        b=sum(caps[t]['upper'] for t in active.values())
        bounds[name]=dict(positions=sorted(active),caps=list(active.values()),heights=heights,
                          length=sum(heights),cross=cross(heights),local_bound=b,
                          upper=cross(heights)+b,deficient=cross(heights)+b-sum(heights)+max(heights))
    print('Bounds',bounds)
    assert [bounds[s]['cross'] for s in NAMES]==[1514,1248,1090]
    # Only full-height intervals remain in I and II. The only flexible ones are
    # the interval studied in critical.py and the following cap-6 case in II.
    high={}
    for cap in caps:
        if cap['id']==5:
            continue
        for u,_ in cap['high']:
            e=cap['root'],u
            if e==SPECIAL:
                continue
            if e==(584,443):
                assert switches(e)==(767,)
                for k in (0,1):
                    g=graph(e,{767:k})
                    lens=[len(p)-1 for p in paths(*e)]
                    ds=Counter()
                    for i in range(len(g)):
                        for j,d in enumerate(distances(g,i)):
                            assert d>=0
                            a,b=sorted((lens[i],lens[j]))
                            ds[a,b]=max(ds[a,b],d)
                    assert ds[7,7]==4 and ds[6,6]==2 and ds[6,7]==4+k
                continue
            assert not switches(e)
            high[e]=diameter(graph(e,{}))[0]
    for name,base in [('I',54),('II',53)]:
        b=bounds[name]
        assert b['deficient'] < b['cross']+base+16
        order=[i for i in b['caps'] if i!=0]
        dsum=0
        mult=1
        for t in order:
            v=caps[t]['root']
            scores=[(u,high[v,u]) for u,_ in caps[t]['high'] if (v,u) in high]
            mx=max(d for _,d in scores)
            dsum+=mx
            mult*=sum(d==mx for _,d in scores)
        assert dsum==base and mult==4
        b['other_diameters']=dsum
        b['graded_critical_alternatives']=mult
    assert bounds['III']['upper']<1584
    return caps,bounds


def graded(cases):
    lists={tuple(r['bits']) for r in cases.values()}
    assert lists=={a[i:j] for a in (BITS[:3],BITS[2:]) for i in range(len(a))
                   for j in range(i+1,len(a)+1)}
    assert len(lists)==len(cases)
    assert all((w in IDEALS[s][7]) for w,u in cases for s in NAMES)
    assert all(not any(w in row for w,u in cases) for b in BOXES for i,row in enumerate(b) if i!=7)
    c=parent.read('data/census.json')
    populations={}
    for key in ['all','terminal']:
        end=key=='terminal'
        multipliers=[]
        for box in BOXES:
            counts=[sum(STATS[e][1]==0 for e in parent.options(row,end)) for row in box]
            col=counts.pop(7)
            assert col==(146 if end else 1029)
            multipliers.append(prod(counts))
        scale=sum(multipliers)
        eligible=[r['bits'] for r in cases.values() if len(r['bits'])>1 and (not end or r['reduced'])]
        assert len(eligible)==(5 if end else 9)
        assert scale*col==c[key]['union']['spread'][0]
        populations[key]=dict(total=scale*col,per_interval=scale,parts=multipliers,
                              sensitive=scale*len(eligible),eligible=eligible)
    patterns=[]
    for z in product(range(2),repeat=6):
        digits=dict(zip(BITS,z))
        pat={'word':code(digits,BITS),'core':code(digits),'diameter':1584+int(len(set(code(digits)))==1)}
        for key,p in populations.items():
            pat[key]=sum(len(set(digits[i] for i in b))>1 for b in p['eligible'])
        patterns.append(pat)
    assert [p['word'] for p in patterns if p['all']==9]==['010101','101010']
    assert sum(p['terminal']==5 for p in patterns)==16
    assert sum(p['diameter']==1584 for p in patterns)==56
    assert all(p['diameter']==1584 for p in patterns if p['terminal']==5)
    print('Grade totals',populations)
    print('Joint distribution',Counter((p['diameter'],p['all'],p['terminal']) for p in patterns))
    return dict(cases=[dict(pair=list(e),**r) for e,r in cases.items()],
                populations=populations,patterns=patterns,
                optima=dict(worst=TOTAL*7//8,all=TOTAL//32,terminal=TOTAL//4))


def main():
    rows,cases=local_tables()
    caps,source=bounds(rows)
    switches_data=[dict(row=i,upper=BOOK[i]['upper'],lower=BOOK[i]['lower'],
                        size=BOOK[i]['size'],options=MENU[i]) for i in VARIABLE]
    emit('data/catalogue.json',dict(systems=TOTAL,variables=switches_data,core=CORE,order=BITS))
    emit('data/bounds.json',dict(caps=caps,sources=source))
    emit('data/graded.json',graded(cases))


if __name__=='__main__':
    main()
