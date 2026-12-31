"""All local path polynomials and global terminal-history counts."""
from history_model import *

def distances(row, degree_one=False):
    out=Counter({(0,0):1})
    for roots in row:
        f=Counter((int(bool(LOW[v])),len(P[v])-1) for v in roots
                  if not degree_one or len(NODES[v]['endpoints'])==1)
        out=Counter({}) if not f else combine(out,f)
    return out
def combine(a,b):
    out=Counter()
    for (x,y),n in a.items():
        for (u,v),m in b.items():out[x+u,y+v]+=n*m
    return out
def main():
    local=[]
    for i,cap in enumerate(CAPS):
        vs=tuple(v for v in ORDER if v==cap or below(v,cap))
        assert set(vs)=={mask(t['failures']) for t in LOCAL[tuple(base.CAPS[i]['side'])]}
        one=[v for v in vs if len(NODES[v]['endpoints'])==1]
        h1=max(len(P[v])-1 for v in one)
        local.append(dict(cap=i,nodes=len(vs),strict_arcs=sum(len(LOW[v]) for v in vs),
            degree_one_maximum_height=h1,degree_one_height_maximizers=sum(len(P[v])-1==h1 for v in one),
            hasse_arcs=sum(len(EDGE[v]) for v in vs),
            top=summary_poly(P[cap]),saturated_top=summary_poly(S[cap]),
            deletion_sizes=dict(Counter((v^u).bit_count() for v in vs for u in EDGE[v])),
            records=[dict(mask=v,failures=cells(v),endpoints=list(NODES[v]['endpoints']),
                          lower=list(LOW[v]),covers=list(EDGE[v]),paths=P[v],saturated=S[v]) for v in vs]))
    emit('data/local_orders.json',local)
    sources={};ideals={};classes={};unions={}
    for sat in (False,True):
        key='saturated' if sat else 'strict'
        sources[key]={n:summary_poly(rowpoly([(v,) for v in top],sat)) for n,top in TOPS.items()}
        ideals[key]={n:summary_poly(rowpoly(row,sat)) for n,row in IDEALS.items()}
        cls=[rowpoly(row,sat) for row in DISJOINT]
        positive=polyadd(cls)
        inc=polyadd(ideals[key][n]['coefficients'] for n in ('I','II','III'))
        for k,x in enumerate(ideals[key]['intersection']['coefficients']): inc[k]-=x
        assert inc==positive and all(x>=0 for x in positive)
        classes[key]=[summary_poly(p) for p in cls]
        unions[key]=summary_poly(positive)
    assert [(sources['strict'][n]['minimum'],sources['strict'][n]['maximum']) for n in TOPS]==[(12,58),(11,53),(10,50)]
    assert [(sources['saturated'][n]['minimum'],sources['saturated'][n]['maximum']) for n in TOPS]==[(33,58),(29,53),(27,50)]
    for n,top in TOPS.items():
        m=sum(bool(LOW[v]) for v in top);D=prod(len(NODES[v]['endpoints']) for v in top)
        assert sources['strict'][n]['shortest_count']==factorial(m)*D
        assert all(sources['strict'][n]['coefficients'][m:])
    d=Counter();one=Counter()
    for row in DISJOINT:d.update(distances(row));one.update(distances(row,True))
    assert sum(d.values())==822085189632000 and sum(one.values())==40585176987264
    assert d[0,0]==1843200 and max(y for x,y in d)==58 and sum(n for (x,y),n in d.items() if y==58)==1
    data=dict(source_histories=sources,ideal_histories=ideals,disjoint_class_histories=classes,
              union_histories=unions,profile_distance_distribution=[[x,y,n] for (x,y),n in sorted(d.items())],
              degree_one_distance_distribution=[[x,y,n] for (x,y),n in sorted(one.items())],
              total_profiles=sum(d.values()),degree_one_profiles=sum(one.values()),reduced_profiles=d[0,0],
              computational_dictionary_sets=len(NODES),region_record_sets=len({v for row in IDEALS.values() for roots in row for v in roots}),
              local_cap_entries=sum(x['nodes'] for x in local),
              local_hasse_arcs=sum(x['hasse_arcs'] for x in local),
              degree_one_maximum_height=max(y for x,y in one))
    emit('data/histories.json',data)
    for kind in ('strict','saturated'):
        for name,z in sources[kind].items():print(kind,name,z['minimum'],z['maximum'],z['total'])
        print('UNION',kind,unions[kind]['total'])
    print('PASS full profile distribution, degree-one maximum height',data['degree_one_maximum_height'])
if __name__=='__main__':main()
