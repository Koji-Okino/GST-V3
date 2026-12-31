"""Certificate for the prefix bound, source maxima and background counts."""
from shared import *

@cache
def first_shortening(p):
    # Stay in the forced component of a prefix until the last move.
    for r in range(2,len(p)):
        e=(p[0],p[r])
        if STATS[e][0]>=r: continue
        ps=paths(*e)
        ds=distances(graph(e),ps.index(p[:r+1]))
        candidates=[]
        for row,opts in pieces(e)[1].items():
            witnesses=[]
            for edges in opts:
                possible=[(ds[a]+1,a,b) for edge in edges for a,b in (edge,edge[::-1])
                          if ds[a]>=0 and len(ps[b])==r]
                if not possible:break
                witnesses.append(min(possible))
            else:
                candidates.append((max(w[0] for w in witnesses),row,witnesses))
        if candidates:
            c,row,cert=min(candidates)
            return dict(r=r,c=c,row=row,prefix=p[:r+1],cert=cert)
    raise AssertionError(p)

def proof(name):
    w,u,v,h,B,L,t=CASES[name]
    e=(w,u)
    ps=paths(*e)
    long={i for i,p in enumerate(ps) if len(p)==h+1}
    g=graph(e)
    parts=list(components(g))
    labels={a:i for i,part in enumerate(parts) for a in part}
    assert long in list(map(set,parts))
    dims=[max(max(distances(g,i)) for i in part) for part in parts]
    partsizes=[(len(ps[a[0]])-1,len(a),d) for a,d in zip(parts,dims)]
    links={}
    for row,options in pieces(e)[1].items():
        st=[{tuple(sorted((labels[i],labels[j]))) for i,j in opt} for opt in options]
        assert len(set.intersection(*st))==1
        links[row]=sorted(st[0])[0]
    if name=='III':
        assert partsizes==[(8,9,5),(9,293,18),(8,81,14),(7,5,3)]
        assert set(links.values())=={(0,1),(1,2),(2,3),(0,3)}
        assert max(dims[i]+1+dims[j] for i,j in links.values())==33
        assert dims[0]+dims[3]+dims[2]+2==24 and dims[1]+dims[0]+dims[3]+2==28
    else:
        assert sorted(partsizes)==[(6,3,2),(7,7,4)]
        assert [diameter(graph(e,{767:z}))[0] for z in range(2)]==[4,5]
    assert dims[labels[min(long)]]==B
    special={}
    rows=[]
    for i in sorted(long):
        ds=distances(g,i)
        for j in sorted(long):
            d=ds[j]
            if j<=i or d<=L:continue
            for x in (i,j):special[x]=first_shortening(ps[x])
            a,b=special[i],special[j]
            R,S=a['r'],b['r']
            x,y=h+1-R,h+1-S
            delta=d-L-1
            k=h+2-R-S
            q=x*(a['c']+1)+y*(b['c']+1)+max(x,y)*(delta+B-L-1)+delta
            assert k>0 and k*t>q
            rows.append([i,j,d,k,q,q//k+1])
    assert len(rows)==(17 if name=='III' else 1) and max(row[-1] for row in rows)==t
    assert not switches((w,v)) and STATS[w,v]==(h,0)
    n=diameter(graph((w,v),{}))[0]
    assert n==L+1
    return dict(components=partsizes,links=links,prices=special,pairs=rows,
                rival=[w,v,len(paths(w,v)),n],paths=len(ps),full=len(long),
                forced_edges=len(pieces(e)[0]),assignment_count=prod(len(MENU[i]) for i in switches(e)))

def backgrounds(name,terminal):
    w,u,v,h,B,L,t=CASES[name]
    poly=Counter({0:1})
    for j,row in enumerate(IDEALS[name]):
        if j==6:continue
        f=Counter(height(e) for e in parent.options(row,terminal) if not STATS[e][1])
        assert j==7 or all(not STATS[e][1] for e in parent.options(row,terminal))
        out=Counter()
        for k,x in poly.items():
            for l,y in f.items():out[k+l]+=x*y
        poly=out
    assert SPECIAL in parent.options(IDEALS[name][7],terminal)
    poly2=Counter({0:1})
    for j,row in enumerate(IDEALS[name]):
        if j in (6,7):continue
        nxt=Counter()
        for k,x in poly2.items():
            for e in parent.options(row,terminal):
                nxt[k+height(e)]+=x
        poly2=nxt
    spec={k+7:x for k,x in poly2.items()}
    counts=[sum(x for k,x in a.items() if k>=t) for a in (poly,spec)]
    return dict(graded=poly,split=spec,counts=counts,total=sum(counts),minimum=t)

def source(name):
    w,u,v,h,B,L,t=CASES[name]
    tops=TOP[name]
    caps=read('data/bounds.json')['caps']
    H=[]; columns=[]; maxcost=0
    for i,z in enumerate(tops):
        if not LOW[z]:continue
        cap=caps[cap_id(z)]
        assert z==cap['root']
        H.append(cap['height'])
        if i in (6,7):continue
        scores=[]
        for y,_ in cap['high']:
            assert not switches((z,y)) and STATS[z,y][1]==0
            scores.append([y,diameter(graph((z,y),{}))[0]])
        d=max(y for x,y in scores)
        maxcost+=d
        columns.append([i,z,cap['height'],d,[x for x,y in scores if y==d]])
    assert prod(len(row[-1]) for row in columns)==4
    assert maxcost==(45 if name=='III' else 49)
    assert [y for y,_ in caps[cap_id(w)]['high']]==[u,v]
    assert [y for y,_ in caps[0]['high']]==[255,302]
    assert STATS[383,255]==(7,0) and diameter(graph((383,255),{}))[0]==14
    rest=max(bound for a,b,_,bound,_ in read('data/local.json')
             if a in CLOSED[383] and (a,b)!=SPECIAL)
    assert rest==28
    upper=read('data/bounds.json')['sources'][name]['deficient']
    deficient=upper-39+max(rest,17)
    base=cross(H)+maxcost+L+1+16
    assert deficient<base and sum(H)-h>=t
    assert base==(1168 if name=='III' else 1317)
    return dict(heights=H,columns=columns,other=maxcost,cross=cross(H),base=base,
                deficient=deficient,old_bound=upper,rest_cap0=rest)

def main():
    for name in CASES:
        a=proof(name)
        s=source(name)
        bg=[backgrounds(name,flag) for flag in [False,True]]
        print(name,len(a['pairs']),'exceptional path pairs, max sufficient m',max(z[-1] for z in a['pairs']))
        print(name,'diameter',s['base'],'+ epsilon, backgrounds',[x['total'] for x in bg])
        output('data/'+name+'.json',dict(proof=a,source=s,backgrounds=bg))
if __name__=='__main__':main()
