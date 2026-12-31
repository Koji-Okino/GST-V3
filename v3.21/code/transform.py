"""Bounded transformations and lower bounds for selected minimum rule systems."""
from metric import *
from argparse import ArgumentParser


def steps(p):
    return list(zip(p,p[1:]))


def input_paths(first,second):
    _,es=parent.match('all',first['start'],first['end'])
    if es!=parent.match('all',second['start'],second['end'])[1]:
        raise ValueError('Different endpoint profiles')
    result=[]
    for obj in (first,second):
        events=list(map(tuple,obj['steps']))
        word,local=parent.project(es,events)
        result.append((word,local,events))
    return es,result


def group(word,reverse):
    w=word[:]
    swaps=[]
    for j in range(1,len(w)):
        while j>0 and (w[j-1]<w[j] if reverse else w[j-1]>w[j]):
            swaps.append([j-1,-1])
            w[j],w[j-1]=w[j-1],w[j]
            j-=1
    return swaps


def local_route(e,p,q,digits):
    if p==q:
        return []
    ps=paths(*e)
    start,stop=ps.index(p),ps.index(q)
    g=graph(e,digits)
    dist=distances(g,stop)
    assert dist[start]>=0
    route=[]
    while start!=stop:
        nxt=min(t for t in g[start] if dist[t]==dist[start]-1)
        a,b=ps[start],ps[nxt]
        # Distinct components at the endpoints of a bridge have disjoint interiors.
        j=next(t for t,(v,w) in enumerate(zip(a,b)) if v!=w)-1
        k=next(t for t,(v,w) in enumerate(zip(a[::-1],b[::-1])) if v!=w)-1
        row=ROW[a[j],a[-k-1]]
        options=MENU[row][digits.get(row,0)]
        mid=a[j:len(a)-k]
        side=options.index(mid)
        assert b[j:len(b)-k]==options[1-side]
        route.append((j,row,side))
        start=nxt
    return route


ROW={(r['upper'],r['lower']):i for i,r in enumerate(BOOK)}


def replay(es,events,moves,digits):
    data=events[:]
    word,_=parent.project(es,data)
    for m in moves:
        if not isinstance(m,list) or len(m) not in (2,3) or any(type(x)!=int for x in m):
            raise ValueError('Malformed move')
        i,r=m[:2]
        if not 0<=i<len(data)-1:
            raise ValueError('Bad offset')
        if r==-1:
            if len(m)!=2 or word[i]==word[i+1]:
                raise ValueError('Bad exchange')
            data[i],data[i+1]=data[i+1],data[i]
            word[i],word[i+1]=word[i+1],word[i]
        else:
            if not 0<=r<len(MENU) or len(m)!=3 or m[2] not in (0,1):
                raise ValueError('Bad bridge')
            x=MENU[r][digits.get(r,0)]
            old,new=steps(x[m[2]]),steps(x[1-m[2]])
            if data[i:i+len(old)]!=old or len(set(word[i:i+len(old)]))!=1:
                raise ValueError('Wrong side')
            data[i:i+len(old)]=new
            word[i:i+len(old)]=[word[i]]*len(new)
    actual,_=parent.project(es,data)
    assert word==actual
    return data


def crossing_lower(es,inputs):
    # Use a fixed-length coordinate as the marker. A move involving any
    # third coordinate contributes zero to this pair's lower bound.
    answer=0
    for i,j in combinations([i for i,e in enumerate(es) if e[0]!=e[1]],2):
        if STATS[es[j]][1]:
            i,j=j,i
        if STATS[es[j]][1]:
            continue
        observations=[]
        for word,local,_ in inputs:
            at=0
            out=[]
            for event in word:
                if event==i: at+=1
                if event==j: out.append(local[i][at])
            observations.append(out)
        D=hasse(es[i])[2]
        answer+=sum(D[a][b] for a,b in zip(*observations,strict=True))
    return answer


def transform(first,second,system):
    digits=decode(system)
    es,inputs=input_paths(first,second)
    (a,p,x),(b,q,y)=inputs
    candidates=[]
    for rev in (False,True):
        left,right=group(a,rev),group(b,rev)
        candidates.append((len(left)+len(right),rev,left,right))
    count,rev,left,right=min(candidates)
    moves=left[:]
    offset=0
    for i in sorted(range(65),reverse=rev):
        part=local_route(es[i],p[i],q[i],digits)
        moves.extend([offset+j,r,k] for j,r,k in part)
        offset+=len(q[i])-1
    moves.extend(reversed(right))
    if x==y:
        moves=[]
        count=0
    assert replay(es,x,moves,digits)==y
    bridges=len(moves)-count
    swap_lower=crossing_lower(es,inputs)
    assert swap_lower<=count
    assert 2*count<=cross([len(v)-1 for v in p])+cross([len(v)-1 for v in q])
    assert len(moves)<=1584+int(len(set(code(digits)))==1)
    result=dict(system=system,bits=code(digits),moves=moves,swaps=count,bridges=bridges,
                upper=len(moves),lower=bridges+swap_lower,swap_lower=swap_lower,
                optimal=(count==swap_lower))
    return result


@cache
def local_diameter(e,relevant):
    return diameter(graph(e,dict(relevant)))[0]


def fixed_ends(first,system):
    """Exact diameter for any graded interval. Only endpoint lists are read."""
    _,es=parent.match('all',first['start'],first['end'])
    if any(STATS[e][1] for e in es):
        raise ValueError('The fixed endpoints have more than one saturated length')
    digits=decode(system)
    lengths=[height(e) for e in es]
    diameters=[local_diameter(e,tuple((i,digits[i]) for i in switches(e))) for e in es]
    return dict(system=system,length=sum(lengths),exchanges=cross(lengths),
                local=sum(diameters),diameter=cross(lengths)+sum(diameters))


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('first')
    parser.add_argument('second',nargs='?')
    parser.add_argument('--graded',action='store_true')
    group=parser.add_mutually_exclusive_group()
    group.add_argument('--system',type=int)
    group.add_argument('--bits',default='0000')
    args=parser.parse_args()
    if args.graded==(args.second is not None):
        parser.error('Give one endpoint file with --graded, or two history files')
    try:
        n=system_for(args.bits) if args.system is None else args.system
        first=json.loads(Path(args.first).read_bytes())
        ans=fixed_ends(first,n) if args.graded else transform(first,json.loads(Path(args.second).read_bytes()),n)
    except (KeyError,TypeError,ValueError,OSError) as err:
        parser.error(str(err))
    print(json.dumps(ans,indent=2))


if __name__=='__main__':
    main()
