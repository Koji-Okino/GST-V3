"""GST v3.39: exact distances between cost-22 tuples in the feasible graph."""
from pathlib import Path
from functools import cache
from itertools import combinations, product
from collections import Counter
import argparse, json
import barriers as B
import spectrum as S

ROOT=Path(__file__).resolve().parents[1]
VERSION='v3.39'
DOI='10.5281/zenodo.25192956'

@cache
def internal_mask(r):
    orders,parts,bits,rel=S.local(r)
    component={x:i for i,p in enumerate(parts) for x in p}
    return sum(1<<j for j,(x,y) in enumerate(combinations(range(len(orders[0])),2))
               if component[x]==component[y])

def internal_distance(r,p,q):
    bits=S.local(r)[2]
    return ((bits[p]^bits[q]) & internal_mask(r)).bit_count()

@cache
def internal_representatives(r):
    seen={}
    for i,b in enumerate(S.local(r)[2]):seen.setdefault(b & internal_mask(r),i)
    return tuple(seen.values())

def endpoint_tuple(orientation='+', choices=(0,0,0,0,0), common3=0):
    """choices in record order 2,7,12,15,17; 15 is an actual path index."""
    pp={r:(0,0) for r in S.RECS};pp[3]=(common3,common3)
    for r,k in zip(S.ACTIVE,choices):
        if r in (7,17):pp[r]=B.block_pair(r,internal_representatives(r)[k],orientation)
        else:pp[r]=(k,k)
    return pp

def statistics(first,second,profile,ep=(247,72,281)):
    profile,ep=tuple(profile),tuple(ep)
    if profile not in S.PROFILES:raise ValueError('profile outside the thirteen')
    for pp in (first,second):
        sig,mask,cost=S.inspect_pairs(pp,ep)
        if cost!=22 or not any(S.accepts(p,sig) for p in S.templates(profile)):
            raise ValueError('both endpoints must be feasible cost-22 tuples')
    if first[3]!=second[3]:raise ValueError('different common record-3 paths are disconnected')
    p,q=(S.translate(x,ep,True) for x in (first,second))
    s,t=B.pair_sign(7,p[7]),B.pair_sign(7,q[7])
    local={r:internal_distance(r,p[r][0],q[r][0]) for r in S.ACTIVE}
    E=sum(local.values());w,z=p[15][0],q[15][0];bits=S.local(15)[2]
    X=((bits[w]^bits[z]) & ~internal_mask(15)).bit_count()
    opposite=s!=t
    distance=84+2*E if opposite else 2*(E+X)
    unrestricted=(44 if opposite else 0)+2*(E+X)
    peak=42 if opposite else (22 if p==q else 23)
    support=3 if opposite or any(p[r]!=q[r] for r in (2,12,15)) else 2
    return dict(orientations=[s,t],internal_distances=local,E=E,X=X,
                distance=distance,unrestricted_distance=unrestricted,
                excess=distance-unrestricted,minimum_cost_ceiling=peak,
                minimum_peak_changed_records=support)

def canonical_walk(p,q):
    """Construct a shortest feasible walk for canonical endpoint labels."""
    now=dict(p);walk=[dict(now)];s=B.pair_sign(7,p[7]);t=B.pair_sign(7,q[7])
    def put(r,side,path):
        old=now[r];assert path in B.graph(r)[old[side]]
        new=list(old);new[side]=path;now[r]=tuple(new);walk.append(dict(now))
    def single(r,side,target):
        for v in B.sort_path(r,now[r][side],target)[1:]:put(r,side,v)
    def paired(r,target):
        # Both sides have identical internal orders. A swap within a component
        # is copied to the other side; for equal paths, arbitrary swaps work.
        orders=S.local(r)[0];ids={w:i for i,w in enumerate(orders)}
        for v in B.sort_path(r,now[r][0],target)[1:]:
            oldword=orders[now[r][0]];newword=orders[v]
            js=[i for i,(a,b) in enumerate(zip(oldword,newword)) if a!=b]
            assert len(js)==2 and js[1]==js[0]+1
            x,y=oldword[js[0]],oldword[js[1]]
            other=list(orders[now[r][1]]);i=other.index(x)
            assert i+1<len(other) and other[i+1]==y
            other[i],other[i+1]=other[i+1],other[i]
            mirror=ids[tuple(other)];put(r,0,v);put(r,1,mirror)
    def pair_route(r,route):
        assert now[r]==route[0]
        for pair in route[1:]:
            sides=[i for i in (0,1) if now[r][i]!=pair[i]];assert len(sides)==1
            put(r,sides[0],pair[sides[0]])
    if s==t:
        for r in S.ACTIVE:paired(r,q[r][0])
    else:
        pair_route(15,B.activate(15,p[15][0],s))
        single(7,0,p[7][1])
        assert now[7][0]==now[7][1]
        # At this cost-30 vertex, do every internal or neutral adjustment.
        paired(7,q[7][0])
        for r in (2,12):paired(r,q[r][0])
        paired(17,q[17][1])
        paired(15,B.block_pair(15,q[15][0],s)[0])
        single(7,1,q[7][1])
        pair_route(17,B.reverse_pair(17,*now[17]))
        pair_route(15,B.activate(15,q[15][0],s)[::-1])
    assert now==q
    return walk

def connect(first,second,profile,ret=(497,2,139),ep=(247,72,281)):
    profile,ret,ep=tuple(profile),tuple(ret),tuple(ep)
    if ret not in S.m.UNIVERSAL:raise ValueError('invalid retained pair')
    stats=statistics(first,second,profile,ep)
    pp,qq=(S.translate(x,ep,True) for x in (first,second))
    states=canonical_walk(pp,qq);steps=[]
    for p in states:
        p=S.translate(p,ep);sig,k,d=S.inspect_pairs(p,ep)
        assert any(S.accepts(pat,sig) for pat in S.templates(profile))
        steps.append(dict(paths=p,signs=sig,cost=d,changed=S.names(k)))
    assert len(steps)-1==stats['distance']
    assert max(x['cost'] for x in steps)==stats['minimum_cost_ceiling']
    assert max(len(x['changed']) for x in steps)==stats['minimum_peak_changed_records']
    return dict(version=VERSION,doi=DOI,profile=profile,retained=ret,endpoints=ep,
                **stats,walk=steps)

def poly(r,internal=True):
    ids=internal_representatives(r) if internal else range(len(S.local(r)[0]))
    return Counter((internal_distance(r,i,j) if internal else B.pair_cost(r,(i,j)))
                   for i in ids for j in ids)

def multiply(p,q):
    out=Counter()
    for i,a in p.items():
        for j,b in q.items():out[i+j]+=a*b
    return out

def distributions():
    A=Counter({0:1})
    for r in (2,7,12,17):A=multiply(A,poly(r))
    same=multiply(A,poly(15,False));opposite=multiply(A,poly(15))
    N=108864
    L={2*k:v for k,v in same.items()}
    D=Counter({2*k:2*v for k,v in same.items()})
    for k,v in opposite.items():D[84+2*k]+=2*126**2*v
    assert sum(L.values())==N*N and sum(D.values())==(2*N)**2
    return L,dict(D)

def example(kind='diameter'):
    p=endpoint_tuple();q=dict(p)
    if kind=='reversal':q={r:pair[::-1] for r,pair in p.items()}
    else:
        for r in S.ACTIVE:
            ids=range(len(S.local(r)[0])) if r==15 and kind=='same' else internal_representatives(r)
            score=lambda j:(B.pair_cost(r,(0,j)) if kind=='same' and r==15 else internal_distance(r,0,j))
            v=max(ids,key=score)
            q[r]=B.block_pair(r,v,'+' if kind=='same' else '-') if r in (7,17) else (v,v)
    return connect(p,q,B.TYPES['D'])

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--example',choices=['diameter','same','reversal'],default='diameter')
    parser.add_argument('--source',type=Path);parser.add_argument('--target',type=Path)
    parser.add_argument('--profile',type=int,nargs=5,default=B.TYPES['D'])
    parser.add_argument('--endpoints',type=int,nargs=3,default=S.ENDS[0])
    parser.add_argument('--retained',type=int,nargs=3,default=(497,2,139))
    parser.add_argument('--out',type=Path);a=parser.parse_args()
    try:
        if a.source or a.target:
            if not(a.source and a.target):raise ValueError('supply both source and target')
            read=lambda p:{int(r):tuple(pair) for r,pair in json.loads(p.read_text()).items()}
            result=connect(read(a.source),read(a.target),a.profile,a.retained,a.endpoints)
        else:result=example(a.example)
        raw=json.dumps(result,indent=2,sort_keys=True)+'\n'
        if a.out:a.out.write_text(raw)
        else:print(raw,end='')
    except (ValueError,KeyError,TypeError,OSError) as e:parser.error(str(e))
