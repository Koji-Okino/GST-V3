"""GST v3.38: feasible tuple reconfiguration, with one common path at record 3 fixed."""
from pathlib import Path
from functools import cache
from collections import deque
from itertools import product
import argparse,json
import spectrum as S

ROOT=Path(__file__).resolve().parents[1]
TYPES={'L':next(t for t in S.PROFILES if t[4]==3),
       'R':next(t for t in S.PROFILES if t[3]==3),
       'D':next(t for t in S.PROFILES if t[3]==t[4])}

@cache
def graph(r):
    orders=S.local(r)[0]; ids={w:i for i,w in enumerate(orders)}
    edges=[]
    for w in orders:
        row=[]
        for j in range(len(w)-1):
            v=w[:j]+(w[j+1],w[j])+w[j+2:]
            if v in ids:row.append(ids[v])
        edges.append(tuple(sorted(row)))
    return tuple(edges)

def pair_cost(r,pair):
    p,q=pair;b=S.local(r)[2]
    return (b[p]^b[q]).bit_count()
def pair_sign(r,pair):
    tp=S.order_types(r);return S.sign(*(tp[i] for i in pair))

@cache
def sort_path(r,p,q):
    """Bubble the next target event left; each step is one legal adjacent swap."""
    orders=S.local(r)[0];ids={w:i for i,w in enumerate(orders)}
    w=list(orders[p]);target=orders[q];trace=[p]
    for i,e in enumerate(target):
        j=w.index(e)
        while j>i:
            w[j-1],w[j]=w[j],w[j-1];j-=1
            v=ids[tuple(w)];assert v in graph(r)[trace[-1]];trace.append(v)
    assert trace[-1]==q and len(trace)-1==pair_cost(r,(p,q))
    return tuple(trace)

@cache
def block_pair(r,w,sgn):
    """Stable component sorting on opposite sides, with the specified sign."""
    orders,parts,_,_=S.local(r);a,b=map(set,parts);word=orders[w]
    u=tuple(x for x in word if x in a);v=tuple(x for x in word if x in b)
    ids={seq:i for i,seq in enumerate(orders)}
    return (ids[u+v],ids[v+u]) if sgn=='+' else (ids[v+u],ids[u+v])

@cache
def activate(r,w,sgn):
    p,q=block_pair(r,w,sgn);trace=[(w,w)]
    trace.extend((v,w) for v in sort_path(r,w,p)[1:])
    trace.extend((p,v) for v in sort_path(r,w,q)[1:])
    assert len(trace)==S.LO[r]+1
    assert [pair_cost(r,x) for x in trace]==list(range(S.LO[r]+1))
    assert pair_sign(r,trace[-1])==sgn
    return tuple(trace)

@cache
def reverse_pair(r,p,q):
    trace=[(p,q)]
    trace.extend((v,q) for v in sort_path(r,p,q)[1:])
    trace.extend((q,v) for v in sort_path(r,q,p)[1:])
    assert trace[-1]==(q,p)
    return tuple(trace)

def reverse_walk(pairs):
    """Canonical endpoints. Return (record 7,15,17) pairs at all 85 vertices."""
    sig,k,d=S.inspect_pairs(pairs,S.ENDS[0]);assert d==22 and k==S.mask((7,17))
    assert sig in ('+0+','-0-')
    assert all(p==q for r,(p,q) in pairs.items() if r not in (7,17))
    current=[pairs[r] for r in S.SPECIAL];trace=[tuple(current)]
    activation=activate(15,pairs[15][0],sig[0])
    phases=[(1,activation),(0,reverse_pair(7,*pairs[7])),
            (2,reverse_pair(17,*pairs[17])),(1,activation[::-1])]
    for i,route in phases:
        assert current[i]==route[0]
        for pair in route[1:]:current[i]=pair;trace.append(tuple(current))
    assert len(trace)==85 and trace[-1]==tuple(pairs[r][::-1] for r in S.SPECIAL)
    return tuple(trace)

def chamber(pattern):
    lower=sum(S.LO[r] for r,s in zip(S.SPECIAL,pattern) if s!='*')
    n=4
    for r,s in zip(S.SPECIAL,pattern):
        orders,parts,_,_=S.local(r)
        if s=='*':n*=len(orders)
        else:
            # One minimum pair per choice of the two common internal orders.
            tp=S.order_types(r);n*=sum(z==1 for z in tp)
    return lower,n

def intersection(p,q):
    if any(a!=b and '*' not in (a,b) for a,b in zip(p,q)):return None
    fixed=''.join(b if a=='*' else a for a,b in zip(p,q))
    return sum(S.LO[r] for r,s in zip(S.SPECIAL,fixed) if s!='*')

def component_count(kind,budget):
    pats=S.templates(TYPES[kind]);present=[p for p in pats if chamber(p)[0]<=budget]
    parent={p:p for p in present}
    def find(p):
        while parent[p]!=p:p=parent[p]
        return p
    for i,p in enumerate(present):
        for q in present[:i]:
            h=intersection(p,q)
            if h is not None and h<=budget:parent[find(p)]=find(q)
    classes={}
    for p in present:classes.setdefault(find(p),[]).append(p)
    count=0
    for ps in classes.values():
        if len(ps)==1 and chamber(ps[0])[0]==budget:count+=chamber(ps[0])[1]
        else:count+=1
    return count

def solve(profile,pairs=None,ret=(497,2,139),ep=(247,72,281)):
    t=tuple(profile);ep=tuple(ep);ret=tuple(ret)
    if t not in S.PROFILES or t[3]!=t[4]:raise ValueError('choose one of the three class D profiles')
    if ep not in S.ENDS or ret not in S.m.UNIVERSAL:raise ValueError('invalid endpoints or retained pair')
    if pairs is None:
        pairs={r:(0,0) for r in S.RECS};pairs[7]=(0,45);pairs[17]=(0,69);pairs=S.translate(pairs,ep)
    sig,k,d=S.inspect_pairs(pairs,ep)
    if d!=22 or sig not in ('+0+','-0-'):raise ValueError('input must be a feasible cost-22 tuple')
    pp=S.translate(pairs,ep,True)
    # Record 3 stays fixed; canonical reindexing there is unnecessary for these walks.
    canonical=dict(pp);canonical[3]=(0,0)
    raw=reverse_walk(canonical);steps=[]
    for state in raw:
        now=dict(pp);now.update(dict(zip(S.SPECIAL,state)));now=S.translate(now,ep)
        sig,mask,d=S.inspect_pairs(now,ep)
        assert any(S.accepts(p,sig) for p in S.templates(t))
        steps.append(dict(paths=now,signs=sig,cost=d,changed=S.names(mask)))
    assert steps[0]['paths']==pairs
    assert steps[-1]['paths']=={r:x[::-1] for r,x in pairs.items()}
    return dict(version='v3.38',doi='10.5281/zenodo.25155746',profile=t,retained=ret,endpoints=ep,
                moves=84,minimum_cost_ceiling=42,maximum_changed_records=3,walk=steps)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest='command',required=True)
    q=sub.add_parser('components');q.add_argument('budget',type=int)
    q=sub.add_parser('reverse');q.add_argument('--profile',type=int,nargs=5,default=TYPES['D'])
    q.add_argument('--paths',type=Path);q.add_argument('--endpoints',type=int,nargs=3,default=S.ENDS[0])
    q.add_argument('--retained',type=int,nargs=3,default=(497,2,139));q.add_argument('--out',type=Path)
    a=p.parse_args()
    try:
        if a.command=='components':result={k:component_count(k,a.budget) for k in TYPES}
        else:
            pp=None if a.paths is None else {int(r):tuple(v) for r,v in json.loads(a.paths.read_text()).items()}
            result=solve(a.profile,pp,a.retained,a.endpoints)
        raw=json.dumps(result,indent=2)+'\n'
        if getattr(a,'out',None):a.out.write_text(raw)
        else:print(raw,end='')
    except (ValueError,KeyError,TypeError,OSError) as exc:p.error(str(exc))
