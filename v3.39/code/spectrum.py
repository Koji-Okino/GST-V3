"""GST v3.37. Ordered background paths, with freely chosen interleavings."""
from pathlib import Path
from collections import Counter,defaultdict
from functools import cache
from itertools import product,combinations
import argparse,csv,json
import model as m
import query

# The classifier repeatedly asks for the same finite downsets. No caller mutates them.
query.below=cache(query.below)

ROOT=Path(__file__).resolve().parents[1]
ACTIVE=(2,7,12,15,17)
SPECIAL=(7,15,17)
RECS=tuple(m.CAP)
ENDS=tuple(product((247,260),(72,73),(281,282)))
TOP={2:1,7:14,12:1,15:25,17:14}
LO={7:12,15:20,17:10}
PROFILES=sorted((a,41-a-e,a-f,e,f) for f,e in [(3,5),(5,3),(5,5)]
                for a in range(14+f,27-e))
def mask(records):
    return sum(1<<j for j,r in enumerate(ACTIVE) if r in records)
def names(k):
    return tuple(r for j,r in enumerate(ACTIVE) if k>>j&1)

def templates(t):
    """List of sufficient two-record patterns. Strings are in 7,15,17 order."""
    if t not in PROFILES:raise ValueError('profile outside the thirteen')
    e,f=t[3:]
    if f==3:return ('+*+','+-*')
    if e==3:return ('-*-','-+*')
    return ('+*+','+-*','-*-','-+*','*++','*--')
def accepts(pattern,signs):
    return all(p=='*' or p==x for p,x in zip(pattern,signs))
def bounds(t,k):
    if not 0<=k<32:raise ValueError('mask must be in 0..31')
    s=set(names(k));choices=[]
    for pattern in templates(t):
        fixed=set(r for r,p in zip(SPECIAL,pattern) if p!='*')
        if fixed<=s:choices.append(sum(LO[r] for r in fixed)+len(s)-2)
    if not choices:return None
    return min(choices),sum(TOP[r] for r in s)

@cache
def local(r,v=None):
    """Event orders in the original path-index order. Rank labels use path zero."""
    u,w=m.CANON[r]
    first,rel,words=m.event_poset(u,w if v is None else v)
    parts=tuple(tuple(g) for g in m.connected(len(first),rel))
    orders=tuple(tuple(first.index(e) for e in seq) for seq in words)
    bits=[]
    for seq in orders:
        ranks={x:i for i,x in enumerate(seq)}
        bits.append(sum(1<<j for j,(x,y) in enumerate(combinations(range(len(seq)),2))
                        if ranks[x]>ranks[y]))
    return orders,parts,tuple(bits),rel
@cache
def order_types(r):
    orders,parts,_,_=local(r)
    if r not in SPECIAL:return [0]*len(orders)
    a,b=parts
    return [1 if set(p[:len(a)])==set(a) else -1 if set(p[:len(b)])==set(b) else 0 for p in orders]
def sign(x,y):
    return '+' if (x,y)==(1,-1) else '-' if (x,y)==(-1,1) else '0'

@cache
def catalog(r):
    """Count distinct ordered pairs, recording one representative per sign and cost."""
    orders,parts,bits,rel=local(r)
    typ=order_types(r);freq=Counter();pick={}
    for i,b in enumerate(bits):
        for j,c in enumerate(bits):
            key=sign(typ[i],typ[j]),(b^c).bit_count()
            freq[key]+=1
            if key not in pick:pick[key]=i,j
    assert sum(freq.values())==len(bits)**2
    assert {d for z,d in freq}==set(range(TOP[r]+1))
    if r in SPECIAL:
        for z in '+-':
            assert {d for w,d in freq if w==z}==set(range(LO[r],TOP[r]+1))
    return freq,pick

def poly_product(P,Q):
    ans=Counter()
    for (a,i),x in P.items():
        for (b,j),y in Q.items():ans[a|b,i+j]+=x*y
    return ans
def poly_sum(*terms):
    ans=Counter()
    for factor,P in terms:
        for key,n in P.items():ans[key]+=factor*n
    return Counter({k:n for k,n in ans.items() if n})
def local_poly(r,s='*'):
    out=Counter()
    for (z,d),n in catalog(r)[0].items():
        if s in (z,'*'):out[mask([r]) if d else 0,d]+=n
    return out
def mul(*args):
    P={(0,0):1}
    for Q in args:P=poly_product(P,Q)
    return P
@cache
def distribution(equal,lower):
    """Closed inclusion-exclusion formulas, for one fixed endpoint triple."""
    if lower not in (247,260):raise ValueError('record-3 lower endpoint')
    X,Y,Z=[local_poly(r) for r in SPECIAL]
    p,q,r=[local_poly(rec,'+') for rec in SPECIAL]
    L=mul(p,poly_sum((1,mul(Y,r)),(1,mul(q,Z)),(-1,mul(q,r))))
    extra=mul(q,r,poly_sum((1,X),(-2,p)))
    U=poly_sum((2,L),(2,extra)) if equal else L
    ans=mul({(0,0):len(local(3,lower)[0])},local_poly(2),local_poly(12),U)
    assert all(x>0 for x in ans.values())
    return ans

# Four colors in first-cut order F,C,B,E. A whole record is a single group
# unless its two components are used at different boundaries/centers.
def groups(pattern):
    out=[]
    for r in RECS:
        split=r in SPECIAL and pattern[SPECIAL.index(r)]!='*'
        if split:
            out.extend((r,j,len(g)) for j,g in enumerate(local(r)[1]))
        else:
            out.append((r,-1,m.CAP[r]))
    return out
@cache
def coloring(t,pattern):
    """One assignment for every pair with this pattern. No path index is used."""
    a,b,c,e,f=t
    assert pattern in templates(t)
    data=groups(pattern)
    colors={}
    for r,z in zip(SPECIAL,pattern):
        if z=='*':continue
        j=0 if r in (7,15) else 1
        colors[r,j]=0 if (j==0)==(z=='+') else 3
    if f==e==5 and pattern[0]!='*':colors[14,-1]=0 if pattern[0]=='+' else 3
    pool=[(r,j,h) for r,j,h in data if (r,j) not in colors]
    for bits in product((1,2),repeat=len(pool)):
        if sum(h for (_,_,h),k in zip(pool,bits) if k==1)==c:break
    else:raise AssertionError((t,pattern))
    colors.update({(r,j):k for (r,j,h),k in zip(pool,bits)})
    assert [sum(h for r,j,h in data if colors[r,j]==k) for k in range(4)]==[f,c,b,e]
    return {r:tuple(colors.get((r,j),colors.get((r,-1))) for j in range(len(local(r)[1]))) for r in RECS}

def choose(t,k,d):
    limits=bounds(t,k)
    if limits is None or not limits[0]<=d<=limits[1]:raise ValueError('unattainable support or cost')
    for pattern in templates(t):
        need={r:z for r,z in zip(SPECIAL,pattern) if z!='*'}
        S=names(k)
        if not set(need)<=set(S):continue
        ds={r:LO[r] if r in need else 1 for r in S}
        extra=d-sum(ds.values())
        if extra<0:continue
        for r in S:
            add=min(extra,TOP[r]-ds[r]);ds[r]+=add;extra-=add
        assert not extra
        pairs={r:(0,0) for r in RECS}
        for r,w in ds.items():
            pairs[r]=next(pair for (z,h),pair in catalog(r)[1].items() if h==w and z==need.get(r,z))
        return pattern,pairs
    raise AssertionError('interval construction')

@cache
def index_maps(r,lower):
    orders=local(r)[0];alt=local(r,lower)[0]
    assert local(r)[3]==local(r,lower)[3] and len(orders)==len(alt)
    back={seq:i for i,seq in enumerate(alt)}
    fwd=tuple(back[w] for w in orders)
    inverse={i:j for j,i in enumerate(fwd)}
    return fwd,tuple(inverse[i] for i in range(len(fwd)))
def translate(pairs,endpoints,back=False):
    pp=dict(pairs)
    for r,v in zip((17,18),endpoints[1:]):
        tr=index_maps(r,v)[int(back)]
        pp[r]=tuple(tr[i] for i in pp[r])
    return pp

def inspect_pairs(pairs,endpoints):
    if endpoints not in ENDS:raise ValueError('invalid endpoint triple')
    if set(pairs)!=set(RECS):raise ValueError('supply exactly the nine positive-height records')
    lows=dict(zip((3,17,18),endpoints));dist={}
    for r in RECS:
        orders,parts,bits,rel=local(r,lows.get(r))
        if len(pairs[r])!=2 or any(type(i) is not int or not 0<=i<len(bits) for i in pairs[r]):raise ValueError('invalid local index')
        i,j=pairs[r];dist[r]=(bits[i]^bits[j]).bit_count()
    if dist[3]:raise ValueError('record 3 must match')
    pp=translate(pairs,endpoints,True)
    sig=''.join(sign(*(order_types(r)[i] for i in pp[r])) for r in SPECIAL)
    return sig,mask([r for r,w in dist.items() if w]),sum(dist.values())

def construct(t,pattern,pairs,ret,ep):
    """Here pairs use actual endpoint indices, including any common path at 3."""
    assert ret in m.UNIVERSAL and ep in ENDS
    sig,k,d=inspect_pairs(pairs,ep);assert accepts(pattern,sig)
    v,p,q=ret;case=m.case(v,p,q);H=case['H']
    coordinates=((0,5),(1,4),(min(case['J']),1),(max(case['J'])+1,0))
    col=coloring(t,pattern)
    low=dict(zip((3,17,18),ep))
    obj=dict(ideal='III',digits={},intervals={'6':[571,v,p,q]})
    for side,name in enumerate(('first','second')):
        slots=[[] for _ in range(H+1)]
        for r in RECS:
            u,w=m.CANON[r];v0=low.get(r,w)
            orders,parts,_,_=local(r,v0)
            obj['intervals'][str(r)]=[u,v0,*pairs[r]]
            colors=col[r] if r!=3 else (col[3][0],)*len(parts)
            cut={i:coordinates[z][side] for part,z in zip(parts,colors) for i in part}
            seq=[cut[i] for i in orders[pairs[r][side]]]
            assert seq==sorted(seq)
            for j in seq:slots[j].append(r)
        obj[name]=[r for j,slot in enumerate(slots) for r in slot+([6] if j<H else [])]
    return obj

def verify_obj(obj,t,k,d,ret,ep):
    a=query.classify(obj);assert a['universal'] and a['pair']==list(ret)
    assert tuple(a['statistics'][x] for x in ('a','b','c','e','f'))==t
    assert tuple(obj['intervals'][str(r)][1] for r in (3,17,18))==ep
    changed=[];cost=0
    for key,(u,v,i,j) in obj['intervals'].items():
        r=int(key)
        if r==6 or i==j:continue
        changed.append(r);words=m.event_poset(u,v)[2];rank={x:n for n,x in enumerate(words[j])}
        cost+=sum(rank[x]>rank[y] for x,y in combinations(words[i],2))
    assert sorted(changed)==list(names(k)) and d==cost

def solve(t,ret=(497,2,139),ep=(247,72,281),k=None,d=None,pairs=None):
    t,ret,ep=map(tuple,(t,ret,ep))
    if ret not in m.UNIVERSAL or ep not in ENDS:raise ValueError('invalid retained pair or endpoints')
    patterns=templates(t);P=distribution(t[3]==t[4],ep[0])
    result=dict(profile=t,retained=ret,endpoints=ep,ordered_tuples=sum(P.values()))
    if pairs is not None:
        if k is not None or d is not None:raise ValueError('select either fixed paths or support/cost')
        sig,k,d=inspect_pairs(pairs,ep)
        pat=next((p for p in patterns if accepts(p,sig)),None)
        if pat is None:return dict(**result,feasible=False,signs=sig)
    else:
        rows=sorted((w,len(names(s)),s) for s,w in P if (k is None or s==k) and (d is None or d==w))
        if not rows:return dict(**result,feasible=False,mask=k,cost=d)
        d,_,k=rows[0]
        pat,pp=choose(t,k,d);pairs=translate(pp,ep)
        sig,_,_=inspect_pairs(pairs,ep)
    obj=construct(t,pat,pairs,ret,ep);verify_obj(obj,t,k,d,ret,ep)
    return dict(**result,feasible=True,signs=sig,pattern=pat,mask=k,support=names(k),cost=d,
                tuples_at_support_and_cost=P[k,d],paths=pairs,history=obj)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('t',nargs=5,type=int)
    parser.add_argument('--support',nargs='+',type=int,choices=ACTIVE)
    parser.add_argument('--cost',type=int);parser.add_argument('--paths',type=Path)
    parser.add_argument('--endpoints',type=int,nargs=3,default=(247,72,281))
    parser.add_argument('--retained-pair',type=int,nargs=3,default=(497,2,139))
    parser.add_argument('--out',type=Path)
    args=parser.parse_args()
    try:
        pairs={int(r):tuple(p) for r,p in json.loads(args.paths.read_text()).items()} if args.paths else None
        result=solve(args.t,args.retained_pair,args.endpoints,mask(args.support) if args.support else None,args.cost,pairs)
        if args.out and 'history' in result:
            args.out.write_text(json.dumps(result.pop('history'),indent=2)+'\n')
            result['history_file']=str(args.out)
        print(json.dumps(result,indent=2))
    except (ValueError,OSError,TypeError) as exc:parser.error(str(exc))
