"""Ordered maximizing pairs with fixed projections, and the complete diagonal
case in ideal II. Intervals with coincident endpoints remain distinguished."""
from model import *
from math import factorial
from collections import Counter
from query import tables

def grid(a,b,t):
    """Number of 0<=x<=a, 0<=y<=b with x+y<=t."""
    def tri(v): return (v+1)*(v+2)//2 if v>=0 else 0
    return tri(t)-tri(t-a-1)-tri(t-b-1)+tri(t-a-b-2)

def counts(z,p,q,lengths):
    if type(z)!=int or z not in (0,1) or p not in L|S or q not in L|S:
        raise ValueError('Invalid digit or focal path index')
    if any(type(b)!=int or b<0 for b in lengths):raise ValueError('Require nonnegative lengths')
    lengths=[b for b in lengths if b]
    m=sum(lengths);s=len(lengths)
    J=(m*m-sum(b*b for b in lengths))//2
    R=tables()
    rs=len(R[z,p,q,1]['walk'])-1
    rl=len(R[z,p,q,0]['walk'])-1 if p in L and q in L else None
    mx=J+6*m+rs
    if rl is not None:mx=min(mx,J+7*m+rl)
    dp=Counter({(0,0):1})
    for b in lengths:
        dp+=Counter({(k+1,a+b):v for (k,a),v in dp.items()})
    out=dict(long_only=0,tie=0,short_only=0)
    for (k,a),v in dp.items():
        multiplicity=v*factorial(k)*factorial(s-k)
        if rl is None:
            out['short_only']+=multiplicity*(a+1 if p in L else 1)*(m-a+1 if q in L else 1)
        else:
            t=m+rl-rs
            if t<0:out['long_only']+=multiplicity
            else:
                low=grid(a,m-a,t-1)
                out['short_only']+=multiplicity*low
                out['tie']+=multiplicity*(grid(a,m-a,t)-low)
    return dict(maximum=mx,ordered=sum(out.values()),**out)

def options_by_height():
    hist={}
    for i,u in enumerate(src):
        if i==6:continue
        c=Counter()
        for a in down[u]|{u}:
            for b in down[a]|{a}:
                w=paths(a,b)
                if len(w)==1:c[len(w[0])-1]+=1
        if c!={0:1}:hist[i]=[c[k] for k in range(max(c)+1)]
    return hist

def census():
    hist=options_by_height()
    assert len(hist)==10
    # (numbers of positions on each side, lengths on each side).
    state=Counter({(0,0,0,0):1})
    for row in hist.values():
        new=Counter()
        for (k,l,a,b),v in state.items():
            new[k,l,a,b]+=v*row[0]
            for h,n in enumerate(row[1:],1):
                new[k+1,l,a+h,b]+=v*n
                new[k,l+1,a,b+h]+=v*n
        state=new
    bg=Counter()
    for (k,l,a,b),v in state.items():
        if not k:bg[b]+=v
    assert set(bg)==set(range(28)) and sum(bg.values())==prod(map(sum,hist.values()))
    result={'local_counts':hist,'chain_backgrounds':[bg[m] for m in range(28)],'digits':[]}
    for z in (0,1):
        R=6+2*z
        rows=[]
        for m in range(28):
            row=dict(m=m,backgrounds=0,long_only=0,tie=0,short_only=0)
            if m>=6+z:
                row['backgrounds']=bg[m]
                for (k,l,a,b),v in state.items():
                    if a+b!=m:continue
                    f=v*factorial(k)*factorial(l)*(2-z)
                    if m<R:row['long_only']+=f
                    else:
                        n=grid(a,b,m-R-1)
                        row['short_only']+=f*n
                        row['tie']+=f*(grid(a,b,m-R)-n)
            row['ordered']=sum(row[c] for c in ('long_only','tie','short_only'))
            rows.append(row)
        totals={k:sum(row[k] for row in rows) for k in rows[0] if k!='m'}
        result['digits'].append(dict(z=z,by_height=rows,totals=totals))
    return result

def check_extrema():
    facts=load('focal.json')
    for z in (0,1):
        W=tables()
        for p,q in product(range(10),repeat=2):
            n,h=len(P[p])-1,len(P[q])-1
            M=W[z,p,q,1]['cost']
            cells=lambda F,v:{(i,j) for i,r in enumerate(F) for j,a in enumerate(r) if a==v}
            goal={(0,h),(n,0)}
            if p in L:goal.add((1,h))
            if q in L:goal.add((n,1))
            assert max(map(max,M))==6 and cells(M,6)==goal
            if p in L and q in L:
                F=W[z,p,q,0]['cost']
                assert max(map(max,F))==7 and cells(F,7)=={(0,7),(7,0)}
                assert F[1][7]==F[7][1]==6
            prior=next(v for v in facts['digits'][z]['pairs'] if v['pair']==sorted((p,q)))
            for m in range(47):
                v=counts(z,p,q,[m])
                assert v['maximum']==min(7*m+prior['d'],6*m+prior['r'])
        for m in range(47):
            old=next(x for x in facts['digits'][z]['maxima'] if x['first']<=m<=x['last'])
            diag=[p for p,q in old['pairs'] if p==q]
            assert diag==([] if m<6+z else ([0,7] if z==0 else [0]))
            for p in range(10):
                assert (counts(z,p,p,[m])['maximum']==6*m+old['offset'])==(p in diag)
    print('PASS 298 maximal cut sets, 9400 fixed-background maxima and 94 diagonal lists')

if __name__=='__main__':
    if len(sys.argv)>1 and sys.argv[1]!='--build':
        if len(sys.argv)<4:raise SystemExit('Usage: extremes.py z p q [length ...]')
        z,p,q,*lengths=map(int,sys.argv[1:])
        print(json.dumps(counts(z,p,q,lengths),indent=2))
    else:
        check_extrema()
        r=census()
        path=ROOT/'data/extremes.json'
        if '--build' in sys.argv:path.write_text(json.dumps(r,indent=2)+'\n')
        assert load('extremes.json')==json.loads(json.dumps(r))
        for t in r['digits']:print('diagonal totals digit',t['z'],t['totals'])
        for m in (7,8,9):print('unit positions',m,counts(1,0,0,[1]*m))
        print('PASS chain backgrounds',sum(r['chain_backgrounds']),'heights 0..27')
