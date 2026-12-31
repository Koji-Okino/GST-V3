"""Four projected witnesses with fixed internal orders; costs recomputed on words."""
import resource
s,h=resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,(min(i for i in (s,h,27500000000) if i>=0),h))
from pathlib import Path
from functools import cache
import sys
sizes={7:(3,4),15:(5,4),17:(2,5)}
def block(r):
    a,b=sizes[r];return ('A'*a+'B'*b,'B'*b+'A'*a)
def ranks(x):return [i-j for j,i in enumerate(i for i,t in enumerate(x) if t=='A')]
def cost(x,y):return sum(abs(i-j) for i,j in zip(ranks(x),ranks(y)))
def step(w,k):
    for i in range(len(w)-1):
        if w[i:i+2]==k:yield w[:i]+k[::-1]+w[i+2:]
@cache
def best(x,y,high):
    nxt=[(u,y) for u in step(x,'AB')]+[(x,v) for v in step(y,'BA')]
    t,p=(max if high else min)((best(u,v,high) for u,v in nxt),default=(0,()))
    return t+cost(x,y),((x,y),)+p
def activate(w,first):
    x=y=w;out=[(x,y)]
    for k in ('BA','AB'):
        while k in (x if k=='BA' else y):
            if k=='BA':x=next(step(x,k))
            else:y=next(step(y,k))
            out.append((x,y))
    return out if first==7 else [p[::-1] for p in out]
def sample(first,high):
    w='ABABABABA';z='AAAAABBBB'
    now={7:block(7),15:(w,w),17:block(17)}
    trace=[now.copy()]
    for r,path in [(15,activate(w,first))]+[(r,best(*block(r),high)[1]) for r in (first,24-first)]+[(15,activate(z,first)[::-1])]:
        assert now[r]==path[0]
        for pair in path[1:]:
            now[r]=pair;trace.append(now.copy())
    assert now=={7:block(7)[::-1],15:(z,z),17:block(17)[::-1]}
    out='time,7L,7R,15L,15R,17L,17R,signs,cost\n';cs=[]
    for i,row in enumerate(trace):
        if i:
            changes=[(p,q) for r in row for p,q in zip(trace[i-1][r],row[r]) if p!=q]
            assert len(changes)==1
            p,q=changes[0];assert q in [*step(p,'AB'),*step(p,'BA')]
        sig=''.join('+' if row[r]==block(r) else '-' if row[r]==block(r)[::-1] else '0' for r in row)
        assert any(all(a=='*' or a==b for a,b in zip(p,sig)) for p in ('+*+','*++','-+*','-*-','*--','+-*'))
        cs.append(sum(cost(*row[r]) for r in row))
        out+=','.join([str(i),*(x for pair in row.values() for x in pair),sig,str(cs[-1])])+'\n'
    assert len(cs)==85 and sum(cs)==(2958 if high else 2906)
    assert max(cs)==42 and [i for i,c in enumerate(cs) if c==42]==[20,44 if first==7 else 40,64]
    return out
for r in (7,17):
    for high in (False,True):
        f=Path(__file__).resolve().parents[1]/'examples'/f"first{r}_{'max' if high else 'min'}.csv"
        data=sample(r,high).encode()
        if sys.argv[1:]==['--write']:f.write_bytes(data)
        else:assert f.read_bytes()==data
print('PASS 4 projected geodesics, 336 moves, 340 vertex occurrences')
