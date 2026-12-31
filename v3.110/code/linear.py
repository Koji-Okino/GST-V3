"""Integer cone intersections for the six linear residuals."""
import limit
import csv,json,sys
from pathlib import Path
from collections import Counter
from marks import ROOT,P,marks,rays,dot,primitive,rows,planes,degree,ORDER,inputs47
LINEAR=tuple(p for p in planes if degree(p)==8)
assert LINEAR==('AJKNO','AJLMO','BGHNO','BHIMN','FHLO','FIJN')

def inputs30():
    base={w:(e,f) for e,w,f in inputs47()}
    for s in csv.DictReader((ROOT/'results/remaining30.tsv').read_text('ascii').splitlines(),delimiter='\t'):
        e,w,f=int(s['epsilon']),s['motion_'+ORDER],s['full']
        assert s['decision']=='retained' and base.pop(w)==(e,f)
        yield e,w,f

def diff(a,b):
    return tuple(x-y for x,y in zip(a,b,strict=True))

def cut(vectors,form,room,equation=True):
    """Intersect by one equation or closed half-space. Keep the support test."""
    pos,neg,out=[],[],set()
    for v in vectors:
        g=dot(form,v)
        if g>0:pos.append((g,v))
        if g<0:neg.append((-g,v))
        if g==0 or (g>0 and not equation):out.add(v)
    for g,u in pos:
        for h,v in neg:
            new=tuple(h*x+g*y for x,y in zip(u,v,strict=True))
            if any(new) and room(new):
                out.add(primitive(new))
    return out

def extend(V,labels,roots,quota,p,depth):
    n=len(labels)
    end=4+n*len(roots)
    def room(v):
        return all(sum(x>0 for x in v[4+i:end:n])<=q for i,q in enumerate(quota))
    scores=[]
    for a in roots:
        if a[0] in p:continue
        j=next(t for t,Q in enumerate(P) if a[0] not in Q)
        row=[-int(i==j) for i in range(1,5)]
        row.extend(int(r==a)*(int(y in P[j])-int(y in p)) for r in roots for y in labels)
        scores.append(tuple(row)+(0,)*depth)
    assert len(scores)>=2
    out=set()
    for k,high in enumerate(scores):
        low=scores[:k]+scores[k+1:]
        v=V
        for q in low[1:]:
            v=cut(v,diff(q,low[0]),room)
        v=cut(v,diff(high,low[0]),room,False)
        out.update(x+(-dot(x,low[0]),) for x in v)
    return out

def refine(labels,roots,quota):
    V=set(rays(labels,roots,quota))
    for depth,p in enumerate(LINEAR):
        V=extend(V,labels,roots,quota,p,depth)
    return sorted(V)

def system30(ep,w,f):
    labels,roots,quota=marks(ep,w)
    V=refine(labels,roots,quota)
    names,rules=rows(ep,w,f)
    tags=list(P[1:])+[x+'.'+y for x in roots for y in labels]+list(LINEAR)
    eq={}
    for k,t in enumerate(tags):
        if '.' in t:
            eq[t]=[int(x==t[-1]) for x in names]+[-v[k] for v in V]
        else:
            eq[t]=[int(x==P[0])-int(x==t) for x in names]+[v[k] for v in V]
    return labels,roots,V,names,rules,eq

def verify(ep,w,f,record):
    labels,roots,vectors,names,rules,eq = system30(ep,w,f)
    n = len(names)
    if 'height' in record:
        u,z = record['height'],record['rays']
        assert set(u)==set(names) and len(z)==len(vectors)
        x = [u[i] for i in names]+z
        assert all(type(t)==int and t>=0 for t in x)
        for tag,a in rules.items():
            assert dot(a[:-1],x[:n])>=a[-1],(w,tag)
        for tag,a in eq.items():
            assert dot(a,x)==0,(w,tag)
        status='retained'
    else:
        v = [0]*(n+len(vectors))
        b = 0
        for tag,m in record['inequality'].items():
            assert type(m)==int and m>0
            a = rules[tag]
            b+=m*a[-1]
            for i,t in enumerate(a[:-1]):
                v[i]+=m*t
        for tag,m in record['equality'].items():
            assert type(m)==int
            v = [t+m*a for t,a in zip(v,eq[tag],strict=True)]
        assert b>0 and not any(v[:n]) and max(v[n:],default=0)<=0,w
        status='excluded'
    return status,len(vectors)


def main():
    if len(sys.argv) not in (1,3):
        raise SystemExit('Usage: python -B code/linear.py [DECISIONS.tsv REMAINING.tsv]')
    data=json.loads((ROOT/'data/linear.json').read_text('ascii'))
    lines=['epsilon\tmotion_'+ORDER+'\tfull\tdecision\tcolumns']
    tally=Counter()
    counts=[]
    for ep,w,f in inputs30():
        status,count=verify(ep,w,f,data.pop(w))
        counts.append(count)
        lines.append('\t'.join(map(str,[ep,w,f,status,count])))
        tally[ep,len(f),status]+=1
    assert not data and len(lines)==31
    assert (min(counts),max(counts),sum(counts))==(40,467,3960)
    print('30 vectors, 3960 generators after all six cuts, range 40 to 467.')
    for e,r,a,b in ((0,3,3,1),(0,4,13,1),(1,3,6,4),(1,4,2,0)):
        assert tally[e,r,'excluded']==a and tally[e,r,'retained']==b
        print('epsilon',e,'full',r,'excluded',a,'retained',b)
    keep=[lines[0]]+[s for s in lines[1:] if split(s)[3]=='retained']
    survivors={split(row)[1]for row in keep[1:]}
    assert len(keep)==7 and survivors==set('110222200 112212100 011212201 101222110 111212200 111222100'.split())
    assert {''.join(w[i]for i in (1,0,2,5,6,3,4,8,7)) for w in survivors}==survivors
    for i,(stem,t) in enumerate([('linear',lines),('remaining6',keep)],1):
        out=('\n'.join(t)+'\n').encode('ascii')
        if len(sys.argv)==3:
            Path(sys.argv[i]).write_bytes(out)
        else:
            assert out==(ROOT/'results'/(stem+'.tsv')).read_bytes()
    print('Verified 24 contradictions and 6 feasible assignments in integers.')
    print('No case with four full labels and a moving double root remains.')
def split(s):
    return s.split('\t')

if __name__=='__main__':
    main()
