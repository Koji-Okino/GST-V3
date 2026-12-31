"""One double split: census and exact integer certificates.
Run with Python 3.10+ and assertions enabled. This verifier uses no solver.
Rows, slots, root subscripts and certificate indices start at zero.
"""
import limit
from pathlib import Path
import json
from itertools import combinations_with_replacement, pairwise
from collections import Counter
from itertools import product, combinations
from math import gcd
base={1:'AGkbllM', 2:'AGkbM', 4:'AGkIIbM', 5:'AGkImBi', 6:'AGkNNbllM',
      7:'AGkNNbM', 8:'AGNNkbM', 10:'AGookIIbM', 11:'AIblGkImL',
      13:'AIbMiKgOO', 16:'AIkGlbImL', 22:'AllGkIIbM', 23:'AllGkNNbM', 39:'AmBnnKgOO'}
quadratic='FHIJLNO'
blocks=dict(zip('ABFGHIJKLMNO','1 2 12 13 14 15 23 24 25 34 35 45'.split()))
rows=[]
for v in product(range(-2,3),repeat=5):
    if sum(v) or gcd(*v)!=1 or v<tuple(-x for x in v): continue
    b={a:sum(v[int(p)-1] for p in m) for a,m in blocks.items()}
    e=9-sum(1+(a in quadratic) for a in b if not b[a])
    rows.append((v,b,e))
assert len(rows)==165

def gaps(w,d,b):
    n=len(w)
    start=next(i for i,c in enumerate(w.upper()) if b[c])
    def value(i):
        return b[w[i%n].upper()]*(-1)**(w[i%n].islower()+(i>=n))
    last=start
    x=value(start)
    ans=[]
    for i in range(start+1,start+n+1):
        y=value(i)
        if not y:
            if w[i%n].upper()!=d:x=-x
        else:
            if x*y<0:ans.append((last%n,i%n))
            last=i
            x=y
    return ans

def seeds():
    count=0
    L=[]
    for i,u in base.items():
        for d in quadratic:
            if d in u.upper():continue
            for j in range(1,len(u)+1):
                for a in [d,d.lower()]:
                    w=u[:j]+a+u[j:]
                    count+=1
                    if all(len(gaps(w,d,b))<=e for v,b,e in rows):
                        L.append((i,w,d))
    assert count==1210 and len(L)==len(set(L))==188
    return L

def logarithms(w,d):
    """Log determinant equations, and four cyclic marks including one forced root."""
    n=len(w)
    names=w.upper()
    hidden=[c for c in quadratic if c not in names]
    st=[{'2':1},{'3':1,'2':-1},{'2':2,'3':-1}]
    eq=[]
    wk=[]
    def pair(i,j):
        return (min(i,j),max(i,j)) if type(i)==type(j)==int else (i,j)
    def pto(i,j,k,l):
        for m,a,u,v in ((1,0,0,0),(1,1,0,0),(2,1,2,0),(3,1,-2,3),(3,2,-2,3),(4,1,8,-3),(4,3,8,-3)):
            b=m-a
            if m>1:assert m**m*2**max(0,-u)*3**max(0,-v)==a**a*b**b*2**max(u,0)*3**max(v,0)
            (st if m==1 else wk).append({pair(i,k):m,pair(j,l):m,pair(i,j):-a,pair(k,l):-a,pair(i,l):-b,pair(j,k):-b,'2':-u,'3':-v})
    for group in combinations(range(n),4):pto(*group)
    for r,(v,b,e) in enumerate(rows):
        gg=gaps(w,d,b)
        if len(gg)!=e or e>2:continue
        real=[i for i,c in enumerate(names) if b[c]]
        for i in real:
            z=Counter({('v',i):-1,('c',r):1})
            val=abs(b[names[i]])
            if val in (2,4):z['2']-=val//2
            if val==3:z['3']-=1
            for j,c in enumerate(names):
                if not b[c]:z[pair(i,j)]+=1+(c==d)
            for c in hidden:
                if not b[c]:z[pair(i,c)]+=1
            for t in range(e):z[pair(i,(r,t))]+=1
            eq.append(z)
        for t,(a,y) in enumerate(gg):
            ordered=sorted(real,key=lambda i:(i-y)%n)
            for i,j,k in combinations(ordered,3):pto(i,j,k,(r,t))
    return st,eq,wk
def add(*args):
    z=Counter()
    for x in args:
        z.update(x)
    return {k:v for k,v in z.items() if v}
def scl(m,u):return {k:v*m for k,v in u.items() if v*m}
def sub(a,b):return add(a,scl(-1,b))
def mul(a,b):
    z=Counter()
    for i,v in a.items():
        for j,w in b.items():
            z[min(i,j),max(i,j)] += v*w
    return {k:v for k,v in z.items() if v}
def sq(a):return mul(a,a)
def coefficients(w,d):
    """Finite slots, hidden root sums and S, with first finite slot zero.
    Products of these variables have integer-pair keys. The other keys
    are p (hidden product) and a (degree-seven coefficient divided by c9).
    """ 
    k=w.upper().index(d)
    seq=w[k+1:]+w[:k].swapcase()
    n=len(seq)
    hidden=[c for c in quadratic if c not in w.upper()]
    m=n+len(hidden)
    x=[{i:1} if i else {} for i in range(m+1)]
    S=x[-1]
    st=[sub(x[j],x[i]) for i,j in pairwise(range(n))]
    eq=[]
    Q=[]

    E=[]
    for j,c in enumerate(hidden):
        Q.append(sub({('p',c):4},sq(x[n+j])))
    for r,(v,b,e) in enumerate(rows):

        VS=[i for i,c in enumerate(seq.upper()) if b[c]]
        IV=[i for i,c in enumerate(seq.upper()) if not b[c]]
        IH=[n+j for j,c in enumerate(hidden) if not b[c]]
        tot=add(*(x[t] for t in IV+IH))
        z=sub(S,tot)
        sign={i: (1 if b[seq[i].upper()]*(b[d] or 1)>0 else -1)*(-1)**(seq[i].islower()+sum(j>i for j in IV)+w[k].isupper()) for i in VS}
        U={('a',i):c for i,c in enumerate(v) if c}
        if not b[d]:
            if VS and sum(sign[i]!=sign[j] for i,j in pairwise(VS))==e:
                Q.append(scl(sign[VS[-1]],U))
            continue
        sign[-1]=(-1)**e
        sign[n]=1
        gaps=[(i,j) for i,j in pairwise([-1]+VS+[n]) if sign[i]!=sign[j]]
        assert len(gaps)<=e and (len(gaps)-e)%2==0
        if not e:eq.append(z)
        elif len(gaps)==e:
            for t,a in [(0,1),(1,-1)]:
                if all(0<=p[t]<n for p in gaps):
                    st.append(scl(a,sub(z,add(*(x[p[t]] for p in gaps)))))
        if e>2 and len(gaps)!=e:continue
        pp=add(*[mul(x[i],x[j]) for i,j in combinations(IV+IH,2)],{('p',hidden[t-n]):1 for t in IH},mul(tot,z))
        P=sub(scl(1 if b[d]>0 else -1,U),scl(abs(b[d]),pp))
        if e<2:
            E.append(P)
        elif e==2:
            for i in VS:
                Q.append(scl(sign[i],add(scl(abs(b[d]),mul(x[i],sub(x[i],z))),P)))
            if len(gaps)==2:
                Q.append(sub(scl(abs(b[d]),sq(z)),scl(4,P)))
        if e>=3:
            Q.append(sub(scl(abs(b[d])*(e-1),sq(z)),scl(2*e,P)))
    def uniq(forms):
        return [dict(a) for a in dict.fromkeys(tuple(sorted(row.items(),key=lambda p:str(p[0]))) for row in forms)]
    st=uniq(st)
    eq=uniq(eq)
    Q.extend(mul(a,b) for a,b in combinations_with_replacement(st,2))
    E.extend(mul(a,b) for a in eq for b in x[1:])
    return uniq(Q),uniq(E),m

def verify(strict,equal,weak,certificate):
    combined=strict+equal+weak
    total=Counter()
    last=-1
    assert certificate and certificate[0][0]<len(strict)
    for i,v in certificate:
        assert type(i)==type(v)==int and last<i<len(combined) and v
        assert v>0 or len(strict)<=i<len(strict)+len(equal)
        last=i
        for key,value in combined[i].items():
            total[key]+=v*value
    assert not any(total.values())
    assert gcd(*(v for i,v in certificate))==1

def reflect(w):
    """Read backwards from B, with the relabelling (12)(34)."""
    labels=str.maketrans("12345","21435")
    by_block={v:k for k,v in blocks.items()}
    swap={k:by_block[''.join(sorted(v.translate(labels)))] for k,v in blocks.items()}
    p=w.upper().index('B')
    u=w[:p+1][::-1]+w[p+1:][::-1].swapcase()
    if u[0].islower():u=u.swapcase()
    return ''.join(swap[x] if x.isupper() else swap[x.upper()].lower() for x in u)

def run():
    folder=Path(__file__).resolve().parents[1]/'data'
    def read(name):
        return json.loads((folder/('single_'+name+'.json')).read_text('ascii'))
    active=set(seeds())
    print('Signed single insertions 1210, sign survivors',len(active))
    for kind in ('coefficients','logs'):
        records=read(kind)
        nnz=peak=count=0
        for r,w,d,extra,cert in records:
            active.remove((r,w,d))
            if kind=='coefficients':
                strict,equal,m=coefficients(w,d)
                weak=[]
                for u in extra:
                    assert len(u)==m and all(type(t)==int for t in u)
                    weak.append(sq({j:t for j,t in enumerate(u,1) if t}))
                count+=len(weak)
            else:
                assert extra==[]
                strict,equal,weak=logarithms(w,d)
            verify(strict,equal,weak,cert)
            nnz+=len(cert)
            peak=max(peak,max(abs(t) for _,t in cert))
        print(kind,'certificates',len(records),'weights',nnz,'largest',peak,
              'extra squares',count,'remaining',len(active))
    assert sorted(active)==list(map(tuple,read('left')))
    for name,values in [('rows',[r for r,w,d in active]),('letters',[d for r,w,d in active]),
                        ('real marks',[len(w) for r,w,d in active])]:
        print(name,sorted(Counter(values).items()))
    stabilizers=[r for r,seed in base.items() if reflect(seed)==seed]
    assert stabilizers==[2,16,22,39]
    pairs=set()
    for r,w,d in active:
        if r not in stabilizers:continue
        u=reflect(w)
        h,=[a for a in quadratic if u.upper().count(a)==1]
        assert u!=w and reflect(u)==w and (r,u,h) in active
        pairs.add(tuple(sorted((w,u))))
    assert len(pairs)==13
    print('Reflection pairs in the four invariant seed rows',len(pairs),
          'remaining representatives',len(active)-len(pairs))
if __name__=='__main__':run()
