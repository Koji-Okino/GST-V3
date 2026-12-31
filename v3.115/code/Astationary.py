"""GST v3.115. No G-contact on L with a stationary A.

Run with python -B in the code directory. The contact equations, row spans
and derivative functionals are supplied by contacts.py and local.py.
"""
import limit
from collections import Counter
from itertools import combinations, product
from functools import lru_cache
from math import lcm
from sympy import Matrix
from contacts import system, dirs, dotrow, dot, R, planes, res
from local import span, inds, der_rows, eliminate

s = system('012222222')
key, top, labels = s['key'], s['top'], s['labels']
assert (len(key),len(s['eq']),labels)==(50,31,'BFHIJLNOQZPSWV')
marks = 'GKM'
simple = frozenset('BQZPSWV')
assert simple==frozenset(y for y in labels if s['cap'][y]==1)
whole = (1<<11)-1
flats = {a for a in range(whole+1) if span(a)==a}
proper = sorted(flats-{0,whole})
flags = [f for r in range(1,4) for f in combinations(proper,r)
         if all(a&b==a for a,b in zip(f,f[1:]))]
assert len(proper)==88 and Counter(map(len,flags))=={1:88,2:392,3:353}

def rows(M):
    """Integral row basis over Q."""
    D,piv=M.rref()
    out=[]
    for i in range(len(piv)):
        r=D.row(i)
        d=lcm(*(v.q for v in r))
        out.append(tuple(int(v*d) for v in r))
    return out

# Unknowns are 50 contacts followed by delta_j = tau_j - tau_1, j=2,...,11.
E=rows(Matrix(s['eq']))
assert len(E)==17
equations=Matrix([tuple(v)+(0,)*10 for v in E]+[
    tuple(top[j]-top[0])+tuple(-int(j==i) for i in range(1,11)) for j in range(1,11)])
assert equations.rank()==27

def project(points):
    """Eliminate contacts at the omitted marks. Keep all ten differences."""
    kept=[i for i,(c,y) in enumerate(key) if c[0] in points]
    omit=[i for i in range(len(key)) if i not in kept]
    left=Matrix.hstack(*equations[:,omit].T.nullspace()).T
    return kept,rows((left*equations)[:,kept+list(range(50,60))])

projections={p:project(p) for p in (*marks,marks)}
assert [len(projections[p][1]) for p in (*marks,marks)]==[8,8,7,23]
for p in marks:
    assert all((c[0]==p)==(j in projections[p][0]) for j,(c,y) in enumerate(key))

def rays(points,flag,pattern=None):
    """Gaps on successive proper flats are nonnegative in the closed cone."""
    kept,eq=projections[points]
    positions=[j for j,k in enumerate(kept) if pattern is None or
               key[k][1] in pattern[points.index(key[k][0][0])]]
    chosen=[kept[j] for j in positions]
    n=len(chosen)+len(flag)
    M=[]
    for r in eq:
        row=tuple(r[j] for j in positions)+tuple(
            sum(v*((b&1)-((b>>i)&1)) for i,v in enumerate(r[len(kept):],1))
            for b in flag)
        if any(row):M.append(row)
    # Here each coordinate is a separate nonnegative variable. The degree
    # restrictions across different marks are applied outside the ray routine.
    data=dict(n=n,z=R([0]*n),key=list(range(n)),caps={},cap={},
              U={j:R(int(i==j) for i in range(n)) for j in range(n)},eq=M)
    D,_,_=dirs(data)
    return chosen,list(D.values())

def patterns(p,flag):
    ii,V=rays(p,flag)
    unions={0}
    for v in V:
        m=sum(1<<i for i,x in enumerate(v) if x)
        unions|={u|m for u in unions}
    full=(1<<len(flag))-1
    return [frozenset(key[k][1] for i,k in enumerate(ii) if u>>i&1)
            for u in sorted(unions) if u>>len(ii)==full and
            (p!='G' or u>>ii.index(key.index(('G1','L')))&1)]

def compatible(flag):
    G,K,M=[patterns(p,flag) for p in marks]
    for g in G:
        for k in K:
            if g&k&simple:continue
            forbidden=((g|k)&simple)|(g&k)
            for m in M:
                if not m&forbidden:yield g,k,m

@lru_cache(None)
def candidates(p,pattern):
    """A second copy on a tracked quadratic or a root on an untracked residual."""
    extra=sorted(pattern-simple)+[y for y in labels if (p+'1',y) not in s['U']]
    base=[int(p in pl)+sum(y in pl+r for y in pattern) for pl,r in zip(planes,res)]
    ans=[]
    for m in range(1<<len(extra)):
        add=frozenset(extra[j] for j in inds(m))
        orders=[h+sum(y in pl+r for y in add) for h,pl,r in zip(base,planes,res)]
        seq=tuple(sum(1<<j for j,e in enumerate(orders) if e>k)
                  for k in sorted(set(orders))[:-1])
        ans.append((seq,add))
    return ans

@lru_cache(None)
def valid(flag,seq):
    # At each level refine the lower flat by the rows vanishing to higher order.
    for a,b in zip((0,)+flag,flag+(whole,)):
        if any((a|(b&w)) not in flats for w in seq):return False
    return True

@lru_cache(None)
def options(p,flag,pattern,others):
    return [add for seq,add in candidates(p,pattern)
            if not (add&others) and valid(flag,seq)]

def lifts(flag,c):
    L=[]
    for i,p in enumerate(marks):
        D=options(p,flag,c[i],c[i-1]|c[i-2])
        if not D:return
        L.append(D)
    for a,b,d in product(*L):
        if not(a&b or b&d or a&d):yield a,b,d

def joint(flag,c):
    ii,V=rays(marks,flag,c)
    assert V
    n=len(V[0])
    assert all(any(v[j] for v in V) for j in range(n))
    out=[]
    for v in V:
        u=[0]*len(key)
        for i,w in zip(ii,v):u[i]=w
        for j in range(1,11):
            assert dot(u,dotrow(top[j]-top[0]))==sum(
                ((b&1)-((b>>j)&1))*w for b,w in zip(flag,v[len(ii):]))
        out.append((u,v))
    return out

terms,functionals=der_rows(s,'G1')
def classify(c,add,C):
    x=s['x']
    def identical(row):
        q=dotrow(row)
        return all(dot(u,q)==0 for u,v in C)
    def above(a,b):
        # Strictly positive throughout the locus where all retained
        # coordinates and gaps must be positive.
        q=dotrow(a-b)
        if any(dot(u,q)<0 for u,v in C):return False
        zero=[v for u,v in C if dot(u,q)==0]
        return any(all(v[j]==0 for v in zero) for j in range(len(C[0][1])))
    if ('L' in c[2] and all(identical(x[y]) for y in 'BFHIJNO')
            and identical(x['L']+x['Z'])):
        return 'L pole'
    active=set('FHIJL')
    d=s['u']('G1','L')
    if (active<=c[0] and not active&add[0] and not set('BWNOV')&c[0]
            and all(identical(s['u']('G1',y)-d) for y in active)
            and identical(x['B']+x['F']-x['H']-x['I'])):
        return 'zoom'
    if all(above(x['W'],x[y]) for y in 'IBNO-'):
        return 'W'
    if 'O' in c[2] and 'O' not in add[2]:
        if all(above(x['O'],x[y]) for y in 'WIBN-'):return 'O in W'
    for j,(y,bound,_) in enumerate(terms):
        if len(y)!=1 or y not in active or y not in c[0] or y in add[0]:continue
        assert above(bound,s['z'])
        lower=[functionals[i] for i,(_,h,_) in enumerate(terms) if above(bound,h)]
        if eliminate(lower)==eliminate(lower+[functionals[j]]):return 'D '+y
    raise AssertionError((c,add))

def run(write=lambda *args:None):
    counts=Counter()
    support=Counter()
    for f in flags:
        for c in compatible(f):
            support['raw']+=1
            choices=list(lifts(f,c))
            if not choices:continue
            support['viable']+=1
            C=joint(f,c)
            for add in choices:
                why=classify(c,add,C)
                counts[why]+=1
                cells=[''.join(y+('2' if y in more and y in pat else '')
                               for y in labels if y in pat or y in more) or '-'
                       for pat,more in zip(c,add)]
                name='/'.join(','.join(str(i+1) for i in inds(b)) for b in f)
                write('A',name,cells[0],cells[2],cells[1],'-',len(C),why)
    print('Proper nonempty flats, flags:',len(proper),len(flags))
    print('Tracked support triples with flag:',support['raw'],support['viable'])
    print('Multiplicity assignments:',sum(counts.values()))
    for k in sorted(counts):print(k,counts[k])
    assert support['raw']==45483 and support['viable']==59 and sum(counts.values())==113
    assert counts=={'L pole':5,'zoom':18,'W':28,'O in W':3,
                    'D I':40,'D F':12,'D H':6,'D L':1}
    print('Stationary A: all positive GL contacts excluded.')

if __name__=='__main__':
    run()
