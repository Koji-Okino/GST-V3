"""Stationary N. Exact computation for a pole of the moving partner.
Run without optimization. No data files are inputs to this computation.
"""
import limit
from math import lcm
from functools import cache
from collections import Counter, defaultdict
from itertools import product
import sympy as sp
from contacts import system, planes, res, R, dirs, dotrow, dot
from local import span, inds, rank, pr, der_rows, eliminate
s=system('112222212');s['eq'][:0]=[s['u'](p+'1','N') for p in 'GKN']
top=s['top']


def txt(mask):return ','.join(str(i+1) for i in inds(mask))
CM=(1<<11)-1
flats=[m for m in range(CM) if span(m)==m]
levels=[[m for m in flats if rank([pr[planes[r]] for r in inds(m)])==d] for d in range(4)]


def base(T):
    mat,_=T.rref()
    out=[]
    for i in range(T.rows):
        if any(mat.row(i)):
            row=mat.row(i)
            n=lcm(*(x.q for x in row))
            out.append(tuple(int(x*n) for x in row))
    return out
assert len(s['eq'])==34
original=s['eq']
s['eq']=base(sp.Matrix(s['eq']))
S=sp.Matrix(s['eq']+[v-top[0] for v in top[1:]])
keys=s['key']


def canonical(p):
    # Project [E,0; T,-Id] by the left kernel on all omitted contacts.
    n=[i for i,(c,y) in enumerate(keys) if c[0]==p]
    others=[i for i in range(len(keys)) if i not in n]
    valid=sp.Matrix.hstack(*S[:,others].T.nullspace()).T
    return n,base((valid*S)[:,n].row_join(-valid[:,len(s['eq']):]))
canonicalsets={p:canonical(p) for p in 'GKMN'}
flags=[(a,b,c) for a,b,c in product(*levels[1:]) if a&b==a and b&c==b]


def localvectors(p,flag):
    ii,eq=canonicalsets[p]
    n=len(ii)
    m=n+len(flag)
    gapvec=[[((f&1)-((f>>i)&1)) for i in range(1,11)] for f in flag]
    loc=dict(n=m,z=R([0]*m),key=list(range(m)),caps={},cap={},U={j:R([int(i==j) for i in range(m)]) for j in range(m)})
    loc['eq']=[r[:n]+tuple(sum(i*j for i,j in zip(d,r[n:])) for d in gapvec) for r in eq]
    rays,pk,_=dirs(loc)
    return list(rays.values())

assert (s['n'],len(s['eq']),S.rank())==(52,20,30)
assert [len(canonicalsets[p][1]) for p in 'GKMN']==[9,9,7,5]
assert list(map(len,levels[1:]))==[11,39,38]
lab=s['labels']
flags0=flags
flags=sorted({tuple(f[k] for k in inds(m)) for f in flags0 for m in range(8)},key=lambda x:(len(x),x))
assert Counter(map(len,flags))=={0:1,1:88,2:392,3:353}


@cache
def degs(f,g):
    L=list(inds(g^f))
    return [(i,[(j,1<<j) for j in L if j!=i]) for i in L if span(g^(1<<i))>>i&1]


def passes(a,flag):
    # Compare each row to lower layers and higher multiplicities within its layer.
    for f,g in zip((0,)+flag,flag+(CM,)):
        for i,l in degs(f,g):
            if span(f+sum(m for j,m in l if a[j]>a[i]))>>i&1:return False
    return True
products=[[lab.index(y) for y in q+r if y in lab] for q,r in zip(planes,res)]


@cache
def mult(p,w):
    ii=canonicalsets[p][0]
    letters=''.join(keys[i][1] for i in ii)
    ranges=[range(1,s['cap'][y]+1) if y in w else (0,1) if y not in letters else (0,) for y in lab]
    out=[]
    for v in product(*ranges):
        a=tuple((p in q)+sum(v[j] for j in rr) for q,rr in zip(planes,products))
        out.append((v,a))
    return out


@cache
def toplocal(p,f):
    ii=canonicalsets[p][0]; n=len(ii)
    letters=''.join(keys[i][1] for i in ii)
    rays=localvectors(p,f)
    ans={0}
    for r in rays:
        m=sum(1<<i for i,w in enumerate(r) if w)
        ans|={v|m for v in ans}
    return letters, n, rays, ans


def get(p,f,stats):
    # A subflag is the face with the other gaps zero in any maximal extension.
    top=next(g for g in flags0 if set(f)<=set(g))
    letters,n,rays,ans=toplocal(p,top)
    mm=sum(1<<top.index(x) for x in f)
    out={}
    for m in sorted(ans):
        if m>>n!=mm:continue
        w=frozenset(letters[i] for i in inds(m&((1<<n)-1)))
        if p=='G' and not set('HJ')&w or p=='M' and 'N' not in w:continue
        stats['supports'+p]+=1
        for v,a in mult(p,w):
            if passes(a,f):
                out[v]=a
                stats['pass'+p]+=1
    return out


def masks(D):
    # Bit sets of labels used at least once and labels at full capacity.
    g={}
    for v,a in D.items():
        m=sum(1<<i for i,j in enumerate(v) if j>0)
        n=sum(1<<i for i,j in enumerate(v) if j==s['cap'][lab[i]])
        g.setdefault((m,n),[]).append(v)
    return g


def join(B1,B2):
    ret=set()
    for m,n in B1:
        for l,k in B2:
            if n&l or m&k:continue
            ret.add((m|l,n|k|m&l))
    return ret


def combos(D):
    def walk(seq,b):
        if len(seq)==len(D):
            yield tuple(seq)
            return
        for v in D[list(D)[len(seq)]]:
            c=[i+j for i,j in zip(b,v)]
            if all(c[i]<=s['cap'][y] for i,y in enumerate(lab)):
                yield from walk(seq+[v],c)
    yield from walk([],[0]*len(lab))


def support(v):
    return tuple(i for i,(c,y) in enumerate(keys) if v['GMKN'.index(c[0])][lab.index(y)])


def cone(f,sel):
    # Joint cone in the retained contact coordinates and strictly positive gaps.
    m=len(sel)+len(f)
    eq=[tuple(row[k] for k in sel)+(0,)*len(f) for row in s['eq']]
    eq.extend(tuple((top[i]-top[0])[k] for k in sel)+tuple((z>>i&1)-(z&1) for z in f) for i in range(1,11))
    loc=dict(n=m,z=R([0]*m),key=list(range(m)),caps={},cap={},U={j:R([int(i==j) for i in range(m)]) for j in range(m)})
    loc['eq']=eq
    rays,_,_=dirs(loc)
    if any(not any(v[i] for v in rays.values()) for i in range(m)):return []
    return [tuple(v[sel.index(k)] if k in sel else 0 for k in range(len(keys))) + v[len(sel):] for v in rays.values()]


def letter(v):return ''.join(y*(i>0)+(str(i) if i>1 else '') for y,i in zip(lab,v))


def values(row,rays):
    vec=dotrow(row)
    return tuple(dot(v,vec) for v in rays)


def gt(a,b):
    # Nonnegative on all rays, strict on at least one. Every kept slot is positive.
    return a!=b and all(i>=j for i,j in zip(a,b))


def makesplit(v):return {p:dict(zip(lab,x)) for p,x in zip('GMKN',v)}


@cache
def der(p):
    return der_rows(s,p+'1')


def test(f,sel,v,rays):
    delta=makesplit(v)
    def ev(row):return values(row,rays)
    x={y:ev(r) for y,r in s['x'].items()};x['0']=ev(s['z'])
    if all(gt(x['W'],x[z]) for z in 'IBNO0'):return 'W'
    imax=next(inds(CM^(f[-1] if f else 0)))
    for p in 'GMKN':
        c=p+'1'
        for pl in pr:
            if p in pl:continue
            r=top[imax]-s['D'][c]-sum((s['u'](c,y) for y in pl),s['z'])
            if gt(x['0'],ev(r)):return 'plane'+p
    for p in 'G':
        terms,vec=der(p)
        vals=[ev(g) for y,g,m in terms]
        for i,(y,g,m) in enumerate(terms):
            if len(y)!=1 or delta[p][y]!=1:continue
            if not gt(vals[i],x['0']):continue
            b=[vec[k] for k,r in enumerate(vals) if gt(vals[i],r)]
            if eliminate(b)==eliminate(b+[vec[i]]):return 'D-'+y

    d=ev(s['u']('G1','L'))
    assert gt(d,x['0'])
    for y in 'FHIJL':
        assert ev(s['u']('G1',y))==d and delta['G'][y]==1
    for y in 'ABNOWV':
        assert ev(s['u']('G1',y))==x['0'] and delta['G'][y]==0
    assert ev(s['x']['B']+s['x']['F']-s['x']['H']-s['x']['I'])==x['0']
    return 'scale'



def run(write=lambda *args:None):
    stats=Counter()
    tally=Counter()
    counts=Counter()
    scale=Counter()
    for f in flags:
        b={(0,0)}
        D={}
        for p in 'GMKN':
            D[p]=get(p,f,stats)
            b=join(b,masks(D[p]))
            if not b:break
            stats['join'+p]+=1
        if not b:continue
        cases=defaultdict(list)
        for v in combos(D):cases[support(v)].append(v)
        for sel,vs in sorted(cases.items()):
            tally['pre supports']+=1
            tally['pre tuples']+=len(vs)
            rays=cone(f,sel)
            if rays:
                tally['joint supports']+=1
                tally['joint tuples']+=len(vs)
                for r in rays:
                    assert all(dot(r,dotrow(row))==0 for row in original)
                    for j in range(1,11):
                        assert dot(r,dotrow(top[j]-top[0]))==sum(
                            ((b&1)-((b>>j)&1))*w for b,w in zip(f,r[len(keys):]))
            name='/'.join(map(txt,f)) or '-'
            for v in sorted(vs):
                why=test(f,sel,v,rays) if rays else 'empty'
                counts[why]+=1
                if why=='scale':scale[name]+=1
                write('N',name,*(letter(z) or '-' for z in v),len(rays),why)
    joins=[stats['join'+p] for p in 'GMKN']
    print('N 112222212 G M K N')
    print('Flats',list(map(len,levels[1:])),'flags',len(flags),'successive joins',joins)
    print('Counts',dict(tally))
    print('Outcomes',dict(sorted(counts.items())))
    print('Rescaling flags',dict(scale))
    assert joins==[336,75,18,18]
    assert tally=={'pre supports':106,'pre tuples':227,'joint supports':104,'joint tuples':224}
    assert counts=={'D-H':38,'D-I':50,'D-Q':4,'D-Z':2,'W':44,'empty':3,
                 'planeG':30,'planeK':9,'planeN':23,'scale':24}
    assert scale=={'2,6':4,'6/2,6':20}
if __name__=='__main__':run()
