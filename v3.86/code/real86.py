"""Real cyclic visits, indexed by the singleton labels and then lexicographic pairs."""
from itertools import combinations, permutations, product
from rebuild import ROOT  # memory limit
if not __debug__:
    raise RuntimeError('Run with assertions enabled')

LABELS = tuple(range(5))
EDGES = tuple(combinations(LABELS, 2))
POINTS = tuple((i,) for i in LABELS) + EDGES
def planes(shape):
    return sorted(set(permutations(shape)))
def orient(shape):
    return tuple(a for a in planes(shape) if next(x for x in a if x)>0)
COEFF = orient((-1,1,0,0,0)) + orient((-1,-1,0,1,1)) + tuple(planes((-2,-1,1,1,1)))
VAL = tuple(tuple(sum(a[i] for i in s) for s in POINTS) for a in COEFF)
assert len(VAL)==45

def word(m):
    return ''.join(map(str,m))

def search(n,m):
    budget=[n-sum(r for r,y in zip(m,h) if not y) for h in VAL]
    assert min(budget)>=0
    b=len(budget)
    data=[[0]*b for _ in POINTS]
    for j,row in enumerate(VAL[:b]):
        for i,x in enumerate(row): data[i][j]=(x>0)-(x<0)
    # The latest observed sign is negated at each subsequent forced zero.
    # The first sign is corrected for leading zeros and for the degree at wrap.
    def extend(left,seq,last,start,bud):
        if not left:
            if all(not t or t==u or q for t,u,q in zip(last,start,bud)):
                yield tuple(seq)
            return
        for i,count in enumerate(mult):
            if not count:continue
            mult[i]-=1
            for sig in (1,-1):
                first=start.copy()
                prev=last.copy()
                room=bud.copy()
                for j,x in enumerate(data[i]):
                    if not x:
                        prev[j]=-prev[j]
                        continue
                    v=sig*x
                    if not prev[j]:
                        first[j]=(-1 if (len(seq)+n)%2 else 1)*v
                    elif prev[j]!=v:
                        if not room[j]: break
                        room[j]-=1
                    prev[j]=v
                else:
                    yield from extend(left-1,seq+[sig*(i+1)],prev,first,room)
            mult[i]+=1
    for reals in product(*(range(r%2,r+1,2) for r in m)):
        length=sum(reals)
        if not length:
            yield ()
            continue
        i=next(i for i,r in enumerate(reals) if r)
        mult=list(reals)
        mult[i]-=1
        for seq in extend(length-1,[i+1],data[i],[(-1)**n*x for x in data[i]],budget):
            yield seq


CROSS = tuple((a,b) for a in (0,1) for b in (2,3,4))

def extra_cost(seq,n,row):
    """Direct cyclic count. Convert signs only at nonzero evaluations."""
    obs=[(k,(1 if x>0 else -1)*row[abs(x)-1]) for k,x in enumerate(seq)
         if row[abs(x)-1]]
    if not obs:return 0
    i,v=obs[0]
    obs.append((i+len(seq),v*(-1)**n))
    return sum(a*b*(-1)**(j-i-1)<0 for (i,a),(j,b) in zip(obs,obs[1:]))

def passes(seq,n,m):
    for a,row in zip(COEFF,VAL):
        q=n-sum(w for w,x in zip(m,row) if x==0)
        if extra_cost(seq,n,row)>q:return False
    return True

def quartet(seq):
    # On labels 1,3,4,5 the two colours are (13,45) and (14,35).
    colour={7:'A',15:'A',8:'B',14:'B'}
    w=''.join(colour[abs(x)] for x in seq if abs(x) in colour)
    assert len(w)==4 and w.count('A')==2
    return w

def verdict(seq,n,m):
    """First additional obstruction encountered in the proof."""
    d=sum(m[:5])
    if d==1 and 1 in m[5:9]: return 'contact'
    if d==2:
        assert m[:2]==(1,1)
        if m[5]==0: return 'square'
        if m[5]==1:
            for a,row in zip(COEFF[:10],VAL[:10]):
                if tuple(i for i,v in enumerate(a) if v) in CROSS:
                    q=n-sum(r for r,x in zip(m,row) if not x)
                    if q%2 or extra_cost(seq,n,row):return 'cross'
    if n==7 and word(m)=='110001112222011':
        if quartet(seq) not in ('ABAB','BABA'):return 'alternation'
    return 'open'
