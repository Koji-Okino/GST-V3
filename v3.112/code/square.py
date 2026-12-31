"""Real absolute-value tests for a persistent double root. Python 3, integers only."""
import limit
from collections import Counter
from csv import DictReader
from itertools import combinations
from math import prod
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"

# name: finite product (q denotes t-q), linear combination of x,y,z,w,
# coefficient of the subtracted moment, orientation of the affine cofactor.
D = {
    'u': ('qGHLNO', (1,0,0,0), 1,-1),
    'v': ('qIJKNO', (0,1,0,0), 1,-1),
    'r': ('qHIKLO', (1,1,0,1), 2,-1),
    's': ('qGIJLN', (1,1,1,0), 2,-1),
    'c': ('qHIJN',  (1,0,1,0), 1, 1),
    'd': ('qHJLO',  (0,1,0,1), 1, 1),
    'U': ('HIJLGK', (1,1,0,0), 1,-1),
    'V': ('HJNOGK', (0,0,1,1), 1, 1),
    'X': ('HINOG',  (1,0,1,1), 2, 1),
    'Y': ('JLNOK',  (0,1,1,1), 2, 1),
    'P': ('IJLOG',  (0,0,1,0), 1, 1),
    'Q': ('HILNK',  (0,0,0,1), 1, 1),
}
DIR = {
    'A':(1,0,0,0), 'B':(0,1,0,0), 'G':(1,0,1,0), 'K':(0,1,0,1),
    'q':(1,1,0,0), 'I':(0,1,1,1), 'L':(1,0,1,1),
    'N':(1,1,0,1), 'O':(1,1,1,0),
}

# The last six projection multipliers have subscript 1 here for disambiguation.
PROJ = {
    'w':  ('ABFGJO',(0,0,0,1)),
    'z':  ('ABFHKN',(0,0,1,0)),
    'la': ('ABFILM',(0,0,1,-1)),
    'zy': ('AHIJO',(0,-1,1,0)),
    'wx': ('BHJLN',(-1,0,0,1)),
    'Q1': ('AJKNO',(0,-1,1,1)),
    'Z1': ('AJLMO',(0,-1,1,-1)),
    'P1': ('BGHNO',(-1,0,1,1)),
    'S1': ('BHIMN',(-1,0,-1,1)),
    'W1': ('FHLO',(1,-1,0,-1)),
    'V1': ('FIJN',(1,-1,1,0)),
}
SLOPE = {h:1 for h in 'uvrsUV'} | {'Q1':2,'P1':2,'W1':-1,'V1':1}

def sign(a):
    return (a > 0) - (a < 0)

def dot(v,w):
    return sum(a*b for a,b in zip(v,w))

class V(dict):
    def __add__(self, other):
        v = V(self)
        for k,x in other.items():
            v[k] = v.get(k,0) + x
            if not v[k]:
                del v[k]
        return v
    def __rmul__(self, a):
        return V({k:a*x for k,x in self.items() if a*x})
    def __sub__(self, other):
        return self + (-1)*other

def var(*k):
    return V({k:1})

def system(row):
    order = row['order']
    n = len(order)
    point = order.index
    a,b,g,k,q = map(point, 'ABGKq')
    T = [{'0':0,'+':1,'-':-1}[s] for s in row['T']]
    delta = int(row['delta'])
    eq,gt = [],[]
    two = var(2)
    gt.append(two)

    def small(i):
        assert abs(i) in (1,2)
        return two if abs(i)==2 else V()

    def distance(i,j):
        assert i != j
        return V() if {i,j} == {g,k} else var('d', min(i,j), max(i,j))

    def value(i,word):
        u = V()
        for x in word.replace('F','qq').replace('M',''):
            if x in order:
                for j,y in enumerate(order):
                    if x==y:
                        u = u + distance(i,j)
            else:
                assert x in 'HIJLNO'
                u = u + var('value',x,i)
        return u

    def sg(i,word):
        assert order[i] not in word.replace('F','q')
        return prod(sign(i-j) for j,x in enumerate(order) if x in word)

    def f(i,x):
        if x in 'GILO':
            return sg(i,'ABFHKN')
        if x in 'KN':
            return sg(i,'ABFGJO')
        if x in 'Aq':
            return -sg(i,'BHJLN')
        assert x=='B'
        return -sg(i,'AHIJO')

    # x+y=z with signs s,t,r and formal log absolute values X,Y,Z.
    def add(X,Y,Z,s,t,r):
        if s==t==r==0:
            return
        if not s:
            assert t==r
            eq.append(Y-Z)
        elif not t:
            assert s==r
            eq.append(X-Z)
        elif not r:
            assert s==-t
            eq.append(X-Y)
        elif s==t:
            assert s==r
            gt.extend([Z-X,Z-Y])
        elif s==r:
            gt.extend([X-Y,X-Z])
        else:
            gt.extend([Y-X,Y-Z])

    for i,j,l in combinations(range(n),3):
        gt.extend([distance(i,l)-distance(i,j),distance(i,l)-distance(j,l)])
    for i,j,l,m in combinations(range(n),4):
        outer = distance(i,l)+distance(j,m)
        gt.extend([outer-distance(i,j)-distance(l,m),outer-distance(i,m)-distance(j,l)])

    ss = {h:[None]*n for h in list(D)+list(PROJ)[5:]}
    for i,x in enumerate(order):
        fx = f(i,x)
        tf = T[i]*fx
        Ft = var('f',i)+var('T',i)
        if x in 'AB':
            opts = sorted({tuple(sign(4*tf*dot(v,DIR[x])-m*y) for _,v,m,_ in D.values())
                           for y in range(-5,6)})
            signs = opts[int(row['index_'+x])]
            s0,s1,s2 = ({(dot(v,DIR[x]),m):s for (_,v,m,_),s in zip(D.values(),signs)}[j]
                        for j in [(0,1),(1,1),(1,2)])
            Y = var('E',i)
            Y1,Y2 = var('D1',i),var('D2',i)
            add(Y,Ft,Y1,s0,tf,s1)
            add(Y+two,Ft,Y2,s0,tf,s2)
            add(Y1,Y,Y2,s1,s0,s2)
            add(Y1+two,Ft,Y2,s1,-tf,s2)
        for j,(h,(word,v,m,r)) in enumerate(D.items()):
            t = dot(v,DIR[x])
            if x in 'AB':
                s = signs[j]
                lhs = (Y+small(m) if not t else Y1 if m==1 else Y2)
            elif x=='q' and 'q' in word:
                s = delta
                lhs = var('delta') + small(m)
                word = word.replace('q','')
            elif x in word:
                continue
            else:
                s = sign(t-m)*tf
                lhs = Ft + small(t-m)
            ss[h][i] = r*s*sg(i,word)
            if s:
                eq.append(lhs-value(i,word)-var(h,i))
        for h,(word,v) in PROJ.items():
            if x in word.replace('F','q'):
                continue
            t = dot(v,DIR[x])
            rhs = value(i,word)
            if h in ss:
                ss[h][i] = sign(t)*fx*sg(i,word)
                rhs = rhs + var(h,i)
            elif h=='la':
                rhs = rhs + var('lambda')
            eq.append(var('f',i)+small(t)-rhs)

    for i,left,right in [(g,'JL','AF'),(k,'HI','BF'),(g,'AIO','BLN'),(k,'AIO','BLN'),(q,'AIO','BLN')]:
        eq.append(value(i,left)-value(i,right))
    for h,i,u,v,c in [('Q1',g,'HI','N',1),('P1',k,'JL','O',1),
                      ('W1',g,'AAI','LL',1),('W1',k,'AIJ','LF',2),
                      ('V1',g,'BLH','IF',2),('V1',k,'BBL','II',1),
                      ('S1',g,'AF','I',2),('S1',k,'JL','I',1),
                      ('Z1',g,'HI','L',1),('Z1',k,'BF','L',2)]:
        eq.append(var(h,i)+value(i,v)-value(i,u)-small(c))
    ss['S1'][k] = sg(k,'JLI')
    ss['Z1'][g] = sg(g,'HIL')
    for h,vs in ss.items():
        avail = [i for i in range(n) if vs[i] is not None]
        if h in SLOPE:
            slope = sign(SLOPE[h])
            d = small(SLOPE[h])
        else:
            slope = next((sign(vs[j]-vs[i]) for i,j in combinations(avail,2) if vs[j]!=vs[i]),0)
            d = var('slope',h)
        for i,j in combinations(avail,2):
            if slope:
                add(var(h,i),d+distance(i,j),var(h,j),vs[i],slope,vs[j])
        for i,j,l in combinations(avail,3):
            add(var(h,i)+distance(j,l),var(h,l)+distance(i,j),var(h,j)+distance(i,l),
                vs[i],vs[l],vs[j])
    return eq,gt

def verify(row,cert):
    eq,gt = system(row)
    assert len(cert)==2
    v = V()
    for group,L in zip(cert,(eq,gt)):
        assert len(group)==len(set(i for i,c in group))
        for i,c in group:
            assert type(i) is int and 0<=i<len(L)
            assert type(c) is int and c and (L is eq or c>0)
            v = v + c*L[i]
    assert cert[1] and not v
    return len(eq),len(gt)

def main():
    with (DATA/'f_assignments.tsv').open('r',encoding='ascii',newline='') as f:
        rows = list(DictReader(f,delimiter='\t'))
    certs = json.loads((DATA/'square.json').read_text(encoding='ascii'))
    assert len(rows)==len(certs)==212
    rem = []
    stats = Counter()
    for i,(row,cert) in enumerate(zip(rows,certs)):
        if cert is None:
            rem.append((int(row['row']),row['order'],row['T'],row['index_A'],row['index_B']))
        else:
            verify(row,cert)
            stats[row['five_marks']] += 1
    assert rem == [(j,w,'+++++',a,b) for j in (2,31)
                    for w,a,b in [('qAGKB','0','4'),('AGKBq','2','6')]]
    print('Double-root assignments excluded',sum(stats.values()),dict(sorted(stats.items())))
    print('Retained',rem)

if __name__=='__main__':
    main()
