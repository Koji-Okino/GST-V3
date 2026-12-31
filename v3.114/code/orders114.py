"""Integer certificates for two real orders with both I and L real. Python 3, standard library."""
import limit
from itertools import combinations, product
from functools import lru_cache
from math import prod
from pathlib import Path
import json
if not __debug__:
    raise RuntimeError("Run without -O or -OO.")
ROOT=Path(__file__).resolve().parents[1]
ORDER=None
MARKS="01234567"
A,G,K,B=0,3,4,7
BLOCKS=dict(zip('ABFGHIJKLMNO','1 2 12 13 14 15 23 24 25 34 35 45'.split()))
DIR={x:tuple(int((i in s)!=('5' in s)) for i in '1234') for x,s in BLOCKS.items()}
# name, product (including M at infinity), coefficients, m, orientation
COF=(
    ('u','FGHLNO',(1,0,0,0),1,-1),
    ('v','FIJKNO',(0,1,0,0),1,-1),
    ('r','FHIKLO',(1,1,0,1),2,-1),
    ('s','FGIJLN',(1,1,1,0),2,-1),
    ('c','FHIJMN',(1,0,1,0),1,1),
    ('d','FHJLMO',(0,1,0,1),1,1),
)
PROJ=(
    ('ABFGJO',(0,0,0,1)),('ABFHKN',(0,0,1,0)),
    ('ABFILM',(0,0,1,-1)),('AHIJO',(0,-1,1,0)),
    ('BHJLN',(-1,0,0,1)),('AJKNO',(0,-1,1,1)),
    ('AJLMO',(0,-1,1,-1)),('BGHNO',(-1,0,1,1)),
    ('BHIMN',(-1,0,-1,1)),('FHLO',(1,-1,0,-1)),
    ('FIJN',(1,-1,1,0)),('FIKO',(-1,1,0,-1)),('FGLN',(-1,1,1,0)),
)
def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
def sign(x):
    return (x>0)-(x<0)
def degree(s):
    return sum(1+int(x in 'FHIJLNO') for x in s)
def sg(i,s):
    assert ORDER[i] not in s
    return prod(sign(i-j)**s.count(x) for j,x in enumerate(ORDER) if x in s)
def fsign(i):
    w=ORDER[i]
    signs={sign(dot(row,DIR[w]))*sg(i,s) for s,row in PROJ if degree(s)==9 and 'M' not in s and w not in s}
    assert len(signs)==1,(i,w,signs)
    return signs.pop()
def setorder(t):
    global ORDER,MARKS,A,G,K,B
    ORDER=t
    MARKS=''.join(map(str,range(len(t))))
    A,G,K,B=map(t.index,'AGKB')
    singleton.cache_clear()
def orders():
    for i,row in enumerate((ROOT/'data/survivors.txt').read_text().splitlines(),1):
        a,b=row.upper().split()[1].split('M')
        t=b+a
        if t.index('G')>t.index('K'):t=t[::-1]
        if not ('N' in t and 'O' in t):yield i,t
def reflect(t):return t[::-1].translate(str.maketrans('ABGKILNO','BAKGLION'))
def string(lst):
    return ''.join('0+-'[x] for x in lst)
def basics():
    for word,row in PROJ:
        assert {x for x in BLOCKS if not dot(row,DIR[x])}==set(word)
        assert 7<=degree(word)<=9
    for name,word,row,m,r in COF:
        assert {x for x in BLOCKS if x not in 'AB' and dot(row,DIR[x])==m}==set(word)
        assert degree(word)==11
        assert dot(row,DIR['M'])-m==(-1 if name in 'uvrs' else 0)

@lru_cache(None)
def singleton(i,tf):
    return sorted({tuple(sign(4*tf*dot(row,DIR[ORDER[i]])-m*y) for _,_,row,m,_ in COF)
                   for y in range(-5,6)})
def signs():
    basics()
    mono=[tuple(sign(2*i-j) for i in range(len(ORDER))) for j in range(-1,2*len(ORDER))]
    affine=set(mono)|{tuple(-x for x in w) for w in mono}|{(0,)*8}
    cubic=sorted({tuple(x*y*z for x,y,z in zip(a,b,c)) for a,b,c in product(mono,repeat=3)})

    assert len(cubic)==577
    out=[]
    for beta in cubic:
        tf=[fsign(i)*s for i,s in enumerate(beta)]
        pairs=[]
        for name,word,row,m,r in COF:
            req={i:r*sg(i,word)*sign(dot(row,DIR[x])-m)*tf[i]
                 for i,x in enumerate(ORDER) if x not in word+'AB'}
            pairs.append({(r*sg(A,word)*p[A],r*sg(B,word)*p[B])
                          for p in (mono if name in 'uvrs' else affine)
                          if all(p[i]==v for i,v in req.items())})
        for a,b in product(singleton(A,tf[A]),singleton(B,tf[B])):
            if all((x,y) in choices for x,y,choices in zip(a,b,pairs)):
                out.append((beta,a,b))
    return out

class Vec(dict):
    def __add__(self,other):
        v=Vec(self)
        for k,x in other.items():
            v[k]=v.get(k,0)+x
            if not v[k]:del v[k]
        return v
    def __rmul__(self,n):
        return Vec({k:n*x for k,x in self.items() if n*x})
    def __sub__(self,other):
        return self+(-1)*other
def var(*key):
    return Vec({key:1})
TWO=var(2)
def small(x):
    assert abs(x) in (1,2)
    return TWO if abs(x)==2 else Vec()
def dist(i,j):
    i,j=sorted([str(i),str(j)])
    assert i!=j
    return Vec() if {i,j}=={str(G),str(K)} else var('dist',i,j)
def value(i,word):
    ans=Vec()
    for x in word.replace('M',''):
        if x in ORDER:
            for j,y in enumerate(ORDER):
                if x==y:ans=ans+dist(i,j)
        else:
            assert x in 'FHIJLNO'
            ans=ans+var(x,i)
    return ans

def system(case):
    beta,aa,bb=case
    tf=[fsign(i)*x for i,x in enumerate(beta)]
    eq,gt,wk=[],[TWO],[]
    def sumrule(terms):
        nz=[(s,x) for s,x in terms if s]
        if not nz:return
        assert min(s for s,x in nz)<0<max(s for s,x in nz)
        if len(nz)==2:
            eq.append(nz[0][1]-nz[1][1])
            return
        for sig in (1,-1):
            one=[x for s,x in nz if s==sig]
            if len(one)==1:
                gt.extend(one[0]-x for s,x in nz if s!=sig)
    def interp(vals,d,lead):
        # The order in each vals dictionary is increasing.
        assert list(vals)==sorted(vals)
        if d==0:
            z,y=lead or next(iter(vals.values()))
            for s,x in vals.values():
                assert s==z
                eq.append(x-y)
            return
        for size in (d+1,d+2):
            if size==d+1 and not lead:continue
            for pts in combinations(vals,size):
                terms=[]
                for j,i in enumerate(pts):
                    s,x=vals[i]
                    for h in pts:
                        if h!=i:x=x-dist(i,h)
                    terms.append((s*(-1)**(size-j-1),x))
                if size==d+1:terms.append((-lead[0],lead[1]))
                sumrule(terms)
    marks=MARKS
    for i,j,k in combinations(marks,3):
        x,y,z=dist(i,j),dist(j,k),dist(i,k)
        gt.extend([z-x,z-y])
        wk.append(2*z-x-y-2*TWO)
    for i,j,k,l in combinations(marks,4):
        x,y,z=dist(i,j)+dist(k,l),dist(i,l)+dist(j,k),dist(i,k)+dist(j,l)
        gt.extend([z-x,z-y])
        wk.append(2*z-x-y-2*TWO)
    for word,row in PROJ:
        vals={}
        for i,x in enumerate(ORDER):
            if x in word:continue
            t=dot(row,DIR[x])
            vals[i]=sign(t)*fsign(i)*sg(i,word),var('f',i)+small(t)-value(i,word)
        m=dot(row,DIR['M'])
        interp(vals,9-degree(word),(sign(m),small(m)) if m else None)
    singles={A:aa,B:bb}
    for i,c in singles.items():
        by={(dot(row,DIR[ORDER[i]]),m):s for (_,_,row,m,_),s in zip(COF,c)}
        s0,s1,s2=by[0,1],by[1,1],by[1,2]
        y,y1,y2=var('D0',i),var('D1',i),var('D2',i)
        t=var('f',i)+var('beta',i)
        sumrule([(s0,y),(tf[i],t),(-s1,y1)])
        sumrule([(s0,y+TWO),(tf[i],t),(-s2,y2)])
        sumrule([(s1,y1),(s0,y),(-s2,y2)])
        sumrule([(s1,y1+TWO),(-tf[i],t),(-s2,y2)])
    data={}
    for ix,(name,word,row,m,r) in enumerate(COF):
        vals={}
        for i,x in enumerate(ORDER):
            if x in word:continue
            j=dot(row,DIR[x])
            if i in singles:
                s=singles[i][ix]
                y=var('D0',i)+small(m) if not j else var('D1' if m==1 else 'D2',i)
            else:
                s=sign(j-m)*tf[i]
                y=var('f',i)+var('beta',i)+small(j-m)
            vals[i]=r*s*sg(i,word),y-value(i,word)
        data[name]={i:s for i,(s,v) in vals.items()}
        if name in 'uvrs':
            lead=(1,Vec())
        else:
            sl=next((sign(vals[j][0]-vals[i][0]) for i,j in combinations(vals,2) if vals[i][0]!=vals[j][0]),0)
            lead=(sl,var('slope',name)) if sl else None
        interp(vals,1,lead)
    return (eq,gt,wk),data

def verify(rows,certificate):
    assert isinstance(certificate,list) and len(certificate)==3 and certificate[1]
    w=Vec()
    for kind,(allrows,group) in enumerate(zip(rows,certificate)):
        assert len(group)==len(set(i for i,k in group))
        for i,k in group:
            assert type(i) is int and 0<=i<len(allrows)
            assert type(k) is int and k and (kind==0 or k>0)
            w=w+k*allrows[i]
    assert not w


def main():
    cases=json.loads((ROOT/'data/orders114.json').read_text('ascii'))
    assert list(cases)==['LAIBLGKI','IBLGKIAL']
    for word,certs in cases.items():
        setorder(word)
        assert string(fsign(i) for i in range(8))=='--++--++'
        todo=signs()
        assert len(todo)==len(certs)==(17 if word[0]=='L' else 66)
        print('Order',word,'assignments',len(todo),'cubic lists 577')
        groups=[0,0,0]
        length=[];weights=[];nmut=0;strict=0
        for m,(case,cert) in enumerate(zip(todo,certs)):
            rows,v=system(case)
            c,d=v['c'],v['d']
            assert case[0][G]==case[0][K]!=0
            if word[0]=='L':
                assert case[0][G]<0 and c[1]>0>c[3] and d[2]>0>d[5]
                groups[0]+=1
            elif case[0][G]<0:
                assert min(c[2],c[3],c[4])>0 and d[1]>0>d[3]
                groups[1]+=1
            else:
                assert c[4]<0<c[6] and min(d[3],d[4],d[5])>0
                groups[2]+=1
            verify(rows,cert)
            length.append(sum(map(len,cert)))
            print(m,*map(string,case),*map(len,rows),*map(len,cert))
            for part in cert:
                for pair in part:
                    weights.append(abs(pair[1]))
                    pair[1]+=1
                    try:verify(rows,cert)
                    except AssertionError:nmut+=1
                    else:raise AssertionError('Undetected mutation')
                    pair[1]-=1
            try:verify(rows,[cert[0],[],cert[2]])
            except AssertionError:strict+=1
            else:raise AssertionError('No strict row')
            verify(rows,cert)
        assert groups==([17,0,0] if word[0]=='L' else [0,33,33])
        assert (sum(length),max(weights))==((168,3) if word[0]=='L' else (712,4))
        assert nmut==sum(length) and strict==len(certs)
        print('Sign groups:',*groups)
        print('Nonzero weights, max length, max absolute weight:',sum(length),max(length),max(weights))
        print('Rejected changes and strict deletions:',nmut,strict)
if __name__=='__main__':main()
