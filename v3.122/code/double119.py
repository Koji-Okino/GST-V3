"""Exclude 5 or more double splits for the 14 signed order representatives.
Uses data/cert.json and two archived tables. No floating point.
"""
import limit
from itertools import combinations, product, permutations
from math import gcd
from pathlib import Path
import json

orders = {1:'AGkbllM', 2:'AGkbM', 4:'AGkIIbM', 5:'AGkImBi', 6:'AGkNNbllM',
          7:'AGkNNbM', 8:'AGNNkbM', 10:'AGookIIbM', 11:'AIblGkImL',
          13:'AIbMiKgOO', 16:'AIkGlbImL', 22:'AllGkIIbM', 23:'AllGkNNbM', 39:'AmBnnKgOO'}
letters='ABCDEFGHIJKLMNO'
blocks=list(combinations(range(5),1))+list(combinations(range(5),2))
degree=dict(zip(letters,map(int,'110002122212122')))
contrasts=[]
for v in product(range(-2,3),repeat=5):
    if sum(v) or next((x for x in v if x),-1)<0 or gcd(*v)!=1:continue
    f={c:sum(v[i] for i in b) for c,b in zip(letters,blocks)}
    f.update({c.lower():-a for c,a in f.items()})
    contrasts.append((f,9-sum(degree[c] for c in letters if not f[c])))

def possible(w,D):
    """Count sign changes after factoring all invisible splits."""
    n=len(w)
    for f,r in contrasts:
        i=next((i for i,c in enumerate(w) if f[c]),None)
        if i is None:continue
        last=f[w[i]]
        for j in range(i+1,i+n+1):
            c=w[j%n]
            if f[c]:
                curr=f[c]*(1 if j<n else -1)
                if last*curr<0:r-=1
                if r<0:return False
                last=curr
            elif c.upper() not in D:last=-last
    return True

def grow(w,D=''):
    if len(D)==5:
        yield w,D
        return
    for q in 'FHIJLNO':
        if q in w.upper() or D and q<D[-1]:continue
        for i in range(1,len(w)+1):
            for c in q+q.lower():
                u=w[:i]+c+w[i:]
                if possible(u,D+q):yield from grow(u,D+q)

def verify(w,D,q,coeff):
    """Set q at +infinity. Each q-visible saturated form has the same root sum."""
    assert q in D
    p=w.upper().index(q)
    s=w[p].swapcase()
    w=w[p+1:]+w[:p].swapcase()
    hidden=[x for x in 'FHIJLNO' if x not in w.upper() and x!=q]
    n=len(w)
    X=list(range(n))+hidden
    A=[{i:1,i+1:-1} for i in range(n-1)]  # strict negative
    E=[]                                # equals common sum
    for f,r in contrasts:
        if not f[s]:continue
        eq={}
        val=-f[s]
        i=-1
        gaps=[]
        for j,c in enumerate(w+s):
            if f[c]:
                if val*f[c]<0:gaps.append((i,j))
                i=j
                val=f[c]
            else:
                eq[j]=1+int(c.upper() in D)
                val*=(-1)**eq[j]
        assert len(gaps)<=r
        if len(gaps)<r:continue
        eq.update({x:1 for x in hidden if not f[x]})
        for i,j in gaps:
            u=('r',len(X))
            X.append(u)
            eq[u]=1
            if i!=-1:A.append({i:1,u:-1})
            if j!=n:A.append({j:-1,u:1})
        E.append(eq)
    assert len(coeff)==len(A)+len(E) and all(type(x)==int for x in coeff)
    assert min(coeff[:len(A)])>=0 and sum(coeff[:len(A)])>0
    assert sum(coeff[len(A):])==0
    for x in X:assert sum(a*row.get(x,0) for a,row in zip(coeff,A+E))==0

DATA=Path(__file__).resolve().parents[1]/'data'
def check_orders():
    words=[]
    for line in (DATA/'survivors.txt').read_text().splitlines():
        prof,w=line.split()
        assert prof==''.join(map(str,degree.values()))
        words.append(w)
    assert len(set(words))==len(words)==48
    orbs=(DATA/'orbits.tsv').read_text().splitlines()[1:]
    assert len(orbs)==len(orders)
    used=set()
    for (idx,w),line in zip(orders.items(),orbs):
        labels=set()
        for perm in permutations(range(5)):
            tab=''.join(letters[blocks.index(tuple(sorted(perm[i] for i in b)))] for b in blocks)
            if any(degree[s]!=degree[t] for s,t in zip(letters,tab)):continue
            for word in [w,w[::-1]]:
                r=word.translate(str.maketrans(letters+letters.lower(),tab+tab.lower()))
                i=r.upper().index('A')
                u=r[i:]+r[:i].swapcase()
                labels.add(u if u[0]=='A' else u.swapcase())
        assert labels <= set(words)
        rows=sorted(words.index(u)+1 for u in labels)
        assert min(rows)==idx and words[idx-1]==w and not used.intersection(rows)
        used.update(rows)
        assert line.split()==[str(idx),prof,w,str(len(rows)),','.join(map(str,rows))]
    assert len(used)==48
    print('Signed orders:',len(used),'classes:',len(orders),'primitive rows:',len(contrasts))

def main():
    check_orders()
    if not __debug__:raise RuntimeError('Run with assertions enabled')
    table=json.loads((DATA/'cert.json').read_text())
    assert set(table)==set(map(str,orders))
    sizes=[]
    for i,w0 in orders.items():
        records=table[str(i)]
        for z,d,q,weights in records:
            assert len(set(d))==len(d) and set(d)<=set('FHIJLNO')
            assert not set(d).intersection(w0.upper()) and all(z.upper().count(c)==1 for c in d)
            assert ''.join(c for c in z if c.upper() not in d)==w0
            verify(z,d,q,weights)
        n=0
        for w,D in grow(w0):
            assert any(set(d)<=set(D) and z==''.join(x for x in w if x.upper() not in D or x.upper() in d)
                       for z,d,q,weights in records)
            n+=1
        sizes.append(n)
    assert sizes==[25,290,74,38,0,163,45,0,3,0,0,2,14,50]
    print('five-double orders:',sizes,'sum',sum(sizes))
    count=sum(map(len,table.values()))
    high=max(abs(v) for records in table.values() for z,d,q,ww in records for v in ww)
    assert count==49 and high==15
    print('integer certificates:',count,'maximum absolute coefficient:',high)
if __name__=='__main__':main()
