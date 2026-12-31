"""Check the printed real tables and the two explicit lower bounds."""
import limit
import re
import json
from collections import Counter
from pathlib import Path
from single132 import seeds,base,quadratic,rows,reflect
from angles132 import cases

root=Path(__file__).resolve().parents[1]
displays=re.findall(r'\\\[\n(.*?)\n\\\]',(root/'paper.tex').read_text('utf8'),re.S)
def load(s):
    return json.loads((root/'data'/(s+'.json')).read_text('ascii'))

def tables():
    counts=Counter(i for i,w,d in seeds())
    after=counts-Counter(a[0] for a in load('single_coefficients'))
    logs=Counter(a[0] for a in load('single_left'))
    last=load('orders132')
    final=Counter(a[0] for a in last)
    printed=re.findall(r'(\d+)&\\mathtt\{([A-Za-z]+)\}&(\d+)&(\d+)&(\d+)&(\d+)&(\d+)',displays[3])
    assert len(printed)==len(base)==14
    for (i,u),line in zip(base.items(),printed):
        assert line[:2]==(str(i),u)
        assert list(map(int,line[2:]))==[2*len(u)*len(set(quadratic)-set(u.upper())),counts[i],after[i],logs[i],final[i]]
    found=[]
    for line in displays[27].splitlines():
        if '&' not in line:continue
        ix,words=line.split('&')
        if ix: index=int(ix)
        for w in re.findall(r'\\mathtt\{([A-Za-z]+)\}',words):
            d,=[c for c in quadratic if w.upper().count(c)==1]
            assert w.replace(d,'').replace(d.lower(),'')==base[index]
            found.append([index,w,d])
    assert found==last
    for c in [Counter(d for _,_,d in last),Counter(len(w) for _,w,d in last)]:
        assert r'\#&'+'&'.join(str(c[k]) for k in sorted(c)) in displays[26]
    doubles=[w for _,w,d in last if d=='F']
    assert doubles==['AGkbMf','AGkbfM','AGkIIbfM']
    assert reflect(doubles[0])==doubles[1]
    assert all('F' not in w.upper() for _,w,d in last if len(w)==10)
    print('Tables (4), (27), (28) and the consequence for F agree with the full inventory.')

# Reconstruct gap boundaries without calling the gap or angle routines.
# Lift each successive pair locally in the universal cover.
def endpoints(w,z,j):
    names=w.upper()
    n=len(w)
    _,b,e=rows[j]
    vis=[i for i,x in enumerate(names) if b[x]]
    r=vis[0]
    def sign(i):
        return (1 if w[i%n].isupper() else -1)*b[names[i%n]]*(-1)**(i//n)
    def mult(i):return 2 if names[i%n]=='H' else 1
    gaps=[]
    for i,k in zip(vis,vis[1:]+[n+r]):
        if sign(i)*sign(k)*(-1)**sum(mult(h) for h in range(i+1,k))<0:gaps.append((i,k))
    assert len(gaps)==e
    inv=[i for i in range(n) if i not in vis for _ in range(mult(i))]
    assert len(inv)+e+2*sum(not b[c] for c in quadratic if c not in names)==9
    eps=int(sign(r)*b[z]*(-1)**(e+sum(i>r for i in inv))<0)
    def bound(side):
        idx=inv+[pair[side] for pair in gaps]
        return [eps+sum((h+n-1-s)//n for h in idx) for s in range(n)]
    return bound(0),bound(1)

def arguments():
    expected=[[(0,3),(-3,0),(-1,3)],[(-1,1),(0,3),(0,5),(1,5),(-4,2)],[(-2,2),(-3,0),(0,4),(-2,2),(-2,2),(-2,2)]]
    for (seed,w,z,relations,certs),bounds in zip(cases,expected,strict=True):
        vec=[]
        for add,remove in relations:
            c=Counter(add)
            c.subtract(remove)
            vec.append(c)
        def minimum(c):
            vals=[(a,endpoints(w,z,j)[int(a<0)]) for j,a in c.items() if a]
            return [sum(a*f[i] for a,f in vals) for i in range(len(w))]
        for c,pair in zip(vec,bounds,strict=True):
            assert (min(minimum(c)),-min(minimum({k:-v for k,v in c.items()})))==pair
        for k,a in certs:
            c=Counter()
            for factor,row in zip(a,vec):
                c.update({j:factor*t for j,t in row.items()})
            result=[v-2*sum(i*h for i,h in zip(k,a)) for v in minimum(c)]
            assert min(result)>=0
            if seed==1:
                assert '('+','.join(map(str,result))+')' in displays[24]
                print('Example (25)',k,a,result)
        print('Reconstructed intervals',seed,bounds)

if __name__=='__main__':
    tables()
    arguments()
