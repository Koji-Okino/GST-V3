"""Alternative count for exactly three marked doubles. No intermediate pruning."""
import limit
from itertools import product,combinations,permutations
from pathlib import Path
from math import gcd
from json import loads
data=Path(__file__).resolve().parents[1]/'data'
q='FHIJLNO'
blocks=dict(zip('ABCDEFGHIJKLMNO',[(i,) for i in range(5)]+list(combinations(range(5),2))))
factors='ABFGHIJKLMNO'
rows=[]
for v in product(range(-2,3),repeat=5):
    if sum(v) or gcd(*v)!=1 or tuple(-x for x in v)>v:continue
    vals={c:sum(v[i] for i in blocks[c]) for c in factors}
    deg=9-sum(1+(c in q) for c in factors if not vals[c])
    rows.append((deg,{s:(0 if not vals[c] else 1 if (vals[c]>0)==s.isupper() else -1) for c in factors for s in (c,c.lower())}))
rows.sort(key=lambda r:r[0])
assert len(rows)==165
def pass8(order,d,vect,mask):
    # A bit corresponds to a choice of the signs of the three inserted marks.
    for t,f in rows:
        odd=0
        bitcount=[255]+[0]*t
        prev=None
        for ch in order:
            raw=f[ch]
            if raw:
                bits=vect.get(ch,0) ^ (255 if (odd ^ (raw<0)) else 0)
                if prev is None:
                    prev=first=bits
                    continue
                delta=bits ^ prev
                prev=bits
                if delta:
                    # bitcount[j] classifies words by the discrepancy count so far.
                    for j in range(t,0,-1):bitcount[j]=bitcount[j] ^ ((bitcount[j]^bitcount[j-1])&delta)
                    bitcount[0]&=~delta
            elif ch not in d:
                odd^=1
        assert prev is not None
        # After quotienting by all invisible factors, signs after one
        # half-turn are multiplied by (-1)^t.
        last=(prev^first)^(255 if t%2 else 0)
        mask&=sum(bitcount)-(bitcount[t]&last)
        if not mask:return 0
    return mask
masks=[sum(1<<j for j in range(8) if j>>i&1) for i in range(3)]
def load(p):return loads((data/(p+'.json')).read_text())
sets=[load(p) for p in ('cert','oneaxis','three_linear')]
ss=set()
tot=[0,0,0,0]; raw=0
for row in (data/'orbits.tsv').read_text().splitlines()[1:]:
    r,pr,w,*_=row.split()
    left=[]
    n=len(w)+3
    for d in combinations([c for c in q if c not in w.upper()],3):
        vec=dict(zip(d,masks))
        for pos in combinations(range(1,n),3):
            template=list(w)
            for i in pos:template.insert(i,None)
            for pd in permutations(d):
                for i,c in zip(pos,pd): template[i]=c
                raw+=8
                mask=pass8(template,d,vec,255)
                if mask:
                    for i in range(8):
                        if mask>>i&1:left.append((''.join(c.lower() if vec.get(c,0)>>i&1 else c for c in template),''.join(d)))
    count=[len(left)]
    for records in sets:
        allowed=records[r]
        left=[(x,d) for x,d in left if not any(set(sub)<=set(d) and z==''.join(c for c in x if c.upper() not in d or c.upper() in sub) for z,sub,*_ in allowed)]
        count.append(len(left))
    tot=[a+b for a,b in zip(tot,count)]
    ss.update((int(r),x,d) for x,d in left)
print('Unpruned insertions:',raw,'then discrepancy and subword counts:',*tot)
assert tot==[1859,1368,716,178]
for p in ['pairs','joint','signs','sectors']:
    for record in load('three_'+p):
        ss.remove(tuple(record[:3]))
assert ss==set(map(tuple,load('three_left'))) and len(ss)==18
print('Partition of the 178 marked words and the 18 remaining words verified.')
