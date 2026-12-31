"""Reconstruct the signed-order filter and the six fifteen-root vectors."""
import limit
from pathlib import Path
from collections import Counter

rows=(Path(__file__).resolve().parents[1]/'data/survivors.txt').read_text('ascii').splitlines()
assert len(rows)==len(set(rows))==48
removed=[]
rem=[]
for i,row in enumerate(rows,1):
    profile,word=row.split()
    assert profile=='110002122212122'
    a,b=word.upper().split('M')
    t=b+a
    assert all(t.count(x)==1 for x in 'AGKB')
    if t.index('G')>t.index('K'):t=t[::-1]
    assert all(t.count(y) in (0,2) for y in 'FHIJLNO')
    if 'N' in t and 'O' in t:removed.append((i,word,t))
    else:rem.append(''.join(x for x in 'FHIJLNO' if x in t))
assert removed==[(39,'AmBnnKgOO','AOOGKNNB'),(48,'AooGkNNbM','AOOGKNNB')]
assert Counter(rem)=={'':2,'I':6,'L':6,'N':4,'O':4,'IL':8,'IO':8,'LN':8}
print('Excluded at transcendence degree one:',removed)
print('Signed rows by set of real quadratics:',sorted(Counter(rem).items()))
order='ABFHIJLNO'
mirror='BAFJLHION'
def reflect(word):
    return ''.join(word[order.index(x)] for x in mirror)
words={}
for owner in order:
    n=sum(owner in 'AB'+t for t in rem)
    if not n:continue
    w=''.join(str(int(v)-int(x==owner)) for x,v in zip(order,'112222222'))
    assert sum(map(int,w))==15
    words[w]=(owner,n)
    print(owner,w,reflect(w),n)
assert len(words)==6 and all(words[reflect(w)][1]==v[1] for w,v in words.items())
assert len({min(w,reflect(w)) for w in words})==3
assert sum(v[1] for v in words.values())==160
B=(117*16-2*4-52)*9
assert [B,7*B//2,3*B,9*B//2,10*B]==[16308,57078,48924,73386,163080]
print('15 moving roots: 6 words, 3 classes, 160 word-row pairs.')
print('B, 7B/2, 3B, 9B/2, 10B:',B,7*B//2,3*B,9*B//2,10*B)
