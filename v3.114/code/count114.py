"""Row numbers refer to the original 48-line file, starting at one."""
from orders114 import orders,reflect
from collections import Counter
import limit
rows=dict(orders())
assert len(rows)==46 and set(range(1,49))-set(rows)=={39,48}
assert reflect('LAIBLGKI')=='LGKIALBI'
assert reflect('IBLGKIAL')=='IBLGKIAL'
classes=Counter()
real=Counter()
for i,t in rows.items():
    w=min(t,reflect(t))
    classes[w]+=1
    if w in ('LAIBLGKI','IBLGKIAL'):continue
    real[''.join(x for x in 'FHIJLNO' if x in t)]+=1
assert len(classes)==13
for w,ix in [('LAIBLGKI',[11,17,18,26]),('IBLGKIAL',[16,25])]:
    assert [i for i,t in rows.items() if min(t,reflect(t))==w]==ix
    print('Removed:',w,*ix)
assert real=={'':2,'I':6,'L':6,'N':4,'O':4,'IL':2,'IO':8,'LN':8}
print('Real quadratic sets:',sorted(real.items()))
res={}
for owner in 'ABNO':
    word=''.join(str(int(k)-int(owner==x)) for x,k in zip('ABFHIJLNO','112222222'))
    res[word]=sum(n for s,n in real.items() if owner in 'AB'+s)
    print(owner,word,res[word])
assert res=={'012222222':40,'102222222':40,'112222212':12,'112222221':12}
before=sum(2+sum(y in t for y in 'ILNO') for t in rows.values())
after=sum(2+sum(y in t for y in 'NO') for t in rows.values())
assert (before,after,sum(res.values()))==(160,116,104)
print('Successive candidate pair counts:',before,after,sum(res.values()))
print('Rows, vectors, pairs:',sum(real.values()),len(res),sum(res.values()))
B=(2*(8*117-4)-52-12)*9
assert [B,7*B//2,3*B,9*B//2,10*B]==[16200,56700,48600,72900,162000]
print('B, 7B/2, 3B, 9B/2, 10B:',B,7*B//2,3*B,9*B//2,10*B)
