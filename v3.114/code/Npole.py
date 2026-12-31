"""Necessary contact at a pole of the moving N-root, conditional on 15 moving roots."""
import limit
from contacts import system,dirs,dotrow,dot,planes,res
from local import check2, inds, span
from collections import Counter
from templates114 import check_template
s=system('112222212')
s['eq'][:0]=[s['u']('G1',y) for y in 'HJ']+[s['u'](p,'N') for p in ['G1','K1','N1']]
raw,peak,trace=dirs(s)
print('raw',len(raw),'peak',peak,flush=True)
loops,_=check2(s,raw,False)
print('loops',len(loops),flush=True)
final,_=check2(s,loops,True)
print('final',len(final),flush=True)
cols=list(final.values())
adj=[set(inds(mask)) for mask in s['adj']]
labels=s['labels']
def val(i,r):return dot(cols[i],dotrow(r))
def x(i,y):return val(i,s['x'][y])
def u(i,c,y):return val(i,s['u'](c+'1',y))
mn=[i for i in range(len(cols)) if u(i,'M','N')]
tau=lambda i: tuple(val(i,r) for r in s['top'])
U={i for i in range(len(cols)) if len(set(tau(i)))==1 and not any(u(i,c,y) for c in 'GK' for y in labels)}
from itertools import product
masks={j:sum(1<<k for k,y in enumerate(labels) if y not in 'SZ' and x(j,y)>0)
       for j in U if any(x(j,y)>0 for y in labels if y not in 'SZ')}
assert set(masks)==set(range(18,41))
assert all(not any(x(j,y) for y in labels) and not val(j,s['la']) for j in range(18))
for j in U:
    assert x(j,'P')+x(j,'O')==x(j,'A')+x(j,'F')
    assert x(j,'B')+x(j,'F')==x(j,'H')+x(j,'I')
poss={0}
for m in masks.values():poss|={m|k for k in poss}
tuples=[]
total=0
def classify(d):
    def has(w):return all(d[y]>0 for y in w)
    if has('ABFHIJLNOQPWV'):return '38'
    if d['F']==2 and d['O']==1 and has('ABHIJLNOQP'):return '43'
    if d['I']==d['L']==2 and has('ABFNOQP'):return '52'
    if has('ABILNOWV') and d['F']==0:return '47'
    if has('BFHIJNOQZW'):return '40'
    if has('AJLFHONPSV'):return '40R'
    return 'other'
for m in sorted(poss):
    if not m & (1<<labels.index('N')):continue
    pool={j for j,g in masks.items() if g&m==g}
    opts=[range(1,1+s['cap'][y]) if m>>k&1 else (0,1) if y in 'SZ' else (0,)
          for k,y in enumerate(labels)]
    for v in product(*opts):
        total+=1
        d=dict(zip(labels,v));d.update(G=0,K=0,M=1);d['-']=0
        a=[sum(d[y] for y in p+r) for p,r in zip(planes,res)]
        if any(span(sum(1<<j for j,h in enumerate(a) if h>q))>>i&1
               for i,q in enumerate(a)):continue
        typ=classify(d)
        tuples.append((m,typ,v,a,sorted(pool)))
cnt=Counter(t[1] for t in tuples)
print('masks',masks,'nposs',len(poss),'total',total,len(tuples),cnt)
print(''.join(labels))
for m,t,v,a,pool in tuples:
 if t=='other':print(''.join(map(str,v)),pool)

assert sorted(U)==list(range(41))
assert mn==[19,24,26,27,28,31,33,34,36,37,38,39,40,51,52]
assert len(cols)==64 and len(mn)==15
bad={j for j in range(len(cols)) if any(u(j,'G',y) for y in labels)}
assert all(adj[i]-bad-U <= {47,49,50,51,52} for i in mn)
assert all(not (adj[i]-bad-U) for i in set(mn)-{36,51,52}-bad)
assert all(i in adj[i] and all(i in adj[j] for j in adj[i]) for i in range(len(cols)))
assert 18 in adj[36]
for j in [47,49,50]:
    common=adj[j]&adj[36]
    assert common=={36,47,49,50,51,52} and 18 not in adj[j]
    assert (set(mn)&adj[j])-{51,52}=={36}
    print('Common neighborhood of 36 and',j,sorted(common))
for i in (51,52):
    assert adj[i]=={36,47,49,50,51,52}
    assert all(u(i,'K',y)>0 for y in 'FIJ')
for i in [36,47,49,50,51,52]:
    d=x(i,'N')
    assert [x(i,y) for y in 'ALFIJBHOVQZ'] == [2*d,2*d,d,d,d,0,0,0,0,0,-d]
    assert val(i,s['la'])==-2*d
    if i not in (51,52):
        assert d==int(i==36)
        assert x(i,'P')>=3*d
        print('Equation (43), column',i,'x_N, x_A, x_L, x_J, x_F, x_O, x_P:',*[x(i,y) for y in 'NALJFOP'])
for i in [18,26,30,38]:
    assert x(i,'I')==x(i,'O')==0 and x(i,'W')==2*(x(i,'B')+x(i,'N'))
assert cnt=={'38':10,'43':1,'52':4,'47':4,'40':18,'40R':18,'other':7}
assert total==23040 and len(tuples)==62 and len(poss)==270
for m,t,v,a,pool in tuples:
    if t=='other': assert set(pool)<={18,26,30,38}
assert (s['n'],len(s['eq']),peak,len(raw),len(loops))==(52,36,5562,1247,82)
assert cols==sorted(cols)
print('Equal-order exceptions excluded by the five systems or W.')
assert bad=={63}
without=U|{63}
assert adj[63]<=without
print('Extra neighbors of 63:', sorted(adj[63]-without))
assert all(adj[63]&adj[j]<=without for j in set(mn)&adj[63])
assert not any(x(63,y) for y in labels) and val(63,s['la'])==0
assert all(len(set(tau(j)))==1 for j in adj[63]&without)
for m,t,v,a,pool in tuples:
   w=0
   for j in set(pool)&adj[63]&without:w|=masks[j]
   if w==m:assert t=='other'
print('Neighbors of column 63:',*sorted(adj[63]))
tally=Counter()
for m,typ,v,_,pool in tuples:
    if typ=='other':continue
    delta=dict(zip(labels,v))
    assert delta['N']==1
    tally[check_template(typ,delta)]+=1
assert tally=={38:10,43:1,52:4,47:4,40:36}
print('v3.113 templates, including 18 reflected tuples:',sorted(tally.items()),'total',sum(tally.values()))
print('GH or GJ positive at every pole of N.')
