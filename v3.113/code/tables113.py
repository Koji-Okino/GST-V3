"""Check the columns and all case assignments."""
import limit
from contacts import dot,dotrow,planes,res
from local import span
from collections import Counter
from itertools import product

def row(*v):return '\t'.join(map(str,v))+'\n'

def analyze(s,cols,adj,out):
    labels=s['labels']
    def val(i,r):return dot(cols[i],dotrow(r))
    def x(i,y):return val(i,s['x'][y])
    def u(i,c,y):return val(i,s['u'](c+'1',y))
    mn=[i for i in range(161) if u(i,'M','N')]
    print('MN:',*mn)
    assert mn==[39,44,46,47,48,51,53,54,56,57,58,59,60,86,87]
    with (out/'columns.tsv').open('w',encoding='ascii',newline='') as f:
        f.write(row('id',*(c[0]+y for c,y in s['key']),*('x'+y for y in labels),
                    'lambda',*('tau'+str(k+1) for k in range(11)),'neighbors'))
        for i,col in enumerate(cols):
            assert i in adj[i] and all(i in adj[j] for j in adj[i])
            f.write(row(i,*col,*(x(i,y) for y in labels),val(i,s['la']),
                        *(val(i,r) for r in s['top']),','.join(map(str,sorted(adj[i])))))
    extra={79,81,84,86,87}
    for i in mn:assert adj[i]-set(range(61))==(extra if i in (56,86,87) else set())
    for i in (79,81,84):assert adj[56]&adj[i]==extra|{38,56}
    for i in (86,87):
        assert adj[i]==extra|{56}
        assert all(u(i,'K',y)>0 for y in 'FIJ')
    for i in extra|{38,56}:
        d=x(i,'N')
        if i!=38:
            assert [x(i,y) for y in 'ALFIJBHOVQZ'] == [2*d,2*d,d,d,d,0,0,0,0,0,-d]
            assert val(i,s['la'])==-2*d
        if i not in (86,87):
            e=int(i==38)
            assert d==int(i==56)
            assert [x(i,y) for y in 'ALJFO']==[2*d,2*d,d+e,d+e,0]
            assert x(i,'P')>=3*d+e
    for i in range(61):
        assert len({val(i,r) for r in s['top']})==1
        assert all(u(i,c,y)==0 for c in 'GK' for y in labels)
        assert x(i,'P')+x(i,'O')==x(i,'A')+x(i,'F')
        assert x(i,'B')+x(i,'F')==x(i,'H')+x(i,'I')
        if i<38:assert not any(x(i,y) for y in labels) and not val(i,s['la'])
    for i in (38,46,50,58):
        assert x(i,'I')==x(i,'O')==0 and x(i,'W')==2*(x(i,'B')+x(i,'N'))
    print('Neighborhoods, orders, endpoint contacts and W comparison verified.')
    enumerate_cases(s,labels,x,out)

def enumerate_cases(s,labels,x,out):
    masks={j:sum(1<<k for k,y in enumerate(labels) if y not in 'SZ' and x(j,y)>0)
           for j in range(38,61)}
    poss={0}
    for m in masks.values():poss|={m|k for k in poss}
    assert len(poss)==270
    tuples=[]
    total=0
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
            typ=classify(d,pool)
            tuples.append((m,typ,v,a,sorted(pool)))
    cnt=Counter(t[1] for t in tuples)
    print('Support unions, assignments, survivors, surviving supports:',
          len(poss),total,len(tuples),len({t[0] for t in tuples}))
    print('Classes:',sorted(cnt.items()))
    assert len({t[0] for t in tuples})==15
    assert cnt=={'E':7,'38':10,'43':1,'52':4,'47':4,'40':14,'40R':14}
    with (out/'cases.tsv').open('w',encoding='ascii',newline='') as f:
        f.write(row('mask','case',*labels,*('row'+str(k+1) for k in range(11)),'pool'))
        for m,typ,v,a,pool in tuples:f.write(row(m,typ,*v,*a,','.join(map(str,pool))))

def classify(d,pool):
    if pool<={38,46,50,58}:return 'E'
    if pool==set(range(38,61)):
        assert all(d[y]>0 for y in 'ABFHIJLNOQPWV')
        return '38'
    if pool=={38,39,43,44,52,53,59,60}:
        assert d['F']==2 and all(d[y]>0 for y in 'ABHIJLNOQP')
        return '43'
    if pool=={52,53}:
        assert d['I']==d['L']==2 and all(d[y]>0 for y in 'ABFNOQP')
        return '52'
    if pool=={47}:
        assert all(d[y]>0 for y in 'ABILNOWV') and d['F']==0
        return '47'
    rev=pool<={38,39,45,46}
    if rev:
        mirror=dict(zip('ABFHIJLNOQZPSWV','BAFJLHIONPSQZVW'))
        d={k:d[y] for k,y in mirror.items()}
    else:assert pool<={38,39,40,41}
    assert all(d[y]>0 for y in 'BFHIJNOQZW')
    return '40R' if rev else '40'
