"""Drive the finite history-graph checks. No one-mark DP is used to find distances."""
from model import *
import io,os,subprocess,tempfile
from extremes import counts
cases=[]
def chain(m):return ((tuple(range(m+1)),),{})
for z in (0,1):
    for m in range(5):cases.append((0,z,chain(m),chain(0)))
    # Two graded records. The first has an actual local substitution.
    assert src[2]==441 and src[3]==273 and 36 in nxt[273]
    Q=paths(441,438);assert len(Q)==2 and set(map(len,Q))=={3}
    cases.append((0,z,(Q,changes(Q,z)),chain(1)))
    for m in range(5,11):cases.append((1,z,chain(m),chain(0)))
R=paths(349,299)
assert 349 in down[src[7]] and R[1]==(349,347,327,324,299) and R[0]==(349,308,306,299)
assert changes(R,1)[1,0]==(0,4,3)
cases.append((2,1,(R,changes(R,1)),chain(0)))
buf=io.StringIO()
def emit(*xs):print(*xs,file=buf)
walks=load('walks.json')
emit(len(cases))
for mode,z,B,C in cases:
    emit(mode,z)
    for T,E in [(P,changes(P,z)),B,C]:
        emit(len(T),*[len(t)-1 for t in T],len(E))
        for (i,j),abc in E.items():emit(i,j,*abc)
    for x in walks:
        if x['z']==z:
            emit(x['p'],x['q'],x['visit'],len(x['walk'])-1)
            for row in x['cost']:emit(*row)
with tempfile.TemporaryDirectory() as tmp:
    exe=Path(tmp)/'explicit'
    subprocess.run([os.getenv('CXX','g++'),'-O3','-std=c++17',str(ROOT/'code/explicit.cpp'),'-o',exe],check=True)
    output=subprocess.check_output([exe],input=buf.getvalue().encode()).decode()
print('\n'.join(t for t in output.splitlines() if not t.startswith('max ')))
rows=[s.split() for s in output.splitlines()]
seen=set()
for r in rows:
    if r[0]!='max':continue
    z,b,c,mult,p,q,best,total,longs,ties,shorts=map(int,r[1:])
    key=z,b,c,p,q
    assert key not in seen and mult==(2 if c else 1)
    seen.add(key)
    v=counts(z,p,q,[b,c])
    assert best==v['maximum']
    assert [total,longs,ties,shorts]==[mult*v[t] for t in ('ordered','long_only','tie','short_only')]
assert len(seen)==1200
print('PASS 1200 ordered projection groups: maximum, multiplicity and route types')
for word in ['all','packed']:
    group=[r for r in rows if r[0]==word]
    assert len(group)==12
    total=sum(int(x[-2]) for x in group);classes=sum(int(x[-1]) for x in group)
    assert (total,classes)==((62838682,100457060) if word=='all' else (768,1536))
    print('PASS',word,'pairs',total,'class distances',classes)
for x in rows:
    if x[0]=='cut':
        z,m,n,a,L7,S7,L6,S6=map(int,x[1:])
        assert L7==(7-a)*m and L6==(6-a)*m
        assert S7==6*m+6+2*z and S6==5*m+6+2*z
print('PASS crossover, placement and nongraded counterexample')
