"""Check the stored words using inter-observation comparisons after a parity twist."""
from rebuild import ROOT
from collections import Counter,defaultdict
from itertools import combinations,permutations

if not __debug__:raise RuntimeError('Assertions are required')
sets=[(i,) for i in range(1,6)]+list(combinations(range(1,6),2))
planes=[]
for shape in [(1,-1,0,0,0),(1,1,-1,-1,0),(-2,-1,1,1,1)]:
    for h in sorted(set(permutations(shape))):
        if tuple(-a for a in h) not in planes:
            planes.append(h)
assert len(planes)==45
rows=[[sum(h[i-1] for i in point) for point in sets] for h in planes]
assert len({tuple(i for i,e in enumerate(row) if e==0) for row in rows})==45
cross=[i for i,h in enumerate(planes[:10]) if sum(x!=0 for x in h[:2])==1]
assert len(cross)==6

def cost(n,w,row):
    # Multiply the sign at position j (counted from zero) by (-1)^j.
    # Expected observations at successive visible sites are now opposite.
    observed=[(j,(row[abs(x)-1]*x)*(-1)**j) for j,x in enumerate(w)
              if row[abs(x)-1]]
    if not observed:return 0
    a=observed[0][1]
    obs=[v for _,v in observed]+[a*(-1)**(len(w)+n)]
    return sum(s*t>0 for s,t in zip(obs,obs[1:]))

base=ROOT/'results'
summary={}
for line in (base/'python86.log').read_text().splitlines():
    n,m,c,k=line.split()
    summary[int(n),m]=int(c),int(k)
assert len(summary)==40 and (base/'python86.log').read_bytes()==(base/'cpp86.log').read_bytes()
checks=Counter()
all_words=defaultdict(set)
open_words=Counter()
letters=Counter()
for line in (base/'signed_words.txt').read_text().splitlines():
    n,m,flag,colour,*indices=line.split()
    n=int(n)
    w=tuple(map(int,indices))
    weights=list(map(int,m))
    assert len(weights)==15 and sum(weights)==2*n+1
    assert (n,m) in summary and w not in all_words[n,m] and w[0]==1
    all_words[n,m].add(w)
    assert all(1<=abs(x)<=15 for x in w)
    for j,r in enumerate(weights,1):
        diff=r-w.count(j)-w.count(-j)
        assert diff>=0 and diff%2==0
    q=[n-sum(r for r,y in zip(weights,row) if y==0) for row in rows]
    c=[cost(n,w,row) for row in rows]
    assert all(0<=x<=y for x,y in zip(c,q))
    d=sum(weights[:5])
    what='open'
    if d==1 and any(a==1 for a in weights[5:9]):
        what='contact'
    elif d==2:
        assert weights[:5]==[1,1,0,0,0]
        if weights[5]==0:
            what='square'
        elif weights[5]==1 and any(q[i]%2 or c[i] for i in cross):
            what='cross'
            if n==7:
                assert sorted(q[i] for i in cross)==[0,0,0,0,2,2]
                assert sum(c[i] for i in cross)==4
    if what=='open' and n==7:
        assert m=='110001112222011'
        alpha=[sets[abs(x)-1] for x in w]
        word=''.join('A' if s in [(1,3),(4,5)] else 'B' for s in alpha
                     if s in [(1,3),(4,5),(1,4),(3,5)])
        assert word==colour and word in ('AABB','BBAA')
        letters[word]+=1
        if sum(letters.values())==1:
            f=[int(4 in s)-int(5 in s) for s in sets]
            assert [(i+1,x>0) for i,x in enumerate([j*f[abs(j)-1] for j in w]) if x]==[
                (2,True),(3,True),(6,True),(7,True)]
            assert cost(n,w,f)==0 and len(w)==9
        what='alternation'
    if what!='alternation':assert colour=='-'
    assert what==flag
    checks[n,what]+=1
    if what=='open':open_words[n,m]+=1
assert letters=={'AABB':4,'BBAA':4}
for key,(a,b) in summary.items():
    assert (len(all_words[key]),open_words[key])==(a,b)
assert checks=={(7,'contact'):196,(7,'cross'):20,(7,'alternation'):8,
                (8,'contact'):8374,(8,'square'):48,(8,'cross'):4192,(8,'open'):2442}
print('Every recorded word passed the index, uniqueness, parity, sign and verdict checks.')
print('Profiles 40 | words 15280 | plane checks',sum(checks.values())*45)
print('Degree 7 | 196 contact | 20 cross (each total charge 4) | 8 alternation (4 AABB, 4 BBAA)')
print('First word, T45 | observations positive at positions 2,3,6,7 | charge 0')
print('Degree 8 | 8374 contact | 48 square | 4192 cross | 2442 open')

# Invert the ten diagonal equations instead of distributing the edge weights.
# The sum of the residuals is 10n - 6d - 4e. Each residual vector determines
# the ten edge weights uniquely, by the double count in REVIEW.md.
from itertools import combinations_with_replacement

edges=sets[5:]
disjoint=[tuple(j for j,f in enumerate(edges) if set(f).isdisjoint(e)) for e in edges]
assert all(len(D)==3 for D in disjoint)
non_diagonal=[tuple(i for i,x in enumerate(row) if not x) for row in rows[10:]]

def census(n,s):
    d=sum(s)
    e=2*n+1-d
    total=10*n-6*d-4*e
    bound=[n-d+s[i-1]+s[j-1] for i,j in edges]
    actions=[]
    for p in permutations(range(1,6)):
        if tuple(s[i-1] for i in p)==s:
            actions.append([edges.index(tuple(sorted((p[i-1],p[j-1])))) for i,j in edges])
    reps=set()
    counts=[0,0,0]
    for units in combinations_with_replacement(range(10),total):
        a=bound.copy()
        for i in units:
            a[i]-=1
        w=[]
        for i,j,k in disjoint:
            twice=a[i]+a[j]+a[k]-e
            if twice<0 or twice%2:
                break
            w.append(twice//2)
        if len(w)!=10:
            continue
        assert sum(w)==e
        assert all(w[i]+sum(w[j] for j in D)==a[i] for i,D in enumerate(disjoint))
        counts[0]+=1
        profile=s+tuple(w)
        if any(sum(profile[i] for i in M)>n for M in non_diagonal[:15]):
            continue
        counts[1]+=1
        if any(sum(profile[i] for i in M)>n for M in non_diagonal[15:]):
            continue
        counts[2]+=1
        least=min(tuple(w[i] for i in p) for p in actions)
        reps.add((n,''.join(map(str,s+least))))
    return counts,reps

rebuilt=[]
representatives=set()
for n in (7,8):
    for d in range(1,n-4):
        for parts in combinations_with_replacement(range(5),d):
            s=tuple(parts.count(i) for i in range(5))
            if s!=tuple(sorted(s,reverse=True)):
                continue
            counts,reps=census(n,s)
            rebuilt.append(' '.join(map(str,[n,''.join(map(str,s)),*counts,len(reps)])))
            representatives.update(reps)
record=[line for line in (base/'counts_detail.log').read_text().splitlines()
        if line.startswith(('7 ','8 ')) and line.split()[1].isdigit()]
assert rebuilt==record and len(record)==9
assert representatives==set(summary)
print('Diagonal residual enumeration | 9 census rows and 40 representatives matched.')
