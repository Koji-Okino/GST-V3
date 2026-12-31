"""Third traversal for (39), from multiplicities and denominator signs."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
root=Path(__file__).resolve().parents[1]
from itertools import product, combinations, permutations
from collections import Counter
from fractions import Fraction as Fr
from functools import cache
import csv
V='12345'
edges=[''.join(x) for x in combinations(V,2)]
triples=[''.join(x) for x in combinations(V,3)]
o2={ 'B':(1,1), 'C':(2,2), 'D':(2,1), 'X':(3,1),'Y':(3,2) }
def counts(w,e,tag):
    for c in range(w//2+1):
      for y in range(min(w//2-c,e)+1):
       for d in range(min(w-2*(c+y),e-y)+1):
        for x in range(min(w-2*(c+y)-d,(e-y-d)//2)+1):
         b=w-2*(c+y)-d-x
         yield b*('B'+tag,)+c*('C'+tag,)+y*('Y'+tag,)+d*('D'+tag,)+x*('X'+tag,),e-y-d-2*x,c+y
def covers(w,e):
  def opt():
    if not w['1']:
      yield from (('T'+t,t) for t in triples if '1' not in t)
      return
    yield '', ''
    for t in triples:
      yield 'T'+t,t
      for a in V:
        if a not in t:
          yield 'F'+a+t,t
          if w[a]==2: yield 'J'+a+t,t
  for event,t in opt():
    we=w.copy(); ee=e.copy()
    if event:
      for i in combinations(t,2): ee[''.join(i)]-=1
      if min(ee.values())<0: continue
      if event[0] in 'FJ': we[event[1]]-=1+(event[0]=='J')
    duos=[]
    for a,b in combinations([z for z in edges if ee[z]],2):
      if len(set(a+b))==4:
        duos.append(('L'+a+b,a,b,1))
        if ee[a]>1: duos.append(('U'+a+b,a,b,2))
        if ee[b]>1: duos.append(('U'+b+a,b,a,2))
    def match(i=0):
      if i==len(duos): yield (); return
      name,a,b,k=duos[i]
      for n in range(1+min(ee[a]//k,ee[b])):
        ee[a]-=n*k; ee[b]-=n
        for suffix in match(i+1): yield (name,)*n+suffix
        ee[a]+=n*k; ee[b]+=n
    for more in match():
      credit=1+bool(event)+len(more)
      pools=[[ (ls,price) for ls,left,price in counts(we[a],ee[a],a) if not left] for a in edges]
      for a in V:
        pool=[((we[a]-r)*('S'+a,)+r*('R'+a,),r) for r in range(we[a]+1)]
        if we[a]==2:pool.append((('W'+a,),0))
        pools.append(pool)
      for choices in product(*pools):
        z=credit-sum(r for ls,r in choices)
        if z>=0:yield (event,)*bool(event)+more+sum((ls for ls,r in choices),())+('Z',)*z
N="BCDXYLU"; M="SZTJ"
def expand(w,plan):
  bag=Counter(plan)
  hall=sum(n for ev,n in bag.items() if ev[0] in M)
  nmin=sum(n%2 for ev,n in bag.items() if ev[0] in N)
  if nmin>hall:return
  t=plan[0]
  if t[0]=='T': weak=['1'] if not w['1'] else [a for a in V if a not in t]
  elif t[0] in 'FJ':weak=[t[1]]
  else:weak=['_']
  noR=all(t[0]!='R' for t in plan)
  for d in weak:
    if any(w[a] and a!=d and w[a]==bag['R'+a] for a in V):continue
    K=''.join(a for a in V if a!=d and w[a]==1)
    mandatory=tuple(t for t,n in bag.items() if n%2)
    free=[[(t,)*j for j in range(0,n+1,2)] for t,n in bag.items() if n>=2 and t[0] not in N]
    extra=[(t,n//2) for t,n in bag.items() if n>=2 and t[0] in N]
    for x in product(*free):
      required=mandatory+sum(x,())
      flex=sum(t[0] in M for t in required)
      for n in range(nmin,flex+1,2):
        if n+flex<2*len(K) or noR and n==hall:continue
        def fill(total,at=0):
          if total==0:yield ();return
          if at==len(extra):return
          t,limit=extra[at]
          for count in range(min(total,limit)+1):
            for s in fill(total-count,at+1):yield (t,)*(count*2)+s
        for pairs in fill((n-nmin)//2):
          yield K,d,tuple(sorted(required+pairs))
def run(l):
  w=dict(zip(list(V)+edges,map(int,l['profile'])))
  e={a:15-sum(v for b,v in w.items() if len(set(a)&set(b))!=1) for a in edges}
  assert list(e.values())==[int(x) for x in l['edges'].split(',')]
  opts=[]
  count=0
  for p in covers(w,e):
    count+=1
    opts.extend((k,d,bag,p) for k,d,bag in expand(w,p))
  return opts,w,count
from collections import defaultdict
@cache
def transit(o,u,p,t,K,d,missing):
  c=t[0]; a=t[1:]
  start,end=o[0],o[-1]
  q=list(o)
  if c in 'SRWFJ':
    i=a[0]
    if i not in (start,end):return
    eps=1 if i==end else -1
    if c in 'WFJ':
      if p!=eps*u:return
    if c=='R' and p!=-eps:return
    if c=='S':
      if (i in K and (u!=1 or eps!=p)) or (u==-1 and p!=-eps):return
    off=int(i==start)
    if c in 'SRF':q[off:off+4]=reversed(q[off:off+4])
    if c in 'FJ':
      chunk=''.join(l for l in q if l in a[1:])
      if chunk not in ''.join(q):return
      at=q.index(chunk[0]); q[at:at+3]=chunk[::-1]
  elif c in N:
    if u==1:return
    i,j=o2[c] if c in o2 else (1+(c=='U'),1)
    lside,rside=set(o[:2]),set(o[-2:])
    sa=set(a[:2])
    if sa not in (lside,rside):return
    if c in 'LU' and set(a[2:])!=(rside if sa==lside else lside):return
    if sa==rside:q.reverse()
    if i%2:q[:2]=reversed(q[:2])
    if j%2:
      off=3 if c in 'LU' else 2
      q[off:]=reversed(q[off:])
    if sa==rside:q.reverse()
  elif c=='T':
    if d not in (start,end):return
    if missing and (u<0 or p!=(1 if d==end else -1)):return
    off=1 if u>0 else 2*int(d==start)
    if set(a)!=set(o[off:off+3]):return
    q[off:off+3]=reversed(q[off:off+3])
  else:assert c=='Z'
  return ''.join(q), -u if c in M+N else u,-p if c in 'SRBXYUTJ' else p
def travel(K,d,bag,missing):
  anchor='S'+K[0]
  arrivals=Counter(bag)
  assert arrivals.pop(anchor)==1
  keys=tuple(arrivals)
  digits=tuple(arrivals.values())
  left0=sum((t[0] in N)*n for t,n in arrivals.items())
  switches=sum((t[0] in M)*n for t,n in arrivals.items())+left0
  @cache
  def choices(o,u,p):
    return tuple((ix,t,successor,t[0] in N,t[0] in N+M) for ix,t in enumerate(keys) if (successor:=transit(o,u,p,t,K,d,missing)))
  @cache
  def suffix(o,u,p,remaining,left,k):
    if left>(k+(u<0))//2:return ()
    if not any(remaining): return ((),)
    ways=[]
    for ix,t,new,pole,sw in choices(o,u,p):
      if remaining[ix]:
        dest=remaining[:ix]+(remaining[ix]-1,)+remaining[ix+1:]
        for rest in suffix(*new,dest,left-pole,k-sw):ways.append(((o,u,p,t),)+rest)
    return tuple(ways)
  for perm in permutations(V.replace(K[0],'')):
    state=(K[0]+''.join(perm),1,-1)
    first=transit(*state,anchor,K,d,missing)
    for route in suffix(*first,digits,left0,switches):
      assert transit(*route[-1],K,d,missing)==(state[0][::-1],1,1)
      yield ((state+(anchor,)),)+route
  choices.cache_clear();suffix.cache_clear()
def pass2(h,w,d):
  for i in V:
    if w[i]!=2 or i==d:continue
    test=[(o,u,p,t[0]) for o,u,p,t in h if t in ('R'+i,'S'+i)]
    if test:
      assert len(test)==2
      if not any(c=='S' and u>0 and (p>0)==(i==o[-1]) for o,u,p,c in test):return False
  return True
def ways(l):
  opts,w,count=run(l)
  possibilities=defaultdict(list)
  for k,d,bag,plan in opts:possibilities[k,d,bag].append(plan)
  total=0; passed=[]
  for (k,d,bag),plans in possibilities.items():
    for h in travel(k,d,bag,not w['1']):
      total+=len(plans)
      if pass2(h,w,d):passed.extend((h,plan,w) for plan in plans)
  return passed,count,len(opts),total
from math import prod
@cache
def ratio(u,tri):
  b=1;c=-b-u
  I=-9*u*b*c+2*c**3
  f=[0,0,0,1,1/u if tri else 0]
  z=[3*u*a+c for a in f];z.append(-sum(z))
  psi=10*sum(t**3 for t in z)+33*I
  return Fr(I,psi)
def analyze(h,full,w,lev):
  # c^2/u' and 1/p sign test
  R=any(t[0]=='R' for t in full)
  assert R or sum(t[0] in 'SZ' and u>0 for o,u,p,t in h)!=sum(t[0] in 'SZ' for t in full)
  tri=None
  assert not any(t[0] in 'FJ' for t in full)
  # Sum known parts of residues
  rem={i:Fr(15) for i in V}
  for t in full:
    c=t[0]; s=t[1:]
    if c=='Z':continue
    if c=='T':
      assert w['1']==0 and '1' not in s
      for i in s:rem[i]-=1
      tri=s
    elif c in 'LU':
      k=1+(c=='U')
      for i in V:
        rem[i]-= k if i in s[:2] else 1 if i in s[2:] else -Fr(k,k+1)
    elif c in o2:
      k,l=o2[c]
      for i in V:rem[i]-= k if i in s else l
    else:
      assert c in 'SWR'
      for i in V:rem[i]-=(1+(c=='W'))*(1-2*(i==s))
  if tri:
    x=rem['1']+1; assert x<-2
    j,=set(V)-set(tri)-{'1'}
    rem[j]-=1/x-1
  D=sum(t[0]=='D' for t in full)
  den=[i for i,(_,_,_,t) in enumerate(h) if t[0]=='D']
  assert (D-len(den))%2==0
  vals=[]
  for i,(o,u,p,t) in enumerate(h):
    c=t[0]
    sgn=0
    if c=='S' and w[t[1]]==1:
      sgn=ratio(rem[t[1]],False)-lev
      assert rem[t[1]]<-1
    elif c=='T':sgn=ratio(x,True)-lev
    elif c=='L':sgn= -lev
    elif c=='Z' and not R and u<0 and h[i-1][3]!='Z' and h[(i+1)%len(h)][3]!='Z' and lev<-Fr(1,27):sgn=1
    elif c=='D':sgn=p*(1 if o[4] in t else -1)
    if sgn:
      vals.append(sgn*prod(2*i-1-2*k for k in den)>0)
  return sum(a!=b for a,b in zip(vals,vals[1:]+[vals[0]^(D%2)]))-D

if __name__=='__main__':
  with (root / 'results/excluded187.tsv').open(encoding='ascii') as f:
    data=list(csv.DictReader(f,delimiter='\t'))
  assert [int(l['row15']) for l in data]==[7,8,11,14,15,20,21,25]
  expected=(root / 'results/boundary187.log').read_text().splitlines()[1:9]
  print("Row allocations real walks pass D+2 D+4 second-level-D+2")
  tot=Counter()
  for l,line in zip(data,expected,strict=True):
    i=int(l['row15'])
    passed,count,nreal,total=ways(l)
    lev=Fr(-72 if i==14 else -63,1000)
    cnt=Counter(analyze(*p,lev) for p in passed)
    assert set(cnt)<={0,2,4}
    for p in passed:
      if analyze(*p,lev)==0:
        assert i==25 and analyze(*p,Fr(-58,1000))==2
    assert list(map(int,line.split()[2:]))==[count,nreal,total,len(passed),0,cnt[2]+cnt[4],cnt[0]]
    print(i,count,nreal,total,len(passed),cnt[2],cnt[4],cnt[0],flush=True)
    tot.update(cnt)
  assert tot=={2:484,4:210,0:4}
  print("Exclusions by first-level excess 2 and 4:",tot[2],tot[4])
  print("Second-level exclusions by excess 2:",tot[0])
