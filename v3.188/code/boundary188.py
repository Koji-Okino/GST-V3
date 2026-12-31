"""Sign tests of the ten label differential differences for degree 15 at gap six.
Allocations and traversals adapted from v3.187 levelcheck187.py.
The triangle options include the distinguished outsider for each T separately.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
root=Path(__file__).resolve().parents[1]
from itertools import product, combinations, permutations
from collections import Counter
from hashlib import sha256
import argparse
from functools import cache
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
  # Enumerate zero to two triangle events, labelling each T by its
  # distinguished outsider and then the three labels in the close block.
  from itertools import combinations_with_replacement
  events=[]
  for t in triples:
    if all(e[''.join(a)] for a in combinations(t,2)):
      for a in V:
        if a in t:continue
        events.append('T'+a+t)
        if w[a]:events.append('F'+a+t)
        if w[a]==2:events.append('J'+a+t)
  for size in range(3):
   for group in combinations_with_replacement(events,size):
    if any(w[a]==0 and not any(t[0]=='T' and t[1]==a for t in group) for a in V):
      continue
    we=w.copy();ee=e.copy()
    for t in group:
      for edge in combinations(t[2:],2):ee[''.join(edge)]-=1
      if t[0] in 'FJ':we[t[1]]-=1+(t[0]=='J')
    if min(ee.values())<0 or min(we.values())<0:continue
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
      credit=1+len(group)+len(more)
      pools=[[ (ls,price) for ls,left,price in counts(we[a],ee[a],a) if not left] for a in edges]
      for a in V:
        pool=[((we[a]-r)*('S'+a,)+r*('R'+a,),r) for r in range(we[a]+1)]
        if we[a]==2:pool.append((('W'+a,),0))
        pools.append(pool)
      # Prune the Cartesian product if the remaining zero count is negative.
      def complete(i,credit,marks):
        if i==len(pools):
          yield group+more+marks+('Z',)*credit
          return
        for events,fee in pools[i]:
          if fee<=credit:yield from complete(i+1,credit-fee,marks+events)
      yield from complete(0,credit,())
N="BCDXYLU"; M="SZTJ"
def expand(w,plan):
  bag=Counter(plan)
  hall=sum(n for ev,n in bag.items() if ev[0] in M)
  nmin=sum(n%2 for ev,n in bag.items() if ev[0] in N)
  if nmin>hall:return
  d=''.join(sorted(t[1] for t in plan if t[0] in 'TFJ'))
  noR=all(t[0]!='R' for t in plan)
  if any(w[a] and a not in d and w[a]==bag['R'+a] for a in V):return
  K=''.join(a for a in V if a not in d and w[a]==1)
  assert K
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
from collections import defaultdict
@cache
def transit(o,u,p,t,K,missing):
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
    d,a=a[0],a[1:]
    if d not in (start,end):return
    if d in missing and (u<0 or p!=(1 if d==end else -1)):return
    off=1 if u>0 else 2*int(d==start)
    if set(a)!=set(o[off:off+3]):return
    q[off:off+3]=reversed(q[off:off+3])
  else:assert c=='Z'
  return ''.join(q), -u if c in M+N else u,-p if c in 'SRBXYUTJ' else p
def travel(K,bag,missing):
  anchor='S'+K[0]
  arrivals=Counter(bag)
  assert arrivals.pop(anchor)==1
  keys=tuple(arrivals)
  digits=tuple(arrivals.values())
  left0=sum((t[0] in N)*n for t,n in arrivals.items())
  switches=sum((t[0] in M)*n for t,n in arrivals.items())+left0
  @cache
  def choices(o,u,p):
    return tuple((ix,t,successor,t[0] in N,t[0] in N+M) for ix,t in enumerate(keys) if (successor:=transit(o,u,p,t,K,missing)))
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
    first=transit(*state,anchor,K,missing)
    for route in suffix(*first,digits,left0,switches):
      if transit(*route[-1],K,missing)!=(state[0][::-1],1,1):continue
      yield ((state+(anchor,)),)+route
  choices.cache_clear();suffix.cache_clear()
def pass2(h,w,d):
  for i in V:
    if w[i]!=2 or i in d:continue
    test=[(o,u,p,t[0]) for o,u,p,t in h if t in ('R'+i,'S'+i)]
    if test:
      assert len(test)==2
      if not any(c=='S' and u>0 and (p>0)==(i==o[-1]) for o,u,p,c in test):return False
  return True

@cache
def orders(t,edge):
  # Return allowed pole order and forced vanishing order.
  c=t[0]
  a=t[2:] if c in 'TFJ' else t[1:]
  k=len(set(edge)&set(a))
  if c in 'SRW':return (k*(1+(c=='W')),0)
  if c in 'FJ':
    if t[1] in edge:return (2+(c=='J'),0)
    return (int(k==1),0)
  if c=='T':return (int(k<2),0)
  if c in o2:
    pair,triple=o2[c]
    if k==1:return (int(pair!=triple),0)
    return (0,(pair if k==2 else triple)-1)
  if c in 'LU':
    if set(edge)==set(t[1:3]):return (0,int(c=='U'))
    if set(edge)==set(t[3:]):return (0,0)
    return (int(k==1 or c=='U'),0)
  assert c=='Z'
  return (0,0)

@cache
def incoming(o,u,p,t,edge):
  # Zero means leave this sample out.
  i,j=edge
  si=-1 if o.index(i)<o.index(j) else 1
  c=t[0]
  a=t[2:] if c in 'TFJ' else t[1:]
  k=len(set(edge)&set(a))
  if c in o2:
    if k==1:return (0 if c in 'BC' else -1 if i in t else 1)
    return si*(1 if min(o.index(i),o.index(j))<2 else -1)
  if c in 'LU':
    if set(edge) in (set(t[1:3]),set(t[3:])):return si*(1 if i in o[:2] else -1)
    def amt(v):return 0 if v not in t else 1+int(c=='U' and v in t[1:3])
    return (amt(i)<amt(j))-(amt(i)>amt(j))
  if c in 'SR':
    if k==1:
      if u==-1 and c=='S':return 0
      return (1 if i in t else -1)
    return -si*p
  if c in 'WFJ':
    eps=1 if o[-1]==t[1] else -1
    return si*eps*u*(1 if t[1] in edge else -1)
  if c=='T':
    w=t[1]
    if k==2:
      eps=1 if o[-1]==w else -1
      return -si*eps*u
    if k==0:return (1 if i==w else -1)*u
    if w in edge and u==-1:return 0
    return (1 if i not in a else -1)
  assert c=='Z'
  return 0

def fail(h,full):
  for edge in edges:
    deg=sum(a-b for a,b in (orders(t,edge) for t in full))-2
    shift=1
    signs=[]
    for o,u,p,t in h:
      bit=incoming(o,u,p,t,edge)
      if bit:signs.append(bit*shift)
      if sum(orders(t,edge))%2:shift*=-1
    assert signs and shift==(-1)**deg
    if sum(a!=b for a,b in zip(signs,signs[1:]+[shift*signs[0]]))>deg:return edge
  return ''

def analyze(index,l):
  w=dict(zip(list(V)+edges,map(int,l['profile'])))
  e={a:15-sum(v for b,v in w.items() if len(set(a)&set(b))!=1) for a in edges}
  assert list(e.values())==[int(x) for x in l['edges'].split(',')]
  assert sum(e.values())==8 and all(0<=w[a]<=2 for a in V)
  allocations=real=walks=strong=residues=0
  cases=defaultdict(list)
  for plan in covers(w,e):
    allocations+=1
    for k,d,bag in expand(w,plan):
      cases[k,d,bag].append(plan)
      real+=1
  sign=product_residue=level=0
  for (K,d,bag),plans in cases.items():
    missing=''.join(a for a in V if not w[a] and d.count(a)==1)
    for h in travel(K,bag,missing):
      walks+=len(plans)
      if not pass2(h,w,d):continue
      strong+=len(plans)
      nplus=sum(t[0] in 'SZ' and u>0 for o,u,p,t in h)
      for plan in plans:
        if not any(t[0]=='R' for t in plan) and nplus==sum(t[0] in 'SZ' for t in plan):
          residues+=1
        elif fail(h,plan):
          sign+=1
        elif index==6:
          check_product(h,plan)
          product_residue+=1
        else:
          assert index==18
          check_level(h,plan)
          level+=1
  assert strong==residues+sign+product_residue+level
  transit.cache_clear()
  incoming.cache_clear()
  return allocations,real,walks,strong,residues,sign,product_residue,level

def check_product(h,plan):
  # Both unmarked triples are nonreal. Their normalized parameters are
  # conjugates. All other poles of r*omega_24 are S2 and S4.
  assert sorted(t for t in plan if t[0]=='T')==['T1345']*2
  assert not any(t[0]=='T' for o,u,p,t in h)
  assert sorted(t for t in plan if t[0] not in 'TBCSRWZ') in (['X24'],['D24']*2)
  assert sorted(t for t in plan if t[0] in 'SRW' and t[1]!='5')==['S2','S3','S4']
  assert sum(1+int(t[0]=='W') for t in plan if t[0] in 'SRW' and t[1]=='5')==2

def check_identity():
  # Both sides are rational functions of h. The final expression has
  # strictly positive numerator and denominator for every real h.
  from sympy import symbols, I, Integer, cancel
  def s(p):return -(p-2)*(2*p-1)/(27*(2*p**2+15*p+42))
  def v(x):return -(x-2)*(2*x-1)/(27*(2*x+1)*(x+2))
  h=symbols('h',real=True)
  H=h**2
  x,y=-8+I*h,-8-I*h
  p=-16+16/(64+H)
  assert cancel(p-(-16-1/x-1/y))==0
  value=(p-2)*s(p)+22*s(Integer(-20))+(1/x-2)*v(x)+(1/y-2)*v(y)
  positive=200*(1224*H**4+357976*H**3+39642955*H**2+1957373160*H+36200632320)
  denominator=7317*(H+36)*(4*H+225)*(157*H**2+19704*H+618240)
  assert cancel(value-positive/denominator)==0

def check_level(h,plan):
  # The two D poles are real. Ordinary S4 and S5 give the same level.
  assert all(t[0] in 'BSDTFRZ' for t in plan)
  triangles=[t for t in plan if t[0] in 'TF']
  assert len(triangles)==2 and all('4' in t[2:] and '5' in t[2:] for t in triangles)
  poles=[t for t in plan if t[0]=='D']
  assert len(poles)==2
  for a in '45':
    assert sum(a in t for t in poles)==1
    assert plan.count('S'+a)==1
  factor=1
  signs=[]
  for o,u,p,t in h:
    if t[0]=='D':
      signs.append(factor*p*(1 if o[-1] in t else -1))
    if t[0]=='D' or t in ('S4','S5'):factor*=-1
  assert factor==1 and len(signs)==2 and signs[0]!=signs[1]

def main(folder):
  raw=(root/'data'/'gap187.tsv').read_bytes()
  assert sha256(raw).hexdigest()=='7077ff15dc80a719f9e08107890cbdb2ae826c873d993ab74c3069ab6d5a9bdc'
  header,*rows=raw.decode('ascii').splitlines()
  assert header=='n\tA\tE\tprofile\tstatus\tedges'
  assert len(rows)==422
  keep=[header]
  removed=['row15\t'+header]
  boundary=[header]
  counts=Counter()
  totals=[]
  check_identity()
  print('Row profile allocations real walks strong reciprocal signs product level')
  for row in rows:
    l=dict(zip(header.split('\t'),row.split('\t')))
    n,e=map(int,(l['n'],l['E']))
    if (n,e)==(15,8):
      assert l['A']=='5'
      i=len(removed)
      result=analyze(i,l)
      print(i,l['profile'],*result,flush=True)
      totals.append(result)
      removed.append(f'{i}\t{row}')
    else:
      counts[n,e]+=1
      keep.append(row)
      if e==8:boundary.append(row)
  assert counts=={(12,8):54,(12,10):57,(12,12):80,(15,10):165,(15,12):48}
  total=tuple(map(sum,zip(*totals)))
  assert len(removed)==19 and total==(427974,20345,201450,198978,47650,149432,216,1680)
  print('Total',*total)
  print('Remaining E=8:',len(boundary)-1,'all:',len(keep)-1)
  if folder is not None:
    folder.mkdir(parents=True,exist_ok=True)
    for name,table in [('excluded188',removed),('boundary188',boundary),('gap188',keep)]:
      (folder/(name+'.tsv')).write_bytes(('\n'.join(table)+'\n').encode('ascii'))

if __name__=='__main__':
  parser=argparse.ArgumentParser(description=__doc__)
  parser.add_argument('--out',type=Path,help='regenerate the three tables here')
  main(parser.parse_args().out)
