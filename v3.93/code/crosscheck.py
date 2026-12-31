"""Second enumeration of branch events by ranked offsets. All 16 triangle words."""
from itertools import combinations,product, permutations
from collections import Counter
from rebuild import ROOT
import five as f
if not __debug__: raise RuntimeError('Enable assertions')
import triangle16 as t
sp=dict(zip('ABCDEFGHIJKLMNO',list(map(str,range(1,6)))+[''.join(x) for x in combinations('12345',2)]))
def gaps(e,s,p):
 a,b=e
 deg=9-sum(int(d) for k,d in zip(sp.values(),p) if (a in k)==(b in k))
 reps=[]
 v=1
 for i,c in enumerate(s):
  L=sp[c.upper()]
  z=(int(a in L)-int(b in L))*(1 if c.isupper() else -1)
  if z: reps.append((i,z*v))
  else: v=-v
 reps.append((reps[0][0]+len(s),reps[0][1]*(-1)**deg))
 arcs=[tuple(i%len(s) for i in range(l,r)) for (l,u),(r,v) in zip(reps,reps[1:]) if u!=v]
 return deg,arcs
def place(word,ranges,events):
 # independently generate all linear extensions with points indexed by a small rational perturbation.
 for ix in product(*ranges):
  for ranks in permutations(range(1,len(ranges)+1)):
   L=[(4*i,events[ch.upper()]) for i,ch in enumerate(word) if ch.upper() in events]
   yield ''.join(y for x,y in sorted(L+[(4*j+i,str(k)) for k,(j,i) in enumerate(zip(ix,ranks))]))
def calc0(w,p,e):
 if 'F' in w.upper() or 'M' in w.upper(): return set()
 r=[gaps(u,w,p) for u in ('13','24',e)]
 if len(r[0][1])!=1 or len(r[1][1])!=1: return set()
 if not r[2][1]: return set()
 lists=set()
 for z in place(w,[u[1][0] for u in r],{'G':'Q','K':'Q','H':'T','J':'T'}):
  k=z.index('2');z=z[k:]+z[:k]
  a,b=sorted((z.index('0'),z.index('1')))
  if 'T' in z[a:b]: continue
  n=z[a:]+z[:a]
  n=n.replace('2','c').replace('0','b').replace('1','b')
  lists.add(n)
  m=z[b:]+z[:a]
  if any(m[:i].count('Q')%2 != m[:m.index('2')].count('Q')%2 for i,ch in enumerate(m) if ch=='T'): return set()
 return lists
rows=[x.strip().split() for x in (ROOT/'data/survivors.txt').read_text(encoding='ascii').splitlines()]
stats=Counter()
for k,(p,w) in enumerate(rows,1):
 if p=='110002112121223':
  z=f.witness(p,w)
  if z:
   e='23' if z[0]==1 else '14'
   L=calc0(w,p,e)
   assert L==set(z[2]), (w,L,z)
   stats[e]+=1;stats[e+'lists']+=len(L)
assert stats=={"23":60,"23lists":636,"14":12,"14lists":54}
print("Five-zero event sets matched:",sorted(stats.items()))
stats=Counter()
for p,w in rows:
 if p!=t.PROFILE: continue
 deg=dict(zip(sp.values(),map(int,p)))
 windows={e:gaps(e,w,p)[1] for e in t.CROSS}
 for i,j in combinations('123',2):
  P=(i+'4',j+'5');Q=(i+'5',j+'4')
  alpha=sum(map(lambda e:len(windows[e]),P))
  beta=sum(map(lambda e:len(windows[e]),Q))
  assert (alpha,beta) in [(2,0),(1,1)]
  m=sum(deg[e] for e in P)
  events={ch:'P' if k in P else 'Q' if k in Q else 'T' for ch,k in sp.items() if k in (*P,*Q,i+j)}
  counts=set()
  for z in place(w,[g for e in P+Q for g in windows[e]],events):
   z=z[z.index('T'):]+z[:z.index('T')]
   seq=z[min(z.index('0'),z.index('1')):max(z.index('0'),z.index('1'))+1]
   # Track from incoming axis to each successive axis. +x = 0, +y = 2, -x = 4, -y = 6
   seq=''.join(ch if not ch.isdigit() else 'a' if int(ch)<alpha else 'b' for ch in seq)
   x=1;y=1 if seq[0]=='a' else -1
   a=2 if seq[0]=='a' else 0
   start=a
   for ch in seq[1:]:
    # angle of quadrant midpoint before reaching each axis
    q={(1,1):1,(1,-1):7,(-1,1):3,(-1,-1):5}[x,y]
    q=a+(q-a+4)%8-4
    axis=(0 if x==1 else 4) if ch in 'Qb' else (2 if y==1 else 6)
    a=q+(axis-q+4)%8-4
    if ch=='P': x=-x
    if ch=='Q': y=-y
   assert (4*m+2*alpha+abs(a-start))%4==0
   K=(4*m+2*alpha+abs(a-start))//4
   assert K<=5
   counts.add(K)
  stats[i+j,tuple(sorted(counts))]+=1
 # Compute phases at target marks directly from ratio of boundary values using roots to the right.
 res=['14','25','35']
 for y in product(*(windows[e][0] for e in res)):
  def arg(a,ch):
   j=w.upper().index(ch)
   v=0
   for b,d in [('4',1),('5',-1)]:
    e=a+b
    v+=d*(2*sum(sp[x.upper()]==e for x in w[j+1:])+sum(v>=j for u,v in zip(res,y) if u==e))
   return v
  v=sum(arg(i,c)-arg(j,c) for i,j,c in [('1','2','F'),('2','3','J'),('3','1','G')])
  assert v%4==0
  stats['comb']+=1
assert stats=={"comb":1000,("12",(4,)):16,("13",(4,)):16,("23",(5,)):16}
print("Branch maxima for 16 words: 12 and 13 give 4, 23 gives 5.")
print("All 1000 simultaneous placements have phase zero modulo four.")
