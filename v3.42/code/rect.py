from grid import grid
from pathlib import Path
from math import comb
from collections import Counter
import sys,csv,io
if not __debug__:raise RuntimeError("Enable assertions")
root=Path(__file__).resolve().parents[1]/'results'
def table(name,rows):
 s=io.StringIO();csv.writer(s,lineterminator='\n').writerows(rows)
 f=root/name
 if sys.argv[1:]==['--write']:f.write_bytes(s.getvalue().encode())
 else:assert f.read_bytes()==s.getvalue().encode()
def paths(a,b,r=1,c=1):
 p=(r*b+c*a-r*c,)
 if r==a and c==b:yield ()
 if r<a:
  for q in paths(a,b,r+1,c):yield (p[0]+b-c,)*c+q
 if c<b:
  for q in paths(a,b,r,c+1):yield (p[0]+a-r,)*r+q
def le(x,y):return all(i<=j for i,j in zip(x,y))
def front(a,b):
 L=set((a+b-1,)+q for q in paths(a,b))
 return {x for x in L if not any(y!=x and le(y,x) for y in L)}
def switch(b,t):
 return tuple(b+2*j if j<=t else min(3*b,2*b+max(t,(j+1)//2)) for j in range(1,3*b+1))
def d(w):return tuple(i-j for j,i in enumerate(i for i,v in enumerate(w) if v=='U'))
def candidates(m,x=()):
 if len(x)==len(m):yield x;return
 for r in range(max(m[len(x)],x[-1] if x else 0),len(m)+1):yield from candidates(m,x+(r,))
def word(x):return ''.join('D'*(j-i)+'U' for i,j in zip((0,)+x,x))
def accepts(a,b,x):
 marked={(1,1)} if x[0]>=a+b-1 else set()
 for r in range(1,a+1):
  for c in range(1,b+1):
   if (r,c) in marked:
    for u,v in ((r+1,c),(r,c+1)):
     if u<=a and v<=b and x[r*c]>=u*b+v*a-u*v:marked.add((u,v))
 return (a,b) in marked
def main():
 for b in range(4,21):
  assert front(3,b)=={switch(b,t) for t in range(2,b-1)}
 for a,b in [(1,5),(2,5),(3,3),(3,4),(3,5),(3,6),(4,4)]:
  G=grid(a,b); F=front(a,b); m=tuple(map(min,zip(*F)))
  S=set(candidates(m))
  assert {d(w) for w in G}=={x for x in S if any(le(p,x) for p in F)}
  assert {d(w) for w in G}=={x for x in S if accepts(a,b,x)}
  print(a,b,len(F),len(S),len(G),len(S)-len(G))
  if (a,b)==(3,5):report(G,F,m,S)
def report(G,F,m,S):
 assert F=={switch(5,2),switch(5,3)}
 assert m==(7,9,11,12,13,13,14,14)+(15,)*7
 assert len(S)==1590 and len(G)==1446
 counts=Counter();rows=[['steps','d3','d4','class','routes']]
 for x in sorted(S):
  w=word(x);p=x[2]==11;q=x[3]==12
  assert (w not in G)==(p and q)
  cls='excluded' if p and q else 't3' if p else 't2' if q else 'both'
  counts[cls]+=1;rows.append([w,x[2],x[3],cls,G.get(w,0)])
 assert counts==dict(excluded=144,t3=216,t2=216,both=1014)
 table('candidates.csv',rows)
 edges=[(v,G[w[:i]+'DU'+w[i+2:]]) for w,v in G.items() for i in range(29) if w[i:i+2]=='UD']
 assert all(u<=v for u,v in edges) and (len(edges),sum(u==v for u,v in edges))==(4954,72)
 assert min(G.values())==6272 and {d(w) for w in G if G[w]==6272}==F
 assert len(set(G.values()))==701 and sum(G.values())==5595404765670720
 print(counts,'routes',sum(G.values()),'distinct multiplicities',len(set(G.values())))
 print('minimum',min(G.values()),'edges',len(edges),'ties',sum(u==v for u,v in edges))
if __name__=='__main__':main()
