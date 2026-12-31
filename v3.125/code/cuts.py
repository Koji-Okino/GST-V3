from new import *
def cuts(w,d):
 for x,y,z in groups(w,d):
  yield [add((1,t),(-1,x),(1,{'2':1})) for t in (y,z)]
 for a in quadratic:
  if a in w.upper():continue
  for i,j,k in combinations(range(len(w)),3):
   g=[add((1,{(a,p):1}),(2,atom(q,r))) for p,q,r in [(i,j,k),(j,i,k),(k,i,j)]]
   for p,x in enumerate(g):
    yield [add((1,g[t]),(-1,x),(2,{'2':1})) for t in range(3) if t!=p]
def base(w,d):
 s,e,h=make(w,d)
 s.extend([{"3":-306,"2":485},{"2":-1054,"3":665}])
 return s,e,h
def stronger(w,d):
 C=list(cuts(w,d))
 ng=sum(1 for _ in groups(w,d))
 for j,c in enumerate(C):
  mult=1 if j<ng else 2
  for a,b in [(1,2),(2,1),(1,3),(3,1)]:
   def lg(x):
    return {} if x==1 else {'3':1} if x==3 else {'2':x//2}
   yield [add((1,t),(mult,lg(a+b)),(-mult,lg(k)),(-mult,{'2':1})) for t,k in zip(c,(a,b))]
def fine(w,d):
 # upper estimates in units of 1/256 of log 2
 C=list(cuts(w,d));ng=sum(1 for _ in groups(w,d))
 for j,c in enumerate(C):
  mult=1 if j<ng else 2
  for a,b in [(1,7),(7,1),(1,15),(15,1),(1,63),(63,1),(1,255),(255,1),(3,5),(5,3)]:
   def up(k):
    m=(((a+b)**256-1)//k**256).bit_length()
    assert (a+b)**256<=k**256<<m
    return m
   yield [add((256,t),(mult*(up(k)-256),{'2':1})) for t,k in zip(c,(a,b))]
