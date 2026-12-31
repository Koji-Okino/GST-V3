from alternative import *
from cuts import base,cuts,stronger,fine,orders,groups,root
from math import comb
def lin(args):
 out=Counter()
 for r,c in args:
  for k,v in r.items():out[k]+=v*c
 return {k:v for k,v in out.items() if v}
def audit(i,t):
 _,w,d=orders[i]
 S,E=restore(w,d);H=[]
 T=list(triples(w,d))
 assert T==list(groups(w,d))
 for x,y,z in T:
  for a in (y,z):S.append(lin([(x,1),(a,-1)]))
  for a,b in [(1,1),(1,2),(2,1),(1,3),(3,1)]:
   m=a+b;u=m**m;v=a**a*b**b;row={}
   for p in (2,3):
    k=0
    while u%p==0:k-=1;u//=p
    while v%p==0:k+=1;v//=p
    row[str(p)]=k
   assert u==v==1
   H.append(lin([(x,m),(y,-a),(z,-b),(row,1)]))
 S.extend([{'2':485,'3':-306},{'3':665,'2':-1054}])
 assert (S,E,H)==base(w,d)
 N=len(T)
 for a in 'FHIJLNO':
  if a in w.upper():continue
  for q in combinations(range(len(w)),3):
   B=[{(a,j):1,tuple(x for x in q if x!=j):2} for j in q]
   for k in range(3):T.append([B[k]]+[b for j,b in enumerate(B) if j!=k])
 M=len(T)
 def walk(node,R):
  if len(node)==1:
   terms=[(R[j],k) for j,k in node[0]]
   assert not lin(terms) and any(j<len(S) and k>0 for j,k in node[0])
   assert all(k>0 or len(S)<=j<len(S)+len(E) for j,k in node[0])
   return 1
  j=node[0]
  if j<M:q=j;a=b=1
  elif j<5*M:
   q,r=divmod(j-M,4);a,b=[(1,2),(2,1),(1,3),(3,1)][r]
  else:
   q,r=divmod(j-5*M,10);a,b=[(1,7),(7,1),(1,15),(15,1),(1,63),(63,1),(1,255),(255,1),(3,5),(5,3)][r]
  m=1 if q<N else 2
  x,y,z=T[q]
  count=0
  for v,k,child in zip((y,z),(a,b),node[1:]):
   if j<5*M:
    f=1
    c={'2':m*((a+b)//2*(a+b!=3)-int(k==2)),'3':m*(int(a+b==3)-int(k==3))}
   else:
    f=256;u=(a+b)**256;r=k**256;power=0
    while r<u:r*=2;power+=1
    c={'2':m*power}
   count+=walk(child,R+[lin([(v,f),(x,-f),(c,1)])])
  return count
 return walk(t,S+E+H)
if __name__=='__main__':
 print('Alternative reconstruction, leaves',sum(audit(i,t) for i,t in json.loads((root/'data/trees124.json').read_text())))
