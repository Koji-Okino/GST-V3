import resource
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,27_500_000_000))
import json,time,itertools
from pathlib import Path
from pysat.solvers import Solver
D=json.load(open('release/upstream/classification.json')); cells=D['cells'];N=45;K=6
clauses=[];nextvar=N*K
def x(v,h):return 1+v*K+h
xor={}
for u,v in itertools.combinations(range(N),2):
 for h in range(K):
  nextvar+=1;z=nextvar;a=x(u,h);b=x(v,h);xor[u,v,h]=z
  clauses += [[-a,-b,-z],[a,b,-z],[a,-b,z],[-a,b,z]]
selectors=[]
for C in cells:
 nextvar+=1;sel=nextvar;selectors.append(sel)
 for u,v in itertools.combinations(C['vertices'],2):clauses.append([-sel]+[xor[u,v,h] for h in range(C['lower_bits'])])
# Each prefix block's least vertex has next bit zero: any label-one vertex
# must have a lower vertex with the same previous prefix. Auxiliary eq-prefix.
for h in range(K):
 for v in range(N):
  support=[]
  for u in range(v):
   if h==0:continue
   nextvar+=1;e=nextvar;support.append(e)
   for j in range(h):clauses.append([-e,-xor[u,v,j]])
   clauses.append([e]+[xor[u,v,j] for j in range(h)])
  if h==0:
   if v==0:clauses.append([-x(v,h)])
  else:clauses.append([-x(v,h)]+support)

mandatory=[i for i,c in enumerate(cells) if c["six_status"]=="possible" or c["name"]=="T_8,0"]
