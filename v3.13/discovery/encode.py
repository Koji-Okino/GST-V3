"""Disjunction of the surviving families for SAT discovery."""
from pathlib import Path
import json,itertools
ROOT=Path(__file__).resolve().parents[1]
def read(path): return json.loads((ROOT/path).read_text())
D=read('upstream/classification.json')['cells']
def setup(C,extra):
 T=list(itertools.combinations(range(45),3))
 pairs=list(itertools.combinations(range(45),2))
 limit=dict.fromkeys(pairs,6)
 for c in sorted(C):
  k=D[c]['lower_bits']
  for p in itertools.combinations(D[c]['vertices'],2):limit[p]=min(k,limit[p])
 eq={};cnf=[]
 for h in range(1,7):
  for p in pairs:
   if limit[p]>h:
    eq[h,p]=len(eq)+1
    if h>1:cnf.append([-eq[h,p],eq[h-1,p]])
  for a,b,c in T:
   uv=[(a,b),(a,c),(b,c)]
   if any(limit[p]<h for p in uv):continue
   y=[eq[h,p] for p in uv if limit[p]>h]
   cnf.append(([-eq[h-1,p] for p in uv[:2]] if h>1 else [])+y)
   if len(y)==3:
    for j in range(3):cnf.append([y[j],-y[(j+1)%3],-y[(j+2)%3]])
   elif len(y)==2:cnf.append([-v for v in y])
 sels={i:len(eq)+1+idx for idx,i in enumerate(sorted(extra))}
 for c,s in sels.items():
  for p in itertools.combinations(D[c]['vertices'],2):
   h=D[c]['lower_bits']
   if h<limit[p]:cnf.append([-s,-eq[h,p]])
 return eq,sels,cnf

def encode():
 P=[set(a) for a in read("evidence/extensions.json")]
 I=set(read('upstream/mandatory.json')['ids'])
 C=I|set.intersection(*P)
 eq,sels,cnf=setup(C,set.union(*P)-C)
 offset=len(eq)+len(sels)
 choices=list(range(offset+1,offset+1+len(P)))
 cnf.append(choices)
 for v,a in zip(choices,P):
  for i in sorted(a-C): cnf.append([-v,sels[i]])
 return choices[-1],cnf
