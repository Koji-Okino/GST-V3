"""Reconstruct the finite cell family directly from row/triangle formulas."""
from collections import defaultdict

def family():
 states=[(None,a,b) for a in range(9) for b in range(a,9)]
 ids={s:i for i,s in enumerate(states)};names={}
 for b in range(9):
  for c in range(b+1):
   for d in range(min(c,4)+1):
    C=frozenset(ids[None,a,b] for a in range(d,c+1))
    if len(C)>1:names[C]=f'R_{b},{c},{d}'
 for c in range(9):
  for d in range(min(c,4)+1):
   C=frozenset(ids[None,a,b] for b in range(d,c+1) for a in range(d,b+1))
   if len(C)>1:names[C]=f'T_{c},{d}'
 cells=sorted(names,key=lambda C:(len(C),tuple(sorted(C))))
 return states,cells,[names[C] for C in cells]

def occurrences(states):
 all_rows=[]
 for s in (62,63):
  for t in range(s,116):
   for d in range(5):
    groups=defaultdict(set)
    for i,(_,a,b) in enumerate(states):
     if a>=d:groups[None,None if t>=76+2*a else a,None if t>=98+2*b else b].add(i)
    for final,C in groups.items():
     if len(C)>1:all_rows.append((s,t,d,final,frozenset(C)))
 return all_rows

def profile(labels,cells,bits):
 assert len(labels)==45 and len(set(labels))==45
 assert all(type(v) is int and 0<=v<1<<bits for v in labels)
 return [next(k for k in range(bits+1) if len({labels[v]%(1<<k) for v in C})==len(C)) for C in cells]

def violations(labels,cells,bits):
 return [i for i,(C,q) in enumerate(zip(cells,profile(labels,cells,bits))) if q>(len(C)-1).bit_length()]
