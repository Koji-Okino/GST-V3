import sys,os
from pathlib import Path
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parents[1]/'previous'))
from model import *
from verify_counts import bits,positions,reduce_edges
from functools import lru_cache,cache
O=records(True);N=records()
R=set(range(72))-DROP
A=set(map(bits,F))
def show(w):return list(positions(w))
def V(t):return [bits(v) for _,_,v in t]
o=V(O);n=V(N)
def cat(t):
 return [i for i,e in enumerate(t) if e&bits(BASE)==0]
if __name__=='__main__':
 for q in [o,n]:
    print('base',cat(q))
    for i in sorted(J):print(i,[j for j,v in enumerate(q) if v>>i&1])
    print([(k,[j for j,x in enumerate(q) if not x&bits(Q)]) for k,Q in enumerate(probes())])
