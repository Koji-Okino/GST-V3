from opts import *
from math import prod
def mk():
 G={}
 for k in [11,12,13,79,96]:
    L=sets('slot'+str(k))
    G['s'+str(k)]=[(bits(a),bits(b)) for a,b in combinations(L,2) if a&b=={k}]
 for k in ['61a','61b','61c','62a','62b','62c']:G['s'+k]=[(bits(a),) for a in sets('slot'+k)]
 for i in range(23):
    L=sets('B'+str(i))
    G['p'+str(i)]=[(bits(v),) for v in L] if i not in H else [(bits(a),bits(b)) for a,b in combinations(L,2) if a&b<=H[i]]
 for i,g in enumerate(TRIPLES):
    vs=sorted({bits(v) for t in g for v in sets('B'+str(t))})
    G['t'+str(i)]=[(a,b)for a,b in combinations(vs,2) if all(not (bits(probes()[j])&a and bits(probes()[j])&b) for j in g)]
 return G
if __name__=='__main__':
 G=mk()
 print('all',prod(map(len,G.values())))
 S=set()
 for key,opts in G.items():
    vals={v for o in opts for v in o};print(key,len(opts),len(vals),len(S&vals))
    S|=vals
 print('different',len(S),sum(len(o[0]) for o in G.values()))
 print('missing N',[i for i in range(21,66) if n[i] not in S])
