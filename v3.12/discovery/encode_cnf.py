import itertools

def encode(states,cells,ids):
 n=len(states);bits=6;nv=n*bits;cnf=[];diff={}
 def x(v,h):return 1+v*bits+h
 for u,v in itertools.combinations(range(n),2):
  for h in range(bits):
   nv+=1;z=nv;a=x(u,h);b=x(v,h);diff[u,v,h]=z
   cnf += [[-a,-b,-z],[a,b,-z],[a,-b,z],[-a,b,z]]
 for i in sorted(ids):
  C=cells[i]
  for u,v in itertools.combinations(C['vertices'],2):cnf.append([diff[u,v,h] for h in range(C['lower_bits'])])
 cnf.append([-x(0,0)])
 for h in range(1,bits):
  for v in range(n):
   support=[]
   for u in range(v):
    nv+=1;e=nv;support.append(e)
    cnf.extend([[-e,-diff[u,v,j]] for j in range(h)])
    cnf.append([e]+[diff[u,v,j] for j in range(h)])
   cnf.append([-x(v,h)]+support)
 return nv,cnf
