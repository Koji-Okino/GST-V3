import limit
from copy import deepcopy
from check124 import check,root,Counter,json
trees=json.loads((root/'data/trees124.json').read_text())
i,t=next((i,t) for i,t in trees if len(t)==3)
def leaf(q):
 while len(q)==3:q=q[1]
 return q[0]
for how in range(7):
 q=deepcopy(t);v=leaf(q)
 if how==0:q.pop()
 if how==1:q[0]=-1
 if how==2:v[0][1]+=1
 if how==3:v[0][1]*=-1
 if how==4:v.clear()
 if how==5:v.append(v[0])
 if how==6:v.pop(0)
 try:check(i,q,Counter())
 except AssertionError:continue
 raise RuntimeError(how)
check(i,t,Counter())
print('Rejected seven tree mutations. Original tree passed.')
