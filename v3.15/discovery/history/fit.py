from basics import *
for k in [62,61]:
 data=json.loads((D/('project%d.json'%k)).read_text())
 v=[set(c) for c,_,_ in data]
 print('eligible pairs among minimal supports',k,len(v))
 for i,j in combinations(range(len(v)),2):
    if not any(q&v[i] and q&v[j] for q in F):
        print('allowed',i,j,v[i],v[j], 'optional',[[c for c in U-BASE if not any(c in q and q&v[t] for q in F)] for t in (j,i)])
