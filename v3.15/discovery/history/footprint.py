from solve import *
import time
def prime(r,opts,name,cut=500):
 t=time.monotonic();x=Eq(r,opts)
 k=0;res=[]
 while True:
    z=x.solve()
    if z is None:break
    for c in sorted(z):
        if c not in z:continue
        y=x.solve(opts-z|{c})
        if y is not None:z=y
    assert x.solve(opts-z)==z
    labels=x.labels(); v=violations(labels,CELLS,6)
    assert opts&set(v)==z
    res.append([sorted(z),labels,v])
    x.s.add_clause([x.g[c] for c in sorted(z)])
    k+=1
    if k<30 or k%100==0: print(name,k,sorted(z),round(time.monotonic()-t,3),flush=True)
    if k%100==0:(D/(name+'.json')).write_text(json.dumps(res))
    if k==cut:break
 print('finish',name,k,round(time.monotonic()-t,3),flush=True)
 (D/(name+'.json')).write_text(json.dumps(res))
 return res
if __name__=='__main__':
 for k in [62,61]:
    constraints=(BASE-{k})|{k-28}
    prime(constraints,U-BASE,'project'+str(k))
