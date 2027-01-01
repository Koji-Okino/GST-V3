from solve import *
import time
T=(U-{62,3,16,18,101,110})|{34}
def run():
 t=time.monotonic()
 x=Eq(T,ALL-T)
 print(len(T),len(x.eq),len(x.clauses),flush=True)
 r=[];i=0
 while True:
    z=x.solve()
    if z is None:break
    for c in sorted(z):
        if c not in z:continue
        y=x.solve(ALL-z|{c})
        if y:z=y
    assert 62 in z
    u=x.solve(ALL-z)
    assert u==z
    labels=x.labels();assert sorted(z)==violations(labels,CELLS,6)
    r.append((sorted(z),labels))
    x.s.add_clause([x.g[c] for c in sorted(z)])
    i+=1
    if i<=20 or i%100==0:print(i,len(z),sorted(z),round(time.monotonic()-t,4),flush=True)
    if i%100==0:(D/'prime.json').write_text(json.dumps(r))
 print('total',i,time.monotonic()-t,flush=True)
 (D/'prime.json').write_text(json.dumps(r))
if __name__=='__main__':run()
