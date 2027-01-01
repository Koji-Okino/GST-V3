from basics import *
from verify_counts import minima
import time
def scan(keep):
 t=time.monotonic()
 k,z,nd=minima([O[i][2] for i in sorted(keep) if i>=21])
 used=set()
 L=[]
 for r in z:
    a=set(r)|I
    if bits(a) in A:continue
    L.append(r)
    if k<17:
       used|={i for i in ALL if bits(a|{i}) not in A}
    else:used|=a
 rem=ALL-used
 print('drop',sorted(R-keep),'add',sorted(keep-R),'k',k,len(z),nd,len(L),len(rem),'required',sorted(used-BASE),'eligible', [i for i in range(63,66) if not n[i]&bits(used)], round(time.monotonic()-t,3), flush=True)
 return rem,L
if __name__=='__main__':
 for s in [(23,67),(23,66),(66,67)]:
    q=R-set(s)
    scan(q)
    if s==(23,67):
      print('with 65',minima([O[i][2] for i in sorted(q) if i>=21]+[N[65][2]])[0])
