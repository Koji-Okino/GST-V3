"""Slope interpolation and the rational-center table."""
import limit
from jets143 import *
from concurrent.futures import ProcessPoolExecutor
from math import comb
import argparse
I='inf'
H='1/2'
D='1/3'
# Entries are (A,B,lower order of F,lower order of F*,contact bound).
# An absent contact means that the two initial forms are coprime on the torus.
cases={
(0,0,0): [(1,1,63,63,2),(1,2,66,66,2)],
(0,0,-1):[(1,1,63,63,0),(1,2,67,67,1)],
(0,0,1):[(1,1,63,63,0),(10,13,759,759,7),(3,4,231,231,3),
          (2,3,163,163,3),(3,5,254,254,4),(4,7,343,343,3),
          (1,2,88,88,1),(2,5,181,181,1),(1,3,92,92,1),(1,4,93,93,0)],
(0,I,0):[(2,1,6,6,0),(1,1,5,5,0),(1,2,7,7,0),(1,8,13,13,0)],
(0,1,0):[(1,1,2,1,0)],
(I,I,0):[(1,1,47,47,0),(1,2,60,58,1),(2,5,124,120,0),(1,4,65,60,0),(1,5,66,60,0)],
(I,H,0):[(1,1,2,3,0),(1,2,3,4,0)],
(-1,I,0):[(4,1,69,71,0),(3,1,67,69,0),(2,1,64,66,1),(1,1,48,49,0),(1,2,54,55,0),(1,3,56,57,1)],
(1,I,0):[(2,1,72,74,0),(4,3,198,201,0),(1,1,61,62,2),(3,4,190,192,0),(1,2,66,67,0)],
(I,D,0):[(1,1,3,3,1)],
(1,1,0):[(1,1,12,12,2),(1,2,13,13,0)]}
# Previous integer support bounds of v3.142. The extra weights for
# (0,0) with s=1 use v3.141 (50) in exactly that shear.
def setup():
    known={}
    for (a,b),data in CASES.items():
        if (a,b)==(0,0): continue
        u,w=[I if x is None else x for x in [a,b]]
        known[u,w,0]=[(1,1,data[3])]+[r[:3] for r in ORDERS.get((a,b),[])]
    known[0,0,0]=[(1,1,63),(1,2,66)]
    known[0,0,-1]=[(1,1,63),(1,2,67)]
    known[0,0,1]=[(1,1,63),(4,7,343),(10,13,759)]+[r[:3] for r in ORDERS[0,0]]
    known[I,D,0]=[(1,1,3)]
    known[I,H,0]=[(1,1,2)]
    for key in [(0,I,0),(1,I,0),(-1,I,0),(I,I,0)]:
        known[key].extend(r[:3] for r in cases[key] if not (key==(-1,I,0) and r[0]==3))
    return known

def possible(known,A,B,d):
    return [j for j in range(d//B+1) if (d-B*j)%A==0
            and all(a*((d-B*j)//A)+b*j>=m for a,b,m in known)]

def jobs():
    known=setup()
    needed={}
    for (a,b,s),rows in cases.items():
        for A,B,m,n,d in rows:
            for key,amt in [((a,b,s,A,B,m),d)]+([] if s else [((b,a,s,B,A,n),d)]):
                needed[key]=max(needed.get(key,0),amt)
    order=sorted(needed,key=lambda u:(str(u[:3]),u[3]+u[4]))
    for key in order:
        a,b,s,A,B,m=key
        prev=known.setdefault((a,b,s),[])
        depth=needed[key]
        low=max(len(possible(prev,A,B,k)) for k in range(m))
        prev.append((A,B,m))
        if low or depth:
            yield key,low,depth,prev
    # All lower bounds must be proved before using them for the upper layers.

def schedule():
    work=[]
    for key,low,depth,prev in list(jobs()):
        a,b,s,A,B,m=key
        high=max([0]+[len(possible(prev,A,B,m+k)) for k in range(depth)])
        cnt=max(low,high)
        h=6*(A+B)+8
        if a==b==0:h=5*max(A,B)+4
        work.append((key+(depth or 1,h),low,high,cnt+1,prev))
    return work

def run(spec):
    job,low,high,num,prev=spec
    a,b,s,A,B,m,depth,h=job
    samples=[sample(job,c) for c in range(3,3+num)]
    res=[]
    if high:
        for k in range(depth):
            exps=possible(prev,A,B,m+k)
            out=fmpq_poly([])
            prod=fmpq_poly([1])
            if exps:
                assert exps==list(range(exps[0],exps[-1]+1,A))
                for c,vals in enumerate(samples[:len(exps)],3):
                    y=vals[k]/c**exps[0]
                    x=c**A
                    out+=prod*((y-out(x))/prod(x))
                    prod*=fmpq_poly([-x,1])
            q=fmpq_poly([])
            for j,l in enumerate(exps):
                q[l]=out[j]
            assert all(q(c)==row[k] for c,row in enumerate(samples,3))
            res.append([str(v) for v in q.coeffs()])
    return [list(job),low,high,num,res]

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--jobs',type=int,default=4,choices=range(1,7))
    args=parser.parse_args()
    tasks=schedule()
    with ProcessPoolExecutor(args.jobs) as pool:
        rows=list(pool.map(run,tasks))
    assert rows==json.loads((Path(__file__).resolve().parents[1]/'data/layers143.json').read_bytes())
    for job,low,high,num,res in rows:
        print(*job[:6],low,high,num,len(res))
    print('Integer determinant samples',sum(r[3] for r in rows))
