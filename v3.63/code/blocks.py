"""Integer comparisons only. Input is the complete output of verify.py."""
import csv,sys,resource
soft,hard=resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,(min(v for v in (soft,hard,27500000000) if v>=0),hard))
if not __debug__: raise SystemExit("Enable assertions")
with open('results/enclosures.csv',encoding='ascii') as fp:
    rows=csv.reader(fp)
    assert next(rows)==['d','lower','upper']
    A=[tuple(map(int,row)) for row in rows]
assert len(A)==90001
assert all(d==10000+i and 0<=l<u<=l+2 for i,(d,l,u) in enumerate(A))
print('Units 1e-7. Length, start, lower, upper, lower bound for every other start')
for m in range(1,6):
    t=sorted((max(r[1] for r in A[i:i+m]),max(r[2] for r in A[i:i+m]),10000+i)
             for i in range(len(A)-m+1))
    l,u,d=t[0]
    assert u<=t[1][0]
    print(m,d,l,u,t[1][0])
print('Cutoff in units of 1e-7, count, least span, number of minimizers, first triple')
for x in (10000,50000,100000,200000,500000,1000000):
    assert all(u<=x or l>=x for d,l,u in A)
    S=[d for d,l,u in A if u<=x]
    B=sorted((c-a,a,b,c) for a,b,c in zip(S,S[1:],S[2:]))
    h=B[0][0]
    print(x,len(S),h,sum(v[0]==h for v in B),*B[0][1:])
