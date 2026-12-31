"""GNU/Linux or WSL, CPython 3.11+ with assertions enabled."""
import resource, sys, csv, io
from math import comb, prod, factorial
from fractions import Fraction as F
from decimal import Decimal as D, getcontext
from pathlib import Path
from itertools import product
soft,hard=resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,(min(x for x in (soft,hard,27500000000) if x>=0),hard))
if not __debug__ or sys.argv[1:] not in ([],['--write']): raise SystemExit('Check options and enable assertions')
getcontext().prec=50
def save(name,rows):
    f=io.StringIO()
    csv.writer(f,lineterminator='\n').writerows(rows)
    data=f.getvalue().encode()
    p=Path(__file__).resolve().parents[1]/'results'/name
    if sys.argv[1:]: p.write_bytes(data)
    assert p.read_bytes()==data
def B(n): return prod(comb(n,k) for k in range(n+1))
def base(n): return B(n)*B(n+1)//(n+1)
def strip(n,d):
    a=n+2
    state={(1,1,1):1}
    for _ in range(2*n+d):
        nxt={}
        for (r,c,l),v in state.items():
            for R,C,m,L in [(r+1,c,a+d-c,c),(r,c+1,a-r,r)]:
                if R<a and C<a+d and 0<=C-R<=d:
                    key=(R,C,L)
                    nxt[key]=nxt.get(key,0)+v*comb(l+m-2,l-1)
        state=nxt
    return sum(state.values())
def local(n,k):
    l=n+1-k
    return F((k+1)*l,k*(l+1))
def binary(n):
    z=F(n+2,n+1)
    u,v=F(1),local(n,1)
    for k in range(2,n+1):
        u,v=u+v,local(n,k)*(z*u+v)
    return u+v
def direct(n,bits):
    r=c=L=w=1
    for step in 'C'+''.join('RC' if b else 'CR' for b in bits)+'C':
        if step=='C':
            w*=comb(L+n-r,L-1)
            L=r
            c+=1
        else:
            w*=comb(L+n+2-c,L-1)
            L=c
            r+=1
    assert (r,c)==(n+1,n+3)
    return w
tests=0
for n in range(1,13):
    z=F(n+2,n+1)
    W=base(n)
    for bits in product((0,1),repeat=n):
        t=sum(a<b for a,b in zip(bits,bits[1:]))
        assert direct(n,bits)==W*z**t*prod(local(n,k) for k,b in enumerate(bits,1) if b)
        tests+=1
print('PASS individual paths',tests)
rows=[['a','b','minimal','minimizing','all_upper','Z_over_2pow']]
for n in range(1,61):
    value=base(n)*binary(n)
    assert value==strip(n,2)
    if n<=10:
        rows.append([n+2,n+4,2**n,int(value),base(n),str(binary(n)/2**n)])
assert [r[3] for r in rows[1:5]]==[2,26,1980,917720],rows[:5]
save('counts.csv',rows)
print('PASS strip versus binary n=1..60')
cases=0
for n in range(1,23):
    for d in range(1,n+1):
        v=strip(n,d)
        assert B(n)*B(n-d)<=v<=comb(2*n+d,n)*B(n+d)*B(n+2*d)
        cases+=1
print('PASS bounds',cases)
rows=[['n','Z_over_2pow','site_product','transition_factor']]
for n in (1,2,4,8,16,32,64,128,256,512,1024,2048,4096,8192,16384):
    z=D(n+2)/(n+1)
    u,v,p=D(1),D(0),D(1)
    for k in range(1,n+1):
        x=local(n,k)
        x=D(x.numerator)/x.denominator
        u,v=(u+v)/2,x*((z if k>1 else 1)*u+v)/2
        p*=(1+x)/2
    if n<=32:
        q=binary(n)/2**n
        assert abs(u+v-D(q.numerator)/q.denominator)<D('1e-45')
    rows.append([n,*(format(x,'.12f') for x in (u+v,p,(u+v)/p))])
    print(*rows[-1])
save('limits.csv',rows)
