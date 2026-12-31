"""Exact products and rational enclosures. CPython 3.11+, Linux/WSL."""
import resource, sys, csv, io
from pathlib import Path
from math import factorial as fac, comb, prod
from fractions import Fraction as Q
from decimal import Decimal as D, getcontext
from functools import cache
s,h=resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,(min(x for x in (s,h,27500000000) if x>=0),h))
if not __debug__ or sys.argv[1:] not in ([],['--write']): raise SystemExit('Check options and enable assertions')
getcontext().prec=85
root=Path(__file__).resolve().parents[1]/'results'
def save(name,rows):
    f=io.StringIO()
    csv.writer(f,lineterminator='\n').writerows(rows)
    data=f.getvalue().encode()
    if sys.argv[1:]: (root/name).write_bytes(data)
    assert (root/name).read_bytes()==data
def point(x): return (Q(x),Q(x))
def add(*args): return tuple(map(sum,zip(*args)))
def mul(x,a): return (x*a[0],x*a[1]) if x>=0 else (x*a[1],x*a[0])
def div(a,b):
    assert min(a+b)>0
    return a[0]/b[1],a[1]/b[0]
def inside(a,b): return b[0]<a[0]<=a[1]<b[1]
def display(a,k):
    q,r=[int(x*10**k) for x in a]
    assert q==r and q>0
    return '%d.%0*d'%(q//10**k,k,q%10**k)
@cache
def logint(n):
    assert type(n)==int and n>0
    if n==1: return point(0)
    k=n.bit_length()-320
    if k>0:
        m=n>>k
        return add(mul(k,logint(2)),(logint(m)[0],logint(m+1)[1]))
    y=D(n).ln()
    return Q(y.next_minus()),Q(y.next_plus())
def logq(x): return add(logint(x.numerator),mul(-1,logint(x.denominator)))
def atan(q):
    def approx(m): return sum(Q((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(m))
    return approx(70),approx(71)
pi=add(mul(16,atan(5)),mul(-4,atan(239)))
log2pi=logq(2*pi[0])[0],logq(2*pi[1])[1]
def F(n):
    return add(point(n*n),mul(-1,logint(fac(n-1))),mul(-n,log2pi),mul(Q(-2,3),logint(n)))
B=[Q(1)]
for i in range(1,23):
    B.append(-sum(comb(i+1,j)*B[j] for j in range(i))/(i+1))
def c(j): return -B[2*j+2]/(j*(2*j+1))
assert [c(j) for j in range(1,5)]==[Q(1,90),-Q(1,420),Q(1,630),-Q(5,2376)]
def P(n,k): return sum((c(j)/n**(2*j) for j in range(1,k+1)),Q(0))
def rem(n,k): return tuple(sorted((P(n,k),P(n,k+1))))
def row(n): return prod(comb(n,j) for j in range(n+1))
def residual(n,S): return add(logint(S),mul(-1,F(n)))
def anchor(n):
    return add(residual(n,row(n)*row(n-1)),mul(-1,rem(n,9)))
A=anchor(100)
A2=anchor(120)
assert max(A[0],A2[0])<min(A[1],A2[1])
print('log C prefix:',display(A,34))
print('C prefix:',end=' ')
def expbound(x):
    y=(D(x.numerator)/D(x.denominator))
    return Q(y.next_minus().exp().next_minus()),Q(y.next_plus().exp().next_plus())
print(display((expbound(A[0])[0],expbound(A[1])[1]),33))
def strip(a,b):
    states={(1,1,1):1}
    for _ in range(a+b-4):
        nxt={}
        for (r,c,l),v in states.items():
            for R,C,m,L in [(r+1,c,b-c,c),(r,c+1,a-r,r)]:
                if R<a and C<b and 0<=C-R<=b-a:
                    key=(R,C,L)
                    nxt[key]=nxt.get(key,0)+v*comb(l+m-2,l-1)
        states=nxt
    return sum(states.values())
table=[['side','S','T']]
last=1
hyper=1
for n in range(1,201):
    S=row(n)*row(n-1)
    T=row(n)**2
    hyper*=n**n
    assert row(n)*fac(n)**(n+1)==hyper**2
    assert T*fac(n)==S*n**n
    if n>1: assert S*fac(n-1)**2==last*((n-1)*n)**(n-1)
    if n<=40:
        assert T==strip(n+2,n+3)
        assert S==prod(comb(n,i)*comb(n-1,i) for i in range(n))
    if n<=20: table.append([n+2,S,T])
    R=add(residual(n,S),mul(-1,A))
    assert all(inside(R,rem(n,k)) for k in range(8))
    if n>1: assert R[1]<old[0]
    last,old=S,R
save('counts.csv',table)
print('PASS exact ratios n=1..200 (199 transitions), strip and square n=1..40')
print('PASS 200 hyperfactorial identities, 1600 consistency tests (Theorem 2 anchor n=100), 199 decreases')
rows=[['side','square_digits','one_wider_digits','square_log10_prefix','one_wider_log10_prefix']]
for a in (8,10,20,50,100,1000,10000,100000):
    n=a-2
    ls=add(F(n),A,rem(n,3))
    lt=add(ls,mul(n,logint(n)),mul(-1,logint(fac(n))))
    logs=[div(x,logint(10)) for x in (ls,lt)]
    digs=[int(x[0])+1 for x in logs]
    if n<=200:
        for x,y in zip(logs,(row(n)*row(n-1),row(n)**2)):
            assert inside(div(logint(y),logint(10)),x)
    rows.append([a,*digs,*(display(x,4) for x in logs)])
    print(*rows[-1])
save('digits.csv',rows)
print('PASS 16 digit counts')
