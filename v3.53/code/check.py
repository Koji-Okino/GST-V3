"""Exact finite checks for GST v3.53. Run from the package root."""
import csv, io, resource, sys
from pathlib import Path
from math import comb, factorial
from fractions import Fraction as F
from decimal import Decimal, getcontext
soft, hard = resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,(min(i for i in (soft,hard,27500000000) if i>=0),hard))
if not __debug__ or sys.argv[1:] not in ([], ['--write']):
    raise SystemExit("Enable assertions. Optional argument --write")
getcontext().prec=45
def dec(x):
    return Decimal(x.numerator)/Decimal(x.denominator)
def save(name,rows):
    f=Path('results')/name
    buf=io.StringIO()
    csv.writer(buf,lineterminator='\n').writerows(rows)
    if sys.argv[1:]: f.write_bytes(buf.getvalue().encode())
    assert f.read_bytes()==buf.getvalue().encode()
def cat(n):
    return comb(2*n,n)//(n+1)
def base(k):
    return 4*2**k*factorial(k)*cat(k-1)
def b(j):
    return F(comb(2*j,j),4**j)
def h(j):
    return (2*j+1)*b(j)
def bounds(k):
    # Use the polynomial in Section 1. Integrate the polynomial exactly.
    e=k+2
    S=sum(F((-1)**(m-1),m**e) for m in range(1,65))
    poly=F(0)
    for j in range(1,k):
        v=(-1)**j*b(j)*h(k-1-j)/h(k-1)
        poly+=v*sum(F(comb(j,l)*2**(j-l),(j+l)**e) for l in range(j+1))
    lower=(2*k-1)*(S+poly)
    upper=lower+F(2*k-1,65**e)
    return lower,upper,poly
data=list(csv.reader(open('results/v352.csv',encoding='ascii')))[1:]
assert len(data)==12
lo={}; hi={}
rows=[['k','lower_R','upper_R','lower_next_ratio','upper_next_ratio']]
for k in range(1,28):
    lo[k],hi[k],poly=bounds(k)
    assert 0<lo[k]<hi[k]<1
    if k<=12:
        n,z,m,q=data[k-1]
        assert (int(n),int(z))==(k,k+2)
        assert F(m)==base(k)*(2*k-1)*(1-F(1,2**(k+1)))
        assert F(q)==base(k)*(2*k-1)*poly
    if k==2: assert hi[2]<lo[1]
    if k>=3: assert lo[k]>hi[k-1]
    if k>=3:
        assert base(k-2)*lo[k-2]*base(k)*lo[k]>(base(k-1)*hi[k-1])**2
for k in range(1,27):
    r=F(base(k+1),base(k))
    assert r==8*k-4
    rows.append([k,lo[k],hi[k],r*lo[k+1]/hi[k],r*hi[k+1]/lo[k]])
    if k in [1,2,3,4,8,12,16,20,26]:
        print(k,format(dec(lo[k]),'.10f'),format(dec(rows[-1][3]),'.10f'))
save('intervals.csv',rows)
assert 3**25*3**28<=27*25**28
assert 8*2**26*51*(10+27*26)<3**28
assert F(2,3)*F(53,51)*F(27,26)<1
print("Exact comparisons passed: bounds 27, adjacent 26, log-convexity 25, v3.52 rows 12.")
# Coefficients of D^(2l-1) in the m-th exponential mode.
modes=[['m','l','coefficient']]
for m in range(1,17):
    for l in range(1,m+1):
        t=sum(comb(l,i)*2**(l-i)*(-1)**(m-l-i)*comb(2*l+m-l-i,2*l)
              for i in range(min(l,m-l)+1))
        a=-F(cat(l-1),4**l)*t
        if l==1: assert a==F((-1)**m*m*(m+3),8)
        modes.append([m,l,a])
save('modes.csv',modes)
print("Mode polynomials 16. Leading square-root coefficients 16/16.")
# Cross-check H_m via X=(1+r)U-2rUX-r(1-2U)X^2 from v3.52.
def mul(a,b):
    t=[0]*(len(a)+len(b)-1)
    for i,v in enumerate(a):
        for j,w in enumerate(b): t[i+j]+=v*w
    return t
def add(a,b,t=1):
    a=a+[0]*max(0,len(b)-len(a))
    for i,v in enumerate(b): a[i]+=t*v
    return a
X=[[]]; Y=[[]]
def power(l,k):
    # [z^k](1-4z)^(l-1/2)
    return sum(comb(l,i)*(-4)**i*comb(2*(k-i),k-i) for i in range(min(k,l)+1))
for k in range(1,28):
    y=[0]
    for i in range(1,k): y=add(y,mul(X[i],X[k-i]))
    Y.append(y)
    a=add([cat(k-1)]*2,[0]+y,-1)
    for i in range(1,k):
        a=add(a,[0]+X[k-i],-2*cat(i-1))
        a=add(a,[0]+Y[k-i],2*cat(i-1))
    X.append(a)
    for m in range(1,17):
        value=sum(v*(-1)**(m-1-i)*(m-i) for i,v in enumerate(a[:m]))
        assert value==sum(d*power(l,k) for n,l,d in modes[1:] if n==m)
        if m==1: assert value==cat(k-1)
        if m==2 and k>1: assert value==-2*(cat(k-1)+cat(k-2))
for k,a,bound in [(1,3,4),(2,14,15),(8,F(6007,100),F(6008,100)),(9,F(6804,100),F(6805,100))]:
    assert a<rows[k][3]<rows[k][4]<bound
print("Inverse recurrence vs. mode expansion: 432/432. Threshold examples passed.")
