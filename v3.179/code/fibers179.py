"""Two examples concerning only the projected pencil in the fiber test."""
from csv import DictReader
from pathlib import Path
from runpy import run_path
from sympy import Matrix, symbols, expand, diff, gcd, cancel, degree, Rational
code=Path(__file__).resolve().parent
run_path(str(code/'limit.py'))
with (code.parent/'data/seven178.tsv').open(encoding='ascii') as f:
    rows=list(DictReader(f,delimiter='\t'))
def v(s):
    return Matrix([int(k in s)-int('5' in s) for k in '1234'])
for i,a,b,P,Q,R,S,b0 in [(13,'14','15','12','13','34','25',2),
                          (16,'12','13','14','15','25','34',-1)]:
    row=rows[i-1]
    assert (row['id'],row['case'],row['a'],row['b'],row['k'],row['simple']) == (
        str(i),'paired',a,b,'45','1,23')
    assert set(row['observed'].split(','))=={P,Q,R,S,'45'}
    M=Matrix.diag(b0,1,1,1)*Matrix.hstack(v('45'),v(P),v(b),v(a)).inv()
    x,y,z,w=M*v('1')
    assert y==0 and x and z==w and z
    c=z/x
    for h,X,r,l in [(P,0,0,0),(Q,3,1,1),(R,1,1,0),(S,2,1,0)]:
        x,y,z,w=M*v(h)
        assert y and (x/y,(z-c*x)/y,(w-c*x)/y)==(X,r,l)
    print(i,'two triples at split 1')
t=symbols('t')
# f and g are rows of two coefficients, so the quintic pair is
# (f[0]*lambda0+f[1]*lambda1,g[0]*lambda0+g[1]*lambda1).
def test(records,f,g):
    P,Q,R,S,C=records
    D=P*Q*R*S*C
    assert degree(D,t)==10 and gcd(D,diff(D,t))==1
    assert all(degree(h,t)<=5 for h in (*f,*g))
    K=cancel((f[0]*g[1]-f[1]*g[0])/D)
    assert K and t not in K.free_symbols
    for h,z in zip((P,Q,R,S),(0,3,1,2)):
        assert all(expand((r-z*s)).as_poly(t).rem(h.as_poly(t)).is_zero
                   for r,s in zip(f,g))
    assert all(s.as_poly(t).rem(C.as_poly(t)).is_zero for s in g)
    u,v=(cancel(h/C) for h in g)
    assert max(degree(u,t),degree(v,t))==3 and gcd(u,v)==1
    def fiber(h):
        rows=[]
        for p in (u,v):
            r=p.as_poly(t).rem(h.as_poly(t))
            rows.append([r.nth(0),r.nth(1)])
        return Matrix(rows).det()==0
    return (fiber(P),fiber(Q))
def pair(i):
    return (t-i)*(t-i-1)
# Example 1: roots 1,...,10 assigned to P,Q,R,S,C in successive pairs.
records=list(map(pair,(1,3,5,7,9)))
M=[]
for x in range(1,11):
    p=[x**j for j in range(6)]
    z=(0,3,1,2,0)[(x-1)//2]
    M.append(p+[-z*s for s in p] if x<=8 else [0]*6+p)
l,r=Matrix(M).nullspace()
def polynomial(v,k):
    return sum(v[j+k]*t**j for j in range(6))
assert test(records,[polynomial(v,0) for v in (l,r)],
            [polynomial(v,6) for v in (l,r)])==(False,False)
print('Pencil 1: neither quadratic lies in a fiber.')
# Example 2: prescribe a cubic row spanning two reducible cubics.
R,S,C=map(pair,(1,3,5))
P=(44*t**2-364*t+660)/57
Q=(-385*t**2+2803*t-4938)/223
a=t-Rational(664,223)
b=t-Rational(53,19)
f=[P*(Q*(t-8)+3*C*a),Q*P*(t-7)]
g=[C*P*a,C*Q*b]
assert test((P,Q,R,S,C),f,g)==(True,True)
print('Pencil 2: both quadratics lie in distinct fibers.')
