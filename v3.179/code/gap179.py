"""Four square roots of cross ratios, a monotonicity identity and exact elimination."""
from pathlib import Path
from runpy import run_path
from itertools import combinations
from collections import Counter
import sympy as sp
run_path(str(Path(__file__).resolve().with_name('limit.py')))
labels = '12345'
pairs = [i+j for i,j in combinations(labels,2)]
profile = '111223322423322'
weights = dict(zip(list(labels)+pairs,map(int,profile),strict=True))
residual = {'24','35'}
# P_i and P_ij have their label strings as keys. At 24 and 35, Q_ij=P_ij.
def diff(ij):
    out = Counter(k for k in weights if len(set(k)&set(ij))!=1)
    if ij in residual:
        out[ij] += 1
    assert sum(weights[k]*e for k,e in out.items())==15
    return out
def deg(keys):
    return sum(weights[k] for k in keys)
X = sp.symbols('X1:6')
def pair(ij):
    i,j=map(int,ij)
    return X[i-1]-X[j-1]
def ld(ij):
    i,j=map(int,ij)
    x,y=X[i-1],X[j-1]
    return x*x+x*y+y*y
def prod(row,fun):
    return sp.prod(map(fun,row))
def sig(row,fun):
    return sum(map(fun,row))
forms={}
for o,sign,a,b,c in [
        ('1',-1,('23','45'),('25','34'),('24','35')),
        ('2',-1,('13','45'),('15','34'),('14','35')),
        ('4', 1,('13','25'),('15','23'),('12','35')),
        ('5',-1,('12','34'),('14','23'),('13','24'))]:
    numer,den,missing=[prod(row,pair) for row in (a,b,c)]
    assert sp.expand(den-sign*numer+sign*missing)==0
    forms[o] = sign*numer/den
    # Linear terms cancel as each matching covers the same labels.
    L = sp.expand(sig(a,ld)-sig(b,ld))
    assert L in (missing,-missing) or sp.expand(L**2-missing**2)==0
    common = Counter(labels)+Counter([o])+Counter(k for k in pairs if o in k)
    for row in (a,b,c):
        expected = common+Counter({k:2+(k in residual) for k in row})
        assert sum((diff(k) for k in row),Counter())==expected
    assert deg(a)==deg(b)==(5 if o=='2' else 6)
    # W(x_o) has additional factors U P_o.
    rhs = Counter(a+b)+sum((diff(k) for k in c),Counter())
    assert rhs==Counter(weights.keys())+Counter([o])+Counter({k:1+(k in residual) for k in c})
assert sp.cancel(forms['1']*forms['4']-forms['2'])==0
print('Four reduced matchings, signs, product and logarithmic derivatives verified.')
t,z,a,b,c,h=sp.symbols('t z a b c H')
u,v=sp.symbols('u v',positive=True)
F=v**3-3*u**2*v-3*(u**3-3*u*v**2)/(u*v)
value=v**3+6*v-3*a/v
assert sp.cancel(sp.cancel(F).subs(u**2,(a+v**2)/(1+v**2))-value)==0
# Track the sign epsilon_r in (32), starting from the complex cubic.
for sign in (-1,1):
    w=sign*sp.I*(u-sp.I*v)**3
    constant=sp.expand(sp.re(w)+3*sp.im(w)/(u*v))
    assert sp.cancel(constant+sign*F)==0
assert sp.diff(value,v)==3*v**2+6+3*a/v**2
assert sp.cancel(sp.diff(v**2*(a+v**2)/(1+v**2),v)-2*v*(v**4+2*v**2+a)/(1+v**2)**2)==0
A=t**3-3*t**2+b*t+c
M=t**2-2*t+a
B=-A.subs(t,-t)
R=A**2-h*M**3
S=sp.expand(A**2+h*M**3)
assert sp.expand(sp.diff(R,t)*S-R*sp.diff(S,t)-2*h*A*M**2*(2*M*sp.diff(A,t)-3*A*sp.diff(M,t)))==0
assert sp.degree(2*M*sp.diff(A,t)-3*A*sp.diff(M,t),t)<=2
print('Both signs in (32), monotonicity and the critical cubic verified.')
T=-sum(S.coeff(t,i)*t**(i-1)/6 for i in (1,3,5))
difference=sp.expand(S-(t*t-6*t+z)*T)
remainder=sp.rem(R,B,t)
assert all(difference.coeff(t,i)==0 for i in (1,3,5,6))
gens=[remainder.coeff(t,i) for i in (0,1,2)]+[difference.coeff(t,i) for i in (4,2,0)]
G=sp.groebner(gens,c,b,z,a,h,order='grevlex',domain=sp.QQ,method='buchberger')
assert len(G)==7 and h**2 in list(G) and G.reduce(h**2)[1]==0
print('Six equations over QQ, reduced grevlex basis of size 7 containing H^2.')
for g in G:
    print(str(sp.Poly(g,c,b,z,a,h,domain=sp.QQ).clear_denoms(convert=True)[1].as_expr()))
