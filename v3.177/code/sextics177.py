"""Exact checks for the last degree-twelve profile."""
from pathlib import Path
from runpy import run_path
from collections import Counter
from fractions import Fraction
from itertools import product

m = run_path(str(Path(__file__).resolve().with_name('real177.py')))
import sympy as sp

V, P, labels = m['V'], m['P'], m['T']
profile = '111111122223323'
degrees = dict(zip(labels, map(int,profile), strict=True))
assert sum(degrees.values())==26
assert [ij for ij in P if degrees[ij]%2]==['12','13','25','34','45']
assert max(degrees.values())==3

# Only the two real sign counts, before any traversal.
raw=eligible=kept=0
types=Counter()
for q in m['allocations'](12,profile):
    raw+=1
    if any(q['R'+i] for i in V): continue
    eligible+=1
    if not any(sum(t[0] in 'BCYDXLUSHZT' for t in w)>=10
               for w in m['real_parts'](q)): continue
    kept+=1
    events=Counter(t[0] for t in q.elements())
    assert not any(events[t] for t in 'YUTF')
    D,X,L=map(events.__getitem__,'DXL')
    types[D,X,L]+=1
    if L:
        assert (D,X,events['Y'],L,events['U'])==(2,0,0,2,0)
        assert q['D45']==q['L2435']==2
        assert q['B45']==1 and q['Z']+events['C']==2
    else:
        assert q['D24']==q['D35']==2 and not q['Z'] and not events['C']
        value=-36+72+5-Fraction(63,2)-Fraction(5*D,6)-Fraction(7*X,4)
        assert value=={6:Fraction(9,2),4:Fraction(53,12)}[D]
assert (raw,eligible,kept)==(168,88,10)
assert types=={(6,0,0):1,(4,1,0):1,(2,0,2):8}
print('Degree 12, E=6. Allocations 168, eligible 88, retained by sign counts 10.')
print('Residue alternatives 9/2 and 53/12. Other eight allocations: L=D=2, X=Y=0, Z+C_2=2, one B_1 at split 45.')

# Exponents in each difference, including M and N.
def factor(ij):
    return {'24':'N','35':'N','45':'M'}.get(ij,'')
def diff(ij):
    entries=[s for s in labels if len(set(s)&set(ij))!=1]
    residual=12-sum(degrees[s] for s in entries)
    assert residual==(2 if factor(ij) else 0)
    return Counter(entries+list(factor(ij)))
def signed(a,b):
    c=a.copy()
    c.subtract(b)
    return {k:v for k,v in c.items() if v}
def deg(a):
    return sum(degrees.get(s,2)*j for s,j in a.items())
K={}
for o,s in [('4','5'),('5','4'),('1','1')]:
    K[o]=Counter([o]+list(V)+[p for p in P if o in p])
    for ij,kl in ([('23','45'),('24','35'),('25','34')] if o=='1' else
                  [('12','3'+s),('13','2'+s),('1'+s,'23')]):
        assert diff(ij)+diff(kl)==K[o]+Counter([ij,kl]*2+list(factor(ij)+factor(kl)))
    if o=='1':continue
    # Square of omega after cancelling C Z_0.
    lhs=diff('12')+diff('3'+s)+diff('13')+diff('2'+s)
    rhs=Counter((labels+['N'])*2)
    assert signed(lhs,rhs)==signed(Counter([o,o]),Counter(['N','1'+s,'1'+s,'23','23']))
det=diff('12')+diff('13')+diff('23')+diff('45')
assert det==K['4']+K['5']+Counter(['12','13','23','45']*2+['M'])
assert deg(Counter(['N','35','24']))==deg(Counter(['34','25']))==6
assert deg(Counter(['4','14']))==deg(Counter(['5','15']))==3
assert set(['4','14']).isdisjoint(['5','15'])
assert [(i,j,k) for i,j,k in product(range(2),range(2),range(4))
        if 3*i+3*j+2*k==6]==[(0,0,3),(1,1,0)]
print('Matching factors, determinant, coprime sextics, parity and cubic numerator verified.')

f=sp.symbols('f0:6')
a,b,c,u=sp.symbols('a b c u')
def d(i,j):return f[i]-f[j]
def C(i):return a+b*f[i]+c*f[i]**2+u*f[i]**3
def ld(i,j):return sp.cancel((C(i)-C(j))/d(i,j))
for s in (4,5):
    assert sp.expand(-d(1,2)*d(3,s)+d(1,3)*d(2,s)-d(1,s)*d(2,3))==0
    assert sp.expand(ld(1,2)+ld(3,s)-ld(1,3)-ld(2,s)-u*d(1,s)*d(2,3))==0
x,y,z,w,h,k=sp.symbols('x y z w h k')
for e in (-1,1):
    G=x*w+e*z*y
    U=y*w-e*x*z
    assert sp.expand(G**2+U**2-(x**2+y**2)*(z**2+w**2))==0
    dG=sum(sp.diff(G,i)*j for i,j in ((x,y*h),(y,-x*h),(z,w*k),(w,-z*k)))
    assert sp.expand(dG-U*(h+e*k))==0
print('Cross ratios, logarithmic derivatives and both signed differential identities verified.')
