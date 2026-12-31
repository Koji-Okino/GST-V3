"""Second enumeration by integer minors. Additional conic and point-count tests."""
import limit
from itertools import combinations,permutations,product
from functools import cache
from pathlib import Path
from fractions import Fraction as F
from math import prod

root=Path(__file__).resolve().parents[1]
cols='ABFGHIJKLMNO'
v=dict(zip(cols,['1000','0100','1100','1010','1001','0111','0110','0101','1011','0011','1101','1110'],strict=True))
def sign(q):
    return (-1)**sum(x>y for x,y in combinations(q,2))
@cache
def minor_rank(chars):
    k=len(chars)
    for ss in combinations(range(4),k):
        if sum(sign(q)*prod(int(v[x][j]) for x,j in zip(chars,q))
               for q in permutations(ss)): return True
    return False
for y,ab in zip('HIJLNO',['LO','JN','IN','HO','IJ','HL']):
    assert all(minor_rank('F'+y+x) for x in ab) and not minor_rank('F'+y+ab)
# Taylor rows for r(u), r'(u), r(u+t), r'(u+t), in the basis through r'''.
# The lower 2x2 block has determinant (1/2)(1/2) - (1/6)(1).
assert F(1,2)*F(1,2)-F(1,6)==F(1,12)
assert 2*6-2-5==5 and 6+5==11
print('Conic: six pairs of proportional nonzero images and diagonal coefficient verified.')
def plane(abx):
    return ''.join(z for z in cols if not minor_rank(abx+z))
Q='FHIJLNO'
motions=set()
# Choose full pairs as subsets instead of constructing a Cartesian product of counts.
for marked in ('IL','IO','LN','NO'):
    for k in (3,4):
        for full in combinations(Q,k):
            for rest in combinations([x for x in 'AB'+marked if x not in full],9-2*k):
                motions.add(''.join(str(2*(x in full)+(x in rest)) for x in 'AB'+Q))
data=(root/'results/motion.tsv').read_text().splitlines()
assert data[0].startswith('motion_ABFHIJLNO')
assert len(motions)==len(data)-1==290
counts={'line':0,'degree':0}
for row in data[1:]:
    code,kind,center,x,u,plane1,d1,w,plane2,d2=row.split('\t')
    motions.remove(code)
    m=dict(zip('AB'+Q,map(int,code),strict=True))
    stationary={z:(2 if z in Q else 1)-m.get(z,0) for z in cols}
    full=[z for z in Q if m[z]==2]
    pairs=[''.join(t) for t in combinations(full,2)]
    centers={(ab,y) for ab in pairs for y in cols if y not in ab and not minor_rank(ab+y)}
    counts[kind]+=1
    if kind=='line':
        assert (center,x) in centers
    else:
        assert not centers and m[x] and d1!=d2
        for ab,p,d in ((u,plane1,d1),(w,plane2,d2)):
            assert ab in pairs and x not in ab and plane(ab+x)==p
            assert 5-sum(stationary[z] for z in p)==int(d)
assert not motions and counts=={'line':120,'degree':170}
print('Verified 290 distinct obstruction witnesses by signed integer minors.')
B=(24*16*3-4)*27
limits=[]
# Nonnegative (I,S6,Slt) with I+3S6+6Slt <= 3B.
for a,b,c in ((1,F(7,2),F(7,2)),(1,2,2),(1,F(9,2),6),(1,10,10),(0,1,1)):
    limits.append(max(a*I+b*S+c*T for I,S,T in [(0,0,0),(3*B,0,0),(0,B,0),(0,0,F(B,2))]))
assert limits==[108486,92988,139482,309960,30996]
print('Fiber, level one, conditional total, exceptional points, integer bases:',*limits)
