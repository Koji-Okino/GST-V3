"""Formal arc and length certificates for points 4 and 5 of affine123.py."""
from affine123 import V,eq,twice
from degree112 import R,t
from sympy import Matrix,Rational
if not __debug__:
    raise RuntimeError('Run without -O or -OO.')

# Columns are coefficients of powers 1,...,6. Divide by the common denominator.
arcs = [
(80,[
    [0, 0, 0, 260, 124, -981],
    [0, 80, 80, -160, 132, 977],
    [0, 80, 80, -260, -280, -336],
    [0, 80, 80, -260, -124, 405],
    [0, 80, 80, -160, -24, 136],
    [0, 0, 0, 0, 0, 100],
    [0, 360, 360, -180, -180, 0],
    [0, 80, 80, -260, -180, 749],
    [0, 0, 0, 0, 0, 0],
    [0, 80, 80, -260, -280, -20],
    [0, 160, 160, -260, -180, 489],
    [80, 80, 0, 0, 0, 0],
    [0, 80, 80, 0, 0, 0],
]),
(48,[
    [0, -48, -48, 0, -36, 395],
    [0, 0, 0, -60, -180, -335],
    [0, -48, -48, 60, 216, -122],
    [0, -216, -216, 60, 528, 0],
    [0, -48, -48, 60, 276, 153],
    [0, 48, 48, -60, -276, -153],
    [0, -48, -48, 60, 180, 273],
    [0, -48, -48, 0, 0, 60],
    [0, 48, 48, 0, 0, 0],
    [0, -96, -96, 60, 276, 213],
    [0, -48, -48, 60, 216, 0],
    [0, -48, -48, 0, 0, 0],
    [48, 0, 0, 0, 0, 0],
])]

def check(k):
    den,C=arcs[k]
    nums=twice[3+k]
    axis=11+k
    assert C[axis][0]==den
    path=[t*0+R.domain.convert(Rational(d,2))+sum(z*t**(j+1) for j,z in enumerate(row))/den
          for d,row in zip(nums,C)]
    def along(g):
        assert not g.diff(t)
        for v,x in zip(V,path):
            g=g.compose(v,x)
        return g
    assert all(all(mon[0]>=7 for mon in along(g)) for g in eq)
    J=[[along(g.diff(y)) for i,y in enumerate(V) if i!=axis] for g in eq]
    blocks=[Matrix([[Rational(poly.coeff(t**m)) for poly in row] for row in J])
            for m in range(4)]
    ranks=[]
    for n in range(1,5):
        mat=Matrix.vstack(*[Matrix.hstack(*[blocks[i-j] if i>=j else Matrix.zeros(19,12)
                                            for j in range(n)]) for i in range(n)])
        ranks.append(mat.to_DM().rank())
    assert ranks==[8,18,29,40]
    print("point",4+k,"arc order >= 7, truncated ranks",ranks)

def main():
    for k in (0,1):
        check(k)
    # A positive-part lattice sum for each of three simplices in dimension 13.
    contributions=[Rational(2**13,2**8), Rational(2**13,2**10),
                   Rational(2*3**13,3**12)]
    assert contributions==[32,8,6]
    extra=1+2+2+2*sum(contributions)
    upper=2*((45642-extra)//2)
    assert (extra,upper,upper//2)==(97,45544,22772)
    print("contributions",contributions,"additional length >=",extra)
    print("upper bounds",upper,upper//2)

if __name__=='__main__':
    main()
