"""Additional calculations by different methods using the same mathematical input."""
import limit
import itertools
import gaps128 as gaps
from flint import fmpz_mat

def enumeration():
    found=set()
    for a,b,c,d in itertools.product(range(-6,7),repeat=4):
        e=-(a+b+c+d)
        if abs(e)>6 or not any((a,b,c,d)):
            continue
        vals=(a,b,a+b,a+c,a+d,a+e,b+c,b+d,b+e,c+d,c+e,d+e)
        s=tuple((x>0)-(x<0) for x in vals)
        found.add(max(s,tuple(-x for x in s)))
    assert sorted(found)==gaps.all_patterns()
    print('Integer box with five absolute values at most 6 realizes all 736 representatives.')

def integers():
    import isotropic128 as g
    M=g.matrix()
    for i in (0,1):
        A=g.minor(M,i)
        f,h=g.stored(i)
        for k in (-2,4):
            B=[[s(k) for s,t in row] for row in A]
            C=[[t(k) for s,t in row] for row in A]
            D=fmpz_mat([b+c for b,c in zip(B,C)]+[[-t for t in c]+b for b,c in zip(B,C)])
            value=D.det()
            assert value==f(k)**2+h(k)**2 and value>0
            print('Norm',i,'node',k,'integer determinant of size 168 matched, bits',value.bit_length())

if __name__=='__main__':
    enumeration()
    integers()
