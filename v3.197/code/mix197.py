"""Exact checks of the exponent arithmetic and the binary-form congruence argument."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from fractions import Fraction as F
from itertools import product
from math import comb


def exponents():
    rho = F(17,87)
    assert F(9,46)-rho == F(1,4002) and F(9,46)<F(16,79)
    assert 8*(1-F(45,64)-F(1,6)) == F(25,24)
    assert max(F(3,16), F(1,6), F(1,10)+F(1,12)) < rho
    upper_x,upper_y=(1-rho)/7,(1-rho)/9
    lower_x,lower_y=rho-upper_y,rho-upper_x
    assert (upper_x,upper_y)==(F(10,87),F(70,783))
    assert (lower_x,lower_y)==(F(83,783),F(7,87))
    assert upper_x+10*upper_y/12<rho
    assert lower_x>upper_y and 8*lower_x+10*lower_y>1
    height=max(1-4*lower_x,1+6*upper_x-10*lower_y)
    assert height==F(77,87) and 12*height==39*rho+3
    first={(j,0) for j in range(9)}|{(j,1) for j in range(3)}
    for delta in (rho, rho+F(1,8004), F(1,5)):
        costs={(a,b):a*delta+b for a in range(15) for b in range(3)}
        assert max(costs[p] for p in first)<=min(costs[p] for p in costs.keys()-first)
        assert sum(costs[p] for p in first)==39*delta+3
    print('Exponents: threshold',rho,'height',height,'fixed bound',F(9,46))


def substitute(f,r,m):
    """Coefficients of f(r+mT), starting with the constant."""
    return [m**j*sum(f[k]*comb(k,j)*r**(k-j) for k in range(j,len(f)))
            for j in range(len(f))]


def cover(f,p,a):
    deg=max(i for i,c in enumerate(f) if c%p)
    out=[]
    for r in range(p):
        g=substitute(f,r,p)
        if g[0]%p:
            continue
        j=next(i for i,c in enumerate(substitute(f,r,1)) if c%p)
        v=0
        while all(c%p==0 for c in g):
            g=[c//p for c in g]
            v+=1
        assert 1<=v<=j and max(i for i,c in enumerate(g) if c%p)<=j
        if v>=a:
            out.append((r,p))
        else:
            for s,k in cover(g,p,a-v):
                out.append((r+p*s,p*k))
    assert len(out)<=deg
    return out


def verify_cover():
    tests=classes=solutions=0
    for d in range(1,5):
        for f in product(range(-1,2),repeat=d+1):
            if not any(f):
                continue
            for p in (2,3,5):
                for a in range(1,4):
                    modulus=p**a
                    roots={r for r in range(modulus)
                           if sum(c*r**i for i,c in enumerate(f))%modulus==0}
                    seen=set()
                    for r,m in cover(f,p,a):
                        assert all(c%modulus==0 for c in substitute(f,r,m))
                        block=set(range(r,modulus,m))
                        assert not (seen&block)
                        seen|=block
                        classes+=1
                    assert seen==roots
                    tests+=1
                    solutions+=len(roots)
    print('Root covers: tests, classes, roots',tests,classes,solutions)


if __name__=='__main__':
    exponents()
    verify_cover()
