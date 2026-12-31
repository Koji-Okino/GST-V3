"""Arithmetic boundary checks and deliberately altered in-memory inputs."""
import limit
from fractions import Fraction as Q
from itertools import combinations_with_replacement as pairs
from itertools import product
from contextlib import redirect_stdout
from io import StringIO
from no127 import Interval, SCALE, Reject
from no127_replay import mul, div, B
import anti127 as a
from exception127 import ranks, fmpz_poly
from equalx127 import local, modres

def test_ranges():
    hits=0
    for base in (SCALE,B):
        pts=[-2*base-3,-base,-5,-1,0,1,3,base-1,base,base+2,2*base+1]
        span=list(pairs(pts,2))
        for (x,y),(r,s) in product(span,repeat=2):
            if base==B and min(x,r)<0:
                continue
            def compare(pair,values):
                low,high=pair
                assert low==min(values).__floor__() and high==max(values).__ceil__()
            if base==SCALE:
                A=Interval(x,y)
                C=Interval(r,s)
                for u,v in [(A*C,[Q(i*j,base) for i,j in product((x,y),(r,s))]),
                            (A.square(),[Q(i*i,base) for i in (x,y)]+([Q(0)] if x<=0<=y else []))]:
                    compare((u.lo,u.hi),v)
                if x>=0 and r>0:
                    t=A/C
                    compare((t.lo,t.hi),[Q(x*base,s),Q(y*base,r)])
            else:
                compare(mul((x,y),(r,s)),[Q(x*r,base),Q(y*s,base)])
                if r>0:
                    compare(div((x,y),(r,s)),[Q(x*base,s),Q(y*base,r)])
            hits+=1
    print('Interval pairs compared with exact rational endpoints:',hits)

def reject(name,op,reason=AssertionError):
    try:
        with redirect_stdout(StringIO()):
            op()
    except reason:
        print('Rejected:',name)
        return
    raise AssertionError('Not detected: '+name)

def verify_target(t):
    u,v=ranks(fmpz_poly([1,-3,1]),t)
    assert u==v==154

if __name__=='__main__':
    test_ranges()
    Interval(0,1).positive('control')
    Interval(-1,0).zero('control')
    reject('upper endpoint zero for strict positivity',lambda:Interval(-1,0).positive('x'),Reject)
    reject('zero outside equation interval',lambda:Interval(1,3).zero('x'),Reject)
    reject('denominator containing zero',lambda:Interval(1,1)/Interval(0,2))
    reject('mixed parity',lambda:a.D.compress(1+a.s))
    a.V[0]+=1
    try:
        reject('base point value',a.check_jets)
    finally:
        a.V[0]-=1
    a.check_jets()
    original=a.stored
    try:
        a.stored=lambda i:original(i)+(i==0)*1
        reject('constant coefficient in first minor',a.check_gcd)
    finally:
        a.stored=original
    a.check_gcd()
    verify_target(a.target)
    reject('row membership after adding one',lambda:verify_target(a.target+1))
    reject('insufficient order in local chart',lambda:local({(0,3):1},{(0,1):1},2))
    reject('loss of degree at first interpolation node',
           lambda:modres([fmpz_poly([1]),fmpz_poly([-7,1])],[fmpz_poly([2]),fmpz_poly([1])],109))
    print('Nine negative controls and the original controls verified.')
