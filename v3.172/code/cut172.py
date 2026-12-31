"""A finite-field specialization for two overlapping pairs of degree at most six."""
import limit
from itertools import combinations
from math import isqrt,prod
P=10000019
DATA={
    (6,2): (5231427,7778391,(3708405,6225025),(7611517,8447206),
        (310603,318925,3853085,4278092,8091588,9203076),
        (220637,2366454,2579373,3585759,4356538,6485065)),
    (6,1): (657866,1806777,(1439554,6841073,5848795,282768),(),
        (317933,3439140,5031264,5070465,6037395,8419096),
        (862144,2825148,2840233,3791214,3974927,4679535)),
}

def regular(M):
    for j in range(6):
        k=next((k for k in range(j,6) if M[k][j]),None)
        if k is None:
            return False
        M[k],M[j]=M[j],M[k]
        a=M[j]
        inv=pow(a[j],-1,P)
        for b in M[j+1:]:
            c=inv*b[j]%P
            for i in range(j+1,6):
                b[i]=(b[i]-c*a[i])%P
    return True

def check(d,z):
    x,l,a,b,positive,negative=DATA[d,z]
    first=(0,1,2,x)
    other=positive+negative
    assert len(a)==d-2*z and len(b)==d-2*(4-z)
    assert all(0<=i<P for i in first+a+b+other) and 0<l<P
    assert len(set(first+a+b+other))==4+2*(d-4)+2*d
    assert len(positive)==len(negative)==d
    assert (l+3)%P and (3*l+1)%P
    for t in other:
        A=l*prod((t-y)**2 for y in first[:z])*prod(t-y for y in a)
        B=prod((t-y)**2 for y in first[z:])*prod(t-y for y in b)
        assert (A+3*B if t in positive else 3*A+B)%P==0
    plus=set(first[:z]+positive)
    checks=0
    for shared in combinations(first,2):
        rest=tuple(i for i in first if i not in shared)
        for second in combinations(other,2):
            roots=shared+second
            m=2*len(set(roots)&plus)
            if not 2<=m<=6:
                continue
            def row(t):
                A=prod((t-y)**2 for y in roots if y in plus)
                B=prod((t-y)**2 for y in roots if y not in plus)
                if t in plus:
                    B*=3
                else:
                    A*=3
                return [A*t**i%P for i in range(7-m)]+[B*t**i%P for i in range(m-1)]
            R={t:row(t) for t in rest+other if t not in roots}
            for four in combinations([t for t in other if t not in second],4):
                assert regular([R[t].copy() for t in rest+four]), (d,shared,second,four)
                checks+=1
    return checks

if __name__=='__main__':
    assert all(P%i for i in range(2,isqrt(P)+1))
    for d,z in DATA:
        count=check(d,z)
        assert count=={(6,1):73710,(6,2):76860}[d,z]
        print(d,z,count)
