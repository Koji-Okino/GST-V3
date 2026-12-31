"""Exact examples for the general rank theorems. Samples are not a proof."""
import limit
from itertools import combinations
from functools import reduce
def gcd_list(L):return reduce(lambda a,b:a.gcd(b),L)
from sympy import Matrix, Poly, Rational as Q
from scale121 import rows, r,u,v,x,p,y,q,construct,degrees
T={d:construct(d)[0] for d in range(2,6)}
def trial(values):
    sub=dict(zip((u,v,x,p,y,q),map(Q,values)))
    a,b,X,P,Y,Z=sub.values()
    assert all(sub.values()) and (1+a*a)*X+(1-2*a)*P==(1+b*b)*Y+(1-2*b)*Z
    M=Matrix(rows).xreplace(sub)
    F={t:Poly(M[list(t),:].det(),r,domain='QQ') for t in combinations(range(5),3)}
    def homogeneous_degree(pairs):
        h=[(pol,d-pol.degree()) for pol,d in pairs if pol]
        return gcd_list([f for f,_ in h]).degree()+min(k for _,k in h)
    gamma=homogeneous_degree([(f,sum(degrees[i] for i in I)) for I,f in F.items()])
    H=F[(2,3,4)]
    B=[f for I,f in F.items() if I[0]<2 and I[1]>=2]+[H,H*Poly(r,r,domain='QQ')]
    delta=homogeneous_degree([(f,4) for f in B])
    rho=Matrix([[f.nth(i) for i in range(5)] for f in B]).rank()
    assert 0<=gamma<=delta<=4
    if H:beta=None
    else:
        adj=M[2:,:].adjugate()
        L=next([Poly(f,r,domain='QQ') for f in row] for row in adj.tolist() if any(row))
        beta=max(f.degree() for f in L)-gcd_list(L).degree()
    assert rho==(5-delta if H else min(5-delta,2*beta+2))
    ranks=[t.xreplace(sub).rank() for t in T.values()]
    possible=[(a,7-gamma-a) for a in range(1,(7-gamma)//2+1)
        if all(3*(d+1)-rk==gamma+max(a-d-1,0)+max(6-gamma-a-d,0) for d,rk in zip(T,ranks))]
    assert possible and gamma==18-ranks[-1]
    if gamma:assert gamma==15-ranks[-2]
    print(values,'gamma delta rho beta:',gamma,delta,rho,beta,'T ranks:',*ranks)
if __name__=='__main__':
    for w in (-3,-2,-1,1,2,3):
        for X in (1,2):trial((w,w,X,1,X,1))
    for a,b,X,P,Z in [(3,1,1,2,3),(2,3,5,-1,2),(1,-1,2,3,-1),(-2,1,1,3,4)]:
        trial((a,b,X,P,Q((1+a*a)*X+(1-2*a)*P-(1-2*b)*Z,1+b*b),Z))
    print('Rank comparisons passed on 16 rational directions.')
