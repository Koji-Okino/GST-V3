"""Rational linear forms in 19 coefficients, checked on the joint cone.

Input is the contact system in core.py, with marks ordered G,K,M.
Flags in the third data field of each column are
0: exact pole order, -1: strict upper bound, +1: weak upper bound.
"""
from core import s, labels, R, dotrow, dot, eliminate, cache

order='1ABFHIJLNO'+'fhijlno'+'rp'
basis={y:R(int(j==k) for k in range(19)) for j,y in enumerate(order)}
e,a,b,F,H,I,J,L,N,O,f,h,i,j,l,n,o,r,p=[basis[c] for c in order]
slopes={y:basis[y] for y in 'FHIJLNO'}
Y0={y:basis[y.lower()] for y in 'FHIJLNO'}
Y0.update(A=-a,B=-b,Q=H+I+F-b+2*e-2*N,P=J+L+F-a-e-2*O,
          W=I+2*b+e-2*N+2*O,V=-L-2*N+2*O-2*a)
Y1={y:Y0[y]+slopes[y]+e for y in slopes}
Y1.update(A=e-a,B=e-b,Q=Y0['Q']+2*e,P=Y0['P']+2*e,W=Y0['W']-e,V=Y0['V']+e)
la=H-J-e+N-O
zs={'Z':H+I-F+b,'S':J+L-F+a+e}
x=s['x']
u=s['u']
G={y:x[y]-u('G1',y) for y in labels}
K={y:x[y]-u('K1',y) for y in labels}
R0=G['H']-G['Q']
P1=K['J']-K['P']

def rows(c,d):
    yield 'constant',e,s['z'],0
    yield 'r',r,R0,0
    yield 'p',p,P1,0
    yield 'lambda',la,s['la'],0
    for y in Y0:
        yield y+'0',Y0[y],G[y],-1 if y=='P' and 'P' in d[0] else 0
        yield y+'1',Y1[y],K[y],-1 if y=='Q' and 'Q' in d[1] else 0
    for y in slopes:
        for k in range(2):
            # δ=1 at infinity or at this endpoint makes this derivative sharp.
            # δ=2 at either place makes the bound strict.
            typ=(-1 if y in d[2] or y in d[k]
                 else 0 if y in c[2] or y in c[k] else 1)
            yield y+'d'+str(k),slopes[y]+(2*k)*e,x[y],typ
            if (y,k)==('L',0):yield 'h-r',H-r,s['la']+x[y]-R0,typ
            if (y,k)==('I',1):yield 'j+2-p',J+2*e-p,s['la']+x[y]-P1,typ
    for y in 'ZS':
        yield y+'d',zs[y],x[y],-1 if y in d[2] else 0

forms=[r for t,r,h,fl in rows((set(),)*3,(set(),)*3)]
assert len(forms)==48 and eliminate(forms)==19
@cache
def spancheck(j,indices):
    V=[forms[k] for k in indices]
    return eliminate(V+[forms[j]])==eliminate(V)

def coeff(tr,C):
    c,d=zip(*tr)
    terms=list(rows(c,d))
    vals=[tuple(dot(v,dotrow(w)) for v in C) for t,r,w,fl in terms]
    for idx,(t,r,h,fl) in enumerate(terms):
        if fl!=0:continue
        a=vals[idx]
        lower=tuple(j for j,b in enumerate(vals) if (a!=b or terms[j][-1]==-1)
                    and all(v>=w for v,w in zip(a,b)))
        if spancheck(idx,lower):return t
