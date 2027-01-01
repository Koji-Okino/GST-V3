"""Recompute the jets and derivative conditions using full rational expansions."""
import kill204 as k
from math import prod,factorial
from functools import cache
from flint import fmpq as Q, fmpq_poly
t=fmpq_poly([0,1])
F=k.witness(6,True,14)
G=k.witness(7,True,15)
Z=k.witness(7,False,6)
p2={(0,(2,)):k.H,(0,(1,1)):-1}
p3={(0,(3,)):k.H**2,(0,(1,2)):-3*k.H,(0,(1,1,1)):2}
lst=[(6,F),(7,G)]
for s in [8,9]:
    f=k.mul(F,p2 if s==8 else p3)
    g=k.mul(Z,{(1,()):1} if s==8 else {(2,()):1,(1,(1,)):-1})
    lst.extend([(s,f),(s,g)])
jets=[(s,n,f,k.jet(list(f),s,dict(enumerate(f.values())),n)) for s,f in lst for n in ([5,7] if s>=8 else [5])]
for M,h in [(13,4),(8,5),(7,6),(6,7),(5,11)]:
    a=Q(h,M)
    @cache
    def rho(m,b):
        return prod((r-b)/(r+1) for r in range(m))
    L=h-a
    def qval(p,*args):
        return sum(int(x)*prod(y**int(j) for y,j in zip(args,m)) for m,x in p.terms())
    def direct(f,roots):
        weights=[a,a,Q(1),h-2*a-1]
        @cache
        def raw(j):
            return sum(root**j*b for root,b in zip(roots,weights))
        @cache
        def reversed(n):
            line=[fmpq_poly([1])]+[fmpq_poly(0) for j in range(n)]
            for root,b in zip(roots,weights):
                data=[root**j*rho(j,b) for j in range(n+1)]
                line=[sum(line[l]*data[j-l] for l in range(j+1)) for j in range(n+1)]
            return line[-1]
        return sum(qval(coeff,a,h)*h**j*(reversed(h+j) if j else 1)*prod(raw(i) for i in p)
                   for (j,p),coeff in f.items())
    nu=nd=0
    for s,n,f,jet in jets:
        scale=prod(h+i-1-a for i in range(2-n,s+1))/rho(h+s,a)*factorial(n)**2*L**n
        for x in range(n+1):
            val=direct(f,[1+t*(a*x+1)/L,t*x,t,t*0])
            got=qval(jet,a,h,0,x)
            assert got==val[n]*scale,(M,h,s,n,x,got,val[n]*scale)
            nu+=1
    for s,f in lst+[(7,Z)]:
        for i in range(2):
            for x in (2,3,7):
                pts=[1,x,0,0] if i==0 else [1,0,x,0]
                val=direct(f,[t+pt for pt in pts])
                assert val[1]==0,(M,h,s,i,x,val[1])
                nd+=1
    print(M,h,'jets',nu,'joint',nd,flush=True)
