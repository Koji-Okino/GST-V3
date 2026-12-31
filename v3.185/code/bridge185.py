"""Finite formal checks of the two-factor operator and the rectangle search."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from math import gcd
import sympy as S
x,y,s,z=S.symbols("x y s z")
X,Y=x+s,y+s
# Distinguished u_j vanish above r, including r=0.
checks=0
for r in (0,1,2,4,9,16):
    def u(i):
        assert i>0
        return S.Symbol("u"+str(i)) if i<=r else S.Integer(0)
    def v(i):
        return S.Symbol("v"+str(i)) if i else s
    def p(i):
        return u(i)+v(i)
    def drift(i,A,B,P):
        if i==1:return A*B
        return i*((A+B-(i-1)*z)*P(i-1)+sum(P(h)*P(i-1-h) for h in range(1,i-1)))
    for i in range(1,26):
        delta=sum(u(h)*v(i-h-1)-v(-h)*u(i+h-1) for h in range(1,r+1))
        f=drift(i,x,y,u)+drift(i,s,X+Y-s,v)+2*i*delta
        assert S.expand(f-drift(i,X,Y,p))==0
        checks+=1
        for j in range(1,26):
            # Polarize the quadratic part on a product of two power sums.
            # A repeated index contributes twice from the diagonal derivative.
            def product_symbol(P):
                if i==j:
                    return -2*i*i*P(2*i-1)
                return -i*j*P(i+j-1)-j*i*P(j+i-1)
            # Differentiating the product in the two blocks independently
            # leaves the off-block terms with exactly one derivative.
            mixed = -2*j*(i*u(i+j-1)+i*v(i+j-1))
            assert product_symbol(p)==mixed==product_symbol(u)+product_symbol(v)
print("First-order identities",checks,"bilinear symbols",25*checks)
# At r=0 symbols are checked formally, not as a presentation of the full ideal.
counts=[0,0,0]
inf=0
for e in range(2,41):
    for m in range(e+1,61):
        d=gcd(e,m)
        a,b=e//d,m//d
        largest=e*m-e-m
        # Reachability on the scaled interval by forward addition.
        n=a*b-a-b
        ok={0}
        for i in range(1,n+1):
            if i-a in ok or i-b in ok:ok.add(i)
        visited=0
        for Q in range(1,n+1):
            if Q in ok: continue
            visited+=1
            q=d*Q
            w=largest-q
            cells=[(i,(w-i*e)//m) for i in range(w//e+1) if (w-i*e)%m==0]
            assert len(cells)==d
            A,B=cells[0][0]+1,cells[-1][1]+1
            assert a*A+b*B+Q==a*b and 0<A<b and 0<B<a
            areas=[(i+1)*(j+1) for i,j in cells]
            k=A*B+(d-1)*min(A*a,B*b)
            assert min(areas)==k==min(areas[0],areas[-1])
            if d>1:
                assert k>d*A*B
                assert (k==3)==(e==4 and q==m-4)
            counts[0 if d==1 else 1+(areas[-1]<areas[0])]+=1
        assert visited==(a-1)*(b-1)//2
        if d>1:
            for q in range(1,2*m+1):
                if q%d:
                    assert (largest-q)%d
                    inf+=1
print("Coprime, first endpoint, second endpoint",*counts)
print("Total finite gaps",sum(counts),"nondivisible inputs",inf)

