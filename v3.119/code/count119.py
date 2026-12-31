"""Degree arithmetic, small primitive directions and a nonreduced trace example."""
import limit
from math import gcd
import sympy as s
def check():
    prior=2*(8*117-4)-52-12-28
    weight=2*(2+2+3+16+16)
    surf=3*prior-12-4-16-weight
    pencil=3*surf
    total=3*pencil
    orbits=total//2
    assert [prior,weight,surf,pencil,total,orbits,orbits**2]==[1772,78,5206,15618,46854,23427,548824329]
    print('threefold, extra weight, surface, pencil, length, quotient:',prior,weight,surf,pencil,total,orbits)
    print('rank 16,15,14 limits:',*(2*(total//(2*m)) for m in (1,2,4)))
    def count(b):
        return sum(gcd(a,r)==1 and (a>0 or a==0 and r>0)
                   for a in range(0,b+1) for r in range(-b,b+1))
    assert count(138)==23256 and count(139)==23808>orbits
    print('primitive directions at heights 138 and 139:',count(138),count(139))
    t=s.symbols('t')
    P=s.Poly((t-2)**2*(t+3)**3*(t*t+1),t)
    n=P.degree()
    M=s.zeros(n)
    for i in range(n-1):M[i+1,i]=1
    M[:,n-1]=s.Matrix([-P.nth(i) for i in range(n)])
    assert s.expand(M.charpoly(t).as_expr()-P.as_expr())==0
    # Symmetric congruence with nonzero diagonal pivots suffices for this example.
    def inertia(B):
        seq=[(B*(M**i)).trace() for i in range(2*n-1)]
        A=s.Matrix(n,n,lambda i,j:seq[i+j])
        rank=A.rank()
        sig=0
        while not A.is_zero_matrix:
            j=next(i for i in range(A.rows) if A[i,i])
            sig+=s.sign(A[j,j])
            A=A-A[:,j]*A[j,:]/A[j,j]
        return rank,sig
    result=[inertia(B) for B in (s.eye(n),M+M**3)]
    assert result==[(4,2),(2,0)]
    print('Example only. Dimension 7. (rank, signature):',result)
if __name__=='__main__':check()
