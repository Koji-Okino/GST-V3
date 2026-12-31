"""Exact row arithmetic, relation with the v3.119 quartics and a rank witness."""
import limit
from sympy import ZZ, Matrix, Rational
from sympy.polys.rings import ring
from directions120 import raw
R,t,r,u,v,x,y,p,q=ring('t r u v x y p q',ZZ)
K=t-1
a,b=r*u*p,1-r*v*q
A,B=t-a,t-b
I,L=t*K+r*((1-t)*x+t*q),t*K+r*((1-t)*p+t*y)
W,V=r*u**2*x-t,t-1+r*v**2*y
NO=[(-(1-t)*r*u*x,(1-t)*b),(t*(a-1),t*r*v*y),(t*K,t*K)]
def row(mod,expr,j):
    h=[expr(n,o)%mod for n,o in NO]
    assert all(not f or f.degree(t)<=1 for f in h)
    return [f.evaluate(t,j) for f in h]
rho=[row(I,lambda n,o:L*o*W+2*A*B*K*n,j) for j in [0,1]]
eta=[row(L,lambda n,o:I*n*V-2*A*B*t*o,j) for j in [0,1]]
T,r,u,v,x,y,p,q= (rho[0][0].ring,*rho[0][0].ring.gens)
def quotient(row,d):return [h.exquo(d) for h in row]
R=quotient(rho[0],r*r*x)
S=quotient(eta[1],r*r*y)
D=[q*f-h for f,h in zip(R,quotient(rho[1],r*r))]
E=[p*f-h for f,h in zip(S,quotient(eta[0],r*r))]
C=[2*(r*u*x+1-r*v*q),-2*(r*v*y+1-r*u*p),r*((1+u**2)*x-q)-2*(1-r*v*q)]
relation=(1+u**2)*x+(1-2*u)*p-(1+v**2)*y-(1-2*v)*q
def star(f):
    return T.from_dict({(i,b,a,d,c,h,g):w for (i,a,b,c,d,g,h),w in f.items()})
def check_row(row,wt,high):
    assert max(f.degree(r) for f in row)==high
    assert all(sum(m[3:])==m[0]+wt for f in row for m in f)
def det(F,G,H):
    return sum(F[i]*(G[j]*H[k]-H[j]*G[k]) for i,j,k in [(0,1,2),(1,2,0),(2,0,1)])
def main():
    for row,w,d in [(R,1,2),(S,1,2),(D,2,1),(E,2,1),(C,0,1)]:check_row(row,w,d)
    for row,target in [(R,S),(D,E),(C,C)]:
        f,g,h=map(star,row)
        assert all((j-k)%relation==0 for j,k in zip([-g,-f,h],target))
    h=det(D,E,C)
    pol=[det(D,C,R),-det(E,C,S),det(D,C,S),-det(E,C,R),r*h,h,det(D,E,R),det(D,E,S)]
    old=T.from_dict({(sum(m[2:])-3,*m):w for m,w in raw.items()})
    assert old==pol[0] and (star(old)-pol[1])%relation==0
    print('Exact monic remainders, reflection and both quartics verified.')
    wt=[3,3,3,3,3,4,5,5]
    for k,w in enumerate(wt):check_row([pol[k]],w,3 if k==5 else 4)
    print('Row weights:',wt,'first minor degree:',sum(wt[:5])+sum(range(5)))
    sample=[3,1,Rational(122,5),Rational(-92,5),Rational(537,10),Rational(-123,10)]
    assert relation.as_expr().subs(dict(zip([f.as_expr() for f in (u,v,x,y,p,q)],sample)))==0
    trial=[int(a.p)*pow(int(a.q),-1,101)%101 if hasattr(a,'p') else a for a in sample]
    def evaluate(f):
        out=[0]*5
        for (j,*ex),c in f.items():
            for a,e in zip(trial,ex):c=c*pow(a,e,101)%101
            out[j]=(out[j]+c)%101
        return out
    mat=Matrix(list(map(evaluate,pol)))
    print('Matrix mod 101 at (2,1,3,4,5):')
    for row in mat.tolist():print(*row)
    assert mat[:5,:].det()%101==89
    print('First minor mod 101:',mat[:5,:].det()%101)
if __name__=='__main__':main()
