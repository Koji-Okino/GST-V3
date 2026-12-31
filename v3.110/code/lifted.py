"""Two endpoint ratios and six quadrics for GST v3.103."""
import limit
from sympy.polys.rings import ring
from sympy import QQ
R,t,a,b,f,h,i,I0,j,l,L0,n,o,r,p=ring('t a b f h i I0 j l L0 n o r p',QQ)
Q=h+i+f-b+2-2*n;P=j+l+f-a+1-2*o;la=h-j-1+n-o
H0=Q*r;J0=P*p-j-1;N0=-r*I0;O0=p*(L0+l+1)-o-1
F0=2*O0-J0-L0-j*l+a*f-a+f+o*(P-2)
A=t-a;B=t-b;G=t;K=t-1
F,H,I,J,L,N,O=(t*t+u*t+v for u,v in ((f,F0),(h,H0),(i,I0),(j,J0),(l,L0),(n,N0),(o,O0)))
def coeff(p,x): return p.coeff_wrt(t,x)
def val(p,x):return p.compose(t,x)
def deg(p):return max(map(sum,p))
U1=J*L+A*F*K-G*O*(2*t+P-2)
U2=H*I+B*F*G-K*N*(2*t+Q)
U3=J*L-A*F*K-I*((j+l-f+a+1)*t+coeff(J*L-A*F*K-I*((j+l-f+a+1)*t),2))
U4=H*I-B*F*G-L*((h+i-f+b)*t+coeff(H*I-B*F*G-L*((h+i-f+b)*t),2))
assert U1.degree(t)<=1 and val(U1,1)==0 and val(U2,0)==0 and U2.degree(t)<=2 and U3.degree(t)<=1 and U4.degree(t)<=1
E=H*K*N-G*J*O-la*I*L
assert E.degree(t)<=3
D=A*I*O-B*L*N
Z=t-l-2*(n-o)-2*a;W=-t+i+2*b+1-2*(n-o)
R1=J*D-A*B*F*K*N-L*O*F*W
R2=H*D+A*B*F*G*O-I*N*F*Z
assert R1.degree(t)==R2.degree(t)==5
quads=[coeff(X,k) for X,k in ((U2,2),(E,3),(R1,5),(R2,5))]
cubics=[val(U1,0),val(U2,1),coeff(U3,0),coeff(U3,1),coeff(U4,0),coeff(U4,1),coeff(E,2),Q*r**2-la*L0,P*p**2+la*val(I,1),a*O0-b*r*L0,(1-a)*val(I,1)*p+(1-b)*val(N,1),coeff(R1,4),coeff(R2,4)]
x8,y8=f-a-h-l-n+o,f-b-1-i-j+n-o
def leading(q): return R.from_dict({m:c for m,c in q.items() if sum(m)==deg(q)})
def euler(q): return sum(v*q.diff(v) for v in R.gens)
k1=2*r*h-la*l-2*r**2
k2=2*p*(j+2)+la*(i+2)-2*p**2
old_gk=cubics[9:11]
del cubics[9:11]
quads.extend((k1,k2))

def main():
    from sympy import resultant
    assert val(E,0)==I0*cubics[7] and val(E,1)==-val(L,1)*cubics[8]
    assert val(A*I*O+B*L*N,0)==-I0*old_gk[0]
    assert val(A*I*O+B*L*N,1)==val(L,1)*old_gk[1]
    assert list(map(deg,quads+cubics))==[2]*6+[3]*11
    print('13 coordinates, 6 quadrics and 11 cubics. Endpoint identities verified.')
    u,e,v,w=quads[:4]
    alpha=u-w-I0
    beta=v-u-L0
    c=2*e+v+w-u
    assert all(z.diff(m)==0 for m in (I0,L0) for z in (alpha,beta,c))
    assert c.diff(r)==Q and c.diff(p)==-P
    d=e.compose(I0,-alpha).compose(L0,-beta)
    assert deg(c)==2 and deg(d)==3
    def restrict(z):
        z=leading(z.compose(a,a+x8).compose(b,b+y8))
        for m in (f,i,n,o):
            z=z.compose(m,0)
        return z.compose(l,h)
    A1,A2,C,D=map(restrict,(k1,k2,c,d))
    assert A1==-h*h+h*j+2*h*r-2*r*r and A2==2*p*(j-p)
    assert C.compose(h,0).compose(r,0)==-j*(j+p)
    for pp in (0,j):
        def univ(z):
            return z.compose(p,pp).compose(h,1).compose(j,1-2*r+2*r*r)
        cc,dd=map(univ,(C,D))
        res=resultant(cc.as_expr(),dd.as_expr(),r.as_expr())
        assert res and cc.gcd(dd)==1
        print('p =',pp,'C =',cc,'D =',dd,'resultant =',res)
    assert all(euler(leading(z))==deg(z)*leading(z) for z in quads+cubics)
    assert leading(x8)*euler(leading(y8))==leading(y8)*euler(leading(x8))
    assert all(deg(u*u-4*v)==2 for u,v in
               ((f,F0),(h,H0),(i,I0),(j,J0),(l,L0),(n,N0),(o,O0)))
    print('Euler identities and seven discriminant degrees verified.')
if __name__=="__main__":
    main()
