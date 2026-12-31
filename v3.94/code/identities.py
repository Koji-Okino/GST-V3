"""Symbolic checks for the local identities in Sections 2 and 7."""
import limit
from itertools import combinations
from sympy import symbols, cancel, diff, simplify

def zero(expr):
    assert cancel(expr)==0, expr

def path():
    t,H,I,L,M,X,S=symbols("t H I L M X S")
    D=t*I*M-H*L
    W=M*L
    C0=t*I*M*X*S-D*H*W
    zero(C0*M-D*M*X*S+H*W*(D*M-X*S))
    zero(H*I+(H-t)*(I-t)-t**2-(2*H*I-t*(H+I)))
    zero(2*H-t-t*H/I-(2*H*I-t*(H+I))/I)
    zero(t**2*(2*I-t)-t**3*I/H-t**2*(2*H*I-t*(H+I))/H)
    z,U,V,Xp,Ip,Hp=symbols("z U V Xp Ip Hp")
    # Differentiate (12) at 1 and g using arbitrary linear jets.
    A=1+(1+Xp)*(t-1)
    B=V+Ip*(t-1)
    L=V+(Ip+V/2)*(t-1)
    M=1+(1/2+Xp*(2-1/V))*(t-1)
    for expr in (A**2*L**2-t**2*B**2*(2*A-t),A*B+(A-t)*(B-t)-M*L):
        zero(expr.subs(t,1))
        zero(diff(expr,t).subs(t,1))
    g=z**2
    A=g*U+Hp*(t-g)
    B=g+Ip*(t-g)
    M=z*U+(Hp-U/2)/z*(t-g)
    expr=t*(B**2*M**2-A**2*(2*B-t))
    zero(expr.subs(t,g))
    zero(diff(expr,t).subs(t,g))
    x,a,b,c=symbols('x a b c')
    k,n=1+g*x,1+x
    Q=a*t**2+b*t+c
    R=cancel(n**2*Q.subs(t,k/n)).expand()
    zero(R.coeff(x,1)-2*Q.subs(t,1)-(g-1)*diff(Q,t).subs(t,1))
    zero(R.coeff(x,1)-2*Q.subs(t,g)+(g-1)*diff(Q,t).subs(t,g))
    zero(R.coeff(x,2)-Q.subs(t,g))
    print("Section 2: contact identity, two congruences, endpoint jets and change of coordinates verified.")

def two():
    sets=[(i,) for i in range(5)]+list(combinations(range(5),2))
    profile="110002112121223"
    def factors(b):
        assert sum(b)==0
        return ''.join(chr(65+i) for i,S in enumerate(sets)
                       if int(profile[i]) and sum(b[j] for j in S)==0)
    contrasts=[(1,-1,0,0,0),(0,0,0,1,-1),(1,0,-1,1,-1),
               (0,-1,1,1,-1),(1,-1,0,1,-1),(0,0,1,0,-1),(0,0,1,-1,0)]
    prod=['FMNO','ABFGJO','BGIMO','AJKNO','FIKO','ABFHKN','ABFILM']
    for b,target in zip(contrasts,prod):
        assert factors(b)==target,(b,factors(b))
        assert sum(int(profile[ord(c)-65]) for c in target)==9
    for b,expected in [((1,0,-1,0,0),'KL'),((0,1,-1,0,0),'IH'),
                       ((1,0,0,0,-1),'J'),((0,1,0,-1,0),'G')]:
        assert set(expected)<=set(factors(b))
    t,F,x,y,I,K,M,N,O=symbols("t F x y I K M N O")
    r=(F*x-I*M)/K
    s=(F*y-K*N)/I
    C=t*K*N+I*M
    zero(K*(t*N-r)-(C-x*F))
    zero(I*(M-t*s)-(C-t*y*F))
    zero(-y*O*K*r-(y*I*M*O-F*x*y*O))
    zero(x*O*I*s-(F*x*y*O-x*K*N*O))
    for i,j in [(2,1),(1,2)]:
        sub={I:i*F*N/y,K:j*F*M/x}
        zero((I*K).subs(sub).subs(y,M*N/x)-2*F**2)
        if i==2:
            zero(r.subs(sub).subs(y,M*N/x)+x**2/M)
            zero(s.subs(sub).subs(y,M*N/x))
        else:
            zero(s.subs(sub).subs(x,M*N/y)+y**2/N)
            zero(r.subs(sub).subs(x,M*N/y))
    g,m,Y=symbols("g m Y")
    zero(((t+g)**2*(Y**2*t+m/g**2)).expand().coeff(t,1)-2*m/g-g**2*Y**2)
    print("Section 7: seven saturated products, four local divisibilities, endpoint substitutions and cubic coefficient verified.")

if __name__=="__main__":
    path()
    two()
