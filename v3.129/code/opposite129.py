"""Exclude opposite squares u^2 = -v^2 in the constant branch."""
import limit
from flint import fmpz_mpoly_ctx, fmpz_poly
import sympy as sp

ring = fmpz_mpoly_ctx.get(('t','w','z'))
t,w,z = ring.gens()
R = -1
P,Q = R+t*(2-t*w),1+R*w*(2-t*w)
D,S = P+R*Q,Q+P*z
J,K = (1-t)**2,(1-w)**2
C = P*Q*((2-t)+z*(2-w))
U = C-t*(1-t)*D-P*S
V = C-w*(1-w)*D*z-Q*S
a = (1+t)*J*D+U-J*C
b = (1+w)*K*D*z+V-K*C
F = a*a-4*t*t*D*J*U
G = b*b-4*w*w*D*K*V*z
H = K*z*R*U-J*V
L = -J*K*S*(P+Q*z)+2*K*z*U+2*J*V-(w*K*z*a+t*J*b)+2*(t+w)*z*J*K*D


def exact(f,g):
    q,r = divmod(f,g)
    assert not r
    return q


def row(f):
    assert f.degrees()[2]==2
    return f.subs({'z':0}),f.derivative('z').subs({'z':0}),exact(f.derivative('z').derivative('z'),2)


def det(X,Y,Z):
    a,b,c = row(X)
    d,e,f = row(Y)
    g,h,i = row(Z)
    return a*(e*i-f*h)+b*(f*g-d*i)+c*(d*h-e*g)


def unpack(f):
    d = [fmpz_poly() for _ in range(int(f.degrees()[0])+1)]
    for (i,j,k),c in f.terms():
        assert k==0
        d[int(i)][int(j)] = c
    return d


def result(f,g):
    a,b = unpack(f),unpack(g)
    n = int(f.degrees()[0]*g.degrees()[1]+f.degrees()[1]*g.degrees()[0])
    def ev(x):
        left = fmpz_poly([h(x) for h in a])
        right = fmpz_poly([h(x) for h in b])
        assert left.degree()==len(a)-1 and right.degree()==len(b)-1
        return left.resultant(right)
    # Newton interpolation at 9 through 9+n with an extra check at 10+n.
    vals = [ev(i+9) for i in range(n+2)]
    out,basis,den = fmpz_poly(),fmpz_poly([1]),1
    for i in range(n+1):
        assert vals[0]%den==0
        out += basis*(vals[0]//den)
        vals = [v-u for u,v in zip(vals,vals[1:])]
        basis *= fmpz_poly([-i-9,1])
        den *= i+1
    assert vals==[0]
    print('Sylvester bound',n,'degree',out.degree())
    return out


if __name__=='__main__':
    m=t*w-1
    f=exact(det(G,H,L),Q*J*K*m**2*(w-1))
    g=exact(det(F,H,L),P*J*K*m**2*(t-1))
    A=exact(G.resultant(L,2),(Q*K)**2*m)
    B=exact(H.resultant(L,2),P*Q*J**2*K**2*m*D)
    assert [p.degrees() for p in [f,g,A,B]]==[(13,15,0),(15,13,0),(23,25,0),(12,12,0)]
    s,r = result(f,g),result(A,B)
    assert (s.degree(),r.degree())==(320,508)
    h = s.gcd(r)
    X = fmpz_poly([0,1])
    assert h==h.content()*X**50*(X-1)**70*(X**2+X-1)**26*(X**2-3*X+1)**5
    print('Primitive gcd of degree 182 verified.')
    T,W = sp.symbols('t w')
    def cv(p):
        return sum(int(v)*T**int(i)*W**int(j) for (i,j,k),v in p.terms())
    end = [cv(p) for p in [f,g,A,B,(t*t-3*t+1)*(t*t+t-1),(w*w-3*w+1)*(w*w+w-1)]]
    gb = sp.groebner(end,T,W,domain=sp.QQ,order='lex')
    assert list(gb)==[T-W,W**2+W-1]
    for p in (P,Q,D):
        assert gb.reduce(cv(p))[1]==0
    print('Terminal basis verified. The remainders of P, Q and D are zero.')
