"""The four quadratics of GST v3.129 (40), (45)-(46) have rank at least two."""
import limit
from math import comb, factorial
import sympy as sp
from flint import fmpz, fmpz_poly, fmpz_mpoly_ctx

ring = fmpz_mpoly_ctx.get(('z', 'R', 't', 'w'))
z, R, t, w = ring.gens()
P, Q = R+t*(2-t*w), 1+R*w*(2-t*w)
D, S = P+R*Q, Q+P*z
J, K = (1-t)**2, (1-w)**2
C = P*Q*(2-t+z*(2-w))
U, V = C-t*(1-t)*D-P*S, C-w*(1-w)*D*z-Q*S
a, b = (1+t)*J*D+U-J*C, (1+w)*K*D*z+V-K*C
F, G = a*a-4*t*t*D*J*U, b*b-4*w*w*D*K*z*V
H = K*z*R*U-J*V
L = -J*K*S*(P+Q*z)+2*K*z*U+2*J*V-w*K*z*a-t*J*b+2*(t+w)*z*J*K*D


def exact(f, g):
    h, rem = divmod(f, g)
    assert not rem
    return h


def coefficients(f):
    assert f.degrees()[0] <= 2
    return f.subs({'z':0}), f.derivative('z').subs({'z':0}), exact(f.derivative('z').derivative('z'), 2)


def minor(f, g, i, j):
    u, v = coefficients(f), coefficients(g)
    return u[i]*v[j]-u[j]*v[i]


def reflect(f, n):
    # R^n z^2 f(1/z,1/R,w,t).
    assert f.degrees()[0] <= 2 and f.degrees()[1] <= n
    return ring.from_dict({(2-i,n-j,b,a):c for (i,j,a,b),c in f.terms()})


def resultant_t(f, g):
    # Exact integer interpolation in w. Check degrees at every node.
    n = int(f.degrees()[2]*g.degrees()[3]+f.degrees()[3]*g.degrees()[2])
    def unpack(h):
        out = [fmpz_poly() for _ in range(h.degrees()[2]+1)]
        for (a,b,i,j), c in h.terms():
            assert a == b == 0
            out[int(i)][int(j)] = c
        return out
    left, right = unpack(f), unpack(g)
    def value(s):
        A,B = (fmpz_poly([p(s) for p in row]) for row in (left, right))
        assert A.degree()+1 == len(left) and B.degree()+1 == len(right)
        return A.resultant(B)
    def tree(i, j):
        if i == j:
            term = (-1)**(n-i)*comb(n,i)*value(7+i)
            return fmpz_poly([-7-i,1]), fmpz_poly([term])
        k = (i+j)//2
        p,u = tree(i,k)
        q,v = tree(k+1,j)
        return p*q, p*v+q*u
    num = tree(0,n)[1]
    den = fmpz(factorial(n))
    h = num//den
    assert h*den == num and h(n+8) == value(n+8)
    print('Sylvester bound', n, 'degree', h.degree(), 'extra node', n+8, flush=True)
    return n, h


def verify():
    assert (reflect(F,4), reflect(G,4), reflect(H,3), reflect(L,2)) == (G,F,-H,L)
    print('Reflection and column reversal verified.')
    T, W, m, n = t-1, w-1, t*w-1, (t*w)**2-3*t*w+1
    f = [exact(minor(H,L,0,2), P*Q*J*K),
         exact(minor(H,L,0,1), Q*T*J*K),
         exact(minor(H,L,1,2), P*W*J*K),
         exact(minor(L,F,1,2), P**2*T*W),
         exact(minor(H,G,0,1), Q**2*T*W)]
    assert [h.degrees()[1:] for h in f] == [(3,6,6),(4,8,6),(4,6,8),(4,11,11),(5,10,10)]
    print('Five divided minors verified.')
    powers = [(5,3,4), (3,5,4), (5,1,6), (1,5,6)]
    h = [exact(f[0].resultant(g,'R'), T**i*W**j*m**6*n**k)
         for g, (i,j,k) in zip(f[1:], powers)]
    assert [g.degrees()[1:] for g in h] == [(0,21,20),(0,20,21),(0,29,28),(0,28,31)]
    print('Four divided resultants verified.')
    bound1, A = resultant_t(h[0], h[2])
    bound2, B = resultant_t(h[1], h[3])
    assert (bound1, A.degree(), bound2, B.degree()) == (1168,1071,1208,1105)
    M = A.gcd(B)
    X = fmpz_poly([0,1])
    assert M//M.content() == X**87*(X-1)**147*(X*X+X-1)**3*(X*X-3*X+1)**14
    print('Primitive gcd verified, degree', M.degree())
    x,y = sp.symbols('t w')
    def E(s):
        return (s*s+s-1)*(s*s-3*s+1)
    rem = h[0]%E(t)%E(w)
    reduced = sp.Poly.from_dict({(int(i),int(j)):int(c) for (_,_,i,j),c in rem.terms()},
                                (x,y), domain=sp.QQ).as_expr()
    gb = sp.groebner([E(x), E(y), reduced], x, y, order='lex', domain=sp.QQ)
    assert list(gb) == [x-y, y*y+y-1]
    def final(g):
        return g.compose(z,R,w,w)%(w*w+w-1)
    assert final(f[0]) == (27-44*w)*(R+1)**3
    assert final(P) == final(Q) == R+1
    print('Lexicographic basis, final minor and P = Q = R+1 verified.')


if __name__ == '__main__':
    verify()
