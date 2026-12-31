"""Small exact tests for both specializations in Lemma 3 and the weights in (45)."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name('limit.py')))
from math import gcd
from sympy import Matrix, Rational, Poly, symbols, diff, expand, cancel
from flint import fmpq, fmpq_mpoly_ctx

def series(x, e, m, limit):
    f = [1]
    for j in range(1,limit+1):
        f.append(expand(sum(Rational((e+m)*i-e*j,e*j)*x[i]*f[j-i]
                            for i in range(2,min(e,j)+1))))
    return f


def nondivisible(e,m,q):
    d = gcd(e,m)
    assert d > 1 and q%d and q > m
    a = e//d
    x = [0,0,*symbols(f'x2:{e+1}')]
    z,u,v,alpha,beta = symbols('z u v alpha beta')
    V = 1+u*z**2+(v*z**3 if d>2 else 0)
    W = Poly(V**a,z)
    subs = {x[i]:W.nth(i) for i in range(2,e+1)}
    C = series(x,e,q,q+4)
    test = C[q+4]+(2*alpha*x[2]*C[q+2]+3*beta*x[3]*C[q+1])/e
    def B(f,i,j,k,l):
        return expand((diff(f,x[i],x[j])-diff(f,x[k],x[l])).subs(subs))
    first = (3,5,4,4) if d>=3 else (3,6,4,5)
    second = (2,5,3,4)
    for g in series(x,e,m,m+e-1)[m+1:]:
        assert not expand(g.subs(subs))
        assert all(not expand(diff(g,t).subs(subs)) for t in x[2:])
        assert not B(g,*first) and not B(g,*second)
    # Expand V^(q/d-a) independently by the ordinary binomial theorem.
    def R(h):
        n = q+1-h
        terms = term = 1
        for j in range(1,n//2+1):
            term = term*(Rational(q,d)-a-j+1)*(V-1)/j
            terms += term
        return Poly(terms,z).nth(n)
    l = first[1]
    assert R(l) and R(4) and R(2)
    assert not expand(B(test,*first)-3*q*beta*R(l)/e**2)
    assert not expand(B(test.subs(beta,0),*second)-2*q*alpha*R(4)/e**2)
    assert not expand(diff(C[q+4],x[5]).subs(subs)-q*R(2)/e)
    print('Partial derivatives PASS',e,m,q)


def divisible(d):
    # a=3, b=4, Q=5. V_1 has coefficients u,v and V_2 has w,t.
    # Work in weights <=6, <=3. D_4 imposes uv=0 and v^2=2u^3/9.
    R = fmpq_mpoly_ctx.get(('u','v','w','t'))
    one = R.term(1,(0,0,0,0))
    u,v,w,t = R.gens()
    def reduce(f):
        out = 0*one
        for (i,j,k,l),c in f.to_dict().items():
            if 2*i+3*j>6 or 2*k+3*l>3 or i*j:
                continue
            if j==2:
                i,j,c = 3,0,c*fmpq(2,9)
            out += R.term(c,(i,j,k,l))
        return out
    def power(P,m,n):
        e = len(P)-1
        f = [one]
        for j in range(1,n+1):
            f.append(reduce(sum(((e+m)*i-e*j)*P[i]*f[j-i]
                                  for i in range(1,min(j,e)+1))/(e*j)))
        return f
    V = [one,0*one,u,v]
    assert not any(power(V,4,6)[5:])
    c1 = power(V,5,6)[6]
    assert c1
    # Shifts 1,-1 and optionally 0. Expand the whole product W first.
    left = [one,-3*one,3+u,-1-u+v]
    right = [one,3*one,3+w,1+w+t]
    e,m,q = 3*d,4*d,5*d
    W = [0*one]*(e+1)
    for i,P in enumerate(left):
        for j,Q in enumerate(right):
            W[i+j] += P*Q
    assert not W[1] and not any(power(W,m,m+e-1)[m+1:])
    f = power(W,q,q+4)
    actual = [f[q+4], 2*W[2]*f[q+2]/e, 3*W[3]*f[q+1]/e]
    factor = reduce(c1*(32+fmpq(5,3)*(8*w+4*t)))
    expected = [factor,reduce(-factor*(2-2*w/3)/d),reduce(-factor*(2*w-t)/d)]
    def top(f):
        return {a:c for a,c in reduce(f).to_dict().items() if a[:2]==(3,0)}
    assert list(map(top,actual)) == list(map(top,expected))
    cols = [top(f) for f in actual]
    assert all(c for c in cols)
    assert [len(c) for c in cols]==[3,3,2]
    # The three coefficient columns are independent over Q.
    from flint import fmpq_mat
    assert fmpq_mat([[c.get((3,0,i,j),0) for c in cols]
                      for i,j in [(0,0),(1,0),(0,1)]]).rank()==3
    print('Two factors PASS',e,m,q)


def weights():
    a,b,c,x,y = symbols('a b c x y')
    nodes = [-(b*x+c*y)/a,x,y]
    forms = [sum(nodes)**2,sum(z*z for z in nodes),
             sum(w*z*z for w,z in zip((a,b,c),nodes))]
    mat = Matrix([[expand(p).coeff(x,i).coeff(y,2-i) for i in range(3)] for p in forms])
    assert not cancel(mat.det()+2*(a+b+c)*(a-b)*(a-c)*(b-c)/a**3)
    print('Unnormalized determinant factor a+b+c PASS')


if __name__=='__main__':
    for args in [(5,10,11),(6,8,9),(6,9,10)]:
        nondivisible(*args)
    for d in (2,3):
        divisible(d)
    weights()
