"""Two exact tests. No ranks, examples or coefficients read from stored tables."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from functools import cache
from math import comb, gcd
from sympy import QQ, Matrix, Poly, Rational, binomial, expand, groebner, symbols


def series(e, n, w, xs):
    """Binomial expansion through weight w in z = 1/T."""
    z = symbols("z")
    p = Poly(sum(x*z**i for i, x in enumerate(xs, 2)), z)
    v = Poly(1, z)
    total = v
    for j in range(1, w//2+1):
        v = (v*p).rem(Poly(z**(w+1), z))
        total += v*binomial(Rational(n,e),j)
    return [total.nth(i) for i in range(w+1)]


def ring(e, m):
    xs = symbols(f"x2:{e+1}")
    c = series(e, m, m+e-1, xs)
    return xs, c, groebner(c[m+1:], *xs, domain=QQ, order='grevlex')


def standard_monomials(gb):
    """Breadth-first enumeration outside the leading monomial ideal."""
    assert gb.is_zero_dimensional
    leads = [g.LM(order=gb.order).exponents for g in gb.polys]
    out = [(0,)*len(gb.gens)]
    seen = set(out)
    for a in out:
        for i in range(len(a)):
            b = a[:i]+(a[i]+1,)+a[i+1:]
            if b in seen:
                continue
            seen.add(b)
            if not any(all(u <= v for u, v in zip(c,b)) for c in leads):
                out.append(b)
    return out


def hankel_rank(e, q, k, xs, gb, basis):
    coeff = series(e, q, q+2*k-1, xs)[q+1:]
    monos = [Poly.from_dict({a:1}, *xs, domain=QQ).as_expr() for a in basis]
    blocks = []
    for c in coeff:
        cols = [Poly(gb.reduce(c*m)[1], *xs).as_dict() for m in monos]
        blocks.append(Matrix([[col.get(a,0) for col in cols] for a in basis]))
    return Matrix.vstack(*(Matrix.hstack(*blocks[i:i+k]) for i in range(k))).to_DM().rank()


def moment_rank(e, m, r):
    """Apply the full operator (5), scaling each moment by X0^(weight-length)."""
    @cache
    def F(p):
        if not p:
            return 1
        total = 0
        for i, h in enumerate(p):
            rest = p[:i]+p[i+1:]
            if h == 1:
                total += r*F(rest)
            else:
                j = h-1
                total += h*(e*m+r-j*(e+m))*F(tuple(sorted(rest+(j,))))
                for s in range(1,j):
                    total += h*e*m*F(tuple(sorted(rest+(s,j-s))))
            for t, l in enumerate(rest):
                merged = rest[:t]+rest[t+1:]+(h+l-1,)
                total -= h*l*F(tuple(sorted(merged)))
        assert total % sum(p) == 0
        return total//sum(p)

    p = [()]
    for h in range(1,r+1):
        p.extend([a+(h,)*j for a in p for j in range(1,(r-sum(a))//h+1)])
    mat = Matrix([[F(tuple(sorted(a+b))) for b in p] for a in p])
    assert all(mat[i,j] == 0 for i,a in enumerate(p) for j,b in enumerate(p)
               if sum(a)+sum(b) > r)
    F.cache_clear()
    return mat.to_DM().rank()


def check_dimensions():
    count = 0
    print("Eq. (17): e m q k r dim(A) rank(H) rank(M_r) dim(L)")
    for e in range(2,5):
        for m in range(e+1,8):
            if gcd(e,m) != 1:
                continue
            xs, _, gb = ring(e,m)
            basis = standard_monomials(gb)
            assert len(basis)*(e+m) == comb(e+m,e)
            f = e*m-e-m
            for i in range(m):
                for j in range(e):
                    r = i*e+j*m
                    if r >= f or r > 9:
                        continue
                    q, k = f-r, (i+1)*(j+1)
                    h = hankel_rank(e,q,k,xs,gb,basis)
                    moment = moment_rank(e,m,r)
                    dim = k*len(basis)-h
                    assert dim > 0 and dim == k*comb(e+m,e)//(e+m)-moment
                    print(e,m,q,k,r,len(basis),h,moment,dim)
                    count += 1
    assert count == 27
    print("Eq. (17) over Q:", count, "cases PASS")


def check_endpoints():
    xs, power, gb = ring(4,6)
    T, u, v = symbols("T u v")
    W = T**4+sum(c*T**(4-i) for i,c in enumerate(xs,2))
    Z = sum(power[i]*T**(6-i) for i in range(7))

    def divide(numer,denom):
        # Divide in T and reduce every coefficient modulo D_6.
        quotient, rem = Poly(numer,T).div(Poly(denom,T))
        assert all(gb.reduce(c)[1] == 0 for c in rem.all_coeffs())
        return sum(gb.reduce(c)[1]*T**j for (j,),c in quotient.terms())

    assert divide(Z**2,W**3) == 1
    # First endpoint: one variable. Other endpoint: D_u D_v at kappa = 2/3.
    f = W.subs(T,T+u)*W.subs(T,T+v)
    dv = f.diff(v)  # f is symmetric
    delta = Poly(dv-dv.xreplace({u:v,v:u}), u).exquo(Poly(u-v,u)).as_expr()
    paired = (dv.diff(u)-Rational(2,3)*delta).subs({u:0,v:0})
    g = divide(W*Z.diff(T)/6,Z)
    gp = divide(Z*paired/Poly(paired,T).LC(), W**2)
    # S = Z/W. Verify clearing directly for both normalized endpoints.
    divide(Z*g,W)
    divide(Z*gp,W)
    G = expand(-g.subs(T,-T))
    Gp = expand(gp.subs(T,-T))
    x2,x3,x4 = xs
    assert G == T**3+T*x2/2-x3/4
    assert Gp == T**4+3*T**2*x2/5-3*T*x3/10+x2**2/40+x4/10
    c,d,C,D = [-2*G.coeff(T,1).coeff(x2), -4*G.coeff(T,0).coeff(x3)/3,
               -2*Gp.coeff(T,2).coeff(x2), -4*Gp.coeff(T,1).coeff(x3)/3]
    assert (c,d,C,D) == (-1,Rational(1,3),Rational(-6,5),Rational(2,5))
    det = Matrix([[3+2*c,C-c],[2*c+3*d,D-d]]).det()
    assert det == Rational(-2,15)
    print("(4,6,2) full endpoints in x = -T, coefficients", c,d,C,D, "determinant",det,"PASS")


if __name__ == '__main__':
    check_endpoints()
    check_dimensions()
