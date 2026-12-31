"""Second check of the two terminal computations by rational lexicographic bases."""
import limit
from restrictions131 import f, g, D, phi, t, w, m, n
import sympy as sy

from coefficients131 import Ephi, E

X,Y,Z = sy.symbols('X Y Z')


def expr(p, power=0):
    return sy.Poly.from_dict({(int(i),int(j)):int(c) for (_,r,i,j),c in p.terms()
                              if r==power},(X,Y),domain=sy.QQ).as_expr()


def verify(coeffs,exceptional):
    from octics131 import minor
    E0 = sy.Poly.from_list(coeffs[::-1],gens=X,domain=sy.QQ)
    assert E0.is_sqf
    factors = E0.factor_list()[1]
    targets = [phi] if exceptional else [minor((0,1,8)),minor((0,7,8))]
    def at(p,x):
        return sum(int(c)*x**i for i,c in enumerate(reversed(p.all_coeffs())))
    pairs = survived = final = 0
    for p,_ in factors:
        for q,_ in factors:
            pairs += 1
            # Reduce by the two univariate equations before building the basis.
            pt, qw = at(p,t),at(q,w)
            def reduce_poly(z):
                for b in (pt,qw):
                    c = int(next(iter(b.terms()))[1])
                    z = (z*c**(int(z.total_degree())+1))%b
                return expr(z)
            basis = sy.groebner([expr(pt),expr(qw)]+[reduce_poly(a) for a in targets],
                                X,Y,order='lex',domain=sy.QQ)
            if list(basis)==[1]:
                continue
            survived += 1
            if basis.reduce(expr(m*n))[1]==0:
                continue
            assert exceptional and p.degree()==q.degree()==10
            assert len(basis)==2 and basis[0].as_poly(X).degree()==1
            def poly(z):
                return sum(Z**j*basis.reduce(expr(z,j))[1] for j in range(z.degrees()[1]+1))
            gb = sy.groebner([basis[1],poly(f),poly(g)],Z,Y,order='lex',domain=sy.QQ)
            assert len(gb)==2 and gb[0].as_poly(Z).degree()==2
            assert gb.reduce(poly(D**2))[1]==0
            final += 1
    print('Degree',E0.degree(),'ordered factor pairs',pairs,'proper ideals',survived,
          'requiring the D^2 test',final,flush=True)
    assert final == int(exceptional)


if __name__ == '__main__':
    verify(Ephi,True)
    verify(E,False)
