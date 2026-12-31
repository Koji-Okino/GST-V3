"""Exact algebra used in the two degree counts. No enumeration of forms."""
from rebuild import ROOT
from itertools import combinations, combinations_with_replacement
from sympy import Rational as Q, cancel, expand, symbols, prod, Matrix

if not __debug__:
    raise RuntimeError("Run without -O")


def same(x, y):
    assert cancel(x-y) == 0, (x, y)


def quartic():
    def ratio(y):
        assert len(y) == 5 and sum(y) == 0
        return Q(sum(x**4 for x in y), sum(x**2 for x in y)**2)
    data = [(4,-1,-1,-1,-1), (3,3,-2,-2,-2), (0,0,0,1,-1), (1,1,-1,-1,0)]
    assert list(map(ratio, data)) == [Q(13,20), Q(7,30), Q(1,2), Q(1,4)]
    # Arbitrary centered variation in the four-dimensional hyperplane.
    z,t = symbols("z t")
    w = symbols("w:4")
    y = [z*x+t*r for x,r in zip(data[1], w+(-sum(w),))]
    Phi = expand(30*sum(x**4 for x in y)-7*sum(x**2 for x in y)**2)
    same(Phi.coeff(t,0), 0)
    same(Phi.coeff(t,1), 0)
    print("Stationary values: 13/20, 7/30, 1/2, 1/4. Centered quartic vanishes to order >= 2.")


def algebra():
    a,b,c,d = symbols("a b c d")
    for n in range(4):
        def L(x,y): return cancel((x**n-y**n)/(x-y))
        same(L(a,b)+L(c,d)-L(a,d)-L(c,b), int(n==3)*(a-c)*(b-d))
        same((L(a,b)-L(b,c))/(a-c),int(n==2)+int(n==3)*(a+b+c))
    for n in range(3):
        same(sum(x**n/prod(x-y for y in (a,b,c) if x!=y) for x in (a,b,c)),int(n==2))
    r,u,v = symbols("r u v")
    A = 2*r/(u-v)**2
    B = r/(u-v)-(2*u+v)*A
    same(B,-3*r*(u+v)/(u-v)**2)
    def resK(x): return A*(x-2*u-3*v)/2 - 2*B/3
    same(resK(u),r/(u-v))
    same(resK(v),0)
    same((c-a)*(d-b),(b-a)*(d-c)+(d-a)*(c-b))
    print("Three Lagrange moments, four monomials, pair residues and crossing identity verified.")


def degrees():
    edges = tuple(combinations(range(5),2))
    alpha = symbols("a:5")
    m = sum(alpha)
    beta = {(i,j): m-alpha[i]-alpha[j] for i,j in edges}
    same(sum(beta.values()),6*m)
    M = Matrix([[int(len(set(p)&set(q))==1) for q in edges] for p in edges])
    assert M.rank()==10
    for i,j in edges:
        sep = sum(w for e,w in beta.items() if (i in e)!=(j in e))
        same(sep,4*m-alpha[i]-alpha[j])
        same(sum(w for e,w in beta.items() if i in e),3*m-3*alpha[i])
        same(2*sep+(2*alpha[i]-4*m)+(2*alpha[j]-4*m),0)
    m,a = symbols("m a")
    lower = -(7*a+2*a-4*m)/3
    upper = m-3*a-2
    same(lower-upper, m/3+2)
    profiles = [t for t in combinations_with_replacement(range(2,13,2),5) if sum(t)==12]
    assert profiles == [(2,2,2,2,4)]
    print("Separation matrix rank 10. All pair counts and residue sums verified.")
    print("Degree 36: unique sorted positive even profile (2,2,2,2,4).")
    print("Symbolic excess of lower over upper bound: m/3 + 2.")
    print("n  alpha  incident  upper  lower")
    for n,k,E,hi,lo in [(30,2,24,2,Q(22,3)),(36,4,24,-2,4),(36,2,30,4,10),
                        (48,4,36,2,Q(28,3)),(54,4,42,4,12)]:
        env = {m:n//3,a:k}
        assert (n-3*k,upper.subs(env),lower.subs(env))==(E,hi,lo)
        print(n,k,E,hi,lo)


if __name__ == "__main__":
    quartic()
    algebra()
    degrees()
