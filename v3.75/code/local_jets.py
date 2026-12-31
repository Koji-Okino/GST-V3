"""Exact local tests of the five residual Wronskians. Python 3.10+, Linux."""
from itertools import combinations
from math import prod
import resource

soft, hard = resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,
                   (min(x for x in (soft, hard, 27_500_000_000) if x >= 0), hard))
if not __debug__:
    raise RuntimeError("Run without -O")

V = (1, 2, 3, 4, 5)
E = tuple(combinations(V, 2))


class Jet(tuple):
    """Ascending coefficients modulo t^N, with N set separately for each case."""
    def __new__(cls, values):
        a = tuple(values)
        return super().__new__(cls, (a + (0,) * N)[:N])

    def __add__(self, b):
        return Jet(x+y for x,y in zip(self,b))

    def __sub__(self, b):
        return Jet(x-y for x,y in zip(self,b))

    def __rmul__(self, c):
        return Jet(c*x for x in self)

    def __mul__(self, b):
        a = [0]*N
        for i,x in enumerate(self):
            if x:
                for j,y in enumerate(b[:N-i]):
                    a[i+j] += x*y
        return Jet(a)

    def derivative(self):
        return Jet(i*self[i] for i in range(1,N))

    def order(self):
        return next((i for i,x in enumerate(self) if x), N)


def root(p):
    """p = c t^(2s) (1 + 4t A). Its normalized square root is integral."""
    k = p.order()
    assert k < N and k % 2 == 0
    c = p[k]
    assert all(x % (4*c) == 0 for x in p[k+1:])
    a = [1]
    for i in range(1,N-k):
        d = p[i+k]//c - sum(a[j]*a[i-j] for j in range(1,i))
        assert d % 2 == 0
        a.append(d//2)
    b = Jet([0]*(k//2) + a)
    assert c*(b*b) == p
    return c,b


def quotient(p, z, length):
    s = z.order()
    assert p.order() >= s and s+length <= N and z[s] == 1
    a = []
    for i in range(length):
        a.append(p[s+i] - sum(a[j]*z[s+i-j] for j in range(i)))
    return Jet(a)


def determinant(f, labels):
    """Rows (1, f_i, f_i^2, f_i'), expanded along the last column."""
    d = Jet([])
    for pos,i in enumerate(labels):
        rest = [j for j in labels if j != i]
        minor = prod(f[k]-f[j] for j,k in combinations(rest,2))
        d = d + (-1)**(3+pos)*(f[i].derivative()*minor)
    return d


def check(edge, m, r):
    global N
    # Only one root b_ij has positive order. Allow a loss of m in forming
    # that root, one on differentiation and m on dividing by Z.
    length = 2*m+2
    N = length+2*m+1
    one = Jet([1])
    def power(d):
        return Jet([0]*d+[1])

    # All five f_i are compositions in t^r, with r dividing 2m.
    # One pair coalesces to order 2m. The units vary independently of r.
    a,d = edge
    f = {i:i*one + (4*i**3)*power(r) + (4*i**4)*power(2*r) for i in V}
    f[d] = f[a] + 480*power(2*m)*(one + 4*power(r))
    u = {i:(i+1)*Jet([1,4*i,4*(i+1)]) for i in V}
    b,c,Q = {},{},{}
    for i,j in E:
        p = u[i]*u[j]*(f[j]-f[i])
        c[i,j],b[i,j] = root(p)
        c[j,i] = -c[i,j]
        assert b[i,j].order() == (m if (i,j) == edge else 0)
    for i,j in E:
        Q[i,j] = c[i,j]*b[i,j]*prod(b[e] for e in E if i not in e and j not in e)

    w = {}
    for i in V:
        labels = [s for s in V if s != i]
        j,k,l,n = labels
        U = b[j,k]*b[l,n]
        T = b[j,l]*b[k,n]
        Z = b[j,n]*b[k,l]
        alpha,beta = c[j,k]*c[l,n], c[j,l]*c[k,n]
        factor = (-1)**(i-1)*prod(c[i,s] for s in labels)
        W = quotient(U.derivative()*T - U*T.derivative(), Z, length)
        w[i] = (factor*alpha*beta)*W
        # Check sign and normalization against the derivative determinant.
        D = determinant(f, labels)
        units = prod(u[s] for s in labels)
        assert (2*w[i]*U*T*Z - factor*D*units*units).order() >= length
        assert w[i].order() == (r-1 if i in edge else m-1)

    for i,j,k in combinations(V,3):
        assert (Q[i,j]*w[k] - Q[i,k]*w[j] + Q[j,k]*w[i]).order() >= length
    common = min(x.order() for x in w.values())
    assert common == min(m,r)-1
    return m-1-common


if __name__ == "__main__":
    h = [check(e,m,r) for m in (1,2,3,6) for r in range(1,2*m+1)
         if (2*m)%r == 0 for e in E]
    count = len(h)
    print(f"Local jets: {count} cases, {sum(t > 0 for t in h)} with h > 0.")
    print(f"Square roots {10*count}, normalized determinants {5*count}, "
          f"Q relations {10*count}, outside orders {3*count}.")
    print("Local series only. No global sextic example is asserted.")
