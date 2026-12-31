"""Check the weighted local orders and colengths in GST v3.141.

Dependencies are the exact integer computations in corners140.py and
endpoint137.py. The calculation does not use F139.json or finite fields.
Run with python -B code/weighted141.py from the distribution root.
"""
import limit
from math import gcd
from flint import fmpz_poly
from corners140 import CASES, INF, prepare, lower
from endpoint137 import tests, t, r, z, v, X, Y

# For each point start with the ordinary order in v3.140 (52).
# Each further tuple is (weight of x, weight of w, target, layers).
# Here x,w are the first and second local coordinates, except that
# x = u, w = v-u at the origin. The order of a point's tests matters.
ORDERS = {
    (0,0): [(1,2,88,4), (2,3,163,8), (3,4,231,14), (1,3,92,4),
            (3,5,254,12), (4,5,295,18), (2,5,181,9), (1,4,93,5)],
    (1,1): [(1,2,13,2), (2,1,13,2)],
    (INF,INF): [(1,2,60,14), (2,1,58,14)],
    (INF,1): [(1,2,74,11), (2,1,67,15)],
    (1,INF): [(1,2,66,15), (2,1,72,9)],
    (INF,-1): [(1,2,66,12), (2,1,55,14)],
    (-1,INF): [(1,2,54,12), (2,1,64,12)],
    (0,INF): [(1,2,7,12), (2,1,6,12)],
    (INF,0): [(1,2,6,12), (2,1,7,13)],
}


def label(a):
    return 'inf' if a is INF else str(a)


def denominator(a, b, x, w):
    """Exact order of the local denominator B in v3.140 (39)."""
    one = x**0

    def chart(point, y):
        return (one,y) if point is INF else (point+y,one)

    def phi(p, q):
        h = (7*p**6 - 3*p**5*q - 13*p**4*q**2 + 37*p**3*q**3
             - 44*p**2*q**4 + 28*p*q**5 - 8*q**6)
        omega = p*(p+q)*(2*p-q)*(p*p+q*q)*h
        return omega**4*p**5*(p*p+q*q)*(2*p-q)

    p,q = chart(a,x)
    s,w = chart(b,w)
    f = phi(p,q)*phi(s,w)*(p*w-q*s)*(p*p-q*q)
    f *= ((p*p-q*q)*s-p*p*w)*((s*s-w*w)*p-s*s*q)
    assert f
    return next(i for i,k in enumerate(f.coeffs()) if k)


def normalize(rows, q, A, B, h):
    """Recover weighted row minima from the ordinary row shifts.

    A stored n equals i+j minus the ordinary row minimum. Thus
    A*n+(B-A)*j differs from A*i+B*j by a constant on that row.
    """
    q *= A
    layers = []
    for row in rows:
        shift = min(A*n+(B-A)*j for n,j,col,k in row)
        q += shift
        layers.append([(A*n+(B-A)*j-shift,j,col,k) for n,j,col,k in row
                       if A*n+(B-A)*j < shift+h])
    return layers,q


def specialize(rows, c, h):
    """Substitute (x,w)=(t^A,c t^B) after removing the row minima."""
    lo = min(j for row in rows for n,j,col,k in row)
    hi = max(j for row in rows for n,j,col,k in row)
    powers = {j:c**(j-lo) for j in range(lo,hi+1)}
    matrix = [[0]*(55*h) for _ in rows]
    for dest,row in zip(matrix,rows,strict=True):
        for n,j,col,k in row:
            assert 0 <= n < h
            dest[55*n+col] += k*powers[j]
    return matrix


def samples(known, A, B, m):
    """Count possible w exponents in each lower weighted degree.

    Within a fixed weight d they form an arithmetic progression of
    step A. After removing the lowest power of c, interpolate in c^A.
    """
    assert gcd(A,B) == 1
    maximum = 0
    for d in range(m):
        exponents = []
        for j in range(d//B+1):
            i,rem = divmod(d-B*j,A)
            if not rem and all(a*i+b*j >= k for a,b,k in known):
                exponents.append(j)
        if exponents:
            assert exponents == list(range(exponents[0],exponents[-1]+1,A))
            maximum = max(maximum,len(exponents))
    return maximum


def verify_weights():
    T = fmpz_poly([0,1])
    polynomials = list(tests())
    assert len(polynomials) == 26
    sheared = [(name,f.compose(t,r,z,z+v,X,Y)) for name,f in polynomials]
    known = {ab:[(1,1,case[3])] for ab,case in CASES.items()}
    total = 0
    print('a b A B m h curves q d r')
    for (a,b),sequence in ORDERS.items():
        origin = (a,b) == (0,0)
        rows,ordinary = prepare(sheared if origin else polynomials,a,b)
        for A,B,m,h in sequence:
            count = samples(known[a,b],A,B,m)
            assert count > 0
            layers,q = normalize(rows,ordinary,A,B,h)
            values = set()
            for c in range(3,3+count):
                w = c*T**B
                d = denominator(a,b,T**A,w+T**A if origin else w)
                certified = lower(specialize(layers,c,h))
                offset = q-d-99*A*(a is INF)-97*B*(b is INF)
                assert offset+certified >= m, (a,b,A,B,c,m)
                values.add((d,certified))
            assert len(values) == 1
            d,certified = values.pop()
            print(label(a),label(b),A,B,m,h,count,q,d,certified,flush=True)
            total += count
            known[a,b].append((A,B,m))
    assert total == 162
    print('Curves checked:',total)
    return known


def frontier(conditions):
    """Minimal j for each i through the first zero."""
    last = max((m+A-1)//A for A,B,m in conditions)
    f = [max([0]+[(m-A*i+B-1)//B for A,B,m in conditions])
         for i in range(last+1)]
    assert f[-1] == 0 and min(f[:-1]) > 0
    return f


def colengths(first, second):
    f,g = frontier(first),frontier(second)
    # The product has the min-plus convolution as its frontier.
    h = [min(f[j]+g[i-j] for j in range(max(i-len(g)+1,0),min(i+1,len(f))))
         for i in range(len(f)+len(g)-1)]
    N = max(i+k for i,k in enumerate(h) if k)
    return N,sum(f),sum(g),sum(h),sum(h)-sum(f)-sum(g)


def verify_counts(known):
    totals = {b:[0,0] for b in (0,1,-1,INF)}
    print('a b N colength(M) colength(N) colength(product) lower')
    for (a,b),first in known.items():
        if (a,b) == (0,0):
            # Reflection sends (x,w) to (x+w,-w). Divide by -w.
            assert all(B >= A for A,B,m in first)
            second = [(A,B,m-B) for A,B,m in first]
        elif a == b:
            # Reflection interchanges the axes. Divide by x-w up to sign.
            lookup = {(A,B):m for A,B,m in first}
            second = [(A,B,min(m,lookup[B,A])-min(A,B)) for A,B,m in first]
        else:
            second = [(B,A,m) for A,B,m in known[b,a]]
        values = colengths(first,second)
        print(label(a),label(b),*values)
        totals[b][0] += values[0]
        totals[b][1] += values[-1]
    jets,orders = zip(*totals.values())
    assert jets == (199,174,130,407) and max(jets) <= 647
    assert orders == (4730,4075,2660,9055)
    assert 209312-sum(orders) == 188792
    print('Jet lengths at 0, 1, -1, infinity:',*jets)
    print('Removed orders at 0, 1, -1, infinity:',*orders)
    print('Total removal:',sum(orders),'remaining degree:',209312-sum(orders))


if __name__ == '__main__':
    verify_counts(verify_weights())
