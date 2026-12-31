"""Independent scalar check of the projected resultant certificate for v3.97.

Run with Python 3 and assertions enabled. This script has no data files.
It uses 64-point interpolation in z and Lagrange interpolation in s.
Polynomials are lists in order of increasing degree. [] denotes zero.
"""
import limit
from math import prod

P = 65537
INV = [0] + [pow(a, -1, P) for a in range(1, P)]
C = (1, -4, 3, -1, 5)
DIRECTION = (2, 3, 5, 7, 11)
OFFSET = (11, 7, -3, 2, -5)
SAMPLES = 1404


def trim(a):
    while a and not a[-1]:
        a.pop()
    return a


def product(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i+j] += x*y
    return trim([c % P for c in r])


def divide(a, b):
    """Ordinary division over F_P."""
    assert b
    r = a.copy()
    q = [0] * max(0, len(a)-len(b)+1)
    m = INV[b[-1]]
    while len(r) >= len(b):
        shift = len(r) - len(b)
        c = q[shift] = m*r.pop() % P
        for j in range(len(b)-1):
            r[shift+j] = (r[shift+j] - c*b[j]) % P
        trim(r)
    return trim(q), r


def gcd(a, b):
    while b:
        a, b = b, divide(a, b)[1]
    return [x*INV[a[-1]] % P for x in a]


def resultant(f, g, bound):
    """Res(f,g) with g padded to the stated degree. Reduce g by f first."""
    if not g:
        return 0
    assert f and len(g) <= bound+1
    value = pow(f[-1], bound+1-len(g), P)
    while len(f) > 1:
        m = len(f)-1
        r = divide(g, f)[1]
        if not r:
            return 0
        if (m*(len(r)-1)) % 2:
            value = -value
        value = value*pow(f[-1], len(g)-len(r), P) % P
        f, g = r, f
    return value*pow(f[0], len(g)-1, P) % P


def lagrange(values):
    """Interpolate values at 0,1,... in F_P by synthetic division."""
    n = len(values)
    h = [1]
    fact = [1]
    for i in range(n):
        h = [(-i*x+y) % P for x, y in zip(h+[0], [0]+h)]
        fact.append(fact[-1]*(i+1) % P)
    a = [0]*n
    for i, y in enumerate(values):
        # h'(i) = i! (-1)^(n-1-i) (n-1-i)!
        weight = y*INV[fact[i]]*INV[fact[n-1-i]] % P
        if (n-1-i) % 2:
            weight = -weight
        carry = 0
        for j in range(n-1, -1, -1):
            carry = (i*carry + h[j+1]) % P
            a[j] += weight*carry
        assert (i*carry + h[0]) % P == 0
    return trim([v % P for v in a])


def basis(nodes):
    """Coefficients of the cardinal polynomials on the given nodes."""
    cols = []
    for x in nodes:
        poly = [1]
        for y in nodes:
            if y != x:
                poly = product(poly, [-y, 1])
        w = INV[prod(x-y for y in nodes if y != x) % P]
        cols.append([c*w % P for c in poly])
    return list(zip(*cols))


NODES = (2, 3, 4, 5)
BASIS = basis(NODES)
DIVISORS = [(t, INV[t], INV[t-1]) for t in NODES]


def forms(u, v, x, p, q):
    """Evaluate F0, F2, F3 and E at a single point of the parameter plane."""
    D = (1 + v*v) % P
    Y = ((1 + u*u)*x + (1-2*u)*p - (1-2*v)*q) % P
    a, b = u*p % P, (1-v*q) % P
    i = (q-x-1) % P
    l0, l1 = D*p % P, (Y-D*p-D) % P
    w, z0 = u*u*x % P, (v*v*Y-D) % P

    # Evaluate the two cubics at four ordinary t-values, then interpolate.
    left, right = [], []
    for t, inv_t, inv_k in DIVISORS:
        I = (t+i)*t + x
        L = (D*t+l1)*t + l0
        left.append((L*L*(w-t) + D*D*(t-a)**2*I*(t-1))*inv_t % P)
        right.append((I*I*(z0+D*t) - (t-b)**2*L*t)*inv_k % P)
    M = []
    prev = 0
    for h, j, k, l in BASIS:
        t = (h*left[0]+j*left[1]+k*left[2]+l*left[3]) % P
        r = (h*right[0]+j*right[1]+k*right[2]+l*right[3]) % P
        M.append((t, r, prev))
        prev = (t-D*r) % P
    assert prev == 0

    # The four multipliers are 2DABK, LW, IZ and -2DABG.
    ab = a*b % P
    s = a+b
    c1 = (-2*D*ab, 2*D*(ab+s), -2*D*(s+1), 2*D)
    c2 = (l0*w, l1*w-l0, D*w-l1, -D)
    c3 = (x*z0, i*z0+x*D, z0+i*D, D)
    c4 = (0, -2*D*ab, 2*D*s, -2*D)
    E = rows(c1, c2, x, i, 1) + rows(c3, c4, l0, l1, D)
    E.append([0, -b*l0 % P, 0, -D*a*x % P, 0])
    return minor(M, 3), minor(M, 1), minor(M, 0), determinant(E)


def minor(M, drop):
    # F_j indexes triples in lexicographic order.
    (a,b,c), (d,e,f), (g,h,i) = M[:drop] + M[drop+1:]
    return (a*(e*i-f*h) + b*(f*g-d*i) + c*(d*h-e*g)) % P


def rows(n, o, x, y, d):
    """Scaled remainders for n*N+o*O modulo d*t^2+y*t+x.

    S(a,b)=(-xb, da-yb) is multiplication by d*t on the quotient.
    Use d^2 times the cubic remainder, then apply d^2, d*S, S^2
    so that all five entries have the common scale d^4. This polynomial
    formula extends to d=0 without division.
    """
    def column(c):
        a, b, h, k = c
        r = (d*d*a - d*x*h + x*y*k) % P
        s = (d*d*b - d*y*h + (y*y-d*x)*k) % P
        l, m = -x*s, (d*r-y*s) % P
        return ((d*l) % P, (d*d*r) % P, -x*m,
                (d*m) % P, (d*d*s) % P, d*l-y*m)
    a,b,c,g,h,i = column(n)
    j,k,l,m,r,s = column(o)
    return [[a,b,j,k,(c+l) % P], [g,h,m,r,(i+s) % P]]


def determinant(M):
    """Eliminate entries below each pivot in place."""
    det = 1
    for i in range(len(M)):
        if not M[i][i]:
            pivot = next((j for j in range(i+1, len(M)) if M[j][i]), None)
            if pivot is None:
                return 0
            M[i], M[pivot] = M[pivot], M[i]
            det = -det
        a = M[i]
        det = det*a[i] % P
        for b in M[i+1:]:
            if b[i]:
                c = b[i]*INV[a[i]] % P
                for j in range(i+1, len(M)):
                    b[j] = (b[j] - c*a[j]) % P
    return det


# A 64th root of unity supplies enough points for all z-degrees.
ROOT = pow(3, 1024, P)
assert pow(ROOT, 32, P) == P-1
GRID = [pow(ROOT, i, P) for i in range(64)]
REVERSE = [int(format(i, '06b')[::-1], 2) for i in range(64)]
BUTTERFLIES = [(j+k, j+k+m, GRID[(-32*k//m) % 64])
               for m in (1,2,4,8,16,32)
               for j in range(0,64,2*m) for k in range(m)]


def interpolate_z(values):
    a = [values[i] for i in REVERSE]
    for i,j,w in BUTTERFLIES:
        x, y = a[i], w*a[j]
        a[i], a[j] = (x+y) % P, (x-y) % P
    return trim([x*INV[64] % P for x in a])


def line(s):
    u, v, x, p, q = [(a+s*b) % P for a,b in zip(C, OFFSET)]
    du,dv,dx,dp,dq = DIRECTION
    samples = [forms((u+du*z) % P, (v+dv*z) % P, (x+dx*z) % P,
                     (p+dp*z) % P, (q+dq*z) % P) for z in GRID]
    f0, f2, f3, e = map(interpolate_z, zip(*samples))
    assert len(f2) == 24 and f2[-1] == 51760
    out = (resultant(f2, f0, 25), resultant(f2, f3, 23),
           resultant(f2, e, 61))

    # Direct products over the two roots of D and the roots of x and q.
    def D(z):
        return (1+(v+dv*z)**2) % P

    def Y(z):
        a, b = u+du*z, v+dv*z
        return ((1+a*a)*(x+dx*z)+(1-2*a)*(p+dp*z)-(1-2*b)*(q+dq*z)) % P

    zx, zq = -x*INV[dx] % P, -q*INV[dq] % P
    t1, t2 = [(j-v)*INV[dv] % P for j in (256,-256)]
    assert not D(t1) and not D(t2)
    return out + (dx*(p+dp*zx) % P, dx**2*D(zx) % P,
                  dq**3*Y(zq) % P, dv**6*Y(t1)*Y(t2) % P)


def verify():
    vals = list(zip(*(line(s) for s in range(SAMPLES))))
    R0, R3, RE = map(lagrange, vals[:3])
    B = [1]
    squarefree = [1]
    for samples, degree, power in zip(vals[3:], (1,2,3,6), (2,2,2,25)):
        h = lagrange(samples[:degree+1])
        assert len(h) == degree+1
        assert all(sum(x*pow(s, j, P) for j,x in enumerate(h)) % P == a
                   for s,a in enumerate(samples))
        squarefree = product(squarefree, h)
        for _ in range(power):
            B = product(B, h)
    derivative = [j*x % P for j,x in enumerate(squarefree) if j]
    assert len(squarefree) == 13 and gcd(squarefree, derivative) == [1]
    assert len(B) == 163
    print('Unpowered product squarefree of degree 12. B has degree 162.')
    quotients = []
    for name, R, target in zip(('R0','R3','RE'), (R0,R3,RE),
                               ((399,27230,53410), (351,26125,47950), (830,43612,37079))):
        q, r = divide(R,B)
        assert not r
        diag = (len(q)-1, q[-1], q[0])
        print(name+'/B (degree, leading, constant)', diag)
        assert diag == target
        quotients.append(q)
    r, s, e = quotients
    for i,c in enumerate(s):
        e[i] = (e[i]+c) % P
    assert gcd(r,trim(e)) == [1]
    print('gcd(R0/B, (R3+RE)/B) = 1 over F_65537.')
    assert (len(r)-1, len(e)-1) == (399,830)
    ordinary, padded = (resultant(r, e, bound) for bound in (830,1241))
    assert (ordinary, padded) == (7588,12151)
    print('Sylvester determinants modulo 65537 (actual, padded):', ordinary, padded)


if __name__ == '__main__':
    verify()
