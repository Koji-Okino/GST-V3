"""Finite field verification of the two-parameter projection."""
import limit
from forms import inputs

import numpy as np
P = 65537
c = [1, -4, 3, -1, 5]
d = [2, 3, 5, 7, 11]
e = [11, 7, -3, 2, -5]

class U:
    """Polynomial in z modulo P, with integer convolution and low powers first."""

    def __init__(self, s):
        self.a = np.atleast_1d(s).astype(np.int64, copy=False) if not isinstance(s, U) else s.a

    def __mul__(self, r):
        return U(np.convolve(self.a, U(r).a) % P)
    __rmul__ = __mul__

    def __add__(self, r):
        a = self.a
        b = U(r).a
        if len(b) > len(a):
            a, b = (b, a)
        v = a.copy()
        v[:len(b)] += b
        v %= P
        return U(v)
    __radd__ = __add__

    def __neg__(self):
        return U(-self.a % P)

    def __sub__(self, r):
        return self + -r

    def __rsub__(self, r):
        return -self + r

    def __repr__(self):
        return 'u' + str(self.a)

    def __bool__(self):
        return any(self.a)

def trim(x):
    while len(x) and (not x[-1]):
        x = x[:-1]
    return x
inv = [pow(i, P - 2, P) for i in range(P)]

def mod(f, g):
    r = f.copy()
    while len(r) >= len(g):
        r[len(r) - len(g):] -= g * (inv[g[-1]] * r[-1] % P)
        r[len(r) - len(g):] %= P
        r = trim(r)
    return r

def resultant(f, g):
    a = 1
    while len(g) > 1:
        m, n = (len(f) - 1, len(g) - 1)
        r = mod(f, g)
        if not len(r):
            return 0
        a = a * (-1) ** (m * n) * pow(int(g[-1]), m - len(r) + 1, P) % P
        f, g = (g, r)
    return a * pow(int(g[-1]), len(f) - 1, P) % P if len(g) else 0

def gcd(f, g):
    while len(g):
        f, g = (g, mod(f, g))
    return f * inv[f[-1]] % P

def interp(v):
    b = np.array([1])
    r = np.zeros(len(v), dtype='int64')
    for j in range(len(v)):
        r[:len(b)] += b * v[0]
        b = np.convolve(b, [-j, 1]) * inv[j + 1] % P
        v = (v[1:] - v[:-1]) % P
    return trim(r % P)

def exact_division(f, g):
    assert len(g) and len(f) >= len(g)
    r = f.copy()
    out = np.zeros(len(f)-len(g)+1, dtype=np.int64)
    while len(r) >= len(g):
        i = len(r)-len(g)
        out[i] = inv[g[-1]]*r[-1] % P
        r[i:] = (r[i:]-out[i]*g) % P
        r = trim(r)
    assert not len(r)
    return out


def line(s):
    return [U([a+s*b,k]) for a,b,k in zip(c,e,d)]


def bad(s):
    u,v,x,p,q = line(s)
    D = 1+v*v
    Y = (1+u*u)*x + (1-2*u)*p - (1-2*v)*q
    return [resultant(trim(i.a),trim(j.a)) for i,j in ((x,p),(x,D),(q,Y),(D,Y))]


def sample(s):
    g, _, f, h, E = [trim(x.a) for x in inputs(*line(s))]
    assert len(f)==24 and f[-1]==51760
    def padded(a,n):
        assert len(a)<=n+1
        return resultant(f,a)*pow(51760, n+1-len(a), P) % P
    return [padded(g,25), padded(h,23), padded(E,61)]


def main():
    assert all(P%i for i in range(2,257))
    B = squarefree = np.array([1],dtype=np.int64)
    for values,deg,m in zip(np.array([bad(s) for s in range(7)]).T,
                            (1,2,3,6),(2,2,2,25)):
        b = interp(values)
        assert len(b) == deg+1
        print('Bad factor, coefficients in ascending order:', *b)
        squarefree = np.convolve(squarefree,b)%P
        for _ in range(m):
            B = np.convolve(B,b)%P
    derivative = np.arange(1,len(squarefree))*squarefree[1:]%P
    assert list(gcd(squarefree,derivative))==[1]
    assert (len(B)-1,B[-1],B[0])==(162,27520,13055)
    print('Unpowered product squarefree. B degree 162, leading 27520, constant 13055.')
    # Newton interpolation of the full padded resultants. At most 1403
    # degrees in s. Convolutions here have <=1404 summands of size <P^2.
    table = np.array([sample(s) for s in range(1404)],dtype=np.int64)
    print('1404 samples, leading coefficient of f in z is 51760.')
    quotients = []
    for name,col,bound,answer in zip(('g','h','E'),table.T,(575,529,1403),
            ((399,27230,53410),(351,26125,47950),(830,43612,37079))):
        raw = interp(col)
        assert len(raw)<=bound+1
        r = exact_division(raw,B)
        assert (len(r)-1,r[-1],r[0]) == answer
        print(name, 'raw degree',len(raw)-1,'quotient degree / leading / constant',*answer)
        quotients.append(r)
    g,h,E = quotients
    combo=E.copy()
    combo[:len(h)] = (combo[:len(h)]+h)%P
    assert list(gcd(g, combo))==[1]
    print('Monic gcd(Q_g, Q_h + Q_E) = 1 modulo 65537.')
    assert (len(g)-1, len(combo)-1) == (399,830)
    ordinary = int(resultant(g, combo))
    padded = ordinary*pow(int(g[-1]), 1241-830, P) % P
    assert (ordinary, padded) == (7588,12151)
    print('Resultants in s at c (actual, padded):', ordinary, padded)
    print('Pair and triple bounds:', 399*1241, 23*399*1241)


if __name__=='__main__':
    main()
