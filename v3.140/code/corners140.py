"""Exact orders at forbidden pairs for the endpoint equation of v3.139.

The argument uses D0 = Phi(u)Phi(v)(u-v)H H* (u^2-1) F and the known
bidegree (380,382) of D0. No coefficient table modulo a prime is needed.
X,Y and z,v below are the variables of endpoint137. After substitution
z and v denote local coordinates, including reciprocals at infinity.
"""
import limit
from math import gcd
from flint import fmpz_mat, fmpz_poly
from endpoint137 import tests, mons, ring, t, r, z, v, X, Y, penalty

INF = None
# pair: (order of homogeneous denominator, sum of row minima,
#        number of layers to use, claimed lower bound on the order of F)
CASES = {
    (0,0): (21,59,4,63),       (1,1): (2,10,2,12),
    (INF,INF): (1,133,11,47),  (INF,1): (2,83,8,62),
    (1,INF): (3,83,8,61),      (INF,-1): (5,98,9,49),
    (-1,INF): (6,98,8,48),     (INF,0): (9,63,8,5),
    (0,INF): (9,63,7,5),       (0,1): (9,0,4,2),
    (1,0): (10,0,4,1),
}
COL = {e:i for i,e in enumerate(mons(9))}


def denominator(a,b,c):
    """Order of the bihomogenized denominator along the ray (T,cT)."""
    T = fmpz_poly([0,1])
    one = T**0
    def chart(point,x):
        return (one,x) if point is INF else (point+x,one)
    def phi(p,q):
        h = 7*p**6-3*p**5*q-13*p**4*q**2+37*p**3*q**3-44*p**2*q**4+28*p*q**5-8*q**6
        w = p*(p+q)*(2*p-q)*(p*p+q*q)*h
        return w**4*p**5*(p*p+q*q)*(2*p-q)
    p,q = chart(a,T)
    s,w = chart(b,c*T)
    d = phi(p,q)*phi(s,w)*(p*w-q*s)*(p*p-q*q)
    d *= ((p*p-q*q)*s-p*p*w)*((s*s-w*w)*p-s*s*q)
    assert d
    return next(i for i,x in enumerate(d.coeffs()) if x)


def prepare(polys,a,b):
    """Translate the finite axes. At infinity use (37) of v3.138.

    The factor on each infinite axis is its local coordinate to the power
    495-16=479, from the triangular change of columns and the penalties.
    Row subtraction within each polynomial replaces transformed multipliers
    by their leading parts. The Laurent exponents are retained exactly.
    """
    rows = []
    total = 0
    for _,f in polys:
        d = max(sum(e[4:]) for e in f.to_dict())
        du,dv = f.degrees()[2:4]
        rev = ring.from_dict({(0,0,du-k if a is INF else k,dv-l if b is INF else l,i,j):h
                              for (_,_,k,l,i,j),h in f.to_dict().items()})
        g = rev.compose(t,r,z if a is INF else z+a,v if b is INF else v+b,
                        z**3*X-2*z-z*z if a is INF else X,
                        v**3*Y-2*v-v*v if b is INF else Y)
        coeff = g.to_dict()
        for h,j in mons(9-d):
            terms = []
            for (e0,e1,k,l,i,m),value in coeff.items():
                assert e0 == e1 == 0
                if a is INF:
                    k += 3*h-penalty(i+h)-du
                if b is INF:
                    l += 3*j-penalty(m+j)-dv
                terms.append((k+l,l,COL[i+h,m+j],int(value)))
            low = min(e[0] for e in terms)
            rows.append([(n-low,l,idx,val) for n,l,idx,val in terms])
            total += low
    assert len(rows) == len(COL) == 55
    return rows,total


def specialize(rows,c,layers):
    # Along (T,cT) remove the minimum T power of each row. A common
    # nonzero scalar clears any negative exponents of the slope c.
    lo = min(l for row in rows for n,l,i,h in row)
    hi = max(l for row in rows for n,l,i,h in row)
    powers = {l:c**(l-lo) for l in range(lo,hi+1)}
    data = [[0]*(55*layers) for _ in rows]
    for dest,row in zip(data,rows,strict=True):
        for n,l,i,h in row:
            if n < layers:
                dest[55*n+i] += h*powers[l]
    return data


def primitive(xs):
    g = gcd(*xs)
    return [x//g for x in xs] if g>1 else xs


def lower(data):
    """Return a lower bound on the order of the normalized determinant.

    Each round verifies independent left relations on the constant layer.
    Replace pivot rows by these combinations divided by T. The pivot
    minor is triangular with nonzero diagonal. Normalize by integer units
    in Q, then discard the last layer, which can no longer be determined.
    """
    total = 0
    while data[0]:
        data.sort(key=lambda r:max(abs(x).bit_length() for x in r[:55]))
        matrix = fmpz_mat([r[:55] for r in data])
        kernel,dim = matrix.transpose().nullspace()
        if not dim:
            break
        rel = [primitive(row) for row in kernel.transpose().tolist()[:dim]]
        piv = [max(i for i,x in enumerate(row) if x) for row in rel]
        assert len(set(piv)) == dim
        A = fmpz_mat(rel)
        assert A*matrix == fmpz_mat(dim,55)
        total += dim
        if len(data[0]) == 55:
            break
        new = (A*fmpz_mat([r[55:] for r in data])).tolist()
        for i,row in zip(piv,new,strict=True):
            data[i] = primitive(row)+[0]*55
        data = [r[:-55] for r in data]
    return total


def main():
    assert sum(3*i-penalty(i) for i,j in COL) == 479
    polys = list(tests())
    assert len(polys) == 26
    loss = {0:0,1:0,-1:0,INF:0}
    jets = dict.fromkeys(loss,0)
    for (a,b),(den,q,layers,m) in CASES.items():
        rows,actual = prepare(polys,a,b)
        assert actual == q, (a,b,actual,q)
        offset = q-(479-380)*(a is INF)-(479-382)*(b is INF)-den
        for c in range(3,3+m):
            assert denominator(a,b,c) == den, (a,b,c)
            value = lower(specialize(rows,c,layers))
            assert value+offset >= m, (a,b,c,value,offset,m)
        print('Pair',a,b,'rays',m,'row sum',q,'denominator order',den,
              'normalized order at least',m-offset,'F order at least',m,flush=True)
        n = CASES[b,a][3] - (a==b)
        loss[b] += m*n
        jets[b] += m+n-1
    assert max(jets.values()) <= 647
    assert list(loss.values()) == [3933,3916,2352,8321]
    assert 209312-sum(loss.values()) == 190790
    print('Rays',sum(case[3] for case in CASES.values()))
    print('Jet lengths at 0, 1, -1, infinity:',*jets.values())
    print('Removed orders at 0, 1, -1, infinity:',*loss.values())
    print('Degree after removing',sum(loss.values()),'orders:',209312-sum(loss.values()))


if __name__ == '__main__':
    main()
