"""Recompute (44)-(52) without importing the primary formulas or certificates."""
import limit
from functools import reduce
from flint import fmpz_mpoly_ctx, fmpz_poly
import sympy as sy
from sympy.polys.rings import ring

context = fmpz_mpoly_ctx.get(('t', 'w', 'R', 'z'))
t, w, R, z = context.gens()
one = t**0
T, W = t-1, w-1
J, K = T*T, W*W
q = t*w-2
m, n = q+1, (q+2)**2-3*(q+2)+1
P, Q = R-t*q, 1-R*w*q
D, S = P+R*Q, Q+P*z
C = P*Q*(2-t+(2-w)*z)
U, V = C+t*T*D-P*S, C+w*W*D*z-Q*S
a, b = (1+t)*J*D+U-J*C, (1+w)*K*D*z+V-K*C
F, G = a*a-4*t*t*D*J*U, b*b-4*w*w*D*K*z*V
H = K*R*z*U-J*V
L = -J*K*S*(P+Q*z)+2*(K*z*U+J*V)-w*K*z*a-t*J*b+2*(t+w)*z*J*K*D
phi = -q*(t*(t-2)**2+w*(w-2)**2)-2*(t-2)*(w-2)
units = t*w*T*W*q*m*n


def exact(p, divisor):
    value, remainder = divmod(p, divisor)
    assert not remainder
    return value


def coefficients(poly, index):
    out = [{} for _ in range(int(poly.degrees()[index])+1)]
    for exps, value in poly.terms():
        powers = list(exps)
        degree = int(powers[index])
        powers[index] = 0
        out[degree][tuple(powers)] = value
    return [context.from_dict(d) for d in out]


def cross(x, y):
    return [x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3)]


def dot(x, y):
    return sum(u*v for u, v in zip(x, y, strict=True))


def strip(poly, factor):
    assert poly and factor
    while (gcd := poly.gcd(factor)).total_degree() > 0:
        poly = exact(poly, gcd)
    return poly.primitive()[1]


# For two quadratic rows with cross product (u,v,s), the resultant is v^2-us.
fz, gz, hz, lz = [coefficients(p, 3) for p in (F, G, H, L)]
assert all(len(p) == 3 for p in (fz, gz, hz, lz))
uvs = cross(hz, lz)
u, v, s = uvs
f = exact(dot(fz, uvs), P*T**3*K*m*m)
g = exact(dot(gz, uvs), Q*J*W**3*m*m)
h = exact(v*v-u*s, m*P*Q*J*J*K*K)
k = exact(dot(hz, cross(fz, gz)), T*W*m*m)
forms = f, g, h, k
rows = [coefficients(p, 2) for p in forms]
assert [p.degrees() for p in forms] == [
    (15,13,8,0), (13,15,8,0), (14,14,8,0), (20,20,11,0)]


def exceptional_minor():
    # Kronecker substitution t=X, w=X^162. Only the final determinant is
    # decoded. The t-degree bound 161 prevents any collision on decoding.
    shifts = (4, 3, 3, 1)
    bounds = tuple(sum(d*p.degrees()[i] for d, p in zip(shifts, forms))
                   for i in (0, 1))
    assert bounds == (161, 159)
    width = int(bounds[0])+1

    def encode(p):
        out = fmpz_poly()
        for (i, j, r, l), c in p.terms():
            assert r == l == 0
            out[int(i+width*j)] = c
        return out

    matrix = []
    for row, count in zip(rows, shifts):
        values = list(map(encode, row))
        for i in range(count):
            line = [fmpz_poly()]*i + values + [fmpz_poly()]*(12-i-len(row))
            matrix.append(line[1:])
    # Fraction-free Bareiss elimination with determinant-preserving pivots.
    previous = fmpz_poly([1])
    for j in range(10):
        pivot = next(i for i in range(j, 11) if matrix[i][j])
        if pivot != j:
            matrix[j], matrix[pivot] = matrix[pivot], matrix[j]
            matrix[j] = [-v for v in matrix[j]]
        for i in range(j+1, 11):
            for l in range(j+1, 11):
                value = matrix[j][j]*matrix[i][l] - matrix[i][j]*matrix[j][l]
                matrix[i][l] = exact(value, previous)
        previous = matrix[j][j]
    det = context.from_dict({(i%width, i//width, 0, 0): c
                             for i, c in enumerate(matrix[-1][-1]) if c})
    assert det.degrees()[:2] == (138,143) and len(det) == 13028
    print('Bareiss determinant', det.degrees()[:2], 'terms', len(det), flush=True)
    return det


def minor(indices):
    a, b, c = [[p[i] for i in indices] for p in rows[:3]]
    return strip(dot(a, cross(b, c)), units)


def eliminate(polys, degrees, gcd_degree, residual_degree):
    # Direct polynomial resultants, with no interpolation grid.
    values = [polys[0].resultant(p, 't') for p in polys[1:]]
    assert [p.degrees() for p in values] == [(0,d,0,0) for d in degrees]
    gcd = reduce(lambda x,y: x.gcd(y), values)
    assert gcd.degrees() == (0,gcd_degree,0,0)
    x = sy.Symbol('x')
    univ = sy.Poly.from_dict({(int(j),):int(c) for (_,j,_,_),c in gcd.terms()},
                             x, domain=sy.QQ)
    for root in (0,1,2):
        while not univ.eval(root):
            univ = univ.exquo(sy.Poly(x-root, x, domain=sy.QQ))
    E = univ.sqf_part().monic()
    assert E.degree() == residual_degree
    print('Direct resultants', degrees, 'gcd', gcd_degree, 'residual', E.degree(), flush=True)
    return E


def terminal(E, equations, expected):
    # Each irreducible factor defines a field. Use the same univariate ring
    # first in t and, after substituting the recovered t, in R.
    pairs = []
    for p, exponent in E.factor_list()[1]:
        assert exponent == 1
        field = sy.QQ.alg_field_from_poly(p)
        algebra, X = ring('X', field)

        def substitute(poly, t0=None):
            value = algebra.zero
            wt = [field.unit**j for j in range(int(poly.degrees()[1])+1)]
            tt = [(X if t0 is None else t0)**j for j in range(int(poly.degrees()[0])+1)]
            for (i,j,r,l), c in poly.terms():
                assert not l and (t0 is not None or not r)
                value += X**int(r)*tt[int(i)]*(int(c)*wt[int(j)])
            return value

        gcd = sum(X**i*field.convert(c) for i,c in enumerate(E.all_coeffs()[::-1]))
        for poly in equations:
            gcd = gcd.gcd(substitute(poly))
        pairs.append((p.degree(), gcd.degree()))
        if p.degree() == 10:
            assert gcd.degree() == 1
            t0 = -gcd.monic().get((0,), field.zero)
            common = substitute(f,t0).gcd(substitute(g,t0))
            assert common.degree() == 2
            for target in (D**2, ((t-2)*R+w-2)**2):
                assert not substitute(target,t0) % common
            print('Degree-ten field, quadratic gcd divides both squares.', flush=True)
        else:
            assert not substitute(m*n) % gcd
    assert sorted(pairs) == expected
    print('Field and gcd degrees', sorted(pairs), flush=True)


def specializations():
    choices = [(2,1,1), (t,1,T**2), (2-t,1,T**3), (-t,1,1),
               (-1,t,t**5), (1,2,1), (-1,1,1)]
    expected = [(191,206,272,82), (318,320,462,189), (306,312,441,141),
                (354,360,501,139), (227,235,335,87), (192,207,281,74),
                (192,207,281,75)]
    for index, (num,den,unit) in enumerate(choices):
        def cleared(poly):
            d = int(poly.degrees()[1])
            return sum(c*num**j*den**(d-j) for j,c in enumerate(coefficients(poly,1)))
        inputs = [exact(cleared(p), one*unit) for p in forms]
        values = [inputs[0].resultant(p,'R') for p in inputs[1:]]
        gcd = reduce(lambda x,y: x.gcd(y), values)
        degrees = tuple(p.degrees()[0] for p in values+[gcd])
        assert degrees == expected[index]
        target = [(t-2)**4,(t-2)**4,one][index] if index < 3 else cleared(phi)**2
        assert strip(gcd,cleared(units)) == strip(target,t)
        print('Table (46), row', index+1, degrees, flush=True)


def gaussian_norms():
    field = sy.QQ_I
    algebra, X = ring('X',field)
    modulus = w*w+1

    def gaussian(poly):
        value = algebra.zero
        for (i,j,r,l), c in (poly % modulus).terms():
            assert not r and not l and j <= 1
            value += X**int(i)*(int(c)*field.imag_unit**int(j))
        return value

    divisor = gaussian(t**3*T**7*m**5*n**24*q**3*phi**2)
    assert divisor.degree() == 74
    norms = []
    for p in (g,h,k):
        numerator = gaussian((f % modulus).resultant(p % modulus,'R'))
        quotient = exact(numerator,divisor)
        conjugate = algebra.from_dict({e:field(c.x,-c.y) for e,c in quotient.items()})
        norm = quotient*conjugate
        assert all(c.y == 0 and c.x.denominator == 1 for c in norm.values())
        assert (numerator.degree(), norm.degree()) == [(192,236),(207,266),(281,414)][len(norms)]
        norms.append(fmpz_poly([int(norm.get((i,),field.zero).x) for i in range(norm.degree()+1)]))
    assert reduce(lambda x,y: x.gcd(y), norms).degree() == 0
    print('Gaussian divisor', divisor.degree(), 'norm degrees', [p.degree() for p in norms],
          'gcd degree 0.', flush=True)


if __name__ == '__main__':
    A = exceptional_minor()
    E = eliminate([phi,A,A.compose(w,t,R,z)], [929,943], 498, 18)
    terminal(E, [phi], [(2,0),(2,0),(2,1),(2,1),(10,1)])
    specializations()
    gaussian_norms()
    minors = [minor(idx) for idx in [(0,1,8),(0,7,8),(0,1,2),(6,7,8)]]
    assert [p.degrees()[:2] for p in minors] == [(26,25),(25,26),(32,27),(27,32)]
    E = eliminate(minors, [1089,1225,1281], 366, 28)
    terminal(E, minors[:2], [(2,0),(2,1),(4,1),(4,1),(8,1),(8,1)])
