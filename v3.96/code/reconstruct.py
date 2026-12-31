"""Exact reconstruction for a rational five-tuple. No arguments runs controls."""
import limit
import sys
from fractions import Fraction
from functools import reduce
from itertools import combinations
from math import isqrt

from sympy import QQ, Rational, sqrt
from sympy.polys.rings import ring


class Rejected(Exception):
    """A necessary condition fails for this five-tuple."""


def require(condition, reason):
    if not condition:
        raise Rejected(reason)


def field_for(r):
    """Return an exact field and the positive square root of r in that field."""
    require(r > 0, 'nonpositive radicand')
    n, d = isqrt(r.numerator), isqrt(r.denominator)
    if n*n == r.numerator and d*d == r.denominator:
        return QQ, QQ(n,d)
    radical = sqrt(Rational(r.numerator, r.denominator))
    field = QQ.algebraic_field(radical)
    return field, field.from_sympy(radical)


def pairwise(polynomials):
    for (s,u),(v,w) in combinations(polynomials.items(), 2):
        require(u.gcd(w).degree() == 0, 'common root of '+s+' and '+v)


def solve(matrix, rhs):
    """Gauss-Jordan elimination with row swaps over the coefficient field."""
    rows = [list(r)+[c] for r,c in zip(matrix,rhs)]
    det = 1
    for k in range(len(rows)):
        pivot = next((j for j in range(k,len(rows)) if rows[j][k]), None)
        require(pivot is not None, 'singular four by four system')
        if pivot != k:
            rows[pivot], rows[k] = rows[k], rows[pivot]
            det = -det
        value = rows[k][k]
        det *= value
        rows[k] = [v/value for v in rows[k]]
        for j in range(len(rows)):
            if j != k:
                rows[j] = [a-rows[j][k]*b for a,b in zip(rows[j],rows[k])]
    return det, [row[-1] for row in rows]


def recover_no(t,A,B,I,L,W,Z):
    G,K = t,t-1
    one = t.ring.one
    zero = t.ring.zero

    def values(N,O):
        f = (L*O*W + 2*A*B*K*N) % I
        g = (I*N*Z - 2*A*B*G*O) % L
        return [f.coeff(1), f.coeff(t), g.coeff(1), g.coeff(t)]

    columns = [values(t,zero),values(one,zero),values(zero,t),values(zero,one)]
    matrix = list(zip(*columns))
    rhs = [-v for v in values(t*t,t*t)]
    det, (n1,n0,o1,o0) = solve(matrix, rhs)
    N,O = t*t+t*n1+n0, t*t+t*o1+o0
    assert not any(values(N,O))
    return N,O,det


def recover_hj(t,I,L,N,O):
    U,V = (t-1)*N,t*O
    r,s,d = U.gcdex(V)
    require(d == t.ring.one, 'noncoprime cubics')
    assert r*U+s*V == d
    h = (r*I*L) % V
    j = (h*U-I*L).exquo(V)
    c = h.coeff(t*t)
    require(c, 'zero common quadratic coefficient')
    assert c == j.coeff(t*t)
    H,J = h.quo_ground(c),j.quo_ground(c)
    lam = t.ring.domain.one/c
    assert H*U-J*V == I*L*lam
    return H,J,lam


def independent_check(t, forms, factors):
    """Check the five forms directly, including the projective point at infinity."""
    differences = [u-v for u,v in combinations(forms,2)]
    require(all(differences), 'coincident forms')
    require(max(f.degree() for f in forms)==9, 'common zero at infinity')
    require(reduce(lambda u,v: u.gcd(v), forms).degree() == 0, 'common finite zero')
    labels = [(k,) for k in range(5)]+list(combinations(range(5),2))
    for c,group in zip('ABCDEFGHIJKLMNO',labels):
        if c in 'CDE':
            continue
        for i,j in combinations(range(5),2):
            if (i in group)==(j in group):
                diff = forms[i]-forms[j]
                require(diff.degree()<9 if c=='M' else not diff % factors[c],
                        'failed split '+c)
    triples = [(x-y)*(x-z)*(y-z) for x,y,z in combinations(forms,3)]
    common = reduce(lambda u,v: u.gcd(v),triples)
    at_infinity = 27-max(f.degree() for f in triples)
    product = reduce(lambda u,v: u*v, factors.values())
    require(at_infinity==1 and common.monic()==product, 'unexpected projective gcd')
    assert common.degree()+at_infinity==19


def reconstruct(inputs, report=print):
    a,i,i0,l,l0 = map(Fraction, inputs)
    i1,l1 = 1+i+i0, 1+l+l0
    require(a*(1-a)*i0*i1*l0*l1, 'zero initial endpoint factor')
    X,Y = i0/l0**2, l1/i1**2
    omega = X*a*a
    sign_test = (omega-a)*(1-a)*i1/l1
    require(sign_test, 'zero branch sign')
    sign = 1 if sign_test>0 else -1
    rad = 1+Y*(omega-2*a-2-i-l)
    field,root = field_for(rad)
    R,t = ring('t',field)
    def exact(q):
        return field.convert(QQ(q.numerator,q.denominator))
    def show(name,value):
        expr = value.as_expr() if isinstance(value,type(t)) else field.to_sympy(value)
        report(name+' = '+str(expr))

    a,i,i0,l,l0,Y,omega = map(exact,(a,i,i0,l,l0,Y,omega))
    b = field.one+(sign*root-field.one)/Y
    zeta = Y*(field.one-b)**2
    assert not omega-zeta-2*a-2*b-i-l
    report('radicand = '+str(rad))
    show('b',b)
    A,B,G,K = t-a,t-b,t,t-1
    I,L = t*t+t*i+i0,t*t+t*l+l0
    W,Z = -t+omega,t-1+zeta
    factors = dict(A=A,B=B,G=G,K=K,I=I,L=L)
    pairwise(factors)
    N,O,det = recover_no(t,A,B,I,L,W,Z)
    show('det',det)
    show('N',N)
    show('O',O)
    factors.update(N=N,O=O)
    pairwise(factors)
    # First of the six divisibilities uses only data already available.
    rem = (A*I*O+B*L*N)%(G*K)
    if rem:
        show('remainder modulo GK',rem)
        raise Rejected('divisibility by GK')
    H,J,lam = recover_hj(t,I,L,N,O)
    f0 = (J*L).coeff(1)/A.coeff(1)
    f1 = -(H*I).evaluate(t,field.one)/B.evaluate(t,field.one)
    F = G*K+(1-t)*f0+t*f1
    assert not (A*F-J*L)%G and not (B*F+H*I)%K
    factors.update(F=F,H=H,J=J)
    pairwise(factors)
    for name,f,g in [('I',J*L-A*F*K,I),
                     ('L',H*I-B*F*G,L), ('N',H*I+B*F*G,N),
                     ('O',J*L+A*F*K,O), ('F',A*I*O-B*L*N,F)]:
        rem = f%g
        if rem:
            show('remainder modulo '+name,rem)
            raise Rejected('divisibility by '+name)
    z,w = A*B*F*H*K*N,A*B*F*G*J*O
    x,y = w-B*H*J*L*N,z-A*H*I*J*O
    forms = [x,y,z,w,R.zero]
    independent_check(t,forms,factors)
    show('lambda',lam)
    for name in 'FHJ':
        show(name,factors[name])
    for name,f in zip('xyzw',forms):
        show(name,f)
    report('ACCEPT: homogenize x, y, z, w, 0 to degree nine.')
    return forms


def self_test():
    from sympy import Matrix
    print('Synthetic controls only. These do not establish existence or nonexistence.')
    for inputs,reason in [
        ((0,0,1,0,1),'zero initial endpoint factor'),
        ((2,0,1,0,1),'nonpositive radicand'),
        ((-1,-3,3,1,1),'divisibility by GK')]:
        lines=[]
        try:
            reconstruct(inputs,lines.append)
        except Rejected as exc:
            assert str(exc)==reason, (inputs,str(exc),reason)
            print(inputs, 'rejected at', reason)
        else:
            raise AssertionError(inputs)
    assert 'det = 2880' in lines and 'b = 2' in lines
    assert 'remainder modulo GK = 7/3 - 14*t/3' in lines
    for d in (1,2):
        field,u = field_for(Fraction(d))
        _,t = ring('t',field)
        A,B,I,L = t+u,t-3,(t+2)**2,t*t+1
        N,O,det = recover_no(t,A,B,I,L,4-t,t+5)
        assert det and not (L*O*(4-t)+2*A*B*(t-1)*N)%I
        assert not (I*N*(t+5)-2*A*B*t*O)%L
        H,J,lam = recover_hj(t,I,L,N,O)
        assert H.degree()==2 and H.LC==J.LC==field.one and J.degree()==2
        assert H*(t-1)*N-J*t*O==I*L*lam
        # Alternative linear check for a double root. Evaluate both the
        # polynomial and its derivative at -2, then evaluate at +i and -i
        # by reducing t^2 to -1. For the Bezout equation match coefficients
        # directly instead of computing an inverse modulo t*O.
        one,zero = t.ring.one,t.ring.zero
        def alternate(n,o):
            v = L*o*(4-t)+2*A*B*(t-1)*n
            w = I*n*(t+5)-2*A*B*t*o
            r = field.convert(-2)
            return Matrix([field.to_sympy(a) for a in (
                v.evaluate(t,r), v.diff(t).evaluate(t,r),
                sum((-1)**(k//2)*c for (k,),c in w.items() if k%2==0),
                sum((-1)**(k//2)*c for (k,),c in w.items() if k%2==1))])
        mat = Matrix.hstack(alternate(t,zero), alternate(one,zero),
                            alternate(zero,t), alternate(zero,one))
        assert mat.det().expand() != 0
        assert alternate(N,O) == Matrix.zeros(4,1)
        def column(v):
            return Matrix([field.to_sympy(v.get((k,),field.zero)) for k in range(6)])
        m = Matrix.hstack(*(column(t**j*u0) for u0 in ((t-1)*N,-t*O) for j in range(3)))
        c = Matrix([field.to_sympy(v.get((j,),field.zero)/lam)
                    for v in (H,J) for j in range(3)])
        assert (m*c-column(I*L)).applyfunc(lambda v:v.expand()) == Matrix.zeros(6,1)
        print('Repeated I, linear solve and Bezout identity verified over',field)


if __name__ == '__main__':
    if len(sys.argv)==1:
        self_test()
    elif len(sys.argv)==6:
        try:
            args = [Fraction(s) for s in sys.argv[1:]]
        except (ValueError,ZeroDivisionError):
            raise SystemExit('Use exact rational inputs such as -3 or 2/5.')
        try:
            reconstruct(args)
        except Rejected as err:
            print('REJECT:',err)
    else:
        raise SystemExit('Usage: python3 -B code/reconstruct.py a i i0 l l0')
