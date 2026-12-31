"""Check the sixteen saturated inputs and the polynomial identities used to exclude them."""
import limit
from csv import DictReader
from pathlib import Path
import sys
from sympy import Matrix, Poly, cancel, diff, discriminant, expand, symbols
from pencil_check import ROOT, D, E, LINES, ORDER, closure

# On AJO: epsilon, full, stationary in ORDER, partial, projection degrees, possible n.
CASES = {
    '110222012': (0, 'HIJO', 'FL', 'N',  'B1 H4 I4 N2', (4,)),
    '110222102': (0, 'HIJO', 'FN', 'L',  'B1 H4 I4 L2', (4,)),
    '100222112': (0, 'HIJO', 'BF', 'LN', 'H4 I4 L2 N2', (4, 8)),
    '111022112': (1, 'IJO',  'H',  'LN', 'B1 I2 L2 N2', (2,)),
    '111202112': (1, 'HJO',  'I',  'LN', 'B1 H2 L2 N2', (2,)),
    '101222012': (1, 'HIJO', 'BL', 'N',  'H4 I4 N2',    (2, 4)),
    '101222102': (1, 'HIJO', 'BN', 'L',  'H4 I4 L2',    (2, 4)),
    '111222002': (1, 'HIJO', 'LN', '',   'B1 H4 I4',    (2,)),
}


def record():
    assert len(sys.argv)<=2
    header,*rows=(ROOT/'results/eleven.tsv').read_text('ascii').splitlines()
    lines=['epsilon\tmotion_'+ORDER+'\tfull\tline\tAJO_representative\tn\targument\tsection5']
    reasons={
        '110222012':'reciprocal_pairs', '110222102':'reciprocal_pairs',
        '111222002':'affine_pencil', '100222112':'normalized_trace',
        '111022112':'three_nodes', '111202112':'three_nodes',
        '101222012':'partial_degree', '101222102':'partial_degree'}
    assert set(reasons)==set(CASES)
    for line in rows:
        e,w,f,status,center,deg,step,cap,ns=line.split('\t')
        if status!='open':
            continue
        rep=w if center=='AJO' else ''.join(w[i] for i in (1,0,2,5,6,3,4,8,7))
        assert rep in CASES and e==str(CASES[rep][0])
        assert tuple(map(int,ns.split(',')))==CASES[rep][-1]
        lines.append('\t'.join((e,w,f,center,rep,ns,reasons[rep],'excluded')))
    assert len(lines)==17
    data=('\n'.join(lines)+'\n').encode('ascii')
    if len(sys.argv)==2:
        Path(sys.argv[1]).write_bytes(data)
    else:
        assert (ROOT/'results/saturated16.tsv').read_bytes()==data


def inputs():
    table = (ROOT/'results/eleven.tsv').read_text('ascii').splitlines()
    rows = list(DictReader(table, delimiter='\t'))
    data = {r['motion_'+ORDER]: r for r in rows if r['status'] == 'open'}
    assert len(rows) == 237 and len(data) == sum(r['status'] == 'open' for r in rows) == 16
    assert ORDER == 'ABFHIJLNO'
    mirror = str.maketrans('ABFGHIJKLMNO', 'BAFKJLHGIMON')
    for w, (ep, full, fixed, part, desc, ns) in CASES.items():
        for reflect in (False, True):
            def swap(x):
                return x.translate(mirror) if reflect else x
            def labels(xs):
                return ''.join(sorted(swap(xs)))
            v = ''.join(w[ORDER.index(swap(x))] for x in ORDER)
            row = data.pop(v)
            m = dict.fromkeys(E, 0) | dict(zip(ORDER, map(int, v), strict=True))
            assert sum(m.values()) == 11 and m['F'] == ep == int(row['epsilon'])
            assert row['full'] == labels(full) == ''.join(x for x in ORDER if m[x] == 2)
            assert labels(fixed) == ''.join(x for x in ORDER if not m[x])
            assert labels(part) == ''.join(x for x in 'HIJLNO' if m[x] == 1)
            center = labels('AJO')
            score = {l: sum(D[x]+m[x] for x in l) for l in LINES}
            assert max(score.values()) == 10 and [l for l in LINES if score[l] == 10] == [center]
            assert row['centers'] == center
            s = {x: D[x]-m[x]-ep*(x == 'F') for x in E}
            assert sum(s.values()) == 8-ep and all(not s[x] for x in center)
            degrees = {}
            for x in ORDER:
                if not m[x] or x in center or x == 'F':
                    continue
                plane = closure(center[:2]+x)
                degrees[x] = 4-sum(s[y] for y in plane)-2*ep*('F' in plane)
            assert degrees == {swap(p[0]): int(p[1:]) for p in desc.split()}
            assert row['degrees'] == ','.join(x+str(d) for x, d in degrees.items())
            assert (int(row['step']), int(row['cap'])) == (ns[0], ns[-1])
            assert tuple(map(int, row['witness_or_n'].split(','))) == ns
    assert not data
    # Affine order from infinity, with G=0 before K=1. L is outside (0,1), N is positive.
    words = (ROOT/'data/survivors.txt').read_text('ascii').splitlines()
    assert len(words) == 48
    for word in words:
        left, right = word.split()[1].upper().split('M')
        order = right+left
        if order.index('G') > order.index('K'):
            order = order[::-1]
        for s in (order, order[::-1].translate(mirror)):
            a, b = s.index('G'), s.index('K')
            assert a < b and 'L' not in s[a+1:b] and 'N' not in s[:a]
            assert not set('FHJ').intersection(s)
    print('Eight AJO inputs and eight BHN reflections: motion, degrees, n and stationary data OK.')
    print('All 48 orders and reflections: H has no simple real root, 1/d < 1 and g > 0.')


t, q, b, d, g, z = symbols('t q b d g z')
h, i, ell, n, H0, I0, L0, N0 = symbols('h i ell n H0 I0 L0 N0')
a, ap, v, vp, C, c = symbols('alpha alpha_p beta beta_p C c')
N, L = t**2+n*t+N0, t**2+ell*t+L0
plus = (t-1)*N*(2*t-z/N0)
minus = L*(C*t+z/L0)


def zero(*expressions):
    for expr in expressions:
        assert cancel(expr) == 0, expr


def at0(f):
    return f.subs(t, 0)


def slope(f):
    return at0(diff(f, t))


def identities():
    # z_col-y and w, followed by their sum and difference.
    for row, expected in [((0,-1,1,0),'AHIJO'), ((0,0,0,1),'ABFGJO'),
                          ((0,-1,1,1),'AJKNO'), ((0,-1,1,-1),'AJLMO')]:
        assert ''.join(x for x in E if not sum(u*y for u,y in zip(row,E[x]))) == expected
    r = -N0/I0
    lam = -H0*N0/(I0*L0)
    star = 2*h/H0+2*N0/(H0*I0)-ell/L0
    R = (t**2+h*t+H0)*(t**2+i*t+I0)
    zero(2*r*(h-r)-lam*ell+H0*N0*star/I0,
         star-star.xreplace({h:i, i:h, H0:I0, I0:H0})-2*(h/H0-i/I0),
         slope(R)/at0(R)-h/H0-i/I0, at0(plus)-z, at0(minus)-z)
    # Equal pair sums of four reciprocals cannot occur for two different partitions.
    x1,x2,x3,x4 = symbols('x1:5')
    p = x1+x2-x3-x4
    zero(p-(x1+x3-x2-x4)-2*(x2-x3), p-(x1+x4-x2-x3)-2*(x2-x4))
    print('Projection rows, endpoint identity, exchange of H and I, and reciprocal pairs OK.')


def traces():
    # For partial N and L insert both conjugates in R+U and R-U respectively.
    zn = 2*g*v*vp
    pn = 2*(t-1)*(t-g)*(t-v)*(t-vp)
    ml = -z*(t-d)*(t-a)*(t-ap)/(d*a*ap)
    inv_a, inv_v = 1/a+1/ap, 1/v+1/vp
    zero(at0(pn)-zn, at0(ml)-z, slope(pn)/zn+1+1/g+inv_v,
         slope(ml)/z+1/d+inv_a, slope(plus)/z+1-n/N0+2*N0/z,
         slope(minus)/z-ell/L0-C*L0/z)
    # Twice the normalized trace of the endpoint identity. Averages of
    # different quadratic elements are taken separately, even in degree eight.
    av = symbols('av')
    def trace(Na, Nb, La, Lb, const):
        return 4*av+2*(Na+Nb)/const-La-Lb
    la, lb = -1/d-1/a, -1/d-1/ap
    zero(slope((t-d)*(t-a))/(d*a)-la)
    both = trace(g*v,g*vp,la,lb,zn)
    logs = slope(pn)/zn+slope(ml)/z
    gap = 1+1/g-1/d
    zero(both-(4*av+inv_v+2/d+inv_a), both-(4*av-logs-gap),
         both.subs(av,logs/4)+gap)
    # When H and I are individually defined over E, av=h/H0.
    zero(4*h/H0-2*(h/H0+i/I0)-2*(h/H0-i/I0))
    # If an involution exchanges H,I, then 4 av = 2 R'(0)/z, the sum of the logs.
    only_l = trace(N0,N0,la,lb,z).subs(av,(slope(plus)+slope(ml))/(4*z))
    only_n = trace(g*v,g*vp,ell/L0,ell/L0,zn).subs(av,(slope(pn)/zn+slope(minus)/z)/4)
    zero(only_l-(-1+n/N0+2*N0/z+1/d), only_n-(-1-1/g-ell/L0+C*L0/z))
    print('Log derivatives and normalized traces for both partials, L only and N only OK.')


def determinant():
    nodes = (1,g,d)
    u = Matrix(symbols('u0:3'))
    w = Matrix(symbols('w0:3'))
    one, s, s2 = (Matrix([x**k for x in nodes]) for k in range(3))
    f = Matrix([(x-q)**2 for x in nodes])
    def det(x,y,zcol):
        return Matrix.hstack(x,y,zcol).det()
    # Divide each equation by sign*s before eliminating the variable constant term and b.
    Y, V, e, x = symbols('Y V e x')
    zero((Y*(x**2+V*(1+c*x))+e*x*(x-b)*(x-q)**2)/(e*x)
         -(Y*(1+c*x)*V/(e*x)-b*(x-q)**2+x*Y/e+x*(x-q)**2))
    P = Poly(det(u,f,w+s.multiply_elementwise(f)),q)
    zero(P.nth(4)-det(u,one,s), P.nth(3)+2*det(u,one,s2))
    van = (g-1)*(d-1)*(d-g)
    zero(det(one,s,s2)-van, P.nth(2).subs({u[1]:u[0],u[2]:u[0]})-3*u[0]*van)
    print('Three-node determinant: coefficients of q^4, q^3 and q^2 OK.')


def reciprocal():
    x, y = symbols('x y')
    U = t*(t-b)*(t-q)**2
    nd = N.subs(t,d)
    zd = N0*(2*d-2*U.subs(t,d)/((d-1)*nd))
    zero(plus.subs({t:d,z:zd})-2*U.subs(t,d),
         discriminant(zd,q)-16*N0**2*d**2*(d-b)/((d-1)*nd))
    # For partial N, Ct+D interpolates the two values -2U(s)/L(s).
    val1, valg = [-2*U.subs(t,s)/L.subs(t,s) for s in (1,g)]
    D0 = (g*val1-valg)/(g-1)
    zero(D0-(-2*g*(1-b)*(1-q)**2/L.subs(t,1)+2*g*(g-b)*(g-q)**2/L.subs(t,g))/(g-1),
         discriminant(x*(1-q)**2+y*(g-q)**2,q)+4*x*y*(g-1)**2,
         diff((1-q)**2/(g-q)**2,q)-2*(q-1)*(g-1)/(g-q)**3)
    a1,a2,a3 = symbols('a1 a2 a3')
    cond = 8*a3*z**2-4*a2*a1*z+a1**3
    # With equal normalized linear terms, both reciprocal factors are even about -c/2.
    for u in (H0,I0):
        factor = 1+u*(t**2+c*t)
        zero(factor.subs(t,t-c/2)-factor.subs(t,-t-c/2))
    shifted = Poly((1+a3*t+a2*t**2+a1*t**3+z*t**4).subs(t,t-a1/(4*z)),t)
    zero(shifted.nth(3), 8*z**2*shifted.nth(1)-cond,
         cond.subs(a1,z*x)/z**2-(8*a3-4*a2*x+z*x**3))
    linz, linx = z+q*y, x+q*c
    zero(Poly(8*(a3+q*h+q**2*i)-4*(a2+q*n+q**2*ell)*linx+linz*linx**3,q).nth(4)-y*c**3)
    print('Two interpolation formulas, squarefreeness, reciprocal quartic and degree test OK.')


def span():
    nodes = symbols('s0:4')
    mat = Matrix([[s**k for k in range(4)] for s in nodes])
    vand = 1
    for j,s in enumerate(nodes):
        for r in nodes[:j]:
            vand *= s-r
    zero(mat.det()-vand)
    s,e = symbols('s e')
    target = Poly(-e*s*(s-b)*(s-q)**2,q)
    zero(target.nth(1)+2*s*target.nth(2),target.nth(2)+e*s*(s-b))
    f = 1+c*t
    R = (t**2+H0*f)*(t**2+I0*f)
    zero(R-t**4-(H0+I0)*t**2*f-H0*I0*f**2, slope(R)-2*c*H0*I0)
    p1,p2,r1,r2 = symbols('p1 p2 r1 r2')
    W = (p1*t**2+r1*f)*f+2*t*(p2*t**2+r2*f)*f
    assert Poly(W,t).degree() == 4 and Poly(W.subs(c,0),t).degree() == 3
    zero(W.subs(t,-1/c))
    basis = [t**2,f,t**3,t*f]
    assert abs(Matrix([[expand(B).coeff(t,j) for B in basis] for j in range(4)]).det()) == 1
    print('Four-node interpolation, fifth zero or degree drop, and coefficient span OK.')


def affine():
    rp = z*ell/L0-2*N0
    up = slope(plus)-rp
    C0 = (rp-up-ell*z/L0)/L0
    V = expand((plus-minus.subs(C,C0))/2)
    zero(at0(V),slope(V)-up,slope(plus-V)-rp)
    assert Poly(V,z).degree() == 1
    A, B = V.coeff(z,0), V.coeff(z,1)
    assert Poly(A,t).degree() == 4 and Poly(A,t).LC() == 1 and Poly(B,t).degree() <= 3
    zero(diff(V,t)*B-V*diff(B,t)-(diff(A,t)*B-A*diff(B,t)))
    for j in range(4):
        X = sum(a*t**k for k,a in enumerate(symbols('p0:4')))+t**4
        Y = sum(a*t**k for k,a in enumerate(symbols('r0:4')[:j+1]))
        W = Poly(diff(X,t)*Y-X*diff(Y,t),t)
        assert W.degree() == j+3
        zero(W.LC()-(4-j)*Poly(Y,t).LC())
    print('Final affine pencil and nonzero Wronskian for degrees 0 through 3 OK.')


if __name__ == '__main__':
    inputs()
    identities()
    traces()
    determinant()
    reciprocal()
    span()
    affine()
    record()
