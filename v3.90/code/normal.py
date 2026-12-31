"""Exact symbolic checks of the normalized quadratics and d=2,4 exclusions."""
import resource
soft, hard = resource.getrlimit(resource.RLIMIT_AS)
limit = min(n for n in (soft, hard, 27_500_000_000) if n >= 0)
resource.setrlimit(resource.RLIMIT_AS, (limit, hard))

from itertools import combinations
import sympy as sp
if not __debug__:
    raise RuntimeError("Use Python without -O")
def zero(z):
    assert sp.cancel(z) == 0, z

edges = [''.join(e) for e in combinations('12345',2)]
splits = list('12345') + edges
p = '110001222222022'
weight = dict(zip(splits, map(int,p)))
forced = {e: [s for s in splits if weight[s] and len(set(e) & set(s)) != 1] for e in edges}
residual = {e:9-sum(weight[s] for s in forced[e]) for e in edges}
assert ''.join(str(residual[e]) for e in edges) == '4002002200'
cross = ['13','14','23','24','35','45']
assert all(residual[e]==0 for e in cross)
for (i,j), extra in zip([('13','14'),('23','24'),('35','45')],
                       [['2','25'], ['1','15'], ['1','2','12']]):
    assert sorted(forced[i]+forced[j]) == sorted(cross+extra*2)
assert sum(weight[s] for s in cross) == 12
assert sum(weight[s] for s in splits if s!='12') == 18

def K(f, i, j):
    J=[k for k in range(5) if k not in (i,j)]
    return (5*(f[i]-f[j])**2/4 + 3*(f[i]+f[j]-2*sum(f[a] for a in J)/3)**2/4
           -2*sum((f[a]-f[b])**2 for a,b in combinations(J,2))/3)
for s in splits:
    f=[sp.Integer(i in s) for i in '12345']
    if weight[s]:
        zero(K(f,2,3) + (1 if len(s)==1 else 0))
        zero(K(f,0,1)+2*K(f,2,3) - (3 if s=='12' else 0))
print('Cross products, residual degrees and occupied indicators verified')
u,v,t,w,V,A,B,Z=sp.symbols('u v t w V A B Z')
f=[u,v,t,-t,w]
k1=K(f,0,1); k2=K(f,2,3)
zero(k1+2*k2-3*(2*t*t+u*v+u*w+v*w-w*w))
zero(k2-(5*t*t-u*u-v*v-w*w+2*(u*v+u*w+v*w)))
L=A*B+2*Z
P=A*A+A*B+Z
Q=B*B+A*B+Z
S=A*A+B*B+4*A*B+3*Z
diff=k1+2*k2-3*V*A*B
d1=u*u-t*t-V*A*A
d2=v*v-t*t-V*B*B
d3=w*w-t*t-V*Z
zero((u+w)*(v+w)-V*L-diff/3-2*d3)
zero(k2-V*(Z-(A-B)**2)-2*diff/3+d1+d2-d3)
zero((u+w)*(u+v)-V*P-((u+w)*(v+w)-V*L)-d1+d3)
zero((v+w)*(u+v)-V*Q-((u+w)*(v+w)-V*L)-d2+d3)
zero(P*L-Q*(A*A-Z)-Z*S)
H=Z*S**2-4*L*P*Q
zero(4*L**2*((Z*S/(2*L))**2-Z*P*Q/L)-Z*H)
H1=(A+B)**2-Z
H2=4*A*A*B*B-(A*A+B*B-6*A*B)*Z+Z*Z
zero(H+H1*H2)
zero(H2-(4*A*B*(A*B+Z)-Z*((A-B)**2-Z)))
print('Two quadrics, product identities, square and factorization verified')

# Here r,s denote the two initial coefficients before normalization.
x,y,r,s,h,ell=sp.symbols('x y r s h ell')
D=x*y; E=(x-y)**2
a=r*x*x/h+(s+r+1/h)*D+y*y
b=r*x*x+(s+1+r/h)*D+y*y/h
q=-r*x*x-(s+r+1)*D-y*y
zero((x-y)*q-(y*a-x*b))
U=sp.expand(q**2-h*a*b)
zero(U.subs(h,1))
zero((a-b).subs(h,1))
zero(U.coeff(x,4))
zero(U.coeff(y,4))
zero(U.coeff(x,1).coeff(y,3)+(h-1)*(h*s+h-1)/h)
zero(U.coeff(x,3).coeff(y,1)+r*(h-1)*(h*r+h*s-r)/h)
sol={s:(1-h)/h,r:1}
ell=-(h-1)**3/h**2
zero(U.subs(sol)-ell*D**2)
a=sp.cancel(a.subs(sol));b=sp.cancel(b.subs(sol))
zero(h*a-x*x-2*D-h*y*y)
zero(h*b-h*x*x-2*D-y*y)
zero((y*a-x*b)**2-ell*D**2*E-h*a*b*E)
J=h*E**2+(6*h+2)*D*E+(h+3)**2*D**2
zero(h**2*a*b-J)
R={A:y*a, B:x*b, Z:ell*D**2*E}
F=h*E+4*D
G=4*a*b+4*ell*D*E-h*ell*E**2
zero(H1.subs(R)-a*b*F)
zero(H2.subs(R)-D**2*a*b*G)
zero(sp.discriminant(F,x)-16*(1-h)*y**2)
d,e=sp.symbols('d e')
Gde=4*(h*e**2+(6*h+2)*d*e+(h+3)**2*d**2)/h**2+4*ell*d*e-h*ell*e**2
zero(Gde.subs({d:D,e:E})-G)
zero(Gde.subs(d,-h*e/4)-9*(h-1)**2*e**2/4)
print('Normalized quadratics, discriminant and nonzero remainder verified')

def d4(a, b, ell):
    # Use the chart y=1 and multiply the two quadratics by h.
    a, b = (sp.cancel(h*f.subs(y, 1)) for f in (a, b))
    A, B = a, x*b
    Z = sp.cancel(h**2*ell*x**2*(x-1)**2)
    zero(Z+(h-1)**3*x**2*(x-1)**2)
    X = (h**2-3*h+3)*x*x+(-2*h**2+4*h)*x+h*h
    Y = h*h*x*x+(-2*h**2+4*h)*x+h**2-3*h+3
    F = -(x+1)*(h*x*x-h*x+h+3*x)*(h*x*x+h*x+h+x)
    zero(b*X-(A*A-Z))
    zero(a*x**2*Y-(B*B-Z))
    zero((x-1)*F-(A*A-B*B))
    zero(sp.discriminant(F, x)-432*h**4*(h-1)**10*(h+3)*(3*h+1))
    assert sp.degree(F, x) == 5 and sp.degree(X*Y, x) == 4

    # Column order I0,I1,I2,M0,M1,M2. Row zero evaluates I(1)-M(1).
    # Subsequent rows are the remainder coefficients in increasing powers.
    def matrix(modulus, first):
        domain = sp.QQ.frac_field(h)
        mod = sp.Poly(modulus, x, domain=domain)
        cols = []
        for sign, f in ((1, first), (-1, A*B)):
            for i in range(3):
                rem = sp.Poly(x**i*f, x, domain=domain).rem(mod)
                cols.append([sign] + [rem.nth(j) for j in range(mod.degree())])
        return sp.Matrix(cols).T

    # Section 4. For the 132 orders, construct the two *cubic*
    # remainders and the common quadratic remainder.
    J = h**2-3*h+3
    f1, f2 = h*x**2+(3-h)*x+h, h*x**2+(h+1)*x+h
    zero(F+(x+1)*f1*f2)
    zero(sp.discriminant(f1,x)+3*(h-1)*(h+3))
    zero(sp.discriminant(f2,x)+(h-1)*(3*h+1))
    zero(sp.Poly(X,x).LC()-J)
    K = 2*h**3*(h-1)**15*(h+3)**3*(4*h-3)/J**6
    D = h**2-12*h-21
    for f,det in ((f1,K*(h+3)**2),(f2,9*K*D)):
        N = matrix((x+1)*f, A*A+Z).col_join(matrix(X,2*Z)[1:,:])
        assert N.shape == (6,6)
        zero(N.det(method="domain-ge")-det)
    # N is now N2. Zero-based entries 2,3 in the first adjugate column.
    W = 9*h**3*(h-1)**14*(h+3)**2*(4*h-3)/J**6
    c2, c3 = 2*h**3-h**2+36*h-21, h**4+2*h**3+35*h**2-40*h-14
    for j,expected in ((2,-W*c2),(3,W*h*c3)):
        value = (-1)**j*N.minor_submatrix(0,j).det(method="domain-ge")
        zero(value-expected)
    d = sp.Symbol("d")
    for expr in (c2,c3):
        assert min(sp.Poly(expr.subs(h,d+12),d).all_coeffs()) > 0
    i0,i1,i2,m0,m1,m2 = sp.symbols("i0 i1 i2 m0 m1 m2")
    I = i0+i1*x+i2*x*x
    M = m0+m1*x+m2*x*x
    Q = sp.Poly((B**2+Z)*I+A*B*M,x)
    zero(Q.nth(1)-h*m0)
    zero(Q.nth(8)-h*h*i2)
    assert Q.nth(0)==0 and Q.degree()==8
    print("132: two mixed determinants, two signed cofactors and both end coefficients of Q verified.")

    # Second obstruction at D=0. Check the square identity as a
    # polynomial identity, then reduce the matrix before taking cofactors.
    P0,Q0,L0 = (u+v)*(u+w)/V,(u+v)*(v+w)/V,(u+w)*(v+w)/V
    T = (u+v)*(u+w)*(v+w)
    zero(P0*L0+Q0*L0-P0*Q0-2*w*T/V**2)
    zero((P0*L0+Q0*L0-P0*Q0)**2-4*P0*Q0*L0*(w*w-t*t)/V-(2*t*T/V**2)**2)
    assert D.subs(h,5)%7==0 and (h*J).subs(h,5)%7!=0
    def reduce7(entry):
        n,d = sp.cancel(entry).subs(h,5).as_numer_denom()
        return int(n)*pow(int(d),-1,7)%7
    N7 = N.applyfunc(reduce7)
    assert N7 == sp.Matrix([list(map(int,r)) for r in
                    ("111666","532056","466440","452216","104626","015456")])
    eta = N7.adjugate()[:,0]%7
    assert list(eta)==[1,1,2,2,3,6] and N7*eta%7==sp.zeros(6,1)
    I, M = (sum(eta[k+i]*x**i for i in range(3)) for k in (0,3))
    P, Q, L = (A*A+Z)*I+A*B*M, (B*B+Z)*I+A*B*M, 2*Z*I+A*B*M
    H = (P*L+Q*L-P*Q)**2-4*P*Q*L*I*Z
    for z, row in [(2,[6,1,3,4,4,5,5,6,3]), (4,[1,6,3,2,5,3,3,0,4])]:
        assert [a.subs({h:5,x:z})%7 for a in (A,B,Z,I,M,P,Q,L,H)] == row
    assert 4*pow(3,-1,7)%7 == 6 and 6 not in {i*i%7 for i in range(7)}
    print("132: square identity, reduction modulo 7, adjugate column, evaluation table and nonsquare verified.")

    # Section 4. The 16 orders have two constant residuals, so XY divides L.
    C5 = matrix(X*Y, 2*Z)
    assert C5.shape == (5, 6)
    # Raw minor obtained by deleting the zero-based column 3 (M0).
    minor = C5[:, [0, 1, 2, 4, 5]].det(method="domain-ge")
    zero(minor-16*(h-1)**12*(h+3)**4/(h**3*(h**2-3*h+3)**2))
    h1 = h*(h**2+6*h-15)
    h2 = -2*(h**3+7*h**2-9*h+9)
    h3 = -8*h*(h**2-3*h+3)
    h4 = 2*(8*h**3-25*h**2+18*h-9)
    vec = sp.Matrix([h1,h2,h1,h3,h4,h3])
    for entry in C5*vec:
        zero(entry)
    I, M = h1+h2*x+h1*x*x, h3+h4*x+h3*x*x
    zero((I-M).subs(x, 1))
    zero(sp.rem(2*Z*I+A*B*M, X*Y, x))
    P = (A*A+Z)*I+A*B*M
    R = -324*h**14*(h-1)**20*(h+3)**8*(h+6)*(4*h-3)
    zero(sp.Poly(P,x).LC()+8*h*h*J)
    assert sp.degree(P,x)==7
    zero(sp.resultant(P,F,x)-R)
    # Build the Sylvester matrix explicitly, first five shifts of P, then
    # seven shifts of F. Coefficients run from highest to lowest power.
    def shifts(poly,n):
        c = sp.Poly(poly,x).all_coeffs()
        return [[0]*k+c+[0]*(n-1-k) for k in range(n)]
    S = sp.Matrix(shifts(P,5)+shifts(F,7))
    assert S.shape==(12,12)
    zero(S.det(method="domain-ge")-R)
    zero(S[list(range(5,12))+list(range(5)),:].det(method="domain-ge")+R)
    print("16: M0 minor, kernel, lc(P), Res(P,F) and reversed Sylvester determinant verified.")


d4(a, b, ell)
