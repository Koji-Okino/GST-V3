"""Cross-check (13) and (51)-(55) directly from the displayed row systems.

The projection rows are literal coefficient vectors from (3). The boundary
calculation reconstructs the model of v3.113 (46)-(52) without importing
degree112.py, boundary113.py or extra114.py.
"""
import limit
from itertools import combinations
from sympy import Matrix, symbols, Rational, expand, cancel, gcd
import contacts as C
import local as L


def check_spans():
    letters='ABFGHIJKLMNO'
    blocks = '1 2 12 13 14 15 23 24 25 34 35 45'.split()
    e = {k: tuple(int((str(i) in t) != ('5' in t)) for i in range(1,5))
         for k,t in zip(letters,blocks)}
    assert e==L.E
    def pairing(t,x):
        return sum(a*b for a,b in zip(t,e[x]))
    def plane(t):return ''.join(x for x in e if pairing(t,x)==0)
    matrices=[Matrix([e[x] for x in tri]) for tri in combinations(letters,3)]
    covered=set(plane(m.nullspace()[0]) for m in matrices if m.rank()==3)
    assert len(covered)==45 and covered==set(L.pr)
    rowmatrix = Matrix([
        (0,0,0,1), (0,0,1,0), (0,0,1,-1), (0,-1,1,0), (-1,0,0,1),
        (0,-1,1,1), (0,-1,1,-1), (-1,0,1,1), (-1,0,-1,1),
        (1,-1,0,-1), (1,-1,1,0)
    ])
    assert all(plane(rowmatrix.row(i))==C.planes[i] for i in range(11))
    assert rowmatrix.rank()==4
    print('45 planes, all 11 row incidence sets, rank verified',flush=True)
    def tovector(mask):
        return [i for i in range(11) if mask&(1<<i)]
    for mask in range(1<<11):
        v=Matrix([list(rowmatrix.row(i)) for i in tovector(mask)]) if mask else Matrix.zeros(0,4)
        kernel=v.nullspace()
        assert L.span(mask)==sum(1<<i for i in range(11) if all((rowmatrix.row(i)*vec)[0]==0 for vec in kernel))
    print('All 2048 row spans match independent null spaces.',flush=True)


def check_boundary():
    z,a,b,f,h,i,X,j,l,Y,n,o,r,p,t=symbols('z a b f h i X j l Y n o r p t')
    I1=X+i+z
    L1=Y+l+z
    lam=h-j-z+n-o
    P=j+l+f-a+z-2*o
    Q=h+i+f-b+2*z-2*n
    H0=r*Q
    J0=p*P-z*(j+z)
    N0=-r*X
    O0=p*L1-z*(o+z)
    F0=2*O0-J0-z*Y-j*l+a*f-a*z+f*z+o*(P-2*z)
    Z=H0+z*X+h*i-F0+b*f-l*(h+i-f+b)
    S=J0+z*Y+j*l-F0+(a+z)*f-a*z-i*(j+l-f+a+z)+z*(j+l-f+a+z)
    k1=2*r*(h-r)-lam*l
    k2=2*p*(j+2*z-p)+lam*(i+2*z)
    X1=r*r*Q-lam*Y*z
    X2=p*p*P+lam*I1*z
    D0=r*Q*X-Y*Z
    D1=p*P*L1-I1*S
    u=H0+z*X+h*i+F0-b*f-2*N0-n*Q+2*n*z+Q*z
    e=H0+N0+h*n-(h+n)*z-J0-O0-j*o-lam*(i+l)
    A=t-a
    B=t-b
    G=t
    K=t-z
    H=t*t+h*t+H0
    J=t*t+j*t+J0
    I=t*t+i*t+z*X
    L=t*t+l*t+z*Y
    N=t*t+n*t+N0
    O=t*t+o*t+O0
    F=t*t+f*t+F0
    W=-t+i+2*b+z-2*(n-o)
    V=t-l-2*(n-o)-2*a
    D=A*I*O-B*L*N
    v=expand(J*D-A*B*F*K*N-L*O*F*W).coeff(t,5)
    w=expand(H*D+A*B*F*G*O-I*N*F*V).coeff(t,5)
    # The ten homogeneous equations in the order used for (53).
    system=Matrix([k1,k2,X1,X2,u,e,v,w,D0,D1])
    Pc,Qc=symbols('Pc Qc')
    red={z:0,n:1-h+j+o,a:j+l+f-2*o-Pc,b:3*h+i+f-2*j-2*o-2-Qc}
    # The four boundary branches in the chart where lambda is one.
    substitution = {i: -2*p*(j-p), l: 2*r*(h-r)}
    for er in (r,Qc):
        for ep in (p,Pc):
            zs = [expand(g.xreplace(red).xreplace(substitution).subs({er:0, ep:0}))
                  for g in (Z,S)]
            assert gcd(*zs) == 1
            print(er,ep,'Z,S gcd = 1')

    # Quadric, linear variable, chart, sample and last four coordinates.
    charts = [
        ((a-b)*h-a*b, h, {a:1,n:0,o:0,h:b/(1-b),j:-b/(1-b)}, {b:3}, [n,o,h,j]),
        ((a+3*n)*j-n*(3*a-4*n), j, {n:1,o:0,h:0,j:(3*a-4)/(a+3),b:-2}, {a:1}, [o,h,j,b]),
        ((b+3*o)*h-o*(3*b-4*o), h, {o:1,n:0,j:0,h:(3*b-4)/(b+3),a:-2}, {b:1}, [n,j,h,a])
    ]
    expected = [
        (Rational(-163195641,2), Rational(-6034,95941), Rational(-6130,287823),
         0, Rational(-1034476420,82842079329)),
        (Rational(4256875,4), Rational(-72,695), Rational(75,556),
         0, Rational(-28125,1236544)),
        (Rational(11325125,8), Rational(-525,3698), Rational(927,12943),
         0, Rational(-984375,54700816))
    ]
    print('Chart, minor, r1, p1, z1, quadratic coefficient:')
    for idx,(pol,dr,ct,pt,tail) in enumerate(charts,1):
        assert gcd(pol.diff(dr),pol.subs(dr,0)) == 1
        sub = {z:0,r:0,p:0,i:0,l:0,f:0} | ct
        assert all(cancel(g.xreplace(sub)) == 0 for g in list(system)+[pol])
        assert cancel((lam*Y*I1).xreplace(sub)) != 0
        cols = [r,p,z,i,l,f]+tail
        M = system.jacobian(cols).xreplace(sub)
        assert all(cancel(g) == 0 for g in (Y*M[3,:]+X*M[2,:]))
        pt.update({X:5,Y:7})
        m = M.xreplace(pt)
        assert m.rank() == 9
        # The left null vector kills the image of any second-order
        # correction to the arc in the direction of the right null vector.
        right = m.nullspace()[0]
        right /= right[-1]
        left = m.T.nullspace()[0]
        left /= left[3]
        data = {key:expand(value).xreplace(pt) for key,value in sub.items()} | pt
        arc = data | {q:data[q]+t*entry for q,entry in zip(cols,right)}
        second = (left.T*system)[0].xreplace(arc).expand().coeff(t,2)
        result = (m.minor_submatrix(3,9).det(), *right[:3], second)
        assert result == expected[idx-1]
        print(idx,*result)


if __name__ == '__main__':
    check_spans()
    check_boundary()
