"""Exclude the exceptional curve and certify independence of the three octics."""
import limit
from math import comb, factorial
from flint import fmpz_poly, fmpz_mat, fmpq_poly
from restrictions131 import ring, R, t, w, T, W, m, n, q, f, g, h, k, D, phi, exact


def interpolate(values):
    # Lagrange interpolation at consecutive integers starting at 7.
    d = len(values)-1
    def tree(i,j):
        if i==j:
            weight = (-1)**(d-i)*comb(d,i)
            return fmpz_poly([-7-i,1]), fmpz_poly([values[i]*weight])
        l = (i+j)//2
        a,b = tree(i,l)
        c,e = tree(l+1,j)
        return a*c,a*e+b*c
    return exact(tree(0,d)[1],factorial(d))


def sample(value,bound):
    a = interpolate([value(i) for i in range(7,bound+8)])
    assert a(bound+8) == value(bound+8)
    return a


def table(p,i,j):
    out = [fmpz_poly() for _ in range(p.degrees()[i]+1)]
    for ex,c in p.terms():
        assert sum(ex)==ex[i]+ex[j]
        out[int(ex[i])][int(ex[j])] = c
    return out


def resultant_t(a,b):
    bound = int(a.degrees()[2]*b.degrees()[3]+a.degrees()[3]*b.degrees()[2])
    A,B = table(a,2,3),table(b,2,3)
    def value(x):
        u,v = [fmpz_poly([c(x) for c in data]) for data in (A,B)]
        assert u.degree()==len(A)-1 and v.degree()==len(B)-1
        return u.resultant(v)
    p = sample(value,bound)
    print('Sylvester bound',bound,'degree',p.degree(),flush=True)
    return p


def exceptional_minor():
    forms,counts = (f,g,h,k),(4,3,3,1)
    assert [p.degrees()[1:] for p in forms] == [(8,15,13),(8,13,15),(8,14,14),(11,20,20)]
    for p in forms:
        d = p.degrees()[1]
        value = sum(c*(2-w)**r*(t-2)**(d-r)*t**i*w**j for (_,r,i,j),c in p.terms())
        assert not value%phi
    def section(x):
        tables = [table(p.subs({'t':x}),1,3) for p in forms]
        def value(y):
            rows = []
            for A,count in zip(tables,counts):
                a = [p(y) for p in A]
                rows.extend(([0]*i+a+[0]*(12-i-len(a)))[1:] for i in range(count))
            return fmpz_mat(rows).det()
        return sample(value,159)
    cols = [section(x) for x in range(7,170)]
    terms = {}
    for j in range(160):
        p = interpolate([a[j] for a in cols[:-1]])
        assert p(169)==cols[-1][j]
        terms.update({(0,0,i,j):c for i,c in enumerate(p.coeffs()) if c})
    A = ring.from_dict(terms)
    assert A.degrees()[2:]==(138,143) and len(A)==13028
    print('Exceptional minor bidegree',A.degrees()[2:],'terms',len(A),flush=True)
    return A


def minor(cols):
    a,b,c = [[sum(v*t**i*w**j for (_,r,i,j),v in p.terms() if r==d)
              for d in cols] for p in (f,g,h)]
    y = sum(a[i]*(b[i-2]*c[i-1]-b[i-1]*c[i-2]) for i in range(3))
    assert y
    for b in (t,w,T,W,q,m,n):
        while not y%b:
            y = exact(y,b)
    return y.primitive()[1]


def residual(G):
    pieces = []
    for v,e in G.factor()[1]:
        if v.degree()==1:
            assert v[1]==1 and v[0] in (0,-1,-2)
        else:
            pieces.append(v)
    out = fmpz_poly([1])
    for p in pieces:
        out *= p
    print('Gcd degree',G.degree(),'residual degree',out.degree(),
          'factor degrees',sorted(p.degree() for p in pieces),flush=True)
    return out,pieces


def terminal(E,parts,polys,exceptional):
    # Over Q[w]/(p), use ascending coefficient lists in t or R.
    data = []
    for p in parts:
        modulus = fmpq_poly(p)
        zero,one,Y = fmpq_poly(),fmpq_poly([1]),fmpq_poly([0,1])
        def trim(a):
            while a and not a[-1]:
                a.pop()
            return a
        def monic(a):
            if not a:
                return []
            g0,c,_ = a[-1].xgcd(modulus)
            assert g0==one
            return [(x*c)%modulus for x in a]
        def remainder(a,b):
            assert b and b[-1]==one
            a = list(a)
            while len(a)>=len(b):
                lc,shift = a[-1],len(a)-len(b)
                for i,x in enumerate(b):
                    a[i+shift] = (a[i+shift]-lc*x)%modulus
                trim(a)
            return a
        def gcd(a,b):
            while b:
                b = monic(b)
                a,b = b,remainder(a,b)
            return monic(a)
        def coeff_t(A):
            return trim([fmpq_poly(v)%modulus for v in table(A,2,3)])
        B = [fmpq_poly([v]) for v in E.coeffs()]
        for P in polys:
            B = gcd(B,coeff_t(P))
        if len(B)==1:
            data.append((p.degree(),0))
            continue
        if not remainder(coeff_t(m*n),B):
            data.append((p.degree(),len(B)-1))
            continue
        assert exceptional and p.degree()==10 and len(B)==2
        # Recover t from the linear gcd. Check f and g in the R variable.
        def coeff_R(A):
            out = [zero]*(A.degrees()[1]+1)
            for (_,r,i,j),v in A.terms():
                out[int(r)] += (-B[0])**int(i)*Y**int(j)*v
            return trim([v%modulus for v in out])
        X = gcd(coeff_R(f),coeff_R(g))
        assert len(X)==3 and not remainder(coeff_R(D**2),X)
        assert not remainder(coeff_R(((t-2)*R+w-2)**2),X)
        data.append((10,1))
    print('Pairs (factor degree, gcd degree)',sorted(data),flush=True)
    return sorted(data)


def verify():
    from coefficients131 import Ephi, E as E28
    A = exceptional_minor()
    B = ring.from_dict({(0,0,j,i):c for (_,_,i,j),c in A.terms()})
    U,V = resultant_t(phi,A),resultant_t(phi,B)
    G = U.gcd(V)
    E,parts = residual(G)
    assert (U.degree(),V.degree(),G.degree(),E.degree()) == (929,943,498,18)
    assert E == fmpz_poly(Ephi)
    assert terminal(E,parts,[phi],True)==[(2,0),(2,0),(2,1),(2,1),(10,1)]
    print('Exceptional curve excluded.',flush=True)
    A,B,C,D0 = [minor(I) for I in [(0,1,8),(0,7,8),(0,1,2),(6,7,8)]]
    deg = [v.degrees()[2:] for v in (A,B,C,D0)]
    assert deg == [(26,25),(25,26),(32,27),(27,32)]
    print('Divided octic minors',deg,flush=True)
    H = [resultant_t(A,v) for v in (B,C,D0)]
    assert [v.degree() for v in H]==[1089,1225,1281]
    G = H[0].gcd(H[1]).gcd(H[2])
    E,parts = residual(G)
    assert (G.degree(),E.degree()) == (366,28)
    assert E == fmpz_poly(E28)
    assert terminal(E,parts,[A,B],False)==[(2,0),(2,1),(4,1),(4,1),(8,1),(8,1)]
    print('Three octic coefficient rows are independent.')


if __name__=='__main__':
    verify()
