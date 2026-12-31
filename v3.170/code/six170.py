"""The twelve remaining six-record choices, over Q(alpha), alpha^2+alpha+1=0."""
import limit
from csv import DictReader
from itertools import permutations
from pathlib import Path

from flint import fmpz_poly
import sympy as s
from exchange169 import coords

ROOT = Path(__file__).resolve().parents[1]
KEYS = "UVWPQRST"
# (D7,D8), degrees of the two exchange determinants, exponents at 0,1,1/3.
EXPECTED = {
    1: ("WP",80,78,22,33,22),
    2: ("WV",89,88,25,34,27),
    3: ("WT",77,76,23,29,23),
    6: ("UV",88,88,25,34,26),
    7: ("UW",84,84,25,35,22),
    8: ("UQ",80,78,22,29,26),
    9: ("UP",80,78,22,33,22),
    11: ("WQ",80,78,22,29,26),
    13: ("UR",79,79,22,33,22),
    14: ("UT",76,76,23,29,22),
    15: ("US",80,80,22,29,27),
}


def configurations():
    with (ROOT/"results"/"lifts168.tsv").open(encoding="ascii", newline="") as f:
        rows = list(DictReader(f, delimiter="\t"))
    with (ROOT/"results"/"choices169.tsv").open(encoding="ascii", newline="") as f:
        table = list(DictReader(f, delimiter="\t"))
    cases = set(EXPECTED) | {4}
    assert len(rows) == 18 and len(table) == 2016
    assert len({(r["profile"],r["observed"]) for r in table}) == 2016
    assert {r["bound169"] for r in table} == {"1","2"}
    assert [(int(r["row168"]),r["profile"],r["observed"]) for r in table if r["bound169"]=="2"] == [
        (j,rows[j-1]["profile"],rows[j-1]["observed"]) for j in sorted(cases)]
    assert len({r["profile"] for r in table}) == 196

    points = [(1,0,0),(0,1,0),(1,1,0),(1,0,1),(1,0,-1),(0,1,1),(0,1,-1),(1,1,1)]
    for i in sorted(cases):
        row = rows[i-1]
        data = [coords(e,row["u"]) for e in [row[k] for k in "abc"]+row["observed"].split(",")]
        def images(perm,sign):
            out = []
            for x,y,z,h in data:
                r,b,c = [(x,y,0)[j] for j in perm]
                v = (r-c) or (b-c)
                assert abs(v)==1
                out.append((v*(r-c),v*(b-c),v*sign*z,v*(h-2*c)))
            return out
        if i==4:
            a,b,c,*obs = images((0,1,2),1)
            assert a==(1,0,0,0) and b==(1,0,0,2) and c==(1,0,1,1)
            assert set(obs)=={(0,1,0,2),(1,0,-1,1),(0,1,1,1),
                              (0,1,-1,1),(1,1,1,1),(1,1,-1,1)}
            continue
        d,e = EXPECTED[i][0]
        known = dict(zip(KEYS,[p+(h,) for p,h in zip(points,(2,2,0,1,1,1,1,1))]))
        for perm in permutations(range(3)):
            for sign in (1,-1):
                a,b,c,*obs = images(perm,sign)
                if (a[:3]==b[:3]==known[d][:3] and {a[3],b[3]}=={0,2} and c==known[e]
                    and set(obs)=={known[k] for k in KEYS if k not in (d,e)}):
                    break
            else:
                continue
            break
        else:
            raise AssertionError(i)
    print("Configurations verified. Row 4 reduces to the quartic-square case of v3.169.")


t,l,a = s.symbols("t l a")


def red(f):
    return s.rem(s.expand(f),a*a+a+1,a)


def pencil():
    u,v,w = s.symbols("u v w")
    ell = (v-u-w)*(v-a*u-(-1-a)*w)*(v-(-1-a)*u-a*w)
    assert red(ell-(v**3-u**3-w**3-3*u*v*w))==0
    assert red((v*v-u*w)*(u*u+v*w)-(u*v+w*w)**2-w*ell)==0
    b = -1-a
    L1,La,Lb = (1-l)*t,-b*l*(t-1),a*t*(t-l)
    U,V,W = red(-L1-b*La-a*Lb),red(L1+La+Lb),red(-L1-a*La-b*Lb)
    assert red(V-U-W-3*L1)==red(V-a*U-b*W-3*La)==red(V-b*U-a*W-3*Lb)==0
    for rho,h in ((a,1),(b,l)):
        assert red((2*U+rho*W).subs(t,h))==red((2*V-rho**2*W).subs(t,h))==0
    Q,S,T = [s.cancel(red(f)/(3*t)) for f in (V**2-U*W,U**2+V*W,U*V+W**2)]
    N = (t-l)*(t-1)
    C = 3*l*(l-1)
    assert red(Q*S-T*T-C*W*N)==0
    P,R = [s.cancel(red(f)/N) for f in (V*S+U*T,U*Q+V*T)]
    forms = [U,V,W,P,Q,R,S,T]
    assert all(s.degree(f,t)==2 for f in forms)
    X,Y,Z = red(V*R*S),red(U*P*Q),red(C*U*V*W)
    assert red(X-Z-V*P*T)==red(Y-Z-U*R*T)==0
    assert red(X-Y-Z-W*P*S)==red(X-Y+Z-W*Q*R)==0
    assert red(s.resultant(U,W,t)-3*l*(l-1)*(3*l-1))==0
    print("Pencil identities and the resultant of U,W verified.")
    return forms,X,Y


class Pair:
    """Polynomials in l with coefficients in Z[a] / (a^2+a+1)."""
    __slots__ = ("u","v")
    def __init__(self,u=0,v=0):
        self.u = fmpz_poly(u) if isinstance(u,(int,list)) else u
        self.v = fmpz_poly(v) if isinstance(v,(int,list)) else v
    def __add__(self,o):
        return Pair(self.u+o.u,self.v+o.v)
    def __sub__(self,o):
        return Pair(self.u-o.u,self.v-o.v)
    def __neg__(self):
        return Pair(-self.u,-self.v)
    def __mul__(self,o):
        u,v,x,y = self.u,self.v,o.u,o.v
        return Pair(u*x-v*y,u*y+v*(x-y))
    def __bool__(self):
        return bool(self.u or self.v)
    def __pow__(self,n):
        if n==0:
            return Pair(1)
        r = self**(n//2)
        return r*r*self if n%2 else r*r
    def __truediv__(self,o):
        x,y = o.u,o.v
        z = x-y
        n = x*z+y*y
        assert n
        u,r = divmod(self.u*z+self.v*y,n)
        v,q = divmod(self.v*x-self.u*y,n)
        assert not (r or q)
        return Pair(u,v)
    def deg(self):
        return max(self.u.degree(),self.v.degree())
    def expr(self):
        def poly(f):
            return sum(int(c)*l**i for i,c in enumerate(f.coeffs()))
        return poly(self.u)+a*poly(self.v)


def convert(f):
    def pol(q):
        return fmpz_poly(list(map(int,reversed(s.Poly(q,l).all_coeffs()))))
    out = []
    for c in reversed(s.Poly(f,t).all_coeffs()):
        assert s.degree(c,a)<=1
        out.append(Pair(pol(c.subs(a,0)),pol(s.expand(c).coeff(a))))
    return out


def rows(f,h):
    """Two rows for H-Rh mod f, each scaled by the eighth power of lc(f)."""
    A,B,C = f
    basis = [(C**8,Pair()),(Pair(),C**8)]
    for k in range(2,10):
        b,c = basis[-1]
        basis.append((-c*A/C,b-c*B/C))
    def row(b):
        return [-sum((q*v for q,v in zip(h,b[j:])),Pair()) for j in range(4)]+list(b)
    return [row(b) for b in zip(*basis)]


def minors(M):
    """Bareiss elimination on twelve common rows and four test rows."""
    M = [r[4:]+r[:4] for r in M]
    den = Pair(1)
    for i in range(12):
        k = next(k for k in range(i,14) if M[i][k])
        if k!=i:
            for r in M:
                r[i],r[k] = r[k],r[i]
        p = M[i][i]
        for r in M[i+1:]:
            for j in range(i+1,14):
                r[j] = (p*r[j]-r[i]*M[i][j])/den
        den = p
    # The four determinants have the same possible column-permutation sign.
    return [(r[12]*u[13]-r[13]*u[12])/den for r in M[12:14] for u in M[14:16]]


def determinants(D,heights,d,e):
    M = []
    div = Pair(1)
    for f,h,k in zip(D,heights,KEYS):
        if k in (d,e):
            continue
        M += rows(f,h)
        div = div*f[2]**8
    f = D[KEYS.index(d)]
    A,B,C = f
    assert C.deg()==0 and C
    M += rows(f,[])+rows(f,heights[0])
    m00,m01,m10,m11 = [z/div for z in minors(M)]
    return C*m00-B*m01+A*m11,m10-m01


def low_lift(D,heights):
    # A solution with degrees (2,8) works on all eight fibers at l=-1/3.
    v = [81,1458,-243,-74,444,240,-972,5076,2916,2160,-11988,-5994]
    def ev(poly):
        return sum(int(c)*(-3)**(22-i) for i,c in enumerate(poly.coeffs()))
    for f,h in zip(D,heights):
        assert ev(f[2].u) or ev(f[2].v)
        for r in rows(f,h):
            z = sum((q*Pair(c) for q,c in zip(r[:3]+r[4:13],v,strict=True)),Pair())
            assert z.deg()<=22 and ev(z.u)==ev(z.v)==0
    print("Common lower lift at -1/3 verified for all eight fibers.")


def check():
    configurations()
    forms,X,Y = pencil()
    D = list(map(convert,forms))
    heights = list(map(convert,(2*X,2*Y,0,X,X,Y,Y,X)))
    low_lift(D,heights)
    for i,(case,m,n,j,k,h) in EXPECTED.items():
        f,g = determinants(D,heights,*case)
        assert (f.deg(),g.deg())==(m,n)
        common = Pair([0,1])**j*Pair([-1,1])**k*Pair([-1,3])**h*Pair([1,3])
        A,B = (f/common).expr(),(g/common).expr()
        assert red(s.resultant(A,B,l))!=0
        print(i,case,m,n,j,k,h,1)
    print("All 2016 choices in 196 profiles have bound one.")


if __name__=="__main__":
    check()
