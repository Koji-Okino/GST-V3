"""Exact quartic and cubic tests for six choices of five records."""
from argparse import ArgumentParser
from collections import Counter
from csv import DictReader, DictWriter
from hashlib import sha256
from io import StringIO
from itertools import combinations, permutations, product
from pathlib import Path
from runpy import run_path

here = Path(__file__).resolve().parent
run_path(str(here / "limit.py"))
root = here.parent
import sympy as s
from flint import fmpz_poly as Poly

def read(name, digest):
    raw = (root / "data" / name).read_bytes()
    assert sha256(raw).hexdigest() == digest
    return list(DictReader(StringIO(raw.decode("ascii")), delimiter="\t"))

def indicator(label):
    return s.Matrix([int(i in label) for i in "12345"])

def coordinates():
    high = read("seven184.tsv","bca9eb1cd72d8bc7f7d1efdd0615e445b0d41aa30e60a3cea8440874038afe7f")
    changes = []
    for r in high:
        if r["case"] != "paired":
            continue
        changes.append(r["id"])
        i = int(r["id"])
        outer = [n for n in r["observed"].split(",") if n != r["k"]]
        M = s.Matrix.hstack(*map(indicator,[r["k"],outer[-1],r["b"],r["a"],"12345"])).inv()
        first,second = r["simple"].split(",")
        x,y,g,j,_ = M*indicator(first)
        assert x*g*j and not y
        M = s.diag(1,1,x/g,x/j,1)*M
        x,y,g,j,_ = M*indicator(second)
        assert x and not y and g==j
        out = []
        for k in outer:
            e,f,r0,w0,_ = M*indicator(k)
            assert f
            out.append((e/f,r0/f,w0/f))
        half = s.Rational(1,2)
        if i < 23:
            assert g/x==-1 and out==[(-1,0,-1),(half,half,-half),(0,1,-1),(0,0,0)]
        else:
            assert g/x==half and out==[(2,1,2),(-1,-1,0),(0,-1,1),(0,0,0)]
        print(i, r["profile"], r["observed"], r["k"])
    assert list(map(int,changes))==[19,21,22,23,24,25]
    return changes,high

x,t,u,d,a,b = s.symbols("x t u d a b")
Z = s.Matrix([1,0,-u])
C = s.Matrix([d,-u-d,1])

def clean(A):
    return A.applyfunc(s.factor)

def ev(v):
    v = s.Matrix([1,v,v*v])
    return v*v.T

def moments(c):
    return c*ev(0)/d-u*s.diag(0,0,1),(-c*u*ev(1)+ev(u)/d)/(u-1)**2

def hankel(a,b,S,d,u):
    q = [a,b]
    for v in S:
        q.append(s.factor(v+(u+d)*q[-1]-d*q[-2]))
    return s.Matrix(3,3,lambda i,j:q[i+j])

def det(M):
    # Replace the last column by M*C, a determinant-preserving operation.
    return s.factor(s.Matrix.hstack(M[:,0],M[:,1],clean(M*C)).det(method="domain-ge"))

def zero(v):
    assert s.cancel(v)==0

def triple_two():
    R,W = moments(s.Rational(1,2))
    A = (a+1)/(2*d*(u-1)**2)
    B = (b+u)/(2*d*(u-1)**2)
    Q = hankel(A,B,clean((R+W)*C-Z),d,u)
    T = [Q,3*Q-R-W,W-2*Q,R-2*Q]
    assert clean(sum(T,s.zeros(3)))==s.zeros(3)
    assert clean(T[0]-T[1]-T[2]-R)==s.zeros(3)
    assert clean(2*T[0]+T[2]-W)==s.zeros(3)
    assert clean((2*T[0]-T[1])*C-Z)==s.zeros(3,1)
    L = (1-d)*a+(d+u-2)*b
    J = (u**2-d)*a+(d-u)*b
    P = d*a*a-(d+u)*a*b+b*b
    zero(-8*d*d*(u-1)**4*det(Q)-(d-u)*P-u*J)
    zero(-2*d*(u-1)**4*det(clean(T[1]))/(3*u**2)-L)
    zero(2*d**2*(u-1)**4*det(clean(T[2]))/u+P-d*u*L)
    zero(s.linear_eq_to_matrix([L,J],a,b)[0].det()+(d+u)*(u-1)**2)
    zero(P.subs({d:-u,b:(1+u)*a/2})-(u-1)**2*a*a/4)
    for i,v,minor in [(0,u,-u/(4*d*(u-1)**2)),(2,1,-u**2/(2*(u-1)**2))]:
        H = clean(T[i].subs({a:0,b:0}))
        assert clean(H*s.Matrix([-v,1,0]))==s.zeros(3,1)
        zero(H.adjugate()[1,1]-minor)
    print("23,24,25: three determinant identities, exceptional line and two kernels verified.")

def triple_one():
    R,W = moments(-1)
    Q = hankel(a,b,clean(Z-(R+W)*C),d,u)
    T = [-R-W,2*Q,R-Q,W-Q]
    assert clean(T[0]*s.Matrix([-d,d-u,1]))==s.zeros(3,1)
    print("The first matrix in (50) has a fixed kernel vector for each u,d.")
    assert clean(sum(T,s.zeros(3)))==s.zeros(3)
    assert clean(T[1]/2+T[2]-R)==s.zeros(3)
    assert clean(-T[0]-T[1]/2-T[2]-W)==s.zeros(3)
    assert clean((-T[0]+T[1]/2)*C-Z)==s.zeros(3,1)
    f = [s.cancel(k*(u-1)**3*det(clean(M))) for k,M in [(1,Q),(d,R-Q),(d,W-Q)]]
    p = [s.Poly(g,a,b) for g in f]
    assert all(g.total_degree()==2 for g in p)
    c = [g.coeff_monomial(a*a) for g in p]
    L = [s.cancel((c[1]*f[j]-c[j]*f[1])/w) for j,w in
         [(0,2*d*u*(u-1)**3),(2,4*d*d*u*u*(u-1)**3)]]
    M,rhs = s.linear_eq_to_matrix(L,a,b)
    D = s.factor(M.det())
    n = clean(M.adjugate()*rhs)
    zero(D+d*d*(u-1)**4*(7*d*d-16*d*u-6*d+7*u*u))
    J = 4*d*d*u-7*d*u*u+6*d*u+9*d+4*u**3
    V = sum(v*n[0]**i*n[1]**j*D**(2-i-j) for (i,j),v in p[1].terms())
    zero(V-18*d**5*u**2*(u-1)**9*J)
    ut = (t*t-9)/(t*t+15)
    dt = -(t+3)**3/((t-3)*(t*t+15))
    sub = {d:dt,u:ut}
    zero(J.subs(sub))
    zero((7*u*u-6*u-9)**2-64*u**4+3*(u-1)*(u+3)**2*(5*u+3))
    D0 = s.factor(D.subs(sub))
    zero(D0+11943936*(t+3)**8*(t*t+5)*(t*t+9)/((t-3)**4*(t*t+15)**8))
    nt = clean(n.subs(sub))
    assert s.gcd(s.fraction(nt[1])[0],t*t+5)==1
    aa,bb = clean(nt/D0)
    for expression in (aa,bb):
        assert s.rem(144*(t+3)**3*(t**2+5),s.fraction(expression)[1],t)==0
    special = [g.subs({d:-3,u:-3}) for g in f]
    G = s.groebner(special,a,b,domain=s.QQ)
    for g in (168*a-360*b+125,256*b*b-128*b+457):
        assert G.reduce(g)[1]==0
    for sign in [1,-1]:
        value = {a:aa.subs(t,3*sign*s.I), b:bb.subs(t,3*sign*s.I)}
        zero(value[b]-s.Rational(1,4)-sign*21*s.I/16)
        for g in special:
            zero(g.subs(value))
    print("19,21,22: adjugate identity, parametrization and both exceptional fibers verified.")
    Rt,Wt = clean(R.subs(sub)),clean(W.subs(sub))
    Qt = hankel(aa,bb,clean((Z-(R+W)*C).subs(sub)),dt,ut)
    Ds = []
    for H in [-Rt-Wt,Qt,Rt-Qt,Wt-Qt]:
        adj = clean(clean(H).adjugate())
        assert s.factor(s.gcd_list([s.fraction(i)[0] for i in adj]))==(t-3)**2
        v = clean(adj[:,2]/adj[2,2])
        poly = s.factor(sum(v[j]*x**j for j in range(3)))
        Dq = s.fraction(poly)[0]
        vec = s.Matrix([s.expand(Dq).coeff(x,i) for i in range(3)])
        assert s.gcd_list(list(vec))==1
        assert clean(clean(H)*vec)==s.zeros(3,1)
        Ds.append(Dq)
    print("Four rank-two matrices and their primitive kernels verified.")
    return ut,dt,Ds

def projectivities(ut,dt,Ds):
    D1,D2,D3,D4 = Ds
    cx = s.factor(x*x-(ut+dt)*x+dt)
    cx0 = s.fraction(cx)[0]
    for f in [D1,D2]:
        assert s.Poly(f,x).LC()==s.expand((t-3)*(t*t+15))
    for i,j,v in [(cx0,D2,t*t-3),(D1,D2,4*t*t-3)]:
        assert s.rem(s.resultant(i,j,x),v,t)==0
    def remainder(z,r):
        poly = lambda f:s.Poly(f,x,domain=s.QQ.frac_field(t))
        return poly(z).rem(poly(r)).as_expr()
    ll = (x-1)*(x-ut)
    basis = [x*ll,ll,-dt*x*x,-dt*x]
    rows = []
    for r,w in [(D1,-1),(D2,2)]:
        row = [remainder(cx*z,r) for z in basis]
        row += [remainder(w*D3*D4*z,r) for z in (x,1)]
        rows += [[s.factor(g.coeff(x,i)) for g in row] for i in [0,1]]
    T = s.Matrix(rows).to_DM().rref()[0].to_Matrix()
    assert T[:,:4]==s.eye(4)
    B,A = clean(T[:2,4:]),clean(T[2:,4:])
    scale = (t+3)**4*(t*t-3)*(4*t*t-3)/((t-3)**3*(t*t+15)**4)
    K = clean((B*A.adjugate())*scale)
    def phi(v):
        return 289*v**4+688*v**3+492*v**2-192*v-189
    zero(K.det()-36*(t-3)**2*(t+3)**4*phi(t)*phi(-t))
    print("Cubic interpolation, two projectivities and their determinant factors verified.")
    return [Poly([int(c) for c in s.Poly(v,t,domain=s.ZZ).all_coeffs()[::-1]]) for v in K]

# Lists contain coefficients in ascending powers of x, over Z[t].
def mul(A,B):
    r = [Poly([])]*(len(A)+len(B)-1)
    for i,a in enumerate(A):
        for j,b in enumerate(B):
            r[i+j] += a*b
    return r

def prem(A,B):
    # Keep the same formal degrees in every column, including leading zeros.
    while len(A)>=len(B):
        a = A[-1]
        A = [b*B[-1] for b in A]
        for i,b in enumerate(B):
            A[i-len(B)] -= b*a
        A.pop()
    return A

def dt4(R):
    if len(R)==1:
        return R[0][0]
    return sum((-1)**j*r*dt4([v[:j]+v[j+1:] for v in R[1:]]) for j,r in enumerate(R[0]))

def cubic_test(K):
    t = Poly([0,1])
    k0,k1,k2,k3 = K
    c = (t-3)*(t*t+15)
    d = -(t+3)**3
    C = [d,-d-(t*t-9)*(t-3),c]
    def cube(A,B):
        return [mul(mul(a,b),c) for a,b,c in [(A,A,A),(A,A,B),(A,B,B),(B,B,B)]]
    E = cube([k2,k0],[k3,k1])
    F = cube([Poly([]),Poly([1])],[Poly([1]),Poly([])])
    L = [C[0]-2*d,C[1]+2*d,c]
    J = [Poly([]),-2*d,Poly([])]
    H = [[prem(mul(ff,v),mul(C,C)) for ff in W] for v,W in [(L,E),(J,F)]]
    # H[coefficient of h][input monomial][output monomial].
    T = []
    for I in combinations(range(4),3):
        for J0 in combinations(range(4),3):
            result = [Poly([]) for i in range(4)]
            for pp in permutations(J0):
                sign = (-1)**sum(i>j for i,j in combinations(pp,2))
                for X in product([0,1],repeat=3):
                    v = sign
                    for i,j,m in zip(I,pp,X):
                        v *= H[m][i][j]
                    result[sum(X)] += v
            T.append(result)
            if len(T)==5:
                break
        if len(T)==5:
            break
    F1,F2 = dt4(T[:4]),dt4(T[:3]+T[4:])
    g = F1.gcd(F2)
    def phi(v):
        return 289*v**4+688*v**3+492*v**2-192*v-189
    G = (t-3)**54*(t+3)**79*(t*t+15)**40*(phi(t)*phi(-t))**4
    assert g==126806761930752*G
    assert (F1//g).gcd(F2//g)==1
    print("Five cubic minors. Determinant degrees:",F1.degree(),F2.degree(),"gcd degree:",g.degree())

def census(changes,high,write):
    rows = read("five184.tsv","cef2c746fa43bd7f0ee87941051bb02f8aad0e978eb656c011382454f62dad2e")
    assert len(rows)==5166 and len({r["profile"] for r in rows})==196
    top = [r for r in rows if int(r["bound184"])>=7]
    for r,t in zip(top,high,strict=True):
        assert [r[k] for k in ("profile","observed","bound184","id178")]==[t[k] for k in ("profile","observed","bound","id")]
    new = []
    for r in rows:
        flag = r["id178"] in changes
        if flag:
            assert r["bound184"]=="7"
        new.append(dict(profile=r["profile"],observed=r["observed"],bound184=r["bound184"],
                        bound185="6" if flag else r["bound184"],id178=r["id178"],
                        method="quartic" if flag else "-"))
    left = [t for t in high if t["id"] not in changes]
    assert Counter(t["case"] for t in left)=={"other":13,"eight":3}
    counts = Counter(int(r["bound185"]) for r in new)
    assert counts=={1:1135,2:404,4:2814,5:172,6:625,7:13,8:3}
    print("196 profiles and 5166 choices:",sorted(counts.items()))
    for name,table in [("five185.tsv",new),("seven185.tsv",left)]:
        stream = StringIO(newline="")
        writer = DictWriter(stream,fieldnames=list(table[0]),delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(table)
        raw = stream.getvalue().encode("ascii")
        path = root / "results" / name
        if write:
            path.write_bytes(raw)
        assert path.read_bytes()==raw,name
        print(name,len(table),"rows verified.")

if __name__=="__main__":
    parser = ArgumentParser(allow_abbrev=False)
    parser.add_argument("--write",action="store_true")
    args = parser.parse_args()
    changes,high = coordinates()
    triple_two()
    matrix = projectivities(*triple_one())
    fixed = run_path(str(here/"interpolate185.py"))
    assert matrix==[fixed["k"+str(i)] for i in range(4)]
    print("Matrix K agrees with the fixed interpolation input.")
    cubic_test(matrix)
    census(changes,high,args.write)
