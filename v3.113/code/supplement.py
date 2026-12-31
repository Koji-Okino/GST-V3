"""Additional exact checks for (23), (63), (72)-(77) in the release."""
import limit
from sympy import Matrix, Rational, expand, factor, symbols, cancel
import boundary113 as model


def derivative():
    t, u, h, i, j, l, n, o, b, f, q = symbols("t u h i j l n o b f q")
    H, I, J, L, N, O, B, F, Q = (1 + s*t for s in (h,i,j,l,n,o,b,f,q))
    first = H*(1-t)*N - u*t*J*O - I*L
    second = H*I + u*t*B*F - (1-t)*N*Q
    assert expand(first + second).coeff(t, 1) == 2*h-l-q
    print("(23) is the sum of the linear coefficients of the first two residuals in (22).")


def center():
    m = model
    values = {m.N:1, m.O:1, m.H:2-m.F, m.J:2-m.F,
              m.A:0, m.B:0, m.U:0, m.V:0, m.R:0, m.T:0, m.z:0}
    assert m.vanishes([g.xreplace(values) for g in (m.lam,m.V,m.U+2*m.z,m.q0)])
    chart = Matrix(m.chart1)
    minor = chart[:3,:].jacobian([m.R,m.T,m.z]).xreplace(values).det()
    assert expand(minor - 16*(2-m.F)**4*m.Y) == 0
    print("Gamma_0: lambda, ell, d, Q vanish. Elimination minor = 16*(2-f)^4*Y.")


def four_plane():
    # A dense chart of three-dimensional subspaces of <u,e,v,w>.
    # At the sample on E, vary the triple over Q(x,y,s).
    m = model
    x, y, s, t = symbols("x y s t")
    rows = m.openchart
    u,e,v,w = rows[4:8]
    eq = rows[:3] + [e+x*u,v+y*u,w+s*u] + rows[8:]
    cols = [m.A,m.B,m.N,m.O,m.R,m.T,m.U,m.V,m.z]
    c = dict.fromkeys(cols, 0)
    sample = {m.H:2,m.J:3,m.F:7,m.X:11,m.Y:13}
    direction = Matrix([1,1,0,0,0,0,0,0,0])
    assert m.vanishes(Matrix(rows).jacobian(cols).xreplace(c)*direction)
    fixed = c | sample
    jac = Matrix(eq).jacobian(cols).xreplace(fixed)
    minor = jac[:,1:]
    det = factor(minor.det(method='domain-ge'))
    assert expand(det + 130*(797654*x + 1931207*y - 2266086*s + 223366)) == 0
    rhs = -m.coefficient(eq,fixed,cols,direction,2)
    def cramer(k):
        g = minor.copy()
        g[:,k] = rhs
        return factor(g.det(method='domain-ge'))
    nr, np = cramer(3), cramer(4)
    out = {x:0,y:0,s:0}
    assert det.xreplace(out) == -29037580
    r2, p2 = (cancel(a/det).xreplace(out) for a in (nr,np))
    assert (r2,p2) == (Rational(642551,1116830),-Rational(157102,1116830))
    scaled = 13*m.p0.xreplace(fixed)*np**2 + 11*m.q0.xreplace(fixed)*nr**2
    fourth = (scaled/(13*det**2)).xreplace(out)
    assert fourth == Rational(308271622133,113391749900)
    # Separately solve all eight retained equations through order four at e,v,w.
    eq0 = [g.xreplace(out) for g in eq]
    inverse = minor.xreplace(out).inv()
    arc = {k: t*d for k,d in zip(cols,direction)}
    for power in range(2,5):
        subs = sample | arc
        residual = Matrix([expand(g.xreplace(subs)).coeff(t,power) for g in eq0])
        for k,d in zip(cols[1:], -inverse*residual):
            arc[k] += d*t**power
    subs = sample | arc
    assert all(expand(g.xreplace(subs)).coeff(t,i) == 0 for g in eq0 for i in range(5))
    assert [expand(rows[3].xreplace(subs)).coeff(t,i) for i in range(5)] == [0,0,0,0,fourth]
    print("E, triple (e+x*u,v+y*u,w+s*u) at the sample: det =",det)
    print("Cramer numerators for r2 and p2:",nr, np)
    print("Triple e,v,w: r2 =",r2,"p2 =",p2)
    print("Eight retained equations vanish through order four. X2 starts at order four:", fourth)


def estimates():
    # Compare weights on I_*, S_6 and S_<6 separately.
    budget = (1,3,6)
    bounds = ((1,Rational(7,2),Rational(7,2)),(1,2,2),(1,Rational(9,2),6))
    factors = [max(Rational(a,b) for a,b in zip(row,budget)) for row in bounds]
    assert factors == [Rational(7,6),1,Rational(3,2)]
    B = (2*(8*117-4)-52)*9
    assert [3*B*k for k in factors] == [57078,48924,73386]
    print("Factors applied to (77): 7/6, 1, 3/2. Bounds: 57078, 48924, 73386.")


if __name__ == "__main__":
    derivative()
    center()
    four_plane()
    estimates()
