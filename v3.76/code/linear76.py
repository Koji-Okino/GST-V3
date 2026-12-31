"""Exact linear tests for prescribed rational sextics. Python 3.10+, Linux/WSL."""
from base71 import E, V, pol, prod, solve_constants, x
from wronskian75 import inputs, qforms, kappa, screen
from itertools import combinations
from sympy import Matrix, Integer


def same(e, i, j):
    return (i in e) == (j in e)


def ratio(b, Q, e, i, j):
    """Same-class ratio modulo b_e. The other class supplies an invertible pivot."""
    if i == j or not same(e, i, j):
        raise ValueError("two distinct labels in the same class required")
    k = next(k for k in V if not same(e, i, k))
    return (Q[j, k] * Q[i, k].invert(b[e])).rem(b[e])


def top_weights(b, c, i):
    """Value of w_i at [1:0], using only the top two input coefficients."""
    j, k, l, n = [p for p in V if p != i]
    def top(a, d):
        return (b[a].nth(6)*b[d].nth(6),
                b[a].nth(6)*b[d].nth(5) + b[a].nth(5)*b[d].nth(6))
    u, du = top((j,k), (l,n))
    v, dv = top((j,l), (k,n))
    z, _ = top((j,n), (k,l))
    factor = (-1)**(i-1)*kappa(c,i)*c[j,k]*c[l,n]*c[j,l]*c[k,n]
    return factor*(u*dv-du*v)/z


def scalar_row(b, c, Q, i=1, j=2, k=3):
    """Coefficients of t_i, t_j, t_k at infinity. Denominators are cleared."""
    u, v = top_weights(b,c,i), top_weights(b,c,j)
    A, B, C = Q[i,k].nth(24), Q[j,k].nth(24), Q[i,j].nth(24)
    return {i:A*B*v*v-B*B*u*v, j:A*B*u*u-A*A*u*v, k:C*C*u*v}


def seed_basis(L, R):
    """Basis of quartics u with [x^5](Ru)=[x^5](R^2 u)=0 modulo L."""
    R2 = (R*R).rem(L)
    # Each column contains the two top coefficients for one monomial.
    cols = [tuple((p*pol(x**z)).rem(L).nth(5) for p in (R,R2)) for z in range(5)]
    def det(a,b):
        return cols[a][0]*cols[b][1]-cols[a][1]*cols[b][0]
    piv = next(((a,b) for a,b in combinations(range(5),2) if det(a,b)),None)
    if piv is None:
        return []
    a,b = piv
    return [pol(x**z - det(z,b)/det(a,b)*x**a - det(a,z)/det(a,b)*x**b)
            for z in range(5) if z not in piv]


def lift_data(b, Q, edges, i, j, e):
    maps = {}
    for k in V:
        if i == k:
            continue
        g = e if k == j else next(g for g in edges if same(g,i,k))
        r = ratio(b,Q,g,i,k)
        maps[k] = (b[g], (r*r).rem(b[g]))
    return maps


def lift(u,i,maps):
    """Keep the degree-five coefficients as constraints. Truncate only in other rows."""
    t, errors = {i:u}, []
    for k,(L,R2) in maps.items():
        v = (R2*u).rem(L)
        errors.append(v.nth(5))
        t[k] = v - pol(v.nth(5)*x**5)
    return t,errors


def constraint_column(t, errors, P, b, kappas, edges, extra):
    s = {i:t[i].mul_ground(Integer(1)/kappas[i]) for i in V}
    out = list(errors)
    # Rows 1 and 2 span the row space of P over the fraction field.
    for k in (1,2):
        row = sum((P[k,j]*s[j] for j in V if j!=k), pol(0))
        out.extend(row.nth(p) for p in range(17))
    for i,j in edges:
        k = next(k for k in V if k not in (i,j))
        rem = (P[k,i]*s[i]+P[k,j]*s[j]).rem(b[i,j])
        out.extend(rem.nth(p) for p in range(6))
    if extra is not None:
        out.append(sum(val*t[k].nth(4) for k,val in extra.items()))
    return Matrix(out)


def solve_stage(b, c, edges, use_scalar):
    """After the constant and (for six edges) root tests. Return a status and t."""
    Q = qforms(b,c)
    P = {}
    for e in E:
        i,j = e
        P[i,j] = c[e]*b[e]**2
        P[j,i] = -P[i,j]
    kappa_values = {h:kappa(c,h) for h in V}
    e = edges[0]
    i,j = e
    basis = seed_basis(b[e],ratio(b,Q,e,i,j))
    if not basis:
        return "seed",None
    maps = lift_data(b,Q,edges,i,j,e)
    extra = scalar_row(b,c,Q) if use_scalar else None
    lifted = [lift(u,i,maps) for u in basis]
    A = Matrix.hstack(*(constraint_column(t,errors,P,b,kappa_values,edges,extra)
                        for t,errors in lifted))
    kernel = A.nullspace()
    if not kernel:
        return "rank 3",None
    if len(kernel)!=1:
        raise ArithmeticError("unexpected kernel dimension")
    z = kernel[0]
    t = {k:sum((z[h]*lifted[h][0][k] for h in range(3)),pol(0)) for k in V}
    return "completion", t


def decide(data, center=None):
    """Choose six edges off a center. Prefer an endpoint of a repeated sextic."""
    if center is not None and center not in V:
        raise ValueError("center must lie in 1..5")
    b = inputs(data)
    c = solve_constants(b)
    if c is None:
        return "constants",None
    if screen(b)[0] < 52:
        return "roots",None
    repeated = [e for e in E if b[e].gcd(b[e].diff()).degree()>0]
    if center is None:
        center = repeated[0][0] if repeated else 1
    edges = [e for e in E if center not in e]
    return solve_stage(b,c,edges,not any(center in e for e in repeated))


def seven(data, edges=None):
    """Any seven distinct edges. No root count or derivative values needed."""
    edges = list(E[:7] if edges is None else edges)
    if len(edges)!=7 or len(set(edges))!=7 or not set(edges).issubset(E):
        raise ValueError("choose seven distinct pairs i < j")
    b = inputs(data)
    c = solve_constants(b)
    return ("constants",None) if c is None else solve_stage(b,c,edges,False)


def recover_factors(t, Q, i=1):
    """For an accepted line, one row of the polar form recovers every a_j."""
    from wronskian75 import common
    row = {i:t[i]}
    for j in V:
        if j==i:
            continue
        k = next(k for k in V if k not in (i,j))
        r,s,h = Q[i,k],Q[j,k],Q[i,j]
        row[j] = (r**2*t[j]+s**2*t[i]-h**2*t[k]).exquo(2*r*s)
    divisor, _, degree = common(row.values(),4)
    if degree!=2:
        raise ArithmeticError("unexpected polar gcd")
    return {j:row[j].exquo(divisor) for j in V}


def assemble_forms(a,Q):
    """Construct all differences and check their additivity."""
    delta = {(i,j):Q[i,j]*prod(a[k] for k in V if k not in (i,j)) for i,j in E}
    F = {1:pol(0), **{j:delta[1,j] for j in V if j!=1}}
    if any(F[j]-F[i]!=delta[i,j] for i,j in E):
        raise ArithmeticError("failure of additivity")
    return F


def reconstruct(data):
    """Return (a,F) or None. Rehomogenize at degrees two and thirty."""
    from base71 import coprime
    b = inputs(data)
    _,t = decide(b)
    if t is None:
        return None
    Q = qforms(b,solve_constants(b))
    a = recover_factors(t,Q)
    if (any(f.degree()>2 for f in a.values()) or
        sum(f.degree()<2 for f in a.values())>1 or
        not coprime(list(b.values())+list(a.values()))):
        raise ArithmeticError("unexpected factors")
    return a,assemble_forms(a,Q)
