"""Second calculation of (21)-(32) for the four endpoint exclusions.

Use integer polynomials for the affine rows and projection. Compare the
outputs of (30) up to sign. Eliminate v directly over a second prime field.
The proof in characteristic zero uses affine130.py.
"""
import limit
from flint import fmpz, fmpz_mpoly_ctx, nmod_mpoly_ctx
from affine130 import cases, projected, records

pmod = 65537
assert fmpz(pmod).is_prime()
small = nmod_mpoly_ctx.get(('z','v'), pmod)
ring = fmpz_mpoly_ctx.get(('t','r','z','v','Y'))
t,r,z,v,Y = ring.gens()


def divide(poly, den):
    q,rem = divmod(poly, den)
    assert not rem
    return q


def coefficients(f, index, size):
    blocks = [dict() for i in range(size)]
    for mon,c in f.terms():
        m = list(mon)
        j,m[index] = int(m[index]),0
        blocks[j][tuple(m)] = c
    return [ring.from_dict(a) for a in blocks]


def remainder(f, a, b):
    # Horner evaluation with t^2 = at+b, then substitute t = 0 and 1.
    c,d = t*0,t*0
    for k in reversed(coefficients(f,0,6)):
        c,d = k + d*b, c + d*a
    return c,c+d


def determinant(rows):
    # Fraction-free elimination with row exchanges.
    m = [list(row) for row in rows]
    n = len(m)
    sign,prev = 1,1
    for i in range(n-1):
        j = next(k for k in range(i,n) if m[k][i])
        if j != i:
            m[j],m[i] = m[i],m[j]
            sign = -sign
        pivot = m[i][i]
        for a in range(i+1,n):
            for b in range(i+1,n):
                m[a][b] = divide(pivot*m[a][b]-m[a][i]*m[i][b],prev)
        prev = pivot
    return sign*m[-1][-1]


def primitive(f, factors):
    # Saturate by repeated gcds without factoring the endpoint products.
    assert f
    f = divide(f, f.content())
    for product in factors:
        while True:
            g = f.gcd(product)
            if g.is_constant():
                break
            f = divide(f,g)
    return f


def reconstruct(index):
    u = z
    one = z**0
    X,P = [(u,one),(-u,one),(-one,u),(3*one,one)][index]
    q = (1+u*u)*X+(1-2*u)*P
    J = (1+v*v)*Y+1-2*v
    x,p,y = J*X,J*P,q*Y
    ell = J*q+p+q-2*x-2*y
    alpha,beta = r*u*p,1-r*v*q
    A,B,K = t-alpha,t-beta,t-1
    I,L = t*K+r*((1-t)*x+t*q),t*K+r*((1-t)*p+t*y)
    W,V = r*u*u*x-t,K+r*v*v*y
    N,O = [K*r*u*x,t*(alpha-1),t*K],[-K*beta,t*r*v*y,t*K]
    C = [2*(r*u*x+beta),2*(alpha-1-r*v*y),r*((1+u*u)*x-q)-2*beta]
    ab = (u+1)*((u+1)*x+(1-3*u)*p)
    cd = (x+p)*(u*x+(1-2*u)*p)
    D,E,F = [],[],[]
    for n,o in zip(N,O):
        h0,h1 = remainder(L*o*W+2*A*B*K*n,1+r*(x-q),-r*x)
        j0,j1 = remainder(I*n*V-2*A*B*t*o,1+r*(p-y),-r*p)
        R = divide(h0,x*r*r)
        D.append(q*R-divide(h1,r*r))
        E.append(divide(p*j1-y*j0,y*r*r))
        F.append(cd*R+ab*divide(j0,r*r))
    m = F[-1].subs({'r':0})
    T = [divide(2*f+m*c,r) for f,c in zip(F,C)]
    matrix = []
    for row in (D,E,C,T):
        pairs = [coefficients(f,1,2) for f in row]
        matrix.append([a for a,b in pairs]+[b for a,b in pairs])

    # Shift t by one to expand the numerator of Q in powers of t-1.
    pn = coefficients(L**2*W+A**2*I*K,0,6)
    qn = coefficients((I**2*V-B**2*L*t).compose(t+1,r,z,v,Y),0,6)
    assert not pn[0] and not qn[0]
    pc = [divide(k,r) for k in pn[1:]]
    qc = [divide(k,r) for k in qn[1:]]
    PP = sum(a*t**i for i,a in enumerate(pc))
    QQ = sum(a*K**i for i,a in enumerate(qc))
    assert (PP-QQ).degrees()[0] == 2
    a,b,c,d = [divide(U.subs({'t':i}),r) for U in (PP-QQ,QQ) for i in (0,1)]
    h,j = [coefficients(U,0,5)[2] for U in (PP-QQ,QQ)]
    (a0,a1),(b0,b1),(c0,_),(d0,_),(h0,h1),(j0,_) = [
        coefficients(U,1,2) for U in (a,b,c,d,h,j)]
    Z0 = h0*(j0+ell)
    theta = (h1*(h0*(a0*d0-b0*c0)-ell*a0*b0)
             -b1*(a0*Z0-h0*h0*c0)+a1*(b0*(Z0+ell*h0)-h0*h0*d0))

    units = [z*(z**4-1),v*(v**4-1),q*X*P*(X-P)*(X+P)*(z*X-P),
             ((z+1)*X+(1-3*z)*P)*(z*X+(1-2*z)*P)]
    both = units+[Y,J,Y**2-1,v*Y-1,(v+1)*Y+1-3*v,v*Y+1-2*v]
    cols = [(0,1,2,3),(0,1,2,4),(0,1,2,5),(0,1,3,4),(0,2,3,4),(1,2,3,4)]
    minors = [determinant([[row[k] for k in c] for row in matrix]) for c in cols]
    f,g,h,i,j,m,s = [primitive(poly,both) for poly in minors+[theta]]

    def bracket(*polys):
        return primitive(determinant([coefficients(a,4,len(polys)) for a in polys]),units)
    U,V = bracket(f,g,Y*g,i,m),bracket(f,g,Y*g,j,m)
    H = divide(U,3*v*v-3*v+2)
    assert divide(V,3*v-1) in (H,-H)
    D = bracket(f,g,Y*g,Y*f,h,s)
    E = bracket(f,g,Y*g,Y**2*g,h,i)
    dg,ds = int(g.degrees()[4]),int(s.degrees()[4])
    W = bracket(*([Y**k*g for k in range(ds)]+[Y**k*s for k in range(dg)]))
    return H,D,E,W

def reduce_poly(f):
    terms = {}
    for (t,r,i,j,y), c in f.terms():
        assert t == r == y == 0
        terms[int(i),int(j)] = int(c) % pmod
    return small.from_dict(terms)


def check(i):
    dz, dv, da, db, A, m = records[i]
    computed = reconstruct(i)
    for new,ref in zip(computed,projected(*cases[i])):
        assert new in (ref,-ref)
    H,D,E,W = map(reduce_poly, computed)
    assert [h.degrees() for h in (H,D,E,W)] == list(zip(dz,(17,dv,27,41)))
    a,b,c = [H.resultant(h,'v') for h in (D,E,W)]
    assert a.degrees() == (da,0) and b.degrees() == (db,0)
    gcd = a.gcd(b)
    unit = small.from_dict({(j,0):int(k) % pmod for j,k in enumerate(A.coeffs())})
    residual, rem = divmod(gcd,unit)
    assert rem.is_zero() and gcd.degrees() == (A.degree()+m,0)
    assert residual.degrees() == (m,0) and residual.gcd(c).is_one()
    print('Case', i+1, 'degrees', da, db, c.degrees()[0],
          'gcd degree', gcd.degrees()[0], 'residual degree', m, 'final gcd 1')


if __name__ == '__main__':
    print('Direct resultants in v modulo', pmod)
    for index in range(4):
        check(index)
