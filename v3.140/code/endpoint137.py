"""Integer elimination for endpoint values at length three. Requires python-flint."""
import limit
from functools import lru_cache
from math import comb
from flint import fmpz, fmpz_poly, fmpz_mpoly_ctx, nmod_mat, fmpz_mat

ring = fmpz_mpoly_ctx.get(('t','r','u','v','X','Y'))
t,r,z,v,X,Y = ring.gens()


def exact(f, g):
    h, rem = divmod(f, g)
    assert not rem
    return h


def strip(f, units):
    assert f
    for g in units:
        while not f % g:
            f = exact(f, g)
    return exact(f, f.content())


def det(M, cols):
    @lru_cache(None)
    def minor(c):
        if not c:
            return z**0
        i = len(M)-len(c)
        return sum((-1)**k*M[i][j]*minor(c[:k]+c[k+1:]) for k,j in enumerate(c))
    return minor(tuple(cols))


def tests():
    u = z
    
    x,p,y,q = 4+(2*u-1)*X,(2*u+1)+(1+u*u)*X,4+(2*v-1)*Y,(2*v+1)+(1+v*v)*Y
    common = 5
    assert common == (1+u*u)*x+(1-2*u)*p == (1+v*v)*y+(1-2*v)*q
    # v3.129 (15)-(16), (20)-(21)
    k = t-1
    alpha, beta = r*u*p, 1-r*v*q
    A, B = t-alpha, t-beta
    I, L = t*k+r*(x+(q-x)*t), t*k+r*(p+(y-p)*t)
    W, V = r*u*u*x-t, k+r*v*v*y
    N, O = (k*r*u*x,t*(alpha-1),t*k), (-k*beta,t*r*v*y,t*k)
    R, D, E, Z = [], [], [], []
    for n,o in zip(N,O):
        rho = (L*o*W+2*A*B*k*n) % I
        eta = (I*n*V-2*A*B*t*o) % L
        R.append(exact(rho.subs({'t':0}),r*r*x))
        D.append(q*R[-1]-exact(rho.subs({'t':1}),r*r))
        Z.append(-exact(eta.subs({'t':0}),r*r))
        E.append(p*exact(eta.subs({'t':1}),r*r*y)+Z[-1])
    C = [2*(r*u*x+beta),2*(alpha-1-r*v*y),r*((1+u*u)*x-q)-2*beta]
    ab = (u+1)*((u+1)*x+(1-3*u)*p)
    cd = (x+p)*(u*x+(1-2*u)*p)
    assert cd-p*ab == u*(x-3*p)*(x-u*p)
    F = [cd*a-ab*b for a,b in zip(R,Z)]
    m = F[2].subs({'r':0})
    T = [exact(2*f+m*c,r) for f,c in zip(F,C)]
    M = []
    for row in (D,E,C,T):
        assert all(not f.degrees()[0] and f.degrees()[1] <= 1 for f in row if f)
        M.append([a.subs({'r':0}) for a in row]+[a.derivative('r') for a in row])
    # v3.129 (17)-(19), using direct polynomial quotients.
    P0 = exact(L*L*W+A*A*I*k,r*t)
    Q0 = exact(I*I*V-B*B*L*t,r*k)
    W0 = P0-Q0
    assert W0.degrees()[0] == 2
    a,b,c,d = [exact(p0.subs({'t':i}),r) for p0 in (W0,Q0) for i in (0,1)]
    h,j = [exact(f.derivative('t').derivative('t').subs({'t':0}),2) for f in (W0,Q0)]
    ell = common+p+q-2*x-2*y
    Z0 = h*(j+ell)-ell*r*(b-a)
    f = h*(a*d-b*c)-ell*a*b
    g,jj = a*Z0-h*h*c,b*(Z0+ell*h)-h*h*d

    theta = h.derivative('r')*f-b.derivative('r')*g+a.derivative('r')*jj
    H = det([D,E,C],(0,1,2))
    g0 = g.subs({'r':0})
    for name,poly,indices in [
        ('theta',theta,[0,1,2]),
        ('GJ',g0*jj-jj.subs({'r':0})*g,[1,2]),
        ('GH',g0*H-H.subs({'r':0})*g,[1])]:
        for i in range(3):
            if i in indices:
                yield name+str(i),strip(poly.subs({'r':0}),[])
            poly=poly.derivative('r')
    for name in ['0123','0124','0134','0235','1245','0125','0135','0145','0234','1234']:
        poly=strip(det(M,tuple(map(int,name))),[u,v,x,y,p,q])
        yield name,poly
        yield name+'*',ring.from_dict({(0,0,l,k,j,i):h for (_,_,k,l,i,j),h in poly.to_dict().items()})

def mons(d):
    return [(i,k-i) for k in range(d+1) for i in range(k+1)]


def W(s):
    return s*(s+1)*(2*s-1)*(s*s+1)*(7*s**6-3*s**5-13*s**4+37*s**3-44*s*s+28*s-8)


def shifted_degree(f,k):
    # Center X at -2/u - 1/u^2, then scale its displacement by u^(-3).
    # In the returned pairs, the second entry is the new column exponent.
    coeff={}
    for e,a in f.to_dict().items():
        m=e[k+2]
        for j in range(m+1):
            for h in range(m-j+1):
                p=list(e)
                p[k]-=m+2*j+h
                p[k+2]=j
                p=tuple(p)
                coeff[p]=coeff.get(p,0)+a*comb(m,j)*comb(m-j,h)*(-2)**(m-j-h)*(-1)**h
    return {(e[k],e[k+2]) for e,b in coeff.items() if b}


def penalty(i):
    return max(i-6,0) if i<9 else 9


def build():
    labels=[]
    rows=[]
    degrees=[]
    shifted=[]
    count={7:0,8:0,9:0}
    for name,f in tests():
        assert all(e[0]==e[1]==0 for e in f.to_dict())
        d=max(sum(e[4:]) for e in f.to_dict())
        count[d]+=1
        direct=f.degrees()[2:4]
        uv=[shifted_degree(f,k) for k in (2,3)]
        # Check the exceptional columns at both ends before row extension.
        for k,s in [(4,z),(5,v)]:
            for h in range(8,10):
                part=ring.from_dict({e:c for e,c in f.to_dict().items() if e[k]+9-d==h})
                assert not part%W(s)**(h-7)
        for i,j in mons(9-d):
            rows.append(f*X**i*Y**j)
            labels.append((name,i,j))
            degrees.append(direct)
            shifted.append(tuple(max(e-3*m+penalty(a+m) for e,a in terms)
                                 for terms,m in zip(uv,(i,j))))
    for F in rows:
        for key,q in ((4,z),(5,v)):
            for m in (8,9):
                part=ring.from_dict({e:c for e,c in F.to_dict().items() if e[key]==m})
                assert not part%W(q)**(m-7)
    print('counts',count,'rows',len(rows),flush=True)
    assert count=={7:1,8:12,9:13} and len(rows)==55
    print('row sums',tuple(map(sum,zip(*degrees))),'shifted sums',tuple(map(sum,zip(*shifted))),flush=True)
    assert tuple(map(sum,zip(*degrees)))==(857,852)
    assert tuple(map(sum,zip(*shifted)))==(-63,-63)
    assert sum(3*i-penalty(i) for i,j in mons(9))==479
    print('column adjustment 479, bidegree bound (416,416)')
    print('after dividing W^4 at both endpoints (372,372)')
    return rows,labels,shifted


def specialize(rows,a):
    fixed=[]
    for f in rows:
        coeff={}
        for e,k in f.subs({'u':a}).to_dict().items():
            if e[4:] not in coeff:
                coeff[e[4:]]=[0]*(f.degrees()[3]+1)
            coeff[e[4:]][e[3]]=k
        fixed.append([fmpz_poly(coeff.get(m,[])) for m in mons(9)])
    return fixed


def interpolate(rows):
    # Bound 416 from the change of columns, no modular interpolation.
    f=fmpz_poly([])
    g=fmpz_poly([1])
    for i in range(418):
        a=(i+1)//2*(-1)**(i%2)
        value=fmpz_mat([[p(a) for p in row] for row in rows]).det()
        if f(a)!=value:
            coeff,rem=divmod(value-f(a),g(a))
            assert not rem and i<417
            f+=coeff*g
        g*=fmpz_poly([-a,1])
    return f


def exceptional(rows,labels,shifted):
    prime=1000003
    assert fmpz(prime).is_prime()
    value=(prime+1)//2
    idx=[i for i,(a,b) in enumerate(mons(9)) if b<8]
    assert len(idx)==52
    numeric=nmod_mat([[int(row[j](value)%prime) for j in idx] for row in rows],prime)
    dropped=[46,47,50]
    chosen=[j for j in range(55) if j not in dropped]
    assert [labels[i] for i in dropped]==[('0125*',0,0),('0135',0,0),('0145*',0,0)]
    mat=nmod_mat([[numeric[i,j] for j in range(52)] for i in chosen],prime)
    assert mat.rank()==52 and int(mat.det())==894471
    bound=sum(shifted[j][0] for j in chosen)+sum(3*mons(9)[i][0]-penalty(mons(9)[i][0]) for i in idx)
    assert bound==413
    print('exception rank 52, omitted rows',[labels[i] for i in dropped],flush=True)
    print('exception determinant mod 1000003',int(mat.det()),'degree bound',bound,'reduced',bound-44)
    return bound


if __name__=='__main__':
    rows,labels,shifted=build()
    a=specialize(rows,2)
    exceptional(a,labels,shifted)
    assert nmod_mat([[int(p(3)%1000003) for p in row] for row in a],1000003).rank()==55
    print('rank at (2,3) mod 1000003 = 55',flush=True)
    f=interpolate(a)
    g=interpolate(specialize(rows,3))
    print('integer slice degrees',f.degree(),g.degree(),flush=True)
    assert f.degree()==g.degree()==382
    s=fmpz_poly([0,1])
    gcd=f.gcd(g)
    assert gcd//gcd.content()==W(s)**4*s**5*(s*s+1)*(2*s-1)
    print('primitive gcd degree',gcd.degree(),'verified')
    import json
    from pathlib import Path
    path=Path(__file__).resolve().parents[1]/'data'/'slices137.json'
    actual=[[int(a) for a in h.coeffs()] for h in (f,g)]
    assert json.loads(path.read_text('ascii'))==actual
    print('All 766 slice coefficients verified.')
