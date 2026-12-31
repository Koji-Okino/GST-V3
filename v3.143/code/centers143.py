"""Integer and finite-field certificates for quadratic centers and two rational ones."""
import limit
from endpoint137 import tests,t,r,z,v,X,Y
from exceptional142 import scale, quadratic_rows, lift, norm_order
from corners140 import prepare,lower
from weighted141 import specialize
from faces142 import charts,S,P,NAMES,sheared,val
from flint import fq_default_ctx, fq_default_poly_ctx, fmpz_mod_poly_ctx, nmod_poly

def golden_infinity(ps,h):
    # u=1/x and v=a, where a^2=a+1. The powers of v now lie in a quadratic field.
    rr,q=prepare(ps,None,0)
    rows=[]
    for row in rr:
        entries=[]
        for n,l,j,c in row:
            k=n-l
            assert k >= 0
            if k>=h: continue
            a,b=1,0
            for _ in range(l): a,b=b,a+b
            entries.extend([(k,0,j,0,a*c),(k,0,j,1,b*c)])
        rows.append(entries)
    return q,norm_order(lift(1,1,rows,1,h))

def integer():
    ps=list(tests())
    star=[(s,f.compose(t,r,v,z,Y,X)) for s,f in ps]
    for a,polys in enumerate((ps,star)):
        q,cert=golden_infinity(polys,8)
        print('infinity, golden',a,q,cert,flush=True)
        assert q+cert//2>=(99-2*a)+1
    for shear,m,d,h in [(False,4,11,8),(True,6,12,9)]:
        D,E,rows=quadratic_rows(star,True,shear,h)
        certs=[norm_order(lift(D,E,rows,c,h)) for c in range(3,5 if shear else 7)]
        print('half, imaginary, transposed, shear',int(shear),certs,flush=True)
        assert min(certs)>=2*(m+d)
    rr,q=prepare(star,0,-2)
    layers=[[e for e in row if e[0]<7] for row in rr]
    certs=[lower(specialize(layers,c,7)) for c in (3,4)]
    print('zero, -2, transposed',q,certs,flush=True)
    assert q+min(certs)>=11
    both=[(s,scale(scale(f,2,2),3,2)) for s,f in ps]
    rr,q=prepare(both,1,1)
    layers=[[e for e in row if e[0]<9] for row in rr]
    cert=lower(specialize(layers,-1,9))
    print('half, half, antidiagonal',q,cert,flush=True)
    assert q+cert>=13

def modular():
    data=charts()
    field=fq_default_ctx(modulus=fmpz_mod_poly_ctx(P)([-1,-1,1]))
    polys=fq_default_poly_ctx(field)
    def homogeneous(pair,degree,swap=False):
        a,b=pair
        if swap:
            a,b=a.transpose(),b.transpose()
        return polys([field([int(a[degree-i,i]),int(b[degree-i,i])])
                      for i in range(degree+1)])
    for i,j,m in [(2,2,8),(3,3,8),(1,2,1),(1,3,1),(0,10,2)]:
        assert val(data[i,j])==val(data[j,i])==m
        f=homogeneous(data[i,j],m)
        g=homogeneous(data[j,i],m,True)
        assert f.degree()==g.degree()==m and f.gcd(g).degree()==0
        print('Coprime faces',NAMES[i],NAMES[j],m)
    Z=nmod_poly([0,1],P)
    for j in (6,7):
        s=2*S[j]%P
        a=data[4,j][0]
        b=data[j,4][0].transpose()
        def ordinary(u):
            return nmod_poly([int(u[4-i,i]) for i in range(5)],P)
        f,g=ordinary(a),ordinary(b)
        assert f.degree()==g.degree()==4 and f.gcd(g)==(Z-s)**2
        def weighted(u):
            r=sheared(u,s)
            assert all(not r[i,j] for i in range(7) for j in range(4)
                       if i+2*j<6)
            return nmod_poly([int(r[6-2*i,i]) for i in range(4)],P)
        f,g=weighted(a),weighted(b)
        assert f.degree()==g.degree()==2 and f.gcd(g).degree()==0
        print('Half and',NAMES[j],'common double slope',s,'coprime quadratic faces')
    a=data[4,4][0]
    assert not a[0,0] and a[1,0]==a[0,1] and a[1,0]
    # w=x+y. Initial parts of F and (F-F*)/(x-y) in the basis x^2,w.
    c=int(a[2,0]-a[1,1]+a[0,2])
    d=int(a[0,1])
    e=int(a[3,0]-a[2,1]+a[1,2]-a[0,3])
    h=int(a[2,0]-a[0,2])
    assert (c*h-d*e)%P
    print('Half diagonal',c,d,e,h,'determinant',(c*h-d*e)%P)

if __name__=='__main__':
    modular()
    integer()
