"""Harmonic records: integral projection and exact quotient algebra tests."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from sympy import symbols, Poly, rem, linear_eq_to_matrix
from flint import fmpz_mpoly_ctx

import itertools

def pencil():
    t,a,b,c,d,x,y,k=symbols('t a b c d x y k')
    P=t**2+a*t+1;R=t**2+b*t+c;Q=t**2+x*t-c*d;S=t**2+y*t+d

    def bar(U):return U.subs(t,-t)
    M=[]
    for W,Z in ((2*k*R**2*bar(S)-t**2*Q,P),(k*P**2*bar(Q)-t**2*S,R)):
                    T=Poly(rem(W,Z,t),t)
                    for i in range(2):M.append(T.nth(i))
    A,v=linear_eq_to_matrix(M,[x,y,d]);B=A.row_join(-v)
    # The last column homogenizes the constant with h.

    def fp(z):
                    return ctx.from_dict({m:int(v) for m,v in Poly(z,k,a,b,c).terms()})
    return [[fp(z) for z in row] for row in B.tolist()]

def exact(f,g):
    q,r=divmod(f,g)
    assert not r and q*g==f
    return q

ctx=fmpz_mpoly_ctx.get(['k','a','b','c'])
k,a,b,c=ctx.gens()
M=pencil()
def det(m):
    if len(m)==1:return m[0][0]
    return sum((-1)**j*x*det([r[:j]+r[j+1:] for r in m[1:]]) for j,x in enumerate(m[0]))
def col(i):
    rows=M[:i]+M[i+1:]
    return [(-1)**(i+j)*det([r[:j]+r[j+1:] for r in rows]) for j in range(4)]
def variation(m,n):
    # Coefficient of z in det(m+z*n), using multilinearity in the rows.
    assert len(m)==len(n)==4
    return sum(det(m[:i]+[n[i]]+m[i+1:]) for i in range(4))

def tests71(u,v,p,q,r,s,i,j):
    return u*q-v*p,r*j-s*i,2*u*i-r*p,2*v*j-s*q

def norm(a,c,u,v): return u*u*c-a*u*v+v*v
def rs(a,c,x,d,h):return norm(a,c,x-a*h,d-c*h)
Res=rs(a,1,b,c,1)
Other=rs(a,1,-b,c,1)
F=exact(det(M),c)
assert F.degrees()[0]==4 and len(F)==233
def tr(z):return list(map(list,zip(*z)))
def adj(z):return [[(-1)**(i+j)*det([r[:i]+r[i+1:] for r in z[:j]+z[j+1:]]) for j in range(4)] for i in range(4)]
def mult(z,u):return [[sum(x*y for x,y in zip(r,c)) for c in tr(u)] for r in z]
def reduceMat(z):
    kx=[r[:] for r in z]
    d=ctx.constant(1);ind=list(range(len(z[0])))
    for j in range(min(len(z),len(z[0]))):
                    target=[(len(kx[i][t]),i,t) for i in range(j,len(z)) for t in range(j,len(z[0])) if kx[i][t]]
                    assert target
                    _,i,t=min(target)
                    kx[i],kx[j]=kx[j],kx[i]
                    ind[t],ind[j]=ind[j],ind[t]
                    for r in kx:r[t],r[j]=r[j],r[t]
                    h=kx[j][j]
                    assert h
                    for r in kx[j+1:]:
                                    for t in range(j+1,len(r)):r[t]=exact(h*r[t]-r[j]*kx[j][t],d)
                                    r[j]=ctx.constant(0)
                    d=h
    return kx,ind
J=[[e.subs({0:0}) for e in r] for r in M];K=[[e.derivative(0) for e in r] for r in M]
assert det(K)==-8*c*Res**4 and det(J)==-c**2*(c**2+1)
T=[[exact(e,2*c*Res**2) for e in r] for r in mult(adj(K),J)]


# Twice the norm difference on the diagonal.
I=[[ctx.constant(int(i==j)) for j in range(4)] for i in range(4)]
inds=list(itertools.combinations_with_replacement(range(4),2))
def matrix(U):return [U[i][j]+(U[j][i] if j!=i else 0) for i,j in inds]
def outer(x,y):return [[u*v for v in y] for u in x]
def sub(A,B):return [[u-v for u,v in zip(r,s)] for r,s in zip(A,B)]
W=[matrix(sub(outer(J[i],K[j]),outer(J[j],K[i]))) for i,j in itertools.combinations(range(4),2)]
def L(m,c0,u,v):return [[2*c0*i*j-m*(i*l+k*j)+2*k*l for j,l in zip(u,v)] for i,k in zip(u,v)]
def normmatrix(s):
    Pn=L(a,1,[1,0,0,-a],[0,0,-c,-1]);Rn=L(b,c,[0,1,0,-b],[0,0,1,-c])
    return [[x-4*s*y for x,y in zip(r,t)] for r,t in zip(Pn,Rn)]
def mak(s):
    Z=normmatrix(s)
    t2=mult(T,T)
    return W+[matrix(mult(tr(i),mult(Z,j))) for i,j in [(I,I),(I,T),(T,T),(T,t2)]]

def residual(sign):
    # Determinant up to sign by fraction-free elimination.
    raw=reduceMat(mak(sign))[0][-1][-1]
    factor=c**5*Res**8*Other**2*(c*c+1)**(2 if sign==1 else 3)
    z=exact(raw,factor)
    const=int(z.content())
    assert const==2**13
    z=exact(z,ctx.constant(const))
    assert (z.total_degree(),len(z))==((18,257) if sign==1 else (16,207))
    print("Sign",sign,"absolute content",const,"degree",z.total_degree(),"terms",len(z))
    return z
def mono(L,H,X,C):
    U,V=L[-1],0
    for i,z in enumerate(reversed(L[:-1]),1):
                    U,V=z*H**i-C*V,H*U-X*V
    return U,V
def prod(x,y):
    return [sum(x[i]*y[j] for i in range(len(x)) for j in range(len(y)) if i+j==n) for n in range(len(x)+len(y)-1)]

# Repeat for each vanishing middle coefficient. Only the first two
# eliminations take place over the integers. Letters k and B now stand
# for the eigenvalue and the remaining middle coefficient.
def slice180(a0, expected):
    results=[]
    B=b if 1 in a0 else a
    ss=2 if 1 in a0 else 1
    A=a.subs(a0);b0=b.subs(a0);D=Res.subs(a0)

    def coef(G):
        return [sum([int(v)*B**u[ss]*c**u[3] for u,v in G.terms() if u[0]==j],ctx.constant(0)) for j in range(4)]

    def remK(z):
        z=z[:]
        for j in range(len(z)-1,3,-1):
            if not z[j]:continue
            for t in range(4): z[j-4+t]-=z[j]*ch[t]
        return z[:4]
    tm=[[z.subs(a0) for z in r] for r in T]
    ch=coef(det([[k*I[i][j]-tm[i][j] for j in range(4)] for i in range(4)]))

    def reduceK(z):
        r=[ctx.constant(0)]*4
        for j in range(z.degrees()[0],-1,-1):
            r=remK([sum([int(v)*B**u[ss]*c**u[3] for u,v in z.terms() if u[0]==j],ctx.constant(0))]+r)
        return sum(v*k**i for i,v in enumerate(r))

    def shrink(z):
        for g in (B,c,D,ctx.constant(2)):
            while z and not z%g:z=z//g
        return z
    from flint import fmpz_poly as Poly1
    # First variation of the determinant of multiplication in the quartic algebra.

    def pair(z,w):
        g,h=coef(z),coef(w)
        r=[remK([0]*i+g) for i in range(4)]
        return variation(r,[remK([0]*i+h) for i in range(4)])

    def half(g):
        return ctx.from_dict({(0,0,u[ss]//2,u[-1]):v for u,v in g.terms() if not u[ss]%2})

    def unip(g):
        z=[[] for i in range(g.degrees()[2]+1)]
        for u,v in g.terms():
            j,l=u[2:];z[j]+=[0]*(1+l-len(z[j]));z[j][l]=int(v)
        return list(map(Poly1,z))
    # Pseudo-division then four shifted rows, retaining all leading factors.

    def res(z,p):
        u,v=unip(z),unip(p)
        for i in range(len(v)-1,3,-1):
            l=v.pop()
            v=[e*u[4] for e in v]
            for j in range(4): v[i+j-4]-=l*u[j]
        mm=[v]
        for i in range(3):
            prev=mm[-1]
            mm.append([u[4]*t-prev[-1]*y for t,y in zip([0]+prev[:3],u[:4])])
        x=det(mm)
        assert x!=0
        # With d=deg_w(L), the initial pseudo-remainder represents
        # a4^(d-3)*L. The next three rows contribute a4^(1+2+3).
        # Norm(L)=Res(Z,L)/a4^d. Verify the resulting polynomial identity.
        deg=p.degrees()[2]
        assert deg>=3
        den=ctx.from_dict({(0,0,0,j):coeff for j,coeff in enumerate(u[4].coeffs())})
        out=ctx.from_dict({(0,0,0,j):coeff for j,coeff in enumerate(x.coeffs())})
        assert z.resultant(p,2)*den**(3*deg-6)==out
        print('Resultant identity verified, degree',deg)
        return x//x.gcd(x.derivative())

    def ggs(i):
        X,Y,Hd,H=tr(adj([[k*I[i][j]-tm[i][j] for j in range(4)] for i in range(4)]))[i]
        yield X,Y,Hd,H
        Q=[-c*Hd,X,H];S=[Hd,Y,H]
        u,v=mono(prod(prod(S,S),[c,-b0,1]),*Q[::-1])
        p,q=mono([0,0,1,A,1],*Q[::-1])
        yield shrink(reduceK(u*q-v*p))
    from flint import fmpq_mpoly_ctx,fmpq_poly, fmpq_mat
    cc=fmpq_mpoly_ctx.get(('l','t','c'))
    l,t,y=cc.gens()

    def cn(g):return cc.from_dict({(u[0],u[ss],u[-1]):int(v) for u,v in g.terms()})
    chi=cn(k**4+sum(v*k**i for i,v in enumerate(ch)))

    def one(i,sg):
        V=next(ggs(i))
        X,Y,d,h=V
        return cn(rs(A,1,X,-c*d,h)-4*sg*rs(b0,c,Y,d,h))
    # Drop a zero eigenvalue over the Gaussian rationals.

    def exc(sg,w):
        assert not (chi%w)%l
        f=(chi%w)//l
        z=cc.constant(0)
        for i in [1,0,3,2]:
            u=one(i,sg)%w%f%w
            C=det([[sum((v*y**zz[2]*t**zz[1] for zz,v in ((u*l**j)%f%w).terms() if zz[0]==q),cc.constant(0)) for j in range(3)]for q in range(3)])%w
            if C:return C
        raise AssertionError("No exceptional norm")

    def zx(g):
        d=g.degrees()[1];h=fmpq_poly([0])
        for u,v in g.terms():
            if u[1]==d:h[u[2]]=v
        return h

    def mon(g,w):
        h=zx(w);a=zx(g)
        gg,ii,jj=a.xgcd(h)
        assert gg==1
        return (g*sum(v*y**j for j,v in enumerate(ii.coeffs())))%w
    # Remove all factors supported on B times the resultant of P and R.

    def sat(g,w):
        g=mon(g,w)
        f=cn(D*B)
        while g.degrees()[1]>0:
            x=mon(f%g%w,w) if f%g%w else cc.constant(0)
            val=g
            while x:
                val,x=x,mon(val%x%w,w) if val%x%w else cc.constant(0)
            if val.degrees()[1]<=0:break
            q,r=divmod(g,val)
            assert not r%w and not (g-q*val)%w
            g=q%w
        return g

    def fieldgcd(g,h,w):
        g=mon(g,w)
        h=h%g%w
        while h:
            h=mon(h,w);g,h=h,g%h%w
        return g
    # The triangular quotient uses eigenvalue, middle coefficient, and c.

    def check(w,z,s,gs):
        assert z%w
        z=sat(z%w,w)
        for v in gs:z=fieldgcd(z,cn(v),w)
        assert z
        if not z.degrees()[1]:return
        f=chi%z%w
        if w==y*y+1:
            assert not f%l
            f=f//l
        def red(v):return v%f%z%w
        n,m,d=f.degrees()[0],z.degrees()[1],w.degrees()[2]
        assert n==(3 if w==y*y+1 else 4) and m>0 and d>0
        if n==3:assert m==(16 if ss==2 else 12)
        N=n*m*d
        results.append(N)
        def vec(p):
            a=[0]*N
            for (i,j,r),v in p.terms():a[(i*m+j)*d+r]=v
            return a
        def mat(p):
            v=red(p)
            return [vec(red(l**i*t**j*y**q*v)) for i in range(n) for j in range(m) for q in range(d)]
        # The row space is the sum of the images of multiplication by the tests.
        rows=[];ts=[]
        for i in [1,0,3,2]:
            V=[red(cn(v))for v in next(ggs(i))]
            def mul(u,v):return red(u*v)
            X,Y,D0,H=V;C=-y*D0
            for p in [one(i,s)]:
                if red(p):rows+=mat(p)
            def remprod(B1,H0,L):
                u,v=L[-1],cc.constant(0)
                for j,r in enumerate(L[-2::-1],1):
                    u,v=red(r*red(H**j)-H0*v),red(H*u-B1*v)
                return u,v
            o=cc.constant(1);a1=cn(A);b1=cn(b0)
            zero=cc.constant(0)
            Q=[C,X,H];S=[D0,Y,H]
            u,v=remprod(X,C,list(map(red,prod(prod(S,S),[y,-b1,o]))))
            p,q=remprod(X,C,[zero,zero,o,a1,o])
            r,s0=remprod(Y,D0,list(map(red,prod(prod(Q,Q),[o,-a1,o]))))
            i0,j0=remprod(Y,D0,[zero,zero,y,b1,o])
            for test in tests71(u,v,p,q,r,s0,i0,j0):
                if red(test):rows+=mat(test)
            valid=red(H*D0)
            for v0 in (rs(a1,1,X,C,H),rs(b1,y,Y,D0,H),rs(a1,1,Y,D0,H),rs(b1,y,X,C,H),rs(a1,1,-Y,D0,H),rs(b1,y,-X,C,H),(H*(D0-C))**2-H*(Y-X)*(X*D0-Y*C)):
                valid=mul(valid,v0)
            ts.append(valid)
            if rows and fmpq_mat(rows).rank()==N:break
        rank=fmpq_mat(rows).rank() if rows else 0
        # For each column its open condition belongs to the test ideal.
        powers=[]
        assert rank==N or len(ts)==4
        for i,tt in enumerate(ts):
            nn=1
            while nn<=2*N and fmpq_mat(rows+[vec(tt)]).rank()!=rank:
                tt=red(tt*tt);nn*=2
            assert nn==1 and fmpq_mat(rows+[vec(tt)]).rank()==rank
            powers.append(nn)
        # Auxiliary test on all four columns, with the same quotient and basis. Avoid Horner reduction, use z=Ht and recur on powers.
        # Construct normalized adjugates by Cayley-Hamilton, compare every column.
        # Compute plain Sylvester determinants, avoid resultant formula.
        def mul2(X,Y):
            return red(X*Y)
        def mt(X,Y):
            return [[red(sum(a*b for a,b in zip(ra,cb))) for cb in tr(Y)] for ra in X]
        eye = [[cc.constant(int(i==j)) for j in range(4)] for i in range(4)]
        tm2 = [[red(cn(v)) for v in row] for row in tm]
        ccc = [red(cn(v)) for v in ch]
        adj2 = eye; polyadj=cc.constant(1)
        for jjj in [3,2,1]:
            m2=mt(tm2,adj2); polyadj=red(l*polyadj+ccc[jjj])
            adj2=[[red(m2[ii][jj]+polyadj*eye[ii][jj]) for jj in range(4)] for ii in range(4)]
        def syl(X,Y):
            o=cc.constant(0)
            return red(det([X+[o],[o]+X,Y+[o],[o]+Y]))
        def reflect(X):
            return [X[0],-X[1],X[2]]
        def times(X,Y):
            return [red(sum(X[i]*Y[j] for i in range(len(X)) for j in range(len(Y)) if i+j==k)) for k in range(len(X)+len(Y)-1)]
        def scale_rem(G,Q):
            C,X,H=Q; k=len(G)-1
            r=[(cc.constant(1),cc.constant(0)),(cc.constant(0),cc.constant(1))]
            CH=red(C*H)
            for i in range(2,k+1):
                r.append(tuple(red(-X*r[-1][j]-CH*r[-2][j]) for j in range(2)))
            hs=[cc.constant(1)]
            for i in range(k):hs.append(mul2(hs[-1],H))
            return tuple(red(sum(mul2(a,hs[k-i])*b[j] for i,(a,b) in enumerate(zip(G,r)))*hs[j]) for j in range(2))
        direct_rows=[]; Ns=[]; one0=cc.constant(1); zero0=cc.constant(0)
        for ii,(X,Y,D0,H) in enumerate(tr(adj2)):
            assert [X,Y,D0,H]==[red(cn(vv))for vv in next(ggs(ii))]
            P=[one0,cn(A),one0]; R=[y,cn(b0),one0]
            Q=[red(-y*D0),X,H]; S=[D0,Y,H]
            UU=red(syl(P,Q)-4*s*syl(R,S))
            u,v=scale_rem(times(times(S,S),reflect(R)),Q)
            p,q=scale_rem([zero0,zero0]+P,Q)
            r0,s0=scale_rem(times(times(Q,Q),reflect(P)),S)
            i0,j0=scale_rem([zero0,zero0]+R,S)
            for tt in [UU,u*q-v*p,r0*j0-s0*i0,2*u*i0-r0*p,2*v*j0-s0*q]:
                if red(tt): direct_rows+=mat(tt)
            Nv=red(H*D0)
            for Uu,Vv in [(P,Q),(R,S),(P,S),(R,Q),(P,reflect(S)),(R,reflect(Q)),(Q,S)]:
                Nv=mul2(Nv,syl(Uu,Vv))
            Ns.append(vec(Nv))
        assert len(Ns)==4
        assert fmpq_mat(direct_rows).rank()==rank
        assert fmpq_mat(direct_rows+Ns).rank()==rank
        assert fmpq_mat(direct_rows+rows).rank()==rank
        print('  sign, field degree, middle degree, dimension, rank, powers:',s,w.degrees()[2],m,N,rank,powers)

    gen=ggs(1);X,Y,d,h=next(gen);g=next(gen)
    for sign in [1,-1]:
        Z=residual(sign).subs(a0)
        u=shrink(reduceK(rs(A,1,X,-c*d,h)-4*sign*rs(b0,c,Y,d,h)))
        p=shrink(pair(u,g))
        assert len(p)==len(half(p)) and len(Z)==len(half(Z)) and half(Z).degrees()[2]==4
        r=res(half(Z),half(p));print('projected',r.degree())
        assert r.degree()==expected[sign]
        lc,fs=r.factor()
        checkpoly=Poly1([lc])
        for pp,power in fs:checkpoly*=pp**power
        assert checkpoly==r
        for a1,j in sorted(fs,key=lambda row:(row[0].degree(),tuple(map(int,row[0].coeffs())))):
            if a1[0]==0 or a1==Poly1([1,0,1]):continue
            w=sum(v*y**i for i,v in enumerate(a1.coeffs())) / int(a1.leading_coefficient())
            check(w,cn(Z),sign,[p])
        w=y*y+1
        check(w,exc(sign,w),sign,[])

    return results

if __name__ == "__main__":
    print("Quartic terms",len(F),"and polynomial matrix T verified.")
    print('P even')
    all_dims=slice180({1:0},{1:45,-1:35})
    print('R even')
    all_dims+=slice180({2:0},{1:37,-1:29})
    assert len(all_dims)==30 and max(all_dims)==96
    print('All thirty algebras checked, largest dimension 96.')
    print('Second calculation on all 120 columns: test spaces and direct membership verified.')
