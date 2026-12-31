"""Exact proof that the eight-row scale matrix has rank >= 2 at solutions.

The inherited quartic test excludes an origin where all five rows have
rank one. A constant row relation then reduces the rank-one case to two
endpoint ratios, followed by projections in v and X. Integer interpolation
always uses more points than the Sylvester degree bound.
"""
import limit
import matrix120 as m
import sympy as s
from sympy.polys.rings import ring
from sympy.polys.euclidtools import dup_resultant
U,V,X,Y,Q,r,k=s.symbols('u v x y q r k')
def row(w):
    T=s.Matrix([[1,0,0],[0,1,0],[1,-1,1]])
    return (s.Matrix([[f.as_expr().subs({s.Symbol('p'):1,Y:Q*Y}) for f in w]])*T).applyfunc(s.expand)
D,E,C,R,S=map(row,[m.D,m.E,m.C,m.R,m.S])
D=(D/Q).applyfunc(s.expand)
a,b,d,Aq,Bq,e=-D[0].subs(r,0),-E[0].subs(r,0),D[2].subs(r,0),s.expand(E[1].subs(r,0)/Q),s.expand(D[1].subs(r,0)/Q),E[2].subs(r,0)
K=(1+U**2)*X+1-2*U
J=(1+V**2)*Y+1-2*V

def c(H,i):return H.applyfunc(lambda h:h.coeff(r,i))
# Reflection in the normalized p=1 chart after the triangular column change.
swap = {U:V,V:U,X:Y,Y:X,Q:1/Q,r:Q*r}
involution = s.Matrix([[0,-1,0],[-1,0,0],[0,0,1]])
for source,target in zip((R,S,D,E,C),(S/Q,R/Q,E/Q,D/Q,C)):
    for entry in source.xreplace(swap)*involution-target:
        numerator = s.cancel(entry).as_numer_denom()[0]
        assert s.reduced(numerator,[K-Q*J],X,Y,U,V,Q,r)[1]==0
print('Reflection verified in the p=1 chart modulo the endpoint relation.')
h=(E-k*D-(k*d-e)*C/2).applyfunc(s.expand)
H=c(h,1)
# The independent row D/q has a nonzero first or second entry at zero.
Sx=(S+k*R-k*D).applyfunc(s.expand)
G=Sx+c(Sx,0)[2]*C/2
G=G.applyfunc(s.expand)
def zero(z):assert s.expand(z)==0
zero(a-(U+1)*((U+1)*X+1-3*U))
zero(b-(X+1)*(U*X+1-2*U))
zero(Aq-(V+1)*((V+1)*Y+1-3*V))
zero(Bq-(Y+1)*(V*Y+1-2*V))
assert c(C,0)==s.Matrix([[0,0,-2]])
assert c(R,0)==s.Matrix([[-a,0,2*(U-X)]])
assert c(S,0)==s.Matrix([[0,Q*Aq,2*Q*(V-Y)]]).applyfunc(s.expand)
assert c(G,0)==s.Matrix([[0,s.expand(Q*(Aq-k*Bq)),0]])
assert c(h,0)==s.Matrix([[s.expand(k*a-b),s.expand(Q*(Aq-k*Bq)),0]])
h1=(k-1)*(Y+1)+V*(3-X)+V**2*Y*(X-1)
h2=(1-k)*(X+1)+k*U*(3-Y)+k*U**2*X*(Y-1)
zero(H[0]-H[2]-Q*(U*X*h1-V*(k*a-b)))
zero(H[1]+H[2]-Q*(V*Y*h2+U*(k*Bq-Aq)))
# If Bq=0 then Aq=0. The simultaneous zeros are (1,1),(-1,-1),(-1,3).
zero(h1.subs({V:-1,Y:-1})+2)
for vv,yy,kk in [(1,1,0),(-1,3,s.Rational(5,2)-X)]:
    z={V:vv,Y:yy,k:kk}
    z[Q]=s.cancel((K/J).subs(z))
    zero(h1.subs(z))
    assert list(s.groebner([t.subs(z) for t in (h2,b-k*a,H[2])],X,U,domain=s.QQ))==[1]
print('Bq=0 excluded.')
zero(h2.subs(k,0)-(X+1))
zero(h1.subs({k:0,X:-1,V:-1})+3*Y+5)
zero(s.cancel(h1.subs({k:0,X:-1,V:(Y+1)/(3-Y)})+3*(Y-1)*(Y+1)**2/(Y-3)**2))
z={k:0,X:-1,V:-1,Y:s.Rational(-5,3),Q:3*U**2+6*U}
zero((K-Q*J).subs(z))
zero(H[2].subs(z)+6*U**2+12*U+1)
assert s.degree(s.gcd(a.subs(z),H[2].subs(z)),U)==0
L=s.Matrix.vstack(D,C,S).subs(z).det().expand().coeff(r,1)
assert s.degree(s.gcd(L,H[2].subs(z)),U)==0
print('k=0 excluded. First coefficient of [D/q,C,S]:',s.factor(L))
f=U**2*X*(X-2)*(Y-1)+U*(3*X+2*Y-9)-X**2+3*X-Y+3
g=f.xreplace({U:V,X:Y,Y:X})
N=U**2*X*(X-2)-3*U*X+9*U+X**2-3*X-3
d0=(U*X-1)*(U*X-2*U+1)
zero(s.cancel(a*h2.subs(k,b/a)-U*(X+1)*f))
zero(s.cancel(Bq*h1.subs(k,Aq/Bq)-V*(Y+1)*g))
zero(f-(d0*Y-N))
w=U**2-U+2
z={X:1,Y:(U-5)/(U-1),k:1/(U+1),V:U*(U-3)/(U**2-1)}
zero(f.subs(X,1)+(U-1)*(U*Y-U-Y+5))
zero(s.cancel(h1.subs(z)))
zero(s.cancel((k*Bq-Aq).subs(z)-4*U*(U-3)*w/((U-1)**3*(U+1)**2)))
def reduce_rat(p):
    aa,bb=s.cancel(p).as_numer_denom()
    return s.rem(aa*s.invert(bb,w,U),w,U)
z[Q]=reduce_rat((K/J).subs(z))
for j in (Y,V,k):z[j]=reduce_rat(z[j])
assert reduce_rat(H[2].subs(z))==(2154-543*U)/484
print('X=1 excluded.')
assert s.degree(H[2],Q)<=2
Hs=[s.cancel(a*H[2].coeff(Q,i).subs(k,b/a)) for i in range(3)]
def pair_res(l,m,n):
    return [s.resultant(i,j,V) for i,j in ((l,m),(l,n),(m,n))]
w=7*U**2+2*U-1
zero(s.cancel(f.subs(X,1/U)+(U-1)*w/U**2))
def at(p):return s.cancel(p.subs(X,1/U)).as_numer_denom()[0]
t=s.expand(sum(s.cancel((Hi*K**i).subs(X,1/U)*U**8)*J**(2-i) for i,Hi in enumerate(Hs)))
assert list(s.groebner([w]+[s.rem(z,w,U) for z in pair_res(at(g),at(b*Bq-a*Aq),t)],Y,U,order='lex',domain=s.QQ))==[1]
print('uX=1 excluded.')
def clear(p,j):
    assert s.degree(p,Y)<=j
    return s.expand(sum(l*N**i*d0**(j-i) for (i,),l in s.Poly(p,Y).terms()))
g1,g2=[s.cancel(h.subs(Y,N/d0)).as_numer_denom()[0] for h in (g,b*Bq-a*Aq)]
jj=clear(J,1)
W=s.resultant(g1,g2,V)
W3,W1=3*d0-N,N-d0
W11=s.Poly(W,U,X).exquo(s.Poly(W3*W1**2,U,X)).primitive()[1].as_expr()
def deg(z): return [s.degree(z,t) for t in (U,X,V)]
assert s.degree(W,U)==15 and s.degree(W,X)==19
assert deg(W11)==[11,13,0]
print('Projected factors, bidegrees:',[(deg(t)[:2],e) for t,e in ((W3,1),(W1,2),(W11,1))])
def kt(p):
    pol=s.Poly(p,X)
    return s.expand(sum(l*(2*U-1)**i*(1+U**2)**(pol.degree()-i) for (i,),l in pol.terms()))
gg=s.Poly(s.gcd(kt(W),kt(s.resultant(g1,jj,V))),U,domain=s.QQ).monic()
print('K=0 gcd:',s.factor(gg.as_expr()))
while gg.degree():
    t=gg.gcd(s.Poly(U*(2*U-1)*(1+U**2),U,domain=s.QQ))
    assert t.degree()
    gg=gg.exquo(t)
P1=c(G,1)
L0=a*P1[1]+Q*Bq*P1[0]
z={Y:3,k:1,V:(X-3)/(3*(X-1))}
z[Q]=s.cancel(K/J.subs(z))
def num(p):return s.cancel(p.subs(z)).as_numer_denom()[0]
Hy,Ly=num(H[2]),num(L0)
yy=s.factor(s.gcd(s.resultant(W3,Hy,U),s.resultant(W3,Ly,U)))
assert s.cancel(yy/(X**2*(X-3)*(X-1))).is_number
print('Y=3 projection gcd:',yy)
# T is twice a times H_3 at k=b/a, cleared after substituting Q=K/J,Y=N/d0.
T=s.expand(sum(clear(2*l,i)*K**i*jj**(2-i) for i,l in enumerate(Hs)))
g0=s.cancel(2*(L0-Q*Bq*H[2])/Q)
assert s.degree(g0,Q)==1 and s.degree(g0,k)==1
assert s.cancel(g0).as_numer_denom()[1].is_number
g0=s.expand(g0.coeff(k)*b+g0.coeff(k,0)*a)
L=s.expand(clear(g0.coeff(Q,0),2)*jj+clear(g0.coeff(Q,1),3)*K)
print('Cleared T and L degrees:',deg(T),deg(L))
P,u,x=ring('u x',s.ZZ)
def coeffs(g):
    return [P.from_dict(s.Poly(h,U,X).as_dict()) for h in s.Poly(g,V).all_coeffs()]
def fastres(f,g):
    # With f=a*v^2+b*v+c and d=degree(g), reduce
    # a^(d-1)*g to t*v+h. Its norm gives the resultant below.
    a,b,c=coeffs(f)
    t,h,*rest=coeffs(g)
    z=P.one
    for y in rest:
        z=z*a
        t,h=a*h-b*t,z*y-c*t
    ans=(a*h*h-b*t*h+c*t*t).exquo(z)
    # A second evaluation of this resultant by the Sylvester determinant.
    f0,g0=coeffs(f),coeffs(g)
    assert len(f0)==3 and len(g0)==5
    def shifted(row,k):return [P.zero]*k+row+[P.zero]*(6-k-len(row))
    matrix=[shifted(f0,k) for k in range(4)]+[shifted(g0,k) for k in range(2)]
    def lap(rows,cols):
        if not rows:return P.one
        return sum(((-1)**i*rows[0][j]*lap(rows[1:],cols[:i]+cols[i+1:]) for i,j in enumerate(cols) if rows[0][j]),P.zero)
    assert ans==lap(matrix,list(range(6)))
    return ans.as_expr()
def reduced(A,unit):
    p0=s.Poly(A,U,X,domain=s.ZZ)
    t=s.Poly(unit,U,X,domain=s.ZZ)
    print('Division by',s.factor(unit))
    return p0.exquo(t).primitive()[1].as_expr()
t0=reduced(fastres(g1,T),N**2)
t1=reduced(fastres(g2,T),U*(U+1))
s0=reduced(fastres(g1,L),N)
assert [deg(p)[:2] for p in (t0,t1,s0)]==[[30,32],[34,35],[36,38]]
print('First resultant bidegrees:',[deg(p)[:2] for p in (t0,t1,s0)])
# Evaluate the resultant in X at d+1 integer arguments, where d is
# the Sylvester degree bound in U. Interpolate in the Newton basis.
def res_one(A,B):
    af,bf=[s.Poly(h,X,U,domain=s.ZZ) for h in (A,B)]
    n,m=af.degree(X),bf.degree(X)
    d=af.degree(U)*m+bf.degree(U)*n
    def init(p):
        return [[int(a) for a in row] for row in p.rep.to_list()]
    def evaluate(arr,t):
        p=[]
        for aa in arr:
            q=0
            for c in aa:q=q*t+c
            p.append(q)
        return p
    ta,tb=init(af),init(bf)
    def value(t):
        f,g=evaluate(ta,t),evaluate(tb,t)
        assert f[0] and g[0] and m>=n
        return int(dup_resultant(g,f,s.ZZ))*(-1)**(n*m)
    offset=2
    vals=[value(t) for t in range(offset,offset+d+1)]
    c=[];y=1
    for i in range(d+1):
        z,r=divmod(vals[0],y)
        assert not r
        c.append(z)
        y*=i+1
        vals=[b-a for a,b in zip(vals,vals[1:])]
    p=[c[-1]]
    for j in range(d-1,-1,-1):
        p=[a-b*(offset+j) for a,b in zip([0]+p,p+[0])]
        p[0]+=c[j]
    g=s.Poly.from_list(p[::-1],U,domain=s.ZZ)
    assert g.eval(offset+d+2)==value(offset+d+2)
    print('Interpolation: bound, degree',d,g.degree(),flush=True)
    return g
rs=[res_one(W11,t) for t in (t0,t1,s0)]
assert [i.degree() for i in rs]==[656,740,788]
z=rs[0].gcd(rs[1])
assert z.degree()==509
z=z.gcd(rs[2])
assert z.degree()==413
p7=7*U**2+2*U-1
pc=U**3-U**2-U+3
factors=[(3*U-1,1),(2*U-1,8),(U,20),(U+1,71),(U-1,194),(U**2+1,8),(p7,50),(pc,1)]
for h,e0 in factors:
    z=z.exquo(s.Poly(h,U,domain=s.ZZ)**e0)
assert z.degree()==0
print('Final gcd degree 413. All eight factors verified.')
for h,unit,expected in [(U-1,X-1,6),(2*U-1,X,2),(3*U-1,X,1),(U**2+1,None,0),(p7,N,5),(pc,None,1)]:
    gb=list(s.groebner([h]+[s.rem(t,h,U) for t in (W11,t0,t1)],X,U,domain=s.QQ,order='lex'))
    assert s.degree(gb[0],X)==expected
    print('u factor:',h,'degree in X:',expected)
    if h==p7:
        # In Q[u]/(p7), the first basis polynomial is (X-7u-2)^5.
        assert s.rem(gb[0]-(X-7*U-2)**5,p7,U)==0
        zero(N.subs(X,7*U+2)-(7*U**2+5)*p7)
        print('Quadratic branch: fifth power at X=7*u+2 and N evaluation verified.')
    if unit is not None:
        assert s.groebner(gb,X,U,domain=s.QQ,order='lex').reduce(unit**expected)[1]==0
    elif expected==0:
        assert gb==[1]
    else:
        assert gb==[X-U,pc]
        assert s.gcd(K.subs(X,U),pc)==1
        assert s.rem((N-X*d0).subs(X,U),pc,U)==0
        assert list(s.groebner([pc]+[s.rem(t.subs(X,U),pc,U) for t in (g1,g2)],V,U,domain=s.QQ))==[V-U,pc]
print('The cubic yields only fixed representatives. Rank one excluded at every solution.')
