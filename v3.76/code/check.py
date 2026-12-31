"""Exact checks for GST v3.76. No positive global sextic example is used."""
from linear76 import (E,V,x,pol,prod,seed_basis,ratio,same,lift,
                      constraint_column,top_weights,scalar_row,decide,seven,solve_stage)
from wronskian75 import qforms, kappa, wr
from itertools import combinations, product
from sympy import symbols, expand, Matrix, Integer, Rational, zeros
if not __debug__:
    raise RuntimeError("Run without -O")

# Generic binary quadratic, polar form, two rows and a linear evaluation.
a,b,c,d,h,k,l,m,n,p,q = symbols("a b c d h k l m n p q")
def form(u,v):
    return h*u**2+2*k*u*v+l*v**2
def det(s,t):
    return s[0]*t[1]-s[1]*t[0]
A,B,C=(a,b),(c,d),(m,n)
I,J,K = det(A,C),det(B,C),det(A,B)
ti,tj,tk = [form(*s) for s in (A,B,C)]
e = h*a*c+k*(a*d+b*c)+l*b*d
u,v = p*a+q*b,p*c+q*d
D=I**2*tj+J**2*ti-K**2*tk
assert expand(D-2*I*J*e)==0
assert expand(e**2-ti*tj-(k*k-h*l)*K**2)==0
assert expand(ti*v*v-2*e*u*v+tj*u*u-K*K*form(q,-p))==0
assert expand(D**2-4*I**2*J**2*ti*tj-(I**2*tj-J**2*ti)**2
              +2*K**2*tk*(I**2*tj+J**2*ti)-K**4*tk**2)==0
print("Four symbolic identities: polarization, determinant, contraction and local square.")

# Endpoints reduce a weighted syzygy to one congruence at a time.
# Use distinct columns over a point, exact field coefficients, arbitrary b values.
for s in range(1,11):
    b0={e:Integer(s+j+1) for j,e in enumerate(E)}
    g={i:Integer(i+s) for i in V}
    z={i:Integer(i*i+s*i) for i in V}
    P={(i,j):g[i]*g[j]*(z[j]-z[i]) for i in V for j in V}
    constants={e:P[e]/b0[e]**2 for e in E}
    Q=qforms(b0,constants)
    X=prod(b0.values())
    r={i:g[i]/prod(b0[e] for e in E if i in e) for i in V}
    for i,j in E:
        assert Q[i,j]==X*r[i]*r[j]*(z[j]-z[i])
    for y in [0,s,2*s]:
        t={i:r[i]**2*(1+2*s*z[i]+y*z[i]**2) for i in V}
        vals={i:t[i]/kappa(constants,i) for i in V}
        for i in V:
            assert sum(P[i,j]*vals[j] for j in V)==0
print("Point checks: 100 scaled minors and 150 syzygy rows.")

# Product reduction only. The three ratios agree by construction.
# See ratio76.py for the separate test starting from polynomial columns.
products_checked = 0
for e in E:
    i,j=e
    for r in range(1,7):
        den=pol(x**(2*r))
        T=pol(1+x)
        # The three P_jk/P_ik have common residue T.
        terms=[T+pol((k+1)*x**(2*r)) for k in V if k not in e]
        for R in terms:
            assert (prod(terms)-R**2*T).rem(den).is_zero
            products_checked += 1
assert products_checked == 180
print(f"Product reductions with a prescribed common residue: {products_checked}, multiplicities 1 through 6.")

# Exhaust all seven-edge choices, all five centers and all weighted patterns up to sum 10.
groups=list(combinations(E,7))+[tuple(e for e in E if center not in e) for center in V]
for group in groups:
    for i,j in E:
        assert any(same(e,i,j) for e in group)
count=0
for aa in product(range(11),repeat=5):
    s=sum(aa)
    if not 0<s<=10: continue
    ds=[s-aa[i-1]-aa[j-1] for i,j in E]
    assert min(ds)>=0 and sum(ds)==6*s and sum(sorted(ds)[-7:])>4*s
    for i,j in E:
        assert sum(ds[k] for k,e in enumerate(E) if same(e,i,j))==2*s+aa[i-1]+aa[j-1]
    if aa==(4,2,2,2,0):
        assert sorted(ds)==[4,4,4,6,6,6,6,8,8,8]
        assert (sum(sorted(ds)[-7:]),sum(sorted(ds)[:7]))==(48,36)
    count+=1
print(f"Coverage: {len(groups)} selections, {10*len(groups)} pivot pairs. Weight patterns: {count}.")

# Synthetic quartics. Moduli and ratios come from known quadratics,
# independently of any global Pluecker system.
def coords(polys):
    return Matrix(5,len(polys),lambda r,c:polys[c].nth(r))

for n0 in range(1,11):
    b1={e:pol((x+20+j)**6 if n0%2 else (x+20+j)**6+1) for j,e in enumerate(E)}
    aa={k:pol(x**2+k*x+k+n0) for k in V}
    if n0%3==0: aa[1]=pol(1)
    assert all(aa[i].gcd(aa[j]).degree()==0 for i,j in E)
    for edge in E:
        i,j=edge
        L=b1[edge]
        R=(aa[j]*aa[i].invert(L)).rem(L)
        seed=seed_basis(L,R)
        assert len(seed)==3 and coords(seed).rank()==3
        coeff=coords(seed).gauss_jordan_solve(coords([aa[i]**2]))[0]
        maps={}
        for h0 in V:
            if h0==i: continue
            g=tuple(sorted((i,h0)))
            maps[h0]=(b1[g], ((aa[h0]*aa[i].invert(b1[g]))**2).rem(b1[g]))
        cols=[lift(y,i,maps) for y in seed]
        assert Matrix([v[1] for v in cols]).T*coeff==zeros(4,1)
        for s0 in V:
            assert sum((t[s0]*coeff[k] for k,(t,err) in enumerate(cols)),pol(0))==aa[s0]**2
        assert not seed_basis(L,pol(1))
print("Synthetic seed tests: 100 three-dimensional spaces, 500 lifted quartics, 100 constant rejections.")

# Check infinity formulas by comparing to the leading term of the
# affine polynomial quotient before any assumption of exact division.
for s in range(1,11):
    b2={e:pol((j+1)*x**6+(s+j*j)*x**5+x+j) for j,e in enumerate(E,1)}
    c2={e:Integer(s+j) for j,e in enumerate(E,1)}
    Q2=qforms(b2,c2)
    ww={}
    for i in V:
        j,k,l,n=[u for u in V if u!=i]
        U,T,Z=b2[j,k]*b2[l,n],b2[j,l]*b2[k,n],b2[j,n]*b2[k,l]
        ww[i]=((-1)**(i-1)*kappa(c2,i)*c2[j,k]*c2[l,n]*c2[j,l]*c2[k,n]
               *wr(U,T).quo(Z).nth(10))
        assert ww[i]==top_weights(b2,c2,i)
    for i,j,k in combinations(V,3):
        A,B,C=Q2[i,k].nth(24),Q2[j,k].nth(24),Q2[i,j].nth(24)
        row=scalar_row(b2,c2,Q2,i,j,k)
        t={s0:Integer(s0+s) for s0 in V}
        e0=(A*A*t[j]+B*B*t[i]-C*C*t[k])/(2*A*B)
        assert sum(row[z]*t[z] for z in row)==A*B*(t[i]*ww[j]**2-2*e0*ww[i]*ww[j]+t[j]*ww[i]**2)
print("Infinity: 50 leading Wronskian values, 100 scalar rows.")

# Exercise the actual last-stage matrix on off-hypothesis data.
# This checks program branches and dimensions, not the completion theorem.
art={e:pol((x+j)**6) for j,e in enumerate(E,1)}
cc={e:Integer(1) for e in E}
P={p:sign*art[i,j]**2 for i,j in E for p,sign in [((i,j),1),((j,i),-1)]}
Q=qforms(art,cc)
for edges,extra,dim in [(E[:7],None,80),(groups[-1],None,74),(groups[-1],{1:Integer(1)},75)]:
    t={i:pol(x**4+i) for i in V}
    vec=constraint_column(t,[0]*4,P,art,{i:1 for i in V},edges,extra)
    assert vec.shape==(dim,1)
    assert solve_stage(art,cc,edges,extra is not None)[0]=="rank 3"
for center in V:
    assert decide(art,center)==("constants",None)
assert seven(art)==("constants",None)
for f in (lambda:decide(art,0),lambda:seven(art,E[:6]),lambda:seven(art,E[:6]+[E[0]]),
          lambda:decide({**art,E[0]:x**6+0.1}),lambda:decide({**art,E[0]:art[E[1]]}),
          lambda:decide({**art,E[0]:x**5})):
    try: f()
    except ValueError: pass
    else: raise AssertionError("expected ValueError")
print("Assembly: 80, 74 and 75 rows, three rank-3 rejections. Constant failure 6, invalid inputs 6.")
print("No positive end-to-end sextic example is claimed.")

# Polar-row recovery without sign choices. Synthetic minors of degree 24.
from linear76 import recover_factors, assemble_forms, reconstruct
assert reconstruct(art) is None
drops=0
for s in range(1,11):
    aa={i:pol(x**2+i*x+s+i) for i in V}
    if s<=5:
        aa[s]=pol(1 if s%2 else x)
    vv={i:pol(i*x**22+i*i+x) for i in V}
    QQ={(i,j):aa[i]*vv[j]-aa[j]*vv[i] for i in V for j in V if i!=j}
    assert all(g.degree()==24 for g in QQ.values())
    tt={i:aa[i]**2*Rational(-s,3) for i in V}
    for i in V:
        f=recover_factors(tt,QQ,i)
        assert all(f[j]==aa[j]*Rational(-s,3) for j in V)
        F=assemble_forms(f,QQ)
        assert all(y.degree()<=30 for y in F.values())
        drops+=int(aa[i].degree()<2)
print(f"Polar-row recovery: 50 rows, {drops} pivot degree drops, 500 additive differences.")
