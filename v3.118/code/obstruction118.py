"""A second derivation of the higher-order obstruction in v3.117, Section 4.
Construct the equations by coefficient extraction. Use an augmented matrix
for the kernel, then solve the six second-order equations before substitution.
"""
import limit
from sympy import (S, Matrix, Poly, zeros, symbols, diff, expand, groebner, QQ)
t=symbols("t")
u,a,b,q,z,ds,e,s,w,v,m,k=symbols("u a b q z d e s w v m k")
slopes=symbols('f h i j l n o')
f,h,i,j,l,n,o=slopes
F2,H2,I2,J2,L2,N2,O2=d2=symbols('F H I J L N O')
X=[u,a,b,q,z,ds,e,s,w,v,m,k]+list(slopes+d2)
x0={x:S.Zero for x in X}
x0.update({u:-1, ds:1,z:1,s:-S.Half,w:1,v:-S.Half})
A,B,Q,Z,P,R,W,V,T=1+t*a,1+t*b,1+t*q,1+t*z,ds+t*e,1+t*s,1+t*w,1+t*v,1+t*m+t**2*k
F,H,I,J,L,N,O=[1+t*y+t*t*yy for y,yy in zip(slopes,d2)]
E=lambda r:r.subs(t,1)
polys=[
 (1-t)*H*N-u*t*J*O-I*L,H*I+u*t*B*F-(1-t)*N*Q,J*L-(1-t)*A*F-t*O*P,H*I-u*t*B*F-L*Z,
 J*L+(1-t)*A*F-2*I*R,2*F*T-A*I*O-B*L*N,2*J*T-(1-t)*A*B*N-L*O*W,2*H*T+u*t*A*B*O-2*I*N*V]
pairs={(i+1,j):expand(p).coeff(t,j) for i,p in enumerate(polys) for j in range(6) if expand(p).coeff(t,j)!=0}
pairs[(9,1)]=2*h-l-q
pairs[(9,2)]=E((2*diff(J,t)*I-diff(I,t)*J)*P-diff(P,t)*I*J)
pairs={(i,j):expand(y) for (i,j),y in pairs.items()}
assert len(pairs)==38
assert all(x.xreplace(x0)==0 for x in pairs.values())
R=Matrix(list(pairs.values()))
M=R.jacobian(X).xreplace(x0)
A1,B1,C1=symbols('A1 B1 C1')
U=Matrix([A1,B1,C1]); XX=Matrix(X)
M1=Matrix([a,H2,q]).jacobian(XX)
assert M.rank()==23
Mext=M.col_join(M1)
assert Mext.rank()==26
zeta=symbols('zeta')
vec1=Mext.gauss_jordan_solve(zeros(M.rows,1).col_join(U))[0]
print('38 equations in 26 variables, rank 23. The projected kernel is three-dimensional.')
d2vars=[F2,I2,L2,N2,O2,k]
assert all(vec1[X.index(x)]==0 for x in d2vars)
S1={x:x0[x]+zeta*dx for x,dx in zip(X,vec1)}
Rvals=R.xreplace(S1).applyfunc(expand)
W2=Rvals.applyfunc(lambda expr:expr.coeff(zeta,2))
ps=[(2,3),(3,3),(4,3),(5,3),(7,3),(6,2)]
idx=[list(pairs).index(i) for i in ps]
LHS=M.extract(idx,range(26))
assert LHS.rank()==6
assert all(LHS[:,i]==zeros(6,1) for i,x in enumerate(X) if x not in d2vars)
Msmall=LHS.extract(range(6),[X.index(x) for x in d2vars])
assert Msmall.det()==2
Hsmall=-Msmall.inv()*W2[idx,:].subs(B1,0)
expected=Matrix([0,A1**2,A1**2,(A1-C1)**2,(A1-C1)**2,6*A1**2-4*A1*C1+C1**2])
assert (Hsmall-expected).applyfunc(expand)==zeros(6,1)
print('Six second-order equations. Determinant 2 and the six residues verified.')
wsub={x:x0[x]+zeta**(1+(x in d2vars))*x for x in X}
sb={x:y.subs(B1,0) for x,y in zip(X,vec1)}
sb.update(dict(zip(d2vars,Hsmall)))
tests = [((1,4),2,6*B1**2/5), ((2,4),3,C1*(A1-C1)**2),
         ((6,3),3,-2*A1*(4*A1**2-5*A1*C1+2*C1**2))]
for index,weight,want in tests:
    row=expand(pairs[index].xreplace(wsub))
    assert min(d[0] for d in Poly(row,zeta).monoms())==weight
    leading=row.coeff(zeta,weight).xreplace(dict(zip(X,vec1)) if weight==2 else sb)
    assert expand(leading-want)==0
print("Initial forms of weights 2, 3, 3 verified. No intermediate coefficient is needed.")
# order 0 reduction after (29)
sub={z:0 for z in [a,b,*d2]}
for index,unknown in [((1,1),u), ((9,1),q), ((3,1),ds), ((3,2),e), ((4,1),z), ((5,1),s), ((6,1),m), ((6,2),k), ((7,1),w), ((8,1),v)]:
 eq=expand(pairs[index].xreplace(sub))
 assert eq.coeff(unknown) in (1,2,-1,-2)
 sub[unknown]=expand(-eq.subs(unknown,0)/eq.coeff(unknown))
eqs=[expand(q_.xreplace(sub)) for q_ in pairs.values()]
for cuts,targets in [([sub[w],sub[v]],[(1+i)**2]),([f],[o**2,l*(l+1),h-l+o/2])]:
 G=groebner(eqs+cuts,*slopes[::-1],domain=QQ,order='grevlex')

 assert all(G.reduce(z)[1]==0 for z in targets)
assert all(sub[Y].subs(dict.fromkeys(slopes,0))==x0[Y] for Y in [q,ds,e,z,s,w,v,m,k,u])
print("All four residue targets vanish with the slope order reversed.")
# Section 6: exact saturation after (46) with independent equations, eliminate all slopes but h,i,l.
c=symbols('c')
A=t; B=t-1
F,H,I,J,L,N=[t*(t+z) for z in slopes[:-1]]
O=t*t+t*o+c
eq6=[H*N*t-t*J*O-(h-j+n-o)*I*L, H*I+t*B*F-2*t*t*N, J*L+t*t*F-2*t*t*O,
 H*I-t*B*F-L*(h+i-f+1)*t, J*L-t*t*F-I*(j+l-f)*t]
T6=H*(A*I*O-B*L*N)+A*B*t*O*F-I*N*(t-l-2*(n-o))*F
ll=[h+i+f-1-2*n,j+l+f-2*o,i+2-2*n+2*o]
eq6=ll+[item for p_ in eq6 for item in Poly(p_,t).all_coeffs() if item!=0] 
inv=symbols("inv")
eq6.append(inv*l-1)
gb=groebner(eq6,inv,c,f,n,o,j,i,l,h,domain=QQ,order='lex')

assert gb.reduce(h-1)[1]==gb.reduce(i-l)[1]==gb.reduce(i*i+3*i+1)[1]==0
tc=expand(T6).coeff(t,5)
assert gb.reduce(tc+4*i+1)[1]==0
assert list(groebner(eq6+[tc],inv,c,f,n,o,j,i,l,h,domain=QQ,order='lex'))==[1]
print("Section 6 with ell invertible. Lex elimination gives h=1, i=ell and i^2+3*i+1=0.")
print("The extra coefficient gives the unit ideal.")
