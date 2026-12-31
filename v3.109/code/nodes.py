"""Two three-planes in the second cubic cut. Exact calculations over Q."""
import limit
from lifted import (a,b,f,h,i,I0,j,l,L0,n,o,r,p,la,P,Q,quads,cubics,deg)
from sympy import (symbols, Matrix, Add, Mul, Rational as Fr, expand,
                   cancel, factor, groebner, Poly, QQ)

Z,C,S = symbols('z c s')
A,B,F,H,I,X,J,L,Y,N,O,R,T = (u.as_expr() for u in (a,b,f,h,i,I0,j,l,L0,n,o,r,p))
coords = [A,F,H,J,N,O,L,R,T,Z,C]
origin = dict.fromkeys(coords,0)
test = origin | {B:3, I:2, X:5, Y:7}

def hom(g):
    d=deg(g)
    return Add(*(Mul(*(v.as_expr()**m for v,m in zip(g.ring.gens,key,strict=True)))
                 *w*Z**(d-sum(key)) for key,w in g.items()))

def zeros(v):
    for g in v:
        assert cancel(g)==0, g

lam,P0,Q0 = map(hom,(la,P,Q))
u,e,v,w,k1,k2=map(hom,quads)
cs=list(map(hom,cubics))
x1,x2=cs[7:9]
cs=cs[:7]+cs[9:]
D=J+2*Z-T
U=I+2*Z
E=H-R
I1=X+I+Z
rows=[R-T*C,k2,Y*P0+I1*Q0*C**2,u,e,v,w]+cs
selected=[0,1,2,3,4,5,6,8,11]
# The appended two rows are U2(1) and U4(0).
vars9=[A,F,H,J,N,O,R,T,Z]
point={g:0 for g in coords}

def reflection():
    refl={A:Z-B,B:Z-A,F:-F-2*Z,H:-J-2*Z,J:-H-2*Z,I:-L-2*Z,
          L:-I-2*Z,N:-O-2*Z,O:-N-2*Z,X:Y+L+Z,Y:X+I+Z,R:-T,T:-R}
    def g(poly):
        return poly.xreplace(refl)
    zeros(g(y)-x for x,y in refl.items())
    zeros([g(lam)-lam,g(P0)+Q0,g(Q0)+P0,g(k1)-k2,g(k2)-k1,
           g(x1)+x2,g(x2)+x1,g(u)+u,g(e)+e,g(v)+w,g(w)+v])
    # The transformed cubic rows modulo linear multiples of the quadrics.
    q=[k1,k2,u,e,v,w]
    variables=[A,B,H,J,O,I,L,F,X,Y,R,T,Z,N]
    # Indexing begins after nine cubics and X1,X2.
    aux=[y*x for y in variables for x in q]
    target=[cs[1],cs[0],cs[4]+cs[5],-cs[5],cs[2]+cs[3],-cs[3],cs[6],cs[8],cs[7]]
    weights=[{19:1,85:-1},{13:-1},{19:-1,49:-1,67:-1},{19:1,49:1},
             {43:-1,61:-1,85:-1},{13:1,43:1,85:1},{86:3},
             {13:-1,19:1,37:1,43:1,49:-1,88:5,91:-1},
             {13:-1,19:1,37:1,43:1,49:-1,87:5,91:-1}]
    for row,h0,coeff in zip(cs,target,weights,strict=True):
        zeros([g(row)-h0-sum(y*aux[j-11] for j,y in coeff.items())])
    zeros(y.xreplace(origin) for y in rows+[k1,x1,x2,lam])
    zeros(g(y).xreplace(origin) for y in [u,e,v,w,k1,k2,x1,x2]+cs)
    print("Both planes, reflection and the transformed cubic span verified.")

def chart():
    # The last two minors below are scaled by 2Y. The first is scaled by U.
    g1=U*E*C+D*L
    g2=2*Y*D*Z+T*C**2*U*Q0
    g3=2*Y*E*Z-T*C*L*Q0
    zeros([U*k1-2*T*g1+L*k2-2*U*E*(R-T*C),
           U*x1-Y*Z*(-k2)-T*g2-U*Q0*(R-T*C)*(R+T*C),
           U*(Y*x2+I1*x1)-U*T*T*rows[2]-U*I1*Q0*(R-T*C)*(R+T*C),
           C*U*g3-2*Y*Z*g1+L*g2])
    d,z,t,c,m,beta=symbols("d z t c m beta")
    rels=[d**2-m*d+c*(z+beta),d*z+t*c**2,z**2+beta*z-t*c*(d-m)]
    gb=groebner(rels,d,z,order='grlex',domain=QQ.poly_ring(c,t,m,beta))
    assert len(gb)==len(rels)
    zeros(x-y for x,y in zip(gb,rels,strict=True))
    print("Three chart identities and the free basis 1,d,z verified.")

def linear():
    # The free center coordinates are parameters. Work over Q(b,i,I0,L0).
    M=Matrix(rows).jacobian(vars9).xreplace(origin)
    determinant=factor(M[selected,:].det(method='domain-ge'))
    assert cancel(determinant+4*Y**4*B*I**2*(B+I)**2*(B+2*I))==0
    # Solve the degree-two part for weight 1 on c and weight 2 on l.
    # Only row 2 has a pure c^2 coefficient. The other c-term is -p*c.
    co=Matrix(rows).diff(L).xreplace(origin)*L
    co[2]+= (X+I)*(I-B)*C**2
    q=-M[selected,:].inv(method='DM')*co[selected,:]
    zeros(M*q+co)
    zeros(q[-3:,:])
    print('Nine-row determinant',determinant)
    print('Common weight-two solution verified. No weight-two term in r,p,z.')

def solve_path(x,y,max_degree):
    # Use l = x*s at order 2 or l = x*s^2 at order 4, with c = y*s.
    # Symbolic x,y at order 4 give the bivariate weighted terms.
    # No higher corrections to l affect the leading values of p,z.
    A0=Matrix(rows).jacobian(vars9).xreplace(test)[selected,:]
    assert A0.det()==-20168400
    arc=test | {L:x*S**(max_degree//2),C:y*S}
    for order in range(1,max_degree+1):
        part=Matrix([expand(rows[k].xreplace(arc)).coeff(S,order) for k in selected])
        for k,term in zip(vars9,-A0.inv()*part,strict=True):
            arc[k]+=term*S**order
    def jet(poly,order):
        return expand(poly.xreplace(arc)).coeff(S,order)
    zeros(jet(rows[k],order) for k in selected for order in range(max_degree+1))
    return jet

def jets():
    x,y=symbols('x y')
    weighted=solve_path(x,y,4)
    zeros([weighted(E,2)-(23*x+6*y**2)/35,weighted(D,2)-(142*x-y**2)/140])
    zeros(weighted(g,k) for g in (T,Z) for k in range(4))
    zeros([5488*weighted(T,4)+95*(2*x-y**2)**2,
           5488*weighted(Z,4)+578*(2*x-y**2)**2])
    print('Test cuts: weight two in H,d and weight four in p,z verified before branch substitution.')
    j=solve_path(1,-Fr(71,92),2)
    assert [j(E,1),j(D,1),j(T,2),j(Z,2)]==[Fr(23,35),Fr(71,70),-Fr(95,1372),-Fr(289,686)]
    assert j(U*E*C+D*L,2)==0 and j(2*Y*D*Z+T*C**2*U*Q0,3)==-Fr(20519,3430)
    j=solve_path(-Fr(6,23),1,4)
    assert [j(E,2),j(D,2),j(T,4),j(Z,4)]==[0,-Fr(25,92),-Fr(2375,59248),-Fr(7225,29624)]
    zeros(j(g,k) for g in (T,Z) for k in range(4))
    assert j(U*E*C+D*L,3)==0 and j(2*Y*D*Z+T*C**2*U*Q0,6)==Fr(1373625,1362704)
    print('First branch: c/l = -71/92 at first order, residual order 3.')
    print('Second branch: l/c^2 = -6/23 at leading order, residual order 6.')
    length=3+6-1
    print('Contribution at each plane',length,'degree saving',2*length*9)

if __name__=='__main__':
    reflection()
    chart()
    linear()
    jets()
