"""Check the two coordinate maps, identities and circuit evaluations."""
import limit
from model119 import network,evaluate,ROOT,F
import sympy as s
import itertools
from math import gcd

def identity():
    c,d,z,e,m,f,k,g=s.symbols('c d z e m f k g')
    u,v,x,y,p,q=c+d,c-d,z+e,z-e,m+f,m-f
    a,b=u*p,1-v*q
    A=1+c*c
    B=1-2*c
    L=(1+u*u)*x+B*p-2*d*p-(1+v*v)*y-B*q-2*d*q
    i,l=q-x-1,y-p-1
    assert s.expand(L-(u*u*x-v*v*y-2*a-2*b-i-l))==0
    m2=k+c*z+d*e/2
    ge=(4*f-(1+2*c)*e)/5
    assert s.expand(L.subs(m,m2)-2*(A*e+B*f-2*d*k))==0
    E=8*d*k/5-B*g
    F=2*d*k*(1+2*c)/5+A*g
    assert s.expand(A*E+B*F-2*d*k)==s.expand(ge.xreplace({e:E,f:F})-g)==0
    back={g:ge,k:m-d*e/2-c*z}
    assert s.expand(E.xreplace(back)-e+2*L/5)==0
    assert s.expand(F.xreplace(back)-f+(1+2*c)*L/10)==0
    # Invariance, including the quadratic correction.
    assert all(s.expand(h.xreplace({d:-d,g:-g})+h)==0 for h in (E,F))
    print('Coordinate identities in both directions and reflection verified over Q.')
    t,A,B,G,K,I,L,N,O,H,J,T=s.symbols('t A B G K I L N O H J T')
    R=A*I*O-B*L*N
    assert s.expand((J*L+A*K*s.Symbol('F'))*T-L*(J*T-A*B*K*N)-A*A*I*K*O-A*K*(s.Symbol('F')*T-R))==0
    assert s.expand((H*I+B*G*s.Symbol('F'))*T-I*(H*T+A*B*G*O)+B*B*L*G*N-B*G*(s.Symbol('F')*T-R))==0
    a,b,i,l,n,o=s.symbols('a b i l n o')
    R=(t-a)*(t*t+i*t+1)*(t*t+o*t+1)-(t-b)*(t*t+l*t+1)*(t*t+n*t+1)
    w=s.expand(R).coeff(t,4)
    assert s.expand(w-(n-a-b-1)+l+o-(i+2*b+1-2*(n-o)))==0
    assert s.expand(w+o-a-b-i-n-(-l-2*a-2*(n-o)))==0
    print('Endpoint identities and both leading comparisons verified.')

def circuits():
    import random
    rand=random.Random(119)
    t=s.symbols('t')
    cover,left,right=map(network,('cover','d','g'))
    cases=[]
    modes=[(0,3),(3,0),(2,3),(5,-4)]
    for d,g in modes:
        passed=0
        for r in range(80):
            args=[rand.randint(-8,9) for j in range(3)]
            try:
                samples=[evaluate(cover,args+[d*sign,g*sign]) for sign in (1,-1)]
            except ZeroDivisionError:continue
            for eq,un,obs in samples:
                P={key:t**deg+sum(s.Rational(obs[key+str(i)])*t**i for i in range(deg))
                   for key,deg in zip('ABFGHIJKLNO',[1,1,2,1,2,2,2,1,2,2,2])}
                A,B,Z,G,H,I,J,K,L,N,O=P.values()
                assert s.expand(H*K*N-G*J*O-obs['lambda']*I*L)==0
                assert (A*Z-J*L).subs(t,0)==(B*Z+H*I).subs(t,1)==0
                assert s.rem(A*I*O+B*L*N,G*K,t)==0
                u=-A.subs(t,0)/L.subs(t,0)
                v=B.subs(t,1)/I.subs(t,1)
                x,y,p,q=I.subs(t,0),L.subs(t,1),L.subs(t,0),I.subs(t,1)
                assert (1+u*u)*x+(1-2*u)*p==(1+v*v)*y+(1-2*v)*q
                c=(u+v)/2
                e=(x-y)/2
                d0=(u-v)/2
                z=(x+y)/2
                assert [c,z,(p+q)/2-d0*e/2-c*z]==args
                assert (d0,(2*(p-q)-(1+2*c)*e)/5) in ((d,g),(-d,-g))
                W=A.subs(t,0)**2*I.subs(t,0)/L.subs(t,0)**2-t
                assert s.rem(L*O*W+2*A*B*K*N,I,t)==0
                for key,row in zip('FILNO',[A*I*O-B*L*N,J*L-A*Z*K,H*I-G*B*Z,H*I+G*B*Z,J*L+A*Z*K]):
                    assert s.rem(row,P[key],t)==eq[key+'0']+eq[key+'1']*t
                assert un["a"]==-un["AG"] and un["one_b"]==un["BK"]
                assert un["N0"]==un["GN"] and un["h2"]*obs["lambda"]==1
                assert un["delta2"]==un["GO"]*un["KO"]*un["NO"]
                R=(1-t)*(-2*A*B*K*u*x+(-B.subs(t,0))*L*W)
                S=t*(-2*A*B*K*(1-u*p)+v*y*L*W)
                R,S=(s.rem(T,I,t) for T in (R,S))
                assert un["delta"]==R.coeff(t,0)*S.coeff(t,1)-S.coeff(t,0)*R.coeff(t,1)
                for l,r in itertools.combinations(P,2):
                    a,b=[s.Poly(P[key],t).all_coeffs() for key in (r,l)]
                    rows=([[0]*j+v+[0]*(n-1-j) for v,n in [(a,len(b)-1),(b,len(a)-1)] for j in range(n)])
                    assert s.Matrix(rows).det()==un[l+r]
            for chart,scalar,other in ((left,d,g),(right,g,d)):
                if not scalar:continue
                result=evaluate(chart,args+[scalar**2,F(other,scalar)])
                for j,out in enumerate(result):
                    for key,value in samples[0][j].items():
                        w=samples[1][j][key]
                        if j==1:assert value*w==out[key]
                        else:
                            assert value+w==2*out[key+'_0']
                            assert value-w==2*scalar*out[key+'_1']
            passed+=1
            cases.append(args+[d,g])
            if passed==3:break
        assert passed==3
    print(len(cases)*2,'rational evaluations of the cover, including both axes.')
    print('Checked reconstructed identities, 10 residuals, 55 resultants and both quotient charts.')
    print('Checked all six explicit units, including determinants of (15) and (17).')
    print('Test inputs are not asserted to be solutions.')
if __name__=='__main__':
    identity()
    circuits()
