"""Two cubic pencils and one inverse for all four sextic profiles."""
import limit
import sympy as s
from pathlib import Path
from itertools import combinations
a,b,t,x,y,z,w=s.symbols("a b t x y z w")
DATA=Path(__file__).resolve().parents[1]/"data"
WORDS=dict(zip("ABCD",("100000322310321","110002311210330",
                       "111001103113023","111101102103033")))
ORDER=dict(zip("ABCD",("14523","41253","12345","23145")))
LABELS=list("12345")+["".join(c) for c in combinations("12345",2)]
ROWS={
 "A":("13","34","1/45","-/15","14/-","35","24"),
 "B":("34","13","-/12","1/24","14/2","23","15"),
 "C":("15","25","1/23","2/13","12/3","35","24"),
 "D":("25","35","2/13","3/12","23/1","15","4"),
}
def pencil(X,Y,Z):
    H=X+Y+Z
    return 2*H*(3*Y-H)*Z,18*X*Y**2-9*X*Y*H+Z*H**2

def inverse(u,v,A,B):
    I=u*A-2*u*B+v*A
    R=u*A+u*B-2*v*A
    L=5*u*A+2*u*B+2*v*A
    N=u*A-v*B
    P=u*A**2-3*u*A*B-2*u*B**2+2*v*A**2+2*v*A*B
    Q=A*u**2-3*A*u*v-2*A*v**2+2*B*u**2+2*B*u*v
    X=-(A+2*B)*R*Q
    Y=-(u+2*v)*I*P
    Z=I*R*L
    return (X,Y,Z),(P,Q,I,R,L,N)

def quad(case):
    c=-2 if case=='D' else 1
    _,f=inverse(c*t+1,t,a-2*t,t+b)
    return [s.Poly(j,t).monic().as_expr() for j in f[2:]]

def check():
    points=[(1,0,-1),(0,1,-1),(1,0,0),(0,1,0),(1,1,0),(1,1,1)]
    for case,word in WORDS.items():
        seq=ORDER[case]
        sizes=dict(zip(LABELS,map(int,word)))
        assert sum(sizes.values())==18 and sizes.pop("".join(sorted(seq[-2:])))==3
        G=(0,0,1) if case=='D' else (0,1,1)
        for j,(pt,row,degree) in enumerate(zip(points+[G],ROWS[case],[3,3,2,2,2,2,1],strict=True)):
            weight=0
            for i,lab in enumerate(row.split('/')):
                if lab=='-':continue
                weight+=sizes.pop(lab)
                p,q,r,d,e=[int(k in lab) for k in seq]
                coords=p-r,q-r,d-e
                scale=next(z for z in coords if z)
                assert coords==tuple(z*scale for z in pt)
                assert e-r==scale*(1 if j<2 else 0 if j>4 else i)
            assert weight==degree
        assert not any(sizes.values())
        U,V=pencil(*G)
        T,S=pencil(G[1],G[0],G[2])
        assert V*S and U==(-2 if case=='D' else 1)*V and T==-2*S
        print(case,word,seq,ROWS[case])
    for swap in (False,True):
        f,g=pencil(y,x,z) if swap else pencil(x,y,z)
        assert s.gcd(f,g)==1
        for j,q in enumerate(points):
            for p in (f,g):
                k=min(sum(m) for m in s.Poly(p.subs({x:x+q[0],y:y+q[1],z:z+q[2]}),x,y,z).monoms())
                assert k>=1+int(j==int(swap))
    u,v,A,B=s.symbols('u v A B')
    (X,Y,Z),forms=inverse(u,v,A,B)
    P,Q,I,R,L,N=forms
    assert s.expand(X+Y+Z-3*P*Q)==0
    for q,f in zip(points,forms):
        for h in s.Matrix([X,Y,Z]).cross(s.Matrix(q)):
            assert s.reduced(h,[f],u,v,A,B,domain=s.QQ)[1]==0
    r,h=pencil(x,y,1-x-y)
    k,l=pencil(y,x,1-x-y)
    (d,e,f),_=inverse(r,h,k,l)
    scale=s.factor(d+e+f)
    Delta=(x+y-1)*(3*x*y+x+y-1)*(6*x*y-4*x-y+1)*(6*x*y-x-4*y+1)
    assert s.expand(scale-432*Delta**2)==0
    for c,coeff in [(1,[12,12,-6,3,-12,-3]),(-2,[-12,-12,6,6,12,3])]:
        triple,parts=inverse(c*t+1,t,a-2*t,t+b)
        assert [s.expand(o).coeff(t,n) for o,n in zip(parts,[3,3,2,2,2,2])]==coeff
        assert [s.expand(o).coeff(t,6) for o in triple]==([0,216,216] if c==1 else [0,0,432])
    assert scale!=0 and all(s.total_degree(i)<=2 for i,n in s.factor_list(scale)[1])
    assert s.expand(d-scale*x)==s.expand(e-scale*y)==0
    for triple,num,den in [((X,Y,Z),u,v),((Y,X,Z),A,B)]:
        p,q=pencil(*triple)
        assert s.expand(p*den-q*num)==0 and s.expand(q)!=0
    print("Pencil orders, both compositions and six row divisibilities verified.")

def rational():
    i,r,l,n=quad("A")
    params={a:6*x*y+6*x+6*y+4,b:6*x*y+3*x+3*y+2}
    assert s.expand((i-(t-x)*(t-y)).subs(params))==0
    assert s.expand((a+2*b).subs(params)-2*(3*x+2)*(3*y+2))==0
    left=s.Poly((t-y)*r-2*(t-x)*l,t).rem(s.Poly(n,t))
    f,g=[s.cancel(3*j.subs(params)/(3*y+2)) for j in left.all_coeffs()]
    assert f==9*x*y+9*x+6*y+7 and g==18*x*x*y+15*x*x+24*x*y+19*x+7*y+6
    m=9*x*x+24*x+13
    assert s.expand(s.resultant(f,g,y)+(3*x+1)*m)==0
    assert s.gcd(m,3*x+2)==1
    assert s.rem(s.resultant(f,18*x*y+15*x+15*y+11,y),m,x)==0
    assert s.expand(s.resultant(r,n,t).subs(params)-2*(3*x+2)*(3*y+2)*(18*x*y+15*x+15*y+11)/9)==0
    sol={x:-s.Rational(1,3),y:-s.Rational(4,3)}
    assert f.subs(sol)==g.subs(sol)==0 and [p.subs(sol) for p in params.values()]==[-s.Rational(10,3),-s.Rational(1,3)]
    print("A: the quadratic branch collides. The rational pair is x=-1/3, y=-4/3.")

if __name__=="__main__":
    check()
    rational()
