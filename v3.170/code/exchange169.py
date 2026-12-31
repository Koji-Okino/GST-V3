"""Six uniqueness bounds via two lifts of the projected sextic."""
import limit
from pathlib import Path
from csv import DictReader
from itertools import combinations
import sympy as S
root=Path(__file__).resolve().parents[1]
table=root/'results'/'lifts168.tsv'
def coords(split,u):
    r,s,t=sorted(set("12345")-set(u))
    i,j=u
    def e(k):
        return int(k in split)
    return (e(r)-e(t),e(s)-e(t),e(i)-e(j),e(i)+e(j)-2*e(t))

def check():
    with table.open(encoding="ascii",newline="") as file:
        rows=list(DictReader(file,delimiter="\t"))
    assert len(rows)==18
    survivors=[]
    for i,row in enumerate(rows,1):
        u,a,b,c=[row[key] for key in ("u","a","b","c")]
        obs=row["observed"].split(",")
        V={e:coords(e,u) for e in [a,b,c]+obs}
        plane=lambda e: V[e][:3]
        shared=[g for g in combinations(obs,3) if S.Matrix([V[j] for j in g]).rank()==2]
        if not shared:
            survivors.append(row["profile"])
            continue
        assert i in (17,18) and len(shared)==1
        W=shared[0]
        sign=1 if i==17 else -1
        def xyz(e):
            x,y,z,h=V[e]
            return x,y,sign*z,h
        def zeros(line):
            return {e for e in V if line(*xyz(e))==0}
        def extra(height,s):
            fits=zeros(lambda x,y,z,h:h-height(x,y,z))
            k,=fits-set(W)-{s}
            assert fits==set(W)|{s,k} and k in obs
            return k
        P=extra(lambda x,y,z:2*y-z,a)
        Q=extra(lambda x,y,z:z,b)
        E=extra(lambda x,y,z:y,c)
        assert set(W)|{P,Q,E}==set(obs)
        assert zeros(lambda x,y,z,h:y-z)==set(W)
        assert zeros(lambda x,y,z,h:y)=={"1",P,Q}
        assert zeros(lambda x,y,z,h:y+z)=={"1",E,c}
        assert "1" in W
        print(i,row["profile"],"u a b c",u,a,b,c,"W",",".join(W),"P Q E",P,Q,E,"sign",sign)
    assert len(survivors)==16
    # At x the two zero values are A_F,B_G. At y they are A_G,B_F.
    P,Q,u,v=S.symbols("P Q u v")
    for A,B,sign in [((0,u),(v,0),-1),((u,0),(0,v),1)]:
        product=(P*A[0]+Q*B[0])*(P*A[1]+Q*B[1])
        assert S.expand(product-sign*P*Q*(A[0]*B[1]-A[1]*B[0]))==0

    print("Opposite ratios in both rows.")
    return rows

def check_center(rows):
    for i,sign in [(5,1),(16,-1)]:
        row=rows[i-1]
        def coord(e):
            x,y,z,h=coords(e,row["u"])
            if i==5:
                x,h=y-x,2*y-h
            s=x or y
            return s*x,s*y,s*z,s*h
        assert {coord(e) for e in row["observed"].split(",")}=={
            (x,y,z,1) for x,y in [(1,0),(0,1),(1,1)] for z in (-1,1)}
        assert [coord(row[k]) for k in "abc"]==[(1,0,0,0),(1,0,0,2),(0,1,0,1+sign)]
        print("Six outer observations:",i,row["profile"],"kappa",sign)
    U,V,M=S.symbols("U V M")
    x,y=V**2-U*M,U**2+V*M
    X,Y=V*x,U*y
    assert S.expand(X-Y-(V**3-U**3-2*U*V*M))==0
    assert S.expand(X*M+U**2*x-x*y)==0
    assert S.expand(-Y*M+V**2*y-x*y)==0
    t,u,v,m,d,h=S.symbols("t u v m d h")
    e=-1-d
    def red(f):
        return S.rem(S.expand(f),d*d+d+1,d)
    U=t*t+u*t+1
    V=d*t*t+v*t+e
    M=m*t
    T=-e*t*t-d
    N=red(U*T+V**2)
    assert N.subs(t,0)==0 and S.degree(N,t)<=3
    W=N/(m*t)+h*U
    x,y=V**2-U*M,U**2+V*M
    K=V*(T+(h+1)*M)+W*U
    assert red(S.cancel((W*y-V*x-U*K)*m*t))==0
    R=red(S.rem(2*(T.diff(t)*M-T*M.diff(t))+V*U.diff(t),U,t))
    assert R.subs(t,0)==-2*m-u-2*v
    assert S.expand(R.subs(v,-m-u/2)-(d+S.Rational(1,2))*(u*u-2*m*u-4)*t)==0
    # Trace of T/t modulo each quadratic, by Vieta.
    assert red(e*u+d*u)==-u
    assert red(e*e*v+d*d*v)==-v
    for sign in (1,-1):
        rel=[2*v+2*m+u,u*u-2*m*u-4,u-v-2*m*(sign+1)]
        G=S.groebner(rel,m,v,u)
        if sign==1:
            assert G.reduce(S.Integer(1))[1]==0
        else:
            assert all(G.reduce(f)[1]==0 for f in (v-u,u*u-1))
            for f in (U,V):
                assert red(S.rem(f.subs({t:u*d,v:u}),u*u-1,u))==0
    print("Two center cases excluded by the derivative and the two traces.")

def check_outer(rows):
    for i in (10,12):
        row=rows[i-1]
        def coord(e):
            x,y,z,h=coords(e,row["u"])
            if i==12:
                x,h=y-x,2*y-h
            s=x or y
            return s*x,s*y,s*z,s*h
        outer={(x,y,z,1) for x,y in [(1,0),(0,1),(1,1)] for z in (-1,1)}
        c=coord(row["c"])
        assert c==((0,1,1,1) if i==10 else (1,1,1,1))
        assert {coord(e) for e in row["observed"].split(",")}==(outer-{c})|{(0,1,0,2)}
        assert [coord(row[k]) for k in "ab"]==[(1,0,0,0),(1,0,0,2)]
        print("Five outer observations:",i,row["profile"],"height at B0",2)
    U,V,M,A,B=S.symbols("U V M A B")
    x,y=V**2-U*M,U**2+V*M
    W=U*A+V*B
    P=V*(M*B-V*A)/U+2*M*A
    k=(V**3-U**3)/M-2*U*V
    assert S.expand(W*y-V*x*A-U*(V*P+U*W))==0
    assert S.expand(y*y-x*k-V**2*(M**2+3*U*V-(V**3-U**3)/M))==0

    d,t,u,v,m,a,b=S.symbols('d t u v m a b')
    e=-1-d
    def red(expr):
        return S.expand(S.rem(S.expand(expr),d*d+d+1,d))
    U=t*t+u*t+1
    V=d*t*t+v*t+e
    M=m*t
    A=a*t+b
    D=-d*a*t-e*b
    mB=S.cancel((V*A+U*D)/t)
    assert S.degree(mB,t)<=1
    P=red(V*D+2*M*A)
    Q=red(2*m*P.diff(t)+U.diff(t)*mB)
    E=red(S.rem(P.coeff(a)*Q.coeff(b)-P.coeff(b)*Q.coeff(a),U,t))
    W=red(S.cancel((M**2+3*U*V)*m-(red(V**3-U**3))/t))
    f=[W.coeff(t,j) for j in range(5)]
    def conj(g):
        return red(g.subs(d,e))
    assert [conj(g) for g in f]==f[::-1]
    def eq(f):
        return 8*f[4]**2*f[1]-4*f[4]*f[3]*f[2]+f[3]**3
    g=red(eq(f))
    h=red(f[1]**2*f[4]-f[3]**2*f[0])
    assert conj(g)==red(eq(f[::-1])) and conj(h)==-h
    F=[E.coeff(t),E.subs(t,0),g.coeff(d),g.subs(d,0),h.coeff(d),d*d+d+1]
    assert S.groebner(F,m,u,v,d,order='grevlex',domain=S.QQ).polys[0].as_expr()==1
    print("Six polynomials, degrees",*[S.Poly(j,m,u,v,d).total_degree() for j in F])
    print("Rational Groebner basis [1].")


if __name__=="__main__":
    rows=check()
    check_center(rows)
    check_outer(rows)
    chosen={5,10,12,16,17,18}
    assert len(set(r["profile"] for r in rows))==18
    print("Choices with bound one",1998+len(chosen),"of 2016")
    print("Remaining rows",*(i for i in range(1,19) if i not in chosen))
