"""Direct homogeneous checks, with no use of the projection inversion."""
import limit
from itertools import combinations
from pathlib import Path
from functools import reduce
from sympy import Poly, QQ, symbols, discriminant, Matrix

u,v=symbols("u v")
def hom(f):
    return Poly(f,u,v,domain=QQ)

def rank(fs):
    return Matrix([[f.nth(i,9-i) for i in range(10)] for f in fs]).rank()

def check(fs,d):
    forms=list(map(hom,fs))
    assert len(set(forms))==5 and any(f.is_zero for f in forms)
    assert all(f.is_zero or (f.is_homogeneous and f.total_degree()==9) for f in forms)
    assert reduce(lambda f,g:f.gcd(g),forms).is_one
    terms=[(f-g)*(g-h)*(h-f) for f,g,h in combinations(forms,3)]
    assert len(terms)==10 and all(f.total_degree()==27 for f in terms)
    common=reduce(lambda f,g:f.gcd(g),terms)
    assert common.monic()==hom(d).monic() and common.is_sqf
    # An affine calculation with the point [1:0] kept separately.
    aff=[Poly(g.as_expr().subs(v,1),u,domain=QQ) for g in terms]
    infinity=27-max(f.degree() for f in aff)
    d0=reduce(lambda f,g:f.gcd(g),aff)
    assert d0.monic()==Poly(d.subs(v,1),u,domain=QQ).monic()
    assert d0.degree()+infinity==common.total_degree()
    nreal=d0.count_roots()+infinity
    print("Ten products. Gcd degree",common.total_degree(),"affine",d0.degree(),
          "at infinity",infinity,"real",nreal,"rank",rank(forms))
    return forms,int(nreal)

def main():
    rows=(Path(__file__).resolve().parents[1]/'data'/'integers153.txt').read_text('ascii').splitlines()
    def coeff(fs):
        return [' '.join(str(f.nth(i,9-i)) for i in range(10)) for f in fs]
    A=u**2-16*u*v-10*v**2
    B=8*u**2-61*u*v-20*v**2
    C=6*u**3-22*u**2*v-45*u*v**2-10*v**3
    E=12*u**3-104*u**2*v-195*u*v**2-30*v**3
    G=12*u**3-55*u**2*v-48*u*v**2-30*v**3
    F=[-4*(u+v)*(u+3*v)*(2*u-5*v)*C*E,-2*u*(3*u+4*v)*A*B*G,
       -49*u*v*(u+3*v)*(4*u-3*v)*A*C,-v*(u+3*v)*A*B*E,0]
    d=u*v*(u+v)*(u+3*v)*(4*u-3*v)*A*B*C*E*G
    forms,nreal=check(F,d)
    assert coeff(forms)==rows[:5]
    assert nreal==16 and rank(forms)==4 and forms[0].gcd(forms[1]).is_one
    assert forms[1]-forms[3]==hom(-3*(u+v)*(4*u-3*v)*A*B*C)
    ds=[discriminant(f.subs(v,1),u) for f in (A,B,C,E,G)]
    assert ds==[296,4361,1574780,497295120,-28293384]
    print("Discriminants",ds)
    labels=list("12345")+["".join(q) for q in combinations("12345",2)]
    factors=dict(zip("1 2 12 13 14 15 23 24 25 35".split(),[A,u+3*v,v,B,u,u+v,E,C,G,4*u-3*v]))
    for lab,h in factors.items():
        for i,j in combinations(range(5),2):
            g=forms[i]-forms[j]
            same=(str(i+1) in lab)==(str(j+1) in lab)
            assert (g.rem(hom(h)).is_zero if same else g.gcd(hom(h)).is_one)
    assert "".join(str(hom(factors.get(k,1)).total_degree()) for k in labels)=="210001211333010"
    print("All split congruences for 210001211333010 verified. Sole nonreal pair at 25.")
    U=u**4+v**4
    V=2*U-u**4
    S=U-u**3*v
    T=U+(u+v)*u**3
    a=S*V*(u+v)
    b=U*T*(u-2*v)
    c=S*U*(3*u+2*v)
    assert hom(c-a-b-v*V*T).is_zero
    forms,nreal=check([a,b,a+b,c,0],U*V*S*T)
    assert coeff(forms)==rows[5:]
    assert nreal==0 and rank(forms)==3
    print("Degree 16 with no real root. Both integer examples verified.")

if __name__=="__main__":
    main()
