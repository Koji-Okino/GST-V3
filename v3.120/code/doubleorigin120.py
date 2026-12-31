"""Count the 90 directions with simultaneous double zero at the origin.
Exclude every one of them for actual solutions.

This uses the splitting into four cases from directions120.py.
All number-field tests are exact in Q[w]/(f) for irreducible f.
"""
import limit
from directions120 import (u,v,x,y,p,q,T,QQ,Poly,groebner,expand,
                           pair,k,red,prod,raw,f1,swap)
from sympy import symbols
from sympy.polys.rings import ring
from functools import lru_cache
from collections import Counter

R,w=ring("w",QQ)

def specialize(left,right,a,b,minimal):
    """left and right express u and v as polynomials in the same parameter.

    If the minimal polynomial has variable v then left depends only on v
    and right=v. Otherwise left=u and right is a rational constant.
    """
    z=minimal.gens[0]
    assert minimal.is_irreducible
    modulus=R.from_dict(minimal.monic().as_dict())
    def ev(expr):
        return R.from_dict(Poly(expr,z,domain=QQ).as_dict())%modulus
    U,V=ev(left),ev(right)
    x0,p0=map(R,pair(a,U))
    y0,q0=map(R,pair(b,V))
    ka,kb=ev(k(a,u).subs(u,left)),ev(k(b,v).subs(v,right))
    if not (U*V*x0*p0*y0*q0*ka*kb)%modulus:
        # Table (25) lists one rejected lift after filtering the v-eliminant.
        assert a+b=='DD' and U==R.zero and V==R.one
        assert (x0,p0,y0,q0)==(-R.one,R.zero,R.one,R.one)
        assert (ka,kb)==(-R.one,R.one)
        return 'unit'
    if a=='B':
        assert (U-1)*(V-1)%modulus
    # Clear the scale denominator by choosing a projective representative.
    x0,p0,y0,q0=[j%modulus for j in (x0*kb,p0*kb,y0*ka,q0*ka)]
    # C and D can meet only at 3*u=1 (or 3*v=1 on the other side).
    assert a=="B" or ((3*U-1)%modulus and (3*V-1)%modulus)
    def evaluate(values):
        @lru_cache(None)
        def monomial(mm):
            for i,e in enumerate(mm):
                if e:
                    rest=mm[:i]+(e-1,)+mm[i+1:]
                    return monomial(rest)*values[i]%modulus
            return R.one
        row=[R.zero]*5
        for mm,c in raw.items():
            j=sum(mm[2:])-3
            row[j]=row[j]+monomial(mm)*c
        assert row[:2]==[R.zero,R.zero]
        return row[2:]
    a0,b0,c0=evaluate((U,V,x0,y0,p0,q0))
    a1,b1,c1=evaluate((V,U,y0,x0,q0,p0))
    assert (1+U**2)*x0%modulus+(1-2*U)*p0%modulus == (1+V**2)*y0%modulus+(1-2*V)*q0%modulus
    if U==V and x0==y0 and p0==q0:
        assert a0
        return "fixed"
    res=(a0*c1-c0*a1)**2-(a0*b1-b0*a1)*(b0*c1-c0*b1)
    assert res%modulus
    return 'resultant'

def check(a,b):
    i,j=pair(a,u)
    m,n=pair(b,v)
    ka,kb=k(a,u),k(b,v)
    sub={x:i,p:j,y:T*m,q:T*n}
    unit=u*v*i*j*m*n*ka*kb
    if a=='B':
        unit*=(u-1)*(v-1)
    allowed=Poly(unit,u,v,domain=QQ)
    rows=[Poly(g.xreplace(sub),T,u,v,domain=QQ).terms_gcd()[1]
          for g in (f1,f1.xreplace(swap))]
    # K=0. Keep the factors possible on the endpoint open set.
    def zero(letter,t):
        return {'B':3*t**2-3*t+2,'C':t+2,'D':t**2-t+1}[letter]
    gb=groebner([zero(a,u),zero(b,v)]+[h.as_expr() for h in rows],
                u,v,T,domain=QQ,order='lex')
    if a+b=='CC':
        assert list(gb)==[u+2,v+2,T+1]
        for sign in (1,-1):
            vals=(-2,-2,-sign,sign,sign,-sign)
            row=[0]*5
            for mm,c in raw.items():
                row[sum(mm[2:])-3]+=c*prod(d**e for d,e in zip(vals,mm))
            assert row==[0,0,-384*sign,512,0]
    else:
        assert list(gb)==[1]
    # K nonzero. Eliminate T by solving the linear endpoint equation.
    tests=[]
    for h in rows:
        power=h.degree(T)
        homogeneous=sum(c*ka**e*kb**(power-e)*u**i*v**j
                        for (e,i,j),c in h.terms())
        tests.append(red(Poly(homogeneous,u,v,domain=QQ),allowed))
    def lex(seq):
        return list(groebner(seq,u,v,domain=QQ,order='lex'))
    last=Poly(lex(tests)[-1],u,v,domain=QQ)
    eliminant=Poly(red(last,allowed),v,domain=QQ)
    if a+b=='DD':
        # The reflected candidate has already been removed with v=0.
        assert last.eval(v,0).is_zero and eliminant.eval(0)!=0
    counts=Counter()
    real=Counter()
    def visit(left,right,poly):
        key=specialize(left,right,a,b,poly)
        counts[key]+=poly.degree()
        real[key]+=poly.count_roots()  # real-line Sturm count on each factor
    degrees=[]
    for f,e in eliminant.factor_list()[1]:
        degrees.append((f.degree(),e))
        if a+b in ('CD','DD') and f.degree()==1:
            assert (f.monic().as_expr(),e) in ((v+1,1),(v-1,2))
        first,last=lex(tests+[f.as_expr()])
        assert last==f.monic().as_expr()
        if f.degree()>1:
            left=expand(u-first)
            assert not left.has(u)
            visit(left,v,f)
        else:
            assert not first.has(v)
            if a+b=='DD' and last==v-1:
                assert expand(first-u*(u-1)**2*(u+1))==0
                assert Poly(first,u,domain=QQ).gcd(allowed.eval(v,1)).as_expr()==u
                print('DD at v=1: h=u*(u-1)^2*(u+1), gcd with unit product=u.')
            for g,r in Poly(first,u,domain=QQ).factor_list()[1]:
                visit(u,expand(v-last),g)
    assert sorted(degrees)=={
        'BB':[(4,1),(12,1)],
        'CC':[(1,1),(2,1),(3,1)],
        'CD':[(1,1),(1,2),(3,1),(12,1)],
        'DD':[(1,1),(1,2),(3,1),(5,1),(12,1)]}[a+b]
    rr=tuple(real[t] for t in ('unit','fixed','resultant'))
    out=tuple(counts[t] for t in ('unit','fixed','resultant'))
    print(a+b,'factors (degree, exponent)',sorted(degrees),
          'unit/fixed/resultant',out,'real',rr,flush=True)
    assert rr=={'BB':(0,2,0),'CC':(0,2,4),
                'CD':(0,0,3),'DD':(1,3,6)}[a+b]
    assert out=={'BB':(0,4,12),'CC':(0,4,4),
                 'CD':(0,0,19),'DD':(1,7,20)}[a+b]

    if out[0]:
        print('DD rejected lift (u,v)=(0,1), [x:p:y:q]=[-1:0:-1:-1], u=p=0.')
    # Discard column one of the triples before summing the two valid classes.
    return out[1:],rr[1:]

if __name__=='__main__':
    table=[check(a,b) for a,b in ('BB','CC','CD','DD')]
    for field,expected in enumerate(((90,15,37,53),(24,7,8,16))):
        # Include both CD and its reflection DC, then add (23) exactly once.
        bb,cc,cd,dd=[sum(row[field]) for row in table]
        subtotals=(bb,cc,cd,cd,dd,1)
        assert subtotals==((16,8,19,19,27,1),(2,6,3,3,9,1))[field]
        print(('Complex','Real')[field],'BB, CC, CD, DC, DD, (23):',subtotals,'sum',sum(subtotals))
        fixed,nonfixed=[sum(row[field][j]*n for row,n in zip(table,(1,1,2,1)))
                        for j in range(2)]
        assert nonfixed%2==0
        total=fixed+nonfixed+1
        assert total==sum(subtotals)
        summary=(total,fixed,nonfixed//2,fixed+1+nonfixed//2)
        assert summary==expected
        print(('Complex','Real')[field],'total, fixed lifts, pairs, orbits:',summary)
    print('Zero common endpoint value: only CC, incompatible linear factors.')
    print('Simultaneous double zero at the origin excluded at every solution.')
