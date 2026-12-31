"""Specialize the integral relations over the indicated prime fields."""
from geometry import e, necessary, D,F,G,S, contact
from project import FACTORS,verify,value,ZZ
from sympy.polys import galoistools as gt
from sympy import isprime
from functools import reduce

# Lists returned here use descending powers, as in galoistools.
def specialize(f,p,z0,v0,u0=None):
    index=0 if u0 is None else 3
    out=[0]*(1+max(k[index] for k in f))
    for (i,j,k,l),c in f.items():
        if u0 is None:assert l==0
        pos=i if u0 is None else l
        out[pos]+=int(c)*pow(z0,j,p)*pow(v0,k,p)*(1 if u0 is None else pow(u0,i,p))
    return gt.gf_strip([t%p for t in out[::-1]])

def common(polys,p):
    return reduce(lambda a,b:gt.gf_gcd(a,b,p,ZZ),polys)

def roots(q,p):
    assert q
    roots=[t for t in range(p) if value(q[::-1],t)%p==0]
    assert len(roots)==len(q)-1 # all roots accounted for, each simple
    return roots

def last(forms):
    for j,p in [(7,23),(8,71)]:
        h=[x%p for x in FACTORS[j][::-1]]
        assert isprime(p) and h[0] and gt.gf_irreducible_p(h,p,ZZ)
        print("Irreducible degree",len(h)-1,"modulo",p)
    ms=necessary()
    # Rational half, both quadratics, and degrees 12 and 18.
    cases=[(3,10007,5004),(4,10007,7367),(6,10009,7039),
           (7,10009,9822),(8,10009,2718)]
    count=0
    rejected=0
    for j,p,t in cases:
        assert isprime(p) and value(FACTORS[j],t)%p==0
        fs=[gt.gf_strip([value(row,t)%p for row in q[::-1]]) for q in forms]
        # At 1/2 first specialize over Q. Confirm the actual degrees.
        if j==3:
            for q,f in zip(forms,fs):
                actual=max(i for i,row in enumerate(q) if value(row[::-1],2))
                assert len(f)-1==actual
        else:assert len(fs[0])==14
        vs=roots(common(fs,p),p)
        print("Prime",p,"z",t,"degrees",[len(q)-1 for q in fs],"v",vs)
        for b in vs:
            inp=[specialize(q,p,t,b) for q in [e]+ms]
            assert len(inp[0])==3
            us=roots(common(inp,p),p)
            print("  v",b,"u",us)
            for a in us:
                d,f,g,ss,nn=[specialize(q,p,t,b,a) for q in (D,F,G,S,contact)]
                assert len(ss)==5
                divisor=common([d,f,g,ss],p)
                if len(divisor)<3:
                    assert len(divisor)==1
                    rejected+=1
                    print("    u",a,"common degree",len(divisor)-1)
                    continue
                assert len(divisor)==3
                rem=gt.gf_rem(nn,gt.gf_mul(divisor,divisor,p,ZZ),p,ZZ)
                assert len(rem)==4 and rem[0]!=0
                print("    u",a,"monic O",divisor,"remainder",rem)
                count+=1
    assert count==5 and rejected==2
    print("Five nonzero remainders. No path survives.")

if __name__=='__main__':
    last(verify())
