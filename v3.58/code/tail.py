"""Rational polynomial inequalities valid on 0 < h <= 1/50, GST v3.58."""
import resource
soft, hard = resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS, (min(v for v in (soft, hard, 27_500_000_000) if v >= 0), hard))
if not __debug__:
    raise SystemExit("Enable assertions.")

from sympy import Poly, Rational as Q, symbols, expand, integrate

s, h = symbols("s h")
a = Q(8,405)
H = Q(1,50)
n = 50
assert 14*12*(n+1)*(2*n+1)*10000*(2*n+1)**3 < 8*2**(n+1)
assert (1+H)**5 < 2  # ratio of the scaled error bound is below one
assert 2*(Q(54)*6/299) < Q(9,4) and Q(9,4)**3 < 12
assert (1+H)**26 < 2
assert 3*a/(1+H) > Q(4,100)
assert a*(2+H)/(1+H)**2 > Q(9,1000)
assert 20*H**4 < Q(1,100000)
assert (Q(3,10000)+20*H**4)*Q(6,100)<Q(1,10000)

def bound(P, power, sign, margin):
    """sign*P(h) > margin*h**power, by a coefficient majorant."""
    assert all(P.nth(k)==0 for k in range(power))
    gap = sign*P.nth(power)-sum(abs(P.nth(k))*H**(k-power)
                                 for k in range(power+1,P.degree()+1))
    assert gap>margin
    return int(gap*10**7)

def check(b, v, t, sign):
    D = 1+h*(s-Q(2,3))+a*h**2+b*h**3
    W = s
    for j in range(1,7):
        R = expand(D*(W.diff(s)-1+W)-W)
        W = expand(W-h**j*integrate(R.coeff(h,j),(s,0,s)))
    terms = Poly(W,h,s).terms()
    assert W.subs(s,0)==0 and all(k<=13 for (j,k),val in terms)
    residual = Poly(D*(W.diff(s)-1+W)-W,h,s)
    assert all(j>=7 for (j,k),val in residual.terms())
    norm = sum(abs(val)*H**(j-7) for (j,k),val in residual.terms())
    assert norm<9

    def at(numer,denom=1):
        # denom**13 * W(h,numer/denom), exactly in Q[h].
        p,d,x = Poly(numer,h),Poly(denom,h),Poly(h,h)
        return sum(val*x**j*p**k*d**(13-k) for (j,k),val in terms)

    denom = (1+h)**2
    numer = denom-a*h**2*(1+h)-b*h**3*(2+h)
    gap = 1-a*h**2-v*h**3
    r1 = bound(at(numer,denom)-Poly(denom,h)**13,3,sign,Q(2,1000))
    r2 = bound(at(gap)-1,3,-sign,Q(15,10000))
    # For the chord use the opposite gap endpoint and the matching t.
    # The smaller b increases the flow, hence gives an upper bound.
    other = 1-a*h**2-(Q(11,1000)-v)*h**3
    r3 = bound(at(other*t)-Poly(t,h),4,-sign,Q(13,100000))
    print(b,v,int(norm*10**7),r1,r2,r3)

if __name__=="__main__":
    print("b v norm_floor7 barrier_margin_floor7 gap_margin_floor7 chord_margin_floor7")
    check(Q(9,1000),Q(9,1000),3*a*h-Q(4,100)*h**2,1)
    check(Q(16,1000),Q(2,1000),3*a*h,-1)
    print("PASS")
