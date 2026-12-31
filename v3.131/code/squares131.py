"""Exclude a squared ratio equal to -1 via exact Gaussian norms."""
import limit
from restrictions131 import R,t,w,T,m,n,q,phi,f,g,h,k,exact,section


def verify():
    section('-1',-R**0,R**0,R**0,(192,207,281,75),True)
    modulus = w*w+1
    def conjugate(a):
        return a.compose(R**0,R,t,-w)
    def norm(a):
        y = (a*conjugate(a))%modulus
        assert y.degrees()[3]==0
        return y
    divisor = (t**3*T**7*m**5*n**24*q**3*phi**2)%modulus
    assert divisor.degrees()[2]==74
    out = []
    for a in (g,h,k):
        p = (f%modulus).resultant(a%modulus,'R')%modulus
        r = exact((p*conjugate(divisor))%modulus,norm(divisor))
        assert (r*divisor-p)%modulus == 0
        out.append(norm(r))
        print('Resultant degree',p.degrees()[2],'quotient norm degree',out[-1].degrees()[2],flush=True)
    assert [a.degrees()[2] for a in out]==[236,266,414]
    assert out[0].gcd(out[1]).gcd(out[2]).degrees()[2]==0
    print('The three quotient norms have constant gcd.')


if __name__=='__main__':
    verify()
