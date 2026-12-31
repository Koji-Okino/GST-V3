"""Recheck the cubic exclusions by modular Sylvester determinants.

Use the six stripped inputs, units and arithmetic helpers from cubics138.
Integer polynomial interpolation and equality of the claimed gcd with
the full gcd over Q are verified in cubics138 itself.
"""
import limit
from math import factorial
from flint import fmpz, nmod_mat, nmod_poly
from cubics138 import tests, det, exact

p = 1000003
assert fmpz(p).is_prime()


def sylvester(f,g):
    def coeff(h):
        out = []
        for j in range(h.degrees()[4]+1):
            out.append(exact(h.subs({'w':0}),factorial(j)))
            h = h.derivative('w')
        return out
    A,B = coeff(f),coeff(g)
    M = []
    for row,other in [(A,B),(B,A)]:
        for shift in range(len(other)-1):
            M.append([0]*shift+row+[0]*(len(other)-2-shift))
    return det(M,range(len(M)))


def projection(f,g,units):
    r = sylvester(f,g)
    for u in units:
        while not r % u:
            r = exact(r,u)
    return exact(r,r.content())


def matrix(poly):
    rows = [nmod_poly([],p) for i in range(poly.degrees()[3]+1)]
    for (a,b,i,j,k),n in poly.terms():
        assert a==b==k==0
        rows[j][i] = int(n)
    return rows


def resultant(left,right,x):
    M = []
    for row,other in [(left,right),(right,left)]:
        values = [int(f(x)) for f in row]
        for shift in range(len(other)-1):
            M.append([0]*shift+values+[0]*(len(other)-2-shift))
    return int(nmod_mat(M,p).det())


def interpolate(A,B):
    degree = int(A.degrees()[3]*B.degrees()[2]+A.degrees()[2]*B.degrees()[3])
    left,right = matrix(A),matrix(B)
    f,g = nmod_poly([],p), nmod_poly([1],p)
    for i in range(degree+2):
        x = -7-i
        delta = (resultant(left,right,x)-int(f(x)))%p
        if i == degree+1:
            assert not delta
        f += g * (delta*pow(int(g(x)),-1,p)%p)
        g *= nmod_poly([-x,1],p)
    return f


if __name__ == '__main__':
    F,units = tests()
    for label,i,degrees,exponents in [
        ('C',0,[508,583],(13,56,12,16,12,46,10)),
        ('H',2,[1324,1550],(12,39,0,12,0,16,18))]:
        A,B,C = [projection(F[i],F[j],units) for j in (i+1,4,5)]
        r,s = interpolate(A,B),interpolate(A,C)
        assert [r.degree(),s.degree()] == degrees
        z = nmod_poly([0,1],p)
        terms = [z,z-1,z-2,z*z-z-1,3*z*z-3*z+1,z*z-z+1,-z*z+3*z-1]
        g = nmod_poly([1],p)
        for f,e in zip(terms,exponents,strict=True):
            g *= f**e
        assert r.gcd(s)*int(g.leading_coefficient()) == g
        print('Case',label,'Sylvester degrees',*degrees,'gcd',g.degree(),'verified modulo',p)
