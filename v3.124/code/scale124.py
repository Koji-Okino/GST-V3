from cubics122 import *
D=u**2*v**2*(x*y-p*q)*(p**2*q**2-3*p*q*x*y+x**2*y**2)
assert s.expand(cf(a,1)*cf(d,1)-cf(b,1)*cf(c,1)-D)==0
assert s.expand(cf(F,3)-cf(h,1)*D)==0
assert s.expand(h*F-b*G+a*J)==0
assert s.expand(Z-h*(j+ell)+ell*r*(b-a))==0
assert s.expand(a*cf(b,1)-b*cf(a,1)-(cf(a,0)*cf(b,1)-cf(b,0)*cf(a,1)))==0
print('Endpoint syzygy, Z, bracket and leading coefficient factorization verified over ZZ.')
for z,w in [(a,u**2*p*(2*x*y-p*q)+v**2*x*x*y),(b,v**2*q*(2*x*y-p*q)+u**2*x*y*y),(c,-v**2*x*x*y),(d,u**2*x*y*y-cf(b,1))]:
    assert s.expand(cf(z,1)-w)==0
assert s.expand(cf(h,0)+(1+u*u)*x+(1-2*u)*p)==0
print('Four slopes and constant of h verified.')
