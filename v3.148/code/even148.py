"""Integer identities for the two real signs and the cubic section."""
import limit
from flint import fmpz_mpoly_ctx as ctx
r=ctx.get(('x','y','z','h','s','u','v'))
x,y,z,h,s,u,v=r.gens()
Q=(x+y+z)**2-2*(x*x+y*y+z*z)+5*h*h
Dd=sum((u*u-h*h)**2*2 for u in (x,y,z))-(x*x+y*y+z*z-3*h*h)**2
F=(Dd-Q**2)//4
L=x-z-2*h
P=5*h+5*z-2*y
R=(z+h)*(y-h)*(y+h)
def q(i,j,k):return 2*h*h-i*i+i*j+i*k+j*k
a=q(x,y,z);b=q(y,x,z)
C=R+L*(a+s*Q);C1=(F+P*C)//L
assert F==L*C1-P*C
assert Dd-Q**2==4*F
one=r.constant(1)
def at_left(f):
    return f.compose(-one,2*u-1,2*v-1,one,s,u,v)
assert at_left(Q)==4*(2-u-v-(u-v)**2)
assert at_left(F)==16*(u-1)*(v-1)*((u-v)**2-1)
for e in (1,-1):
    assert F.compose(x,e*h,z,h,s,u,v)==(x+e*h)*(z+e*h)*((x-z)**2-4*h*h)
assert x*(z-y)+y*(x-z)+z*(y-x)==0
assert y*(x-z)**2-z*(y-x)**2 == (y-z)*(x*x-y*z)
print('Endpoint, rank and plane identities verified.')
nodes=[(0,1,1,0),(1,0,1,0),(1,1,0,0),
       (1,-1,-1,1),(-1,1,-1,1),(-1,-1,1,1),
       (-1,1,1,1),(1,-1,1,1),(1,1,-1,1)]
K=R+L*a
def at(poly,p):
    return poly(*p,0,0,0)
for i,p in enumerate(nodes):
    assert at(Q,p)==at(F,p)==at(K,p)==0
    assert (at(L,p)==0)==(i in (1,3,8))
    if i in (1,3,8):
        assert all(at(K.derivative(j),p)==0 for j in range(4))
    assert at(a,p)==int(i==0) and at(b,p)==int(i==1)
assert C1.compose(h,y,-h,h,s,u,v)==(y*y-h*h)*((2*s+1)*y-3*h)
print('Nine labels, three double conditions, two quadrics and the contact value verified.')
co=[-3*s*s,8*s*s+s,-5*s*s-s,5*s*s-s,9*s-5*s*s,-8*s,
    s-2*s*s,3-4*s,-4]
E=sum(co[3*i+j]*u**i*v**j for i in range(3) for j in range(3))
assert all(i+j+k<=4 for _,_,_,_,k,i,j in E.to_dict())
num=sum(c*a**i*b**j*Q**(4-i-j-k)*L**(2-k)*(-K)**k
        for (_,_,_,_,k,i,j),c in E.terms())
quot,rem=divmod(num,F)
assert not rem and num==F*quot and (len(num),len(quot))==(250,72)
assert num.total_degree()==10 and quot.total_degree()==6
print('Degree 10 identity after clearing denominators:',len(num),'terms and',len(quot),'quotient terms.')
w=s*(s+1)
D=E.discriminant('u')
assert D==-w*(v-1)*(16*v**3-12*v**2+15*w*v+w)
assert D.discriminant('v')==-6912*w**7*(2*s+1)**6*(125*w-16)
print('Both discriminant identities verified over the integers.')
