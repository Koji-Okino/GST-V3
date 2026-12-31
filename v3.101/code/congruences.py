"""Split congruences in the dual-number argument for (20)-(22).

These are polynomial identities before substitution in any commutative
coefficient ring. Monic division, normalization, coprimality and the
local-to-global correspondence are justified in the paper.
"""
import limit
from sympy import ZZ
from sympy.polys.rings import ring
from deformation import indicator, ORDER

R,A,B,F,G,H,I,J,K,L,N,O,lam=ring('A B F G H I J K L N O lam',ZZ)
z,w=A*B*F*H*K*N,A*B*F*G*J*O
x,y=w-B*H*J*L*N,z-A*H*I*J*O
relation=H*K*N-G*J*O-lam*I*L
joint=A*I*O+B*L*N
assert z-w==A*B*F*(relation+lam*I*L)
assert x-y==H*J*(A*I*O-B*L*N)-(z-w)
assert x+y-z-w==-H*J*joint
assert x==B*J*(A*F*G*O-H*L*N)
assert y==A*H*(B*F*K*N-I*J*O)
assert K*(A*F*G*O-H*L*N)-G*O*(A*F*K-J*L)+lam*I*L**2==-L*relation
assert G*(B*F*K*N-I*J*O)-K*N*(B*F*G-H*I)-lam*I**2*L==I*relation
print('Global identities and both signed identities of (21) hold modulo HKN-GJO-lambda IL.')

# A column is proportional to the block indicator iff all coordinates
# vanish on the zero block and pair differences vanish on the other.
def tests(name):
    col=[x,y,z,w]
    e=indicator(name)
    c=col[e.index(1)]
    return [p-flag*c for flag,p in zip(e,col)]

for name,symbol in zip('ABHJ',(A,B,H,J)):
    assert all(not p.compose(symbol,0)
               for p in tests(name))
assert (z.compose(F,0),w.compose(F,0))==(0,0)
assert (x-y).compose(F,0)==H*J*(A*I*O-B*L*N)
assert not (y-z).compose(I,0) and not (z-w-A*B*F*relation).compose(I,0)
assert not (x-w).compose(L,0) and not (z-w-A*B*F*relation).compose(L,0)
assert not z.compose(N,0) and not (x-w).compose(N,0)
assert (y-w).compose(N,0)==-A*J*O*(H*I+B*F*G)
assert not w.compose(O,0) and not (y-z).compose(O,0)
assert (x-z).compose(O,0)==-B*H*N*(J*L+A*F*K)
assert not w.compose(G,0) and not z.compose(K,0)
assert (x-z).compose(G,0).compose(K,-1)==B*H*N*(A*F-J*L)
assert (y-w).compose(K,0).compose(G,1)==-A*J*O*(B*F+H*I)
assert indicator('M')==(0,0,1,1)
assert len(ORDER)==12
print('All 11 finite factors checked. The M indicator is (0,0,1,1).')

# Multiply the internal products from the split classes. The leading
# coefficients for the four saturated differences are fixed at M.
factors=dict(zip('ABFGHIJKLNO',R.gens[:-1]))
def internal(i,j):
    product=R.one
    for name in ORDER:
        block=indicator(name)+(0,)
        if block[i]==block[j]:
            assert name!='M'
            product*=factors[name]
    return product

assert [internal(i,j) for i,j in ((2,4),(3,4),(0,3),(1,2))]==[z,w,w-x,z-y]
print('Internal products agree for z, w, x-w and y-z with their normalized signs.')
