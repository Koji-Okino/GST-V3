"""Formal congruences in arbitrary multiplicity, before any root substitution."""
import limit
from sympy import QQ, groebner, symbols, expand

# Use formal values in the quotient by C. Only impose relations valid modulo C.
# Membership in the actual ideal suffices over rings with nilpotents.
letters = 'ABFGHIJKLNO'
variables = symbols(' '.join(letters) + ' lam')
A,B,F,G,H,I,J,K,L,N,O,lam = variables
marks = dict(zip(letters,variables[:-1],strict=True))
E = H*K*N-G*J*O-lam*I*L
z,w = A*B*F*H*K*N, A*B*F*G*J*O
x,y = w-B*H*J*L*N,z-A*H*I*J*O
D,Csum = A*I*O-B*L*N,A*I*O+B*L*N
assert not expand(x-y-(w-z+H*J*D))
assert not expand(K*(A*F*G*O-H*L*N)-G*O*(A*F*K-J*L)+lam*I*L**2+L*E)
assert not expand(G*(B*F*K*N-I*J*O)-K*N*(G*B*F-H*I)-lam*I**2*L-I*E)
extra = {'G':[A*F-J*L,Csum], 'K':[B*F+H*I,Csum], 'F':[D],
         'I':[J*L-A*F*K], 'L':[H*I-G*B*F],
         'N':[H*I+G*B*F], 'O':[J*L+A*F*K]}
blocks = '1 2 12 13 14 15 23 24 25 35 45'.split()
units = [-B*H*J*L*N,-A*H*I*J*O,-B*H*J*L*N,z,w,w,z,w,z,w,z]
for (name,split),block,unit in zip(marks.items(),blocks,units,strict=True):
    assert not unit.has(split) and len(unit.as_ordered_terms())==1
    assert unit.as_coeff_Mul()[0] in (1,-1)
    assert unit.free_symbols <= set(marks.values())
    relations = [split, K-G+1, E] + extra.get(name,[])
    basis = groebner(relations,*variables,order='grevlex',domain=QQ)
    assert basis.reduce(unit)[1]!=0
    multiplier = {'I':K,'L':G}.get(name,1)
    for label,entry in zip('1234',(x,y,z,w),strict=True):
        indicator = int((label in block) != ('5' in block))
        test = multiplier*(entry-indicator*unit)
        assert basis.reduce(expand(test))[1]==0, (name,label)
print('Eleven finite splits, four entries each. Ideal membership without taking radicals.')
print('Cancellations K modulo I and G modulo L use pairwise coprimality.')
# Monic finite factors of the specified degrees give the column at infinity.
t=symbols('t')
plain={s:t**(1+int(k in 'FHIJLNO')) for k,s in marks.items()}
assert [expand(c.xreplace(plain)).coeff(t,9) for c in (x,y,z,w)]==[0,0,1,1]
print('Leading column at M and the identities of (7) verified.')
