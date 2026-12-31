"""Symbolic identities for the six-quadratic recovery argument."""
import limit
from sympy import Matrix, symbols, expand

def zero(p):
    assert expand(p)==0,p

label='ABFGHIJKLMNO'
blocks='1 2 12 13 14 15 23 24 25 34 35 45'.split()
e={s:Matrix([int((str(j) in block) != ('5' in block)) for j in range(1,5)])
   for s,block in zip(label,blocks,strict=True)}
assert Matrix.hstack(*(e[s] for s in 'HIJL')).det()!=0
assert e['I']+e['O']==e['H']+2*e['J']
assert e['L']+e['N']==2*e['H']+e['J']
assert e['A']==e['O']-e['J'] and e['B']==e['N']-e['H']
for j,tags in [(2,'ABFHKN'),(3,'ABFGJO')]:
    assert ''.join(s for s in label if e[s][j]==0)==tags
assert e['M']==Matrix([0,0,1,1])
assert all(e[s][2]==e[s][3] for s in 'IL')
print('Split directions, monic products, cubic decomposition and singleton identities verified.')

t,D,c,k,E,N,O=symbols('t D c k E N O')
v=Matrix([D,-D,-c*O,c*N])
expected=[D,-D,0,D-c*O,D+c*N,-D+c*(N-O),-D-c*O,
          -D+c*N,D+c*(N-O),c*(N-O),c*N,-c*O]
for s,u in zip(label,expected,strict=True):
    zero(v.dot(e[s])-u)
boundary=(D+c*N)*(t-1)*N-t*(D+c*O)*O
# Modulo I, c(N-O)=D. Modulo L, c(N-O)=-D.
zero(boundary-N*(2*(t-1)*D-c*O)-(c*(N-O)-D)*((t-1)*N+t*O))
zero(boundary+O*(c*N+2*t*D)-(c*(N-O)+D)*((t-1)*N+t*O))
p=D-t*E+k*t*(t-1)
q=D+(1-t)*E+k*t*(t-1)
zero(q-p-E)
zero(p.subs(t,0)-D)
zero(q.subs(t,1)-D)
zero((2*(t-1)*D-p).subs(E,D)-(t-1)*(3*D-k*t))
zero((q+2*t*D).subs(E,-D)-t*(3*D+k*(t-1)))
zero((3*D-k*t)+(3*D+k*(t-1))-6*D+k)
print('Quadratic row reduction, two congruences and cancellation of the scalar verified.')

a,b,c,d=symbols('a b c d')
M=Matrix([[a,b,c],[b,c,d]])
m,n,p=(M[:,pair].det() for pair in [(0,1),(0,2),(1,2)])
for u in M*Matrix([p,-n,m]):zero(u)
zero(a**2*d-b**3-a*n-b*m)
assert m.subs(a,0)==-b**2 and p.subs(b,0)==-c**2
assert M.subs({a:1,b:t,c:t**2,d:t**3}).rank()==1
assert M.subs({a:0,b:0,c:0,d:1}).rank()==1
print('Hankel kernel and the rank-one evaluation identities verified, including infinity.')

s,p,r=symbols('s p r')
row=Matrix([s,-s,p,r])
from sympy import diag, zeros
E=Matrix([[row.dot(e[k]).coeff(u) for u in (s,p,r)] for k in 'HIJLNO'])
assert E==Matrix([[1,0,1],[-1,1,1],[-1,1,0],[1,1,1],[0,0,1],[0,1,0]])
M=E.row_join(-diag(1,2,3,4,5,6)*E)
assert M.det()==-50
T=zeros(24,24)
for j in range(6):
    for d in range(4):
        for c in range(3):T[4*j+d,4*c+d]=E[j,c]
    for d in range(2):
        T[4*j+d,12+2*j+d]=-(j+1)
        T[4*j+d+2,12+2*j+d]=-1
assert abs(T.det())==2500
print('Two reduced determinants -50. Absolute full determinant 2500.')
