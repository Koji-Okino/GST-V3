"""Rank certificates for absence of two quadratic syzygies."""
import limit
from itertools import combinations, combinations_with_replacement
from math import prod
from sympy import Matrix, Poly, symbols

def check():
    labels = 'FGHIJKLMNO'
    # Pairs in lexicographic order. Use the block away from 5.
    e = {k:tuple(int((j in pair)!=(5 in pair)) for j in range(1,5))
           for k,pair in zip(labels,combinations(range(1,6),2))}
    quadrics = list(combinations_with_replacement(range(4),2))
    def evaluation(seq):
        return Matrix([[e[k][i]*e[k][j]for i,j in quadrics] for k in seq])
    E = evaluation(labels)
    B = evaluation('FHIJLNO')
    assert E.det()==-3 and B[:,:7].det()==-1
    X = x,y,z,w = symbols('x y z w')
    Q = ((y-z)*(x-y-z),(w-x+y)*(x-y+z),(w-x)*(w+x-y))
    assert all(q.subs(dict(zip(X,e[k])))==0 for q in Q for k in 'FHIJLNO')
    cubics = list(combinations_with_replacement(range(4),3))
    L = Matrix([[Poly(a*q,*X).coeff_monomial(prod(X[i]for i in index))
                  for index in cubics]for a in X for q in Q])
    minor = L[:,(0,1,2,3,4,5,6,8,9,11,13,17)].det()
    assert minor==-4
    print('Pair-direction quadratic evaluation: determinant',E.det())
    print('Seven-direction minor:',B[:,:7].det())
    print('Cubic multiplication minor:',minor)
if __name__=='__main__':
    check()
