"""The augmented determinant used to count finite real fibers.

Requires reduced.py, model.py, limit.py and SymPy. These checks concern
symbolic degrees and coefficients. The arguments on the local rings at
a singular point and at infinity are given in the text.
"""
import limit
from itertools import combinations
from math import prod
from sympy import Matrix, expand, symbols

from reduced import WEIGHTS, degree, eliminate


def main():
    _, equations, _ = eliminate()
    degrees = [degree(p) for p in equations]
    products = [prod(d) for d in combinations(degrees,12)]
    assert len(products) == 455
    max_total = max(sum(d) for d in combinations(degrees,12))
    assert max_total == 43 and sum(WEIGHTS) == 15
    aug = max_total + 2 - sum(WEIGHTS)
    t,c,d,e = symbols("t c d e")
    x8,y8,x7,y7 = symbols("x8 y8 x7 y7")
    vec = Matrix([x8*t**8+x7*t**7,y8*t**8+y7*t**7])
    moved = (-9*c+d/t)*vec + (c*t+e)*vec.diff(t)
    head = Matrix([expand(p).coeff(t,8) for p in moved])
    assert head == -c*Matrix([x8,y8])
    assert x8*head[1]-y8*head[0] == 0
    print("Variation in the two leading coefficients is proportional.")
    # Euler relation for the weighted leading parts of the reduced system.
    ring = equations[0].ring
    v = ring.gens
    def leading(p):
        return ring.from_dict({m:q for m,q in p.items()
                              if sum(i*j for i,j in zip(m,WEIGHTS))==degree(p)})
    def euler(p):
        return sum(w*x*p.diff(x) for w,x in zip(WEIGHTS,v))
    for p in equations:
        q=leading(p)
        assert euler(q) == degree(q)*q
    a,b,f,_,h,i,_,j,_,ell,_,n,o = v
    X,Y = f-a-h-ell-n+o, f-b-i-j+n-o
    assert X*euler(Y)-Y*euler(X)==0
    print("Weighted Euler identities: 15 rows and the direction row.")
    B = max(products)//prod(WEIGHTS)
    assert aug==30 and B==933120
    assert B*aug//4 == 6998400
    assert B*(aug-1)//4 == 6765120
    print("Augmented degree 30. Without the saving at infinity:",B*aug//4)
    print("Conditional total after saving one degree:",B*(aug-1)//4)


if __name__=="__main__":
    main()
